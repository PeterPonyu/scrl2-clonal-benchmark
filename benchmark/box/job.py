"""The box's job launcher: runs a run list through the benchmark's own drivers and capped wrapper, sharing the box by a
memory budget (plan, sections 23 and 24).

    python3 -I job.py run --runlist FILE [--box /root/bench] [--tag matrix] [--fake] [--dry-run]
    python3 -I job.py status [--box /root/bench] [--tag matrix]

The run list (TSV, one run per line, in priority order: largest first) has the columns
    run_id  dataset  tool  heavy  alone  needs  lock  record  command
- heavy: 1, 0 or auto (benchmark/stageb/heavy.py <dataset> <tool> at dispatch, the answer the driver itself gets): a
  heavy run reserves the wrapper's 32 GiB cap, a light one its 7 GiB cap;
- alone: 1 for Q5's runs (the accuracy runs at the defaults, both arms): they start only on an empty box, and nothing
  starts beside them; every other run (0) shares the box;
- needs: dataset ids of datasets.tsv that must be fetched, checked (and for tier 2 built) first ('-' for none);
- lock: runs that share a key never run at the same time (a driver builds a perturbation's inputs once, under a check
  that a second driver could race); '-' for none;
- record: the run_status.json the wrapper writes, relative to the capsule ('-' if none);
- command: run with bash from the capsule, e.g. `bash benchmark/stageb/dryrun_perturbed.sh larry keep:0.9:0 pba`.

Sharing (section 23): a run starts only while (a) a slot is free: BOX_SLOTS slots of 8 cores (slot k is cores 8k to
8k+7; the taskset stand-in in shim/ pins the wrapper's run there, and each slot has its own lock folder, so the
wrapper's own slot locks never serialise the box), (b) the caps of the running runs, plus its own, plus the reserve
BOX_RESERVE_GIB fit in the box's memory BOX_RAM_GIB, (c) for a GPU run (PRESCIENT), the GPU is free: one GPU run at a
time, and (d) the free disk is at least BOX_MIN_FREE_GIB. If nothing runs and nothing can start for want of disk, the
job writes out/guard/STOP-REQUEST and ends (exit 5): the box is stopped and reported, never left idle. Q5's runs run
alone. A shared run that exceeds its time limit is repeated alone before it is called unfinished (its first receipt
kept as <run_id>.shared.json); a light run stopped at the light cap is run again as heavy (its first receipt kept as
<run_id>.lightcap.json); a run the machine killed (an out-of-memory kill below the cap, or a signal: faults of the
machine, never results; plan, section 20) is run again alone, once (its first receipt kept as <run_id>.fault.json). Data: a run waits for its datasets' .ok markers; once the fetch has ended (out/data/FETCH-DONE)
a dataset without one is not available, and its runs get receipts at once.
Time limit (section 24): every matrix run gets BENCH_TIME_LIMIT = round(1800 x r), r read from out/xcheck/R-FIXED.json
(written once by the cross-check, never changed); the cross-check's own runs (--tag xcheck) get 1800 x 4 = 7200 s,
passed the same way, so that a machine up to 4 times slower than the laptop is measured. At the matrix job's start, job.py prints ledger lines (r, and the size
and sha256 of each file fetched without a published checksum) and writes them to out/job/<tag>/LEDGER-LINES.md.
PRESCIENT: PRESCIENT_ON_BOX=1 (the default) runs it on the box's GPU; 0 leaves its runs to the laptop's GPU, each with
a receipt saying so (its times are then another machine's).
Each run's environment drops the instance's key and any other key or token variable. Every run gets a receipt
out/job/<tag>/receipts/<run_id>.json (times, exit code, slot and cores, the reservation, the record's verdict and
sha256, whether its logs show a full disk) and a log out/job/<tag>/logs/<run_id>.log. STATUS.json is rewritten every
few seconds; ALL-DONE is written at the end. Each run is waited on by its own PID. SIGTERM (the guard at a cap) stops
the running runs and records them as stopped by the guard.
--fake runs nothing of the benchmark (a stand-in writes each run_status.json); --dry-run prints the plan.
"""
import argparse
import csv
import hashlib
import json
import os
import re
import shutil
import signal
import subprocess
import sys
import time

COLS = ['run_id', 'dataset', 'tool', 'heavy', 'alone', 'needs', 'lock', 'record', 'command']
GPU_TOOLS = ('prescient',)
ENV_OF_TOOL = {'cellrank': 'main', 'palantir': 'main', 'scrl': 'main', 'floors': 'main', 'statot': 'statot',
               'moscot': 'moscot', 'pba': 'pba', 'wot': 'wot', 'fatecompass': 'fatecompass', 'lineageot': 'lineageot',
               'slingshot': 'r-include', 'stemnet': 'r-stemnet', 'prescient': 'prescient'}
HEAVY_GIB, LIGHT_GIB = 32.0, 7.0                     # the wrapper's caps (run_capped.sh: 32G and 7G)
BASE_LIMIT_S, MAX_R = 1800, 4.0
DISK_FULL = re.compile(r'No space left on device|Disk quota exceeded|\[Errno 28\]')
MACHINE_FAULTS = ('killed by an out-of-memory kill below the cap', 'killed by a signal')   # run_capped.sh's verdicts
SECRET_ENV = re.compile(r'(API_KEY|_TOKEN|SECRET|PASSWORD)', re.I)
STOP = {'flag': False}


def now():
    return time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())


def base_tool(tool):
    t = tool.split('_seed')[0]
    for k in sorted(ENV_OF_TOOL, key=len, reverse=True):
        if t == k or t.startswith(k + '_'):
            return k
    return t


def sha256(path):
    h = hashlib.sha256()
    with open(path, 'rb') as fh:
        for b in iter(lambda: fh.read(1 << 20), b''):
            h.update(b)
    return h.hexdigest()


def read_runlist(path):
    with open(path, newline='') as fh:
        rows = [r for r in csv.reader(fh, delimiter='\t') if r and not r[0].startswith('#')]
    if rows[0] != COLS:
        sys.exit(f'job: {path}: the header must be {" ".join(COLS)}')
    runs = [dict(zip(COLS, r)) for r in rows[1:]]
    ids = [r['run_id'] for r in runs]
    if len(set(ids)) != len(ids):
        sys.exit('job: run_id values must be unique')
    for r in runs:
        if len(r) != len(COLS) or r['heavy'] not in ('0', '1', 'auto') or r['alone'] not in ('0', '1'):
            sys.exit(f'job: bad row {r}')
    return runs


def mem_gib():
    """The box's memory: the smaller of MemTotal and the container's cgroup limit."""
    t = int(next(line.split()[1] for line in open('/proc/meminfo') if line.startswith('MemTotal'))) / 2 ** 20
    for p in ('/sys/fs/cgroup/memory.max', '/sys/fs/cgroup/memory/memory.limit_in_bytes'):
        try:
            v = open(p).read().strip()
            if v != 'max' and int(v) < 2 ** 60:
                t = min(t, int(v) / 2 ** 30)
        except (OSError, ValueError):
            pass
    return t


class Job:
    def __init__(self, a):
        self.a = a
        self.box = os.path.abspath(a.box)
        self.cap = os.path.join(self.box, 'capsule')
        self.dir = os.path.join(self.box, 'out', 'job', a.tag)
        self.rec_dir = os.path.join(self.dir, 'receipts')
        self.log_dir = os.path.join(self.dir, 'logs')
        self.data_dir = os.path.join(self.box, 'out', 'data')
        self.t0 = time.time()
        self.ram = a.ram_gib or float(os.environ.get('BOX_RAM_GIB') or mem_gib())
        self.reserve = a.reserve_gib if a.reserve_gib is not None else float(os.environ.get('BOX_RESERVE_GIB', '40'))
        self.slots = a.slots or int(os.environ.get('BOX_SLOTS', '1'))
        self.prescient_on_box = os.environ.get('PRESCIENT_ON_BOX', '1') == '1'
        self.r, self.limit = None, int(BASE_LIMIT_S * MAX_R)     # the cross-check measures at 1800 x 4 = 7200 s

    # --- what may run -------------------------------------------------------------------------------------------
    def blocked_reason(self, r):
        tool = base_tool(r['tool'])
        if tool in GPU_TOOLS and not self.prescient_on_box:
            return ('not run on the box (PRESCIENT_ON_BOX=0): a GPU entrant left to the laptop GPU; its times are then '
                    "another machine's")
        if self.a.fake:
            return None
        st = os.path.join(self.box, 'out', 'setup', 'status.json')
        envs = json.load(open(st)).get('envs', {}) if os.path.exists(st) else {}
        env = ENV_OF_TOOL.get(tool)
        if env and envs.get(env, {}).get('ok') is not True:
            return f'not run on the box: environment {env} was not built (a fault of the machine; out/setup/{env}.log)'
        if envs.get('matrix', {}).get('ok') is not True:
            return 'not run on the box: the harness environment (env/matrix) was not built'
        if self.a.tag != 'xcheck':
            xc = os.path.join(self.box, 'out', 'xcheck', 'crosscheck.json')
            if not os.path.exists(xc):
                return 'not run on the box: no cross-check record (out/xcheck/crosscheck.json)'
            v = json.load(open(xc)).get('tools', {}).get(tool, {}).get('verdict', '')
            if not v.startswith('PASS'):
                return f'not run on the box: cross-check {v or "not made for this tool"} (out/xcheck/crosscheck.json)'
        return None

    def data_state(self, r):
        need = [n for n in r['needs'].split(',') if n and n != '-']
        if self.a.fake and not self.a.fake_data:
            return 'ready', None
        for n in need:
            if os.path.exists(os.path.join(self.data_dir, f'{n}.failed')):
                return 'failed', n
        fetched = os.path.exists(os.path.join(self.data_dir, 'FETCH-DONE'))
        for n in need:
            if not os.path.exists(os.path.join(self.data_dir, f'{n}.ok')):
                return ('missing' if fetched else 'waiting'), n
        return 'ready', None

    def is_heavy(self, r):
        if r['heavy'] in ('0', '1'):
            return r['heavy'] == '1'
        if self.a.fake:
            return False
        py = os.path.join(self.cap, 'env', 'matrix', 'bin', 'python')
        out = subprocess.run([py, '-I', 'benchmark/stageb/heavy.py', r['dataset'], r['tool']], cwd=self.cap,
                             capture_output=True, text=True)
        return out.stdout.strip() != '0'       # unknown or an error counts as heavy (plan, section 20)

    def free_disk_gib(self):
        if self.a.fake:
            return self.a.fake_free_gib if self.a.fake_free_gib is not None else 1e9
        s = shutil.disk_usage(self.box)
        return s.free / 2 ** 30

    # --- records ------------------------------------------------------------------------------------------------
    def receipt_path(self, r):
        return os.path.join(self.rec_dir, r['run_id'] + '.json')

    def disk_full_in_logs(self, r):
        logs = [os.path.join(self.log_dir, r['run_id'] + '.log')]
        if r['record'] != '-':
            logs.append(os.path.join(self.cap, os.path.dirname(r['record']), 'run.log'))
        for p in logs:
            try:
                with open(p, errors='replace') as fh:
                    if DISK_FULL.search(fh.read()):
                        return True
            except OSError:
                pass
        return False

    def write_receipt(self, r, **kw):
        rec = dict(run_id=r['run_id'], dataset=r['dataset'], tool=r['tool'], alone=r['alone'] == '1',
                   command=r['command'], record=r['record'], time_limit_s=self.limit, r=self.r, **kw)
        if r['record'] != '-':
            p = os.path.join(self.cap, r['record'])
            if os.path.exists(p):
                try:
                    st = json.load(open(p))
                    rec.update(record_verdict=st.get('verdict'), record_started=st.get('started'),
                               record_sha256=sha256(p))
                except (OSError, ValueError) as e:
                    rec.update(record_verdict=f'unreadable record: {e}')
            else:
                rec.update(record_verdict=None)
        rec['disk_full'] = self.disk_full_in_logs(r)
        tmp = self.receipt_path(r) + '.tmp'
        with open(tmp, 'w') as fh:
            json.dump(rec, fh, indent=1)
        os.replace(tmp, self.receipt_path(r))
        return rec

    def status(self, pending, running, done, note=''):
        tmp = os.path.join(self.dir, 'running.pids.tmp')
        with open(tmp, 'w') as fh:
            fh.write(''.join(f'{pid}\n' for pid in running))
        os.replace(tmp, os.path.join(self.dir, 'running.pids'))
        s = dict(tag=self.a.tag, updated=now(), started=time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime(self.t0)),
                 slots=self.slots, ram_gib=round(self.ram, 1), reserve_gib=self.reserve,
                 reserved_gib=sum(x['gib'] for x in running.values()), gpu_in_use=any(x['gpu'] for x in running.values()),
                 alone_running=any(x['alone'] for x in running.values()), time_limit_s=self.limit, r=self.r,
                 pending=len(pending), running=[x['r']['run_id'] for x in running.values()],
                 running_since={x['r']['run_id']: x['started'] for x in running.values()},
                 done=done, note=note, all_done=not pending and not running)
        tmp = os.path.join(self.dir, 'STATUS.json.tmp')
        with open(tmp, 'w') as fh:
            json.dump(s, fh, indent=1)
        os.replace(tmp, os.path.join(self.dir, 'STATUS.json'))

    # --- the time limit and the ledger lines --------------------------------------------------------------------
    def fix_time_limit(self):
        if self.a.tag == 'xcheck':
            return True
        p = os.path.join(self.box, 'out', 'xcheck', 'R-FIXED.json')
        if not os.path.exists(p):
            if self.a.fake:
                self.r, self.limit = 1.0, BASE_LIMIT_S
                return True
            print(f'[job {now()}] refused: no r in {p} (the cross-check measures it once)', flush=True)
            return False
        d = json.load(open(p))
        self.r = float(d['r'])
        if self.r > MAX_R:
            print(f'[job {now()}] refused: r = {self.r} > {MAX_R}: the machine is quoted again (plan, section 24)', flush=True)
            return False
        self.limit = int(round(BASE_LIMIT_S * self.r))
        return True

    def ledger_lines(self):
        lines = []
        p = os.path.join(self.box, 'out', 'xcheck', 'R-FIXED.json')
        if os.path.exists(p):
            d = json.load(open(p))
            lines.append(f"| The rented machine ({d.get('machine', '?')}) | the cross-check on CellTag "
                         f"(`benchmark/box/crosscheck.sh`), each entrant alone at 8 threads | r = {d['r']}: the median of "
                         f"box/laptop times over {', '.join(d.get('entrants', []))} (laptop runs of at least a minute); "
                         f"every matrix run's limit is round(1800 x r) = {int(round(1800 * float(d['r'])))} s; fixed, "
                         f"never changed | {d.get('measured_utc', '?')} |")
        p = os.path.join(self.data_dir, 'recorded-sums.tsv')
        if os.path.exists(p):
            for line in open(p):
                f = line.rstrip('\n').split('\t')
                if len(f) >= 6:
                    lines.append(f'| {f[0]} `{f[1]}` (no published checksum) | `benchmark/box/fetch_data.sh` on the rented '
                                 f'machine, from {f[5]} | {f[2]} bytes, sha256 {f[3]} | {f[4]} |')
        if lines:
            with open(os.path.join(self.dir, 'LEDGER-LINES.md'), 'w') as fh:
                fh.write('\n'.join(lines) + '\n')
            print(f'[job {now()}] ledger lines for notes/benchmark/LEDGER.md (also in out/job/{self.a.tag}/LEDGER-LINES.md):')
            for line in lines:
                print('  ' + line, flush=True)

    # --- one run ------------------------------------------------------------------------------------------------
    def run_env(self, slot, alone):
        env = {k: v for k, v in os.environ.items() if not SECRET_ENV.search(k)}   # never the instance's key
        lo = slot * 8
        sd = os.path.join(self.dir, 'slotdirs', str(slot))
        os.makedirs(sd, exist_ok=True)
        env.update(BENCH_WINDOW='1', BOX_CPUS=f'{lo}-{lo + 7}', SLOT_DIR=sd, BENCH_TIME_LIMIT=str(self.limit),
                   BENCH_TIME_RATIO=str(self.r if self.r is not None else ''))
        return env

    def start(self, r, heavy, gib, gpu, slot):
        log = open(os.path.join(self.log_dir, r['run_id'] + '.log'), 'ab')
        alone = r['alone'] == '1'
        if self.a.fake:
            rec = os.path.join(self.cap, r['record']) if r['record'] != '-' else '/dev/null'
            os.makedirs(os.path.dirname(rec), exist_ok=True)
            verdict = 'failed (exit 3)' if 'fail' in r['run_id'] else \
                'killed by a signal (no OOM in the journal)' if ('sigkill' in r['run_id'] and not alone) else \
                'killed by an out-of-memory kill below the cap (journal: OOM; scope peak 3G)' if 'oomfault' in r['run_id'] else \
                f'exceeded {self.limit} s' if ('slow' in r['run_id'] and not alone) else \
                'stopped at the light cap (heavy, to be run in a window)' if ('lightcap' in r['run_id'] and not heavy) \
                else 'finished'
            code = (f'import json, os, time; time.sleep({self.a.fake_seconds}); json.dump({{"tool": "{r["tool"]}", '
                    f'"exit_code": 0, "verdict": "{verdict}", "elapsed": "0:00.2", "started": "{now()}", "fake": True, '
                    f'"bench_time_limit": os.environ.get("BENCH_TIME_LIMIT")}}, open("{rec}", "w"))')
            if 'diskfull' in r['run_id']:
                code = 'import sys; print("OSError: [Errno 28] No space left on device"); ' + code
            cmd = [sys.executable, '-I', '-c', code]
        else:
            cmd = ['bash', '-c', r['command']]
        p = subprocess.Popen(cmd, cwd=self.cap, stdout=log, stderr=subprocess.STDOUT, env=self.run_env(slot, alone),
                             start_new_session=True)
        log.close()
        return dict(p=p, r=r, heavy=heavy, alone=alone, gib=gib, gpu=gpu, slot=slot, t=time.time(), started=now())

    def finish(self, run, rc, note=None):
        return self.write_receipt(run['r'], started=run['started'], finished=now(), exit_code=rc, heavy=run['heavy'],
                                  reserved_gib=run['gib'], gpu=run['gpu'], slot=run['slot'],
                                  cores=f"{run['slot'] * 8}-{run['slot'] * 8 + 7}", t_start=round(run['t'], 3),
                                  t_end=round(time.time(), 3), seconds=round(time.time() - run['t'], 1), note=note)

    def kill(self, run):
        try:
            os.killpg(run['p'].pid, signal.SIGTERM)
            for _ in range(60):
                if run['p'].poll() is not None:
                    return
                time.sleep(1)
            os.killpg(run['p'].pid, signal.SIGKILL)
        except ProcessLookupError:
            pass

    # --- the loop -----------------------------------------------------------------------------------------------
    def run(self):
        runs = read_runlist(self.a.runlist)
        os.makedirs(self.rec_dir, exist_ok=True)
        os.makedirs(self.log_dir, exist_ok=True)
        plan = os.path.join(self.dir, 'RUNLIST.tsv')
        if os.path.exists(plan) and sha256(plan) != sha256(self.a.runlist):
            sys.exit(f'job: {plan} holds a different run list; use another --tag')
        if not os.path.exists(plan):
            shutil.copyfile(self.a.runlist, plan)
            with open(plan + '.sha256', 'w') as fh:
                fh.write(f'{sha256(plan)}  RUNLIST.tsv\n')
        if not self.fix_time_limit() and not self.a.dry_run:
            with open(os.path.join(self.dir, 'REFUSED'), 'w') as fh:
                fh.write('no r, or r above 4 (out/xcheck/R-FIXED.json)\n')
            return 4
        if self.a.tag != 'xcheck':
            self.ledger_lines()
        pending = [r for r in runs if not os.path.exists(self.receipt_path(r))]
        done = len(runs) - len(pending)
        print(f'[job {now()}] {self.a.tag}: {len(runs)} runs, {done} with a receipt already; {self.slots} slots; memory '
              f'{self.ram:.0f} GiB, reserve {self.reserve:g} GiB (caps {HEAVY_GIB:g}/{LIGHT_GIB:g} GiB); time limit '
              f'{self.limit} s (r {self.r}); PRESCIENT_ON_BOX={int(self.prescient_on_box)}', flush=True)
        if self.a.dry_run:
            for r in pending:
                why = self.blocked_reason(r)
                print(f"  {r['run_id']}: heavy={r['heavy']} alone={r['alone']} needs={r['needs']} lock={r['lock']} "
                      f"{why or 'would run'}: {r['command']}")
            return 0
        running, retries, repeated, reheavy, refault, waiting_since = {}, {}, set(), set(), set(), {}
        signal.signal(signal.SIGTERM, lambda *_: STOP.update(flag=True))
        signal.signal(signal.SIGINT, lambda *_: STOP.update(flag=True))
        give_up_s = self.limit + 900
        while pending or running:
            if STOP['flag']:
                for run in list(running.values()):
                    self.kill(run)
                    self.finish(run, run['p'].poll(), note='stopped by the guard (a cap, or the job was stopped)')
                self.status(pending, {}, done, note='stopped by a signal')
                print(f'[job {now()}] stopped by a signal; {len(pending)} runs not started', flush=True)
                return 3
            for pid, run in list(running.items()):                  # finished runs, each by its own PID
                rc = run['p'].poll()
                note = None
                if rc is None and time.time() - run['t'] > give_up_s:
                    self.kill(run)
                    rc = run['p'].poll()
                    note = f'given up after {give_up_s // 60} min (the wrapper\'s limit of {self.limit} s did not end it)'
                if rc is None:
                    continue
                del running[pid]
                rec = self.finish(run, rc, note)
                v = rec.get('record_verdict') or ''
                rid = run['r']['run_id']
                if rc == 75 or v.startswith('not started'):
                    k = retries.get(rid, 0)
                    if k < 2:                                         # machine busy: retry after the others
                        retries[rid] = k + 1
                        os.replace(self.receipt_path(run['r']), self.receipt_path(run['r'])[:-5] + f'.notstarted{k + 1}.json')
                        pending.append(run['r'])
                        continue
                if v.startswith(MACHINE_FAULTS) and rid not in refault:
                    refault.add(rid)                                  # a fault of the machine: run again, alone, once
                    os.replace(self.receipt_path(run['r']), self.receipt_path(run['r'])[:-5] + '.fault.json')
                    pending.insert(0, dict(run['r'], alone='1'))
                    print(f'[job {now()}] {rid}: {v}: a fault of the machine; run again alone', flush=True)
                    continue
                if 'light cap' in v and not run['heavy'] and rid not in reheavy:
                    reheavy.add(rid)                                  # a light run past 7 GiB: run again as heavy
                    os.replace(self.receipt_path(run['r']), self.receipt_path(run['r'])[:-5] + '.lightcap.json')
                    pending.insert(0, dict(run['r'], heavy='1'))
                    print(f'[job {now()}] {rid} stopped at the light cap: run again as heavy', flush=True)
                    continue
                if v.startswith('exceeded') and run['r']['alone'] == '0' and rid not in repeated:
                    repeated.add(rid)                                 # section 23: repeated alone before "unfinished"
                    os.replace(self.receipt_path(run['r']), self.receipt_path(run['r'])[:-5] + '.shared.json')
                    pending.insert(0, dict(run['r'], alone='1'))
                    print(f'[job {now()}] {rid} exceeded its limit while sharing: repeated alone', flush=True)
                    continue
                done += 1
                print(f'[job {now()}] done {rid}: exit {rc}; {v or "no record"}', flush=True)
            progressed = False
            alone_now = any(x['alone'] for x in running.values())
            for r in list(pending):
                if alone_now:
                    break
                why = self.blocked_reason(r)
                if why:
                    pending.remove(r)
                    self.write_receipt(r, started=None, finished=now(), exit_code=None, note=why)
                    done += 1
                    progressed = True
                    continue
                state, ds = self.data_state(r)
                if state in ('failed', 'missing'):
                    pending.remove(r)
                    self.write_receipt(r, started=None, finished=now(), exit_code=None,
                                       note=f'not run: dataset {ds} failed its fetch, checksum or build (out/data/{ds}.failed)'
                                       if state == 'failed' else
                                       f'not run: dataset {ds} not available (the fetch ended without it; out/data/)')
                    done += 1
                    progressed = True
                    continue
                if state == 'waiting':
                    t = waiting_since.setdefault(r['run_id'], time.time())
                    if time.time() - t > self.a.data_wait_hours * 3600:
                        pending.remove(r)
                        self.write_receipt(r, started=None, finished=now(), exit_code=None,
                                           note=f'not run: dataset {ds} not available after {self.a.data_wait_hours} h')
                        done += 1
                    continue
                if r['lock'] != '-' and any(x['r']['lock'] == r['lock'] for x in running.values()):
                    continue
                if r['alone'] == '1' and running:
                    break                                             # drain: nothing new starts before a Q5 run
                if self.free_disk_gib() < self.a.min_free_gib:
                    if not running:                                   # nothing runs, nothing can start: never idle
                        why = (f'the job cannot start anything: {self.free_disk_gib():.1f} GiB free, below its floor of '
                               f'{self.a.min_free_gib:g} GiB ({len(pending)} runs waiting)')
                        g = os.path.join(self.box, 'out', 'guard')
                        os.makedirs(g, exist_ok=True)
                        with open(os.path.join(g, 'STOP-REQUEST'), 'w') as fh:
                            fh.write(why + '\n')
                        with open(os.path.join(self.dir, 'DISK-FLOOR'), 'w') as fh:
                            fh.write(now() + ' ' + why + '\n')
                        self.status(pending, running, done, note=why)
                        print(f'[job {now()}] STOP: {why}; out/guard/STOP-REQUEST written', flush=True)
                        return 5
                    break                                             # runs are running: wait for them
                heavy = self.is_heavy(r)
                gib = HEAVY_GIB if heavy else LIGHT_GIB
                gpu = base_tool(r['tool']) in GPU_TOOLS
                if gib + self.reserve > self.ram:                     # could never start here: say so, never wait
                    pending.remove(r)
                    self.write_receipt(r, started=None, finished=now(), exit_code=None,
                                       note=f'not run on the box: its cap ({gib:g} GiB) and the reserve '
                                            f'({self.reserve:g} GiB) exceed the memory ({self.ram:.0f} GiB)')
                    done += 1
                    progressed = True
                    continue
                used = {x['slot'] for x in running.values()}
                free_slots = [k for k in range(self.slots) if k not in used]
                fits = sum(x['gib'] for x in running.values()) + gib + self.reserve <= self.ram
                if not free_slots or not fits or (gpu and any(x['gpu'] for x in running.values())):
                    if r['alone'] == '1':
                        break
                    continue                                          # a smaller or CPU run further down may fit
                run = self.start(r, heavy, gib, gpu, free_slots[0])
                pending.remove(r)
                running[run['p'].pid] = run
                progressed = True
                alone_now = run['alone']
                print(f"[job {now()}] start {r['run_id']} ({'alone' if run['alone'] else 'shared'}, "
                      f"{'heavy' if heavy else 'light'} {gib:g} GiB{', GPU' if gpu else ''}, slot {run['slot']}): "
                      f"{r['command']}", flush=True)
            self.status(pending, running, done)
            if not progressed:
                time.sleep(0.2 if self.a.fake else 3)
        self.status(pending, running, done, note='all runs have a receipt')
        with open(os.path.join(self.dir, 'ALL-DONE'), 'w') as fh:
            fh.write(now() + '\n')
        print(f'[job {now()}] all {len(runs)} runs have a receipt', flush=True)
        return 0


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('mode', choices=['run', 'status'])
    ap.add_argument('--runlist')
    ap.add_argument('--box', default=os.environ.get('BOX', '/root/bench'))
    ap.add_argument('--tag', default='matrix')
    ap.add_argument('--slots', type=int, default=0, help='default: BOX_SLOTS from box_env.sh')
    ap.add_argument('--ram-gib', type=float, default=0, help='default: BOX_RAM_GIB, else MemTotal and the cgroup limit')
    ap.add_argument('--reserve-gib', type=float, default=None, help='default: BOX_RESERVE_GIB, else 40')
    ap.add_argument('--min-free-gib', type=float, default=float(os.environ.get('BOX_MIN_FREE_GIB', '20')))
    ap.add_argument('--fake', action='store_true')
    ap.add_argument('--fake-seconds', type=float, default=0.2)
    ap.add_argument('--fake-data', action='store_true', help='with --fake: honour the data markers')
    ap.add_argument('--fake-free-gib', type=float, default=None)
    ap.add_argument('--dry-run', action='store_true')
    ap.add_argument('--data-wait-hours', type=float, default=2.0, help='only before the fetch has ended')
    a = ap.parse_args()
    j = Job(a)
    if a.mode == 'status':
        p = os.path.join(j.dir, 'STATUS.json')
        print(open(p).read() if os.path.exists(p) else f'no {p}')
        return 0
    if not a.runlist:
        ap.error('--runlist is required')
    return j.run()


if __name__ == '__main__':
    sys.exit(main())
