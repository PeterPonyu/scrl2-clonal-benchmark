"""Laptop: the watchdog of one rental: the first cost guard (rules, item 9), the periodic copy of results, the 30-minute
check of the box's use (item 10), and the trigger of finish_and_destroy.sh when the job is done. create.sh starts it
BEFORE the paid create, holding the rental's unique label (watchdog_unit.sh: the transient systemd user unit
box-watchdog-LABEL under `systemd-inhibit --what=sleep:idle:handle-lid-switch --who=box-watchdog-LABEL`; it outlives
the shell that started it; systemd restarts it after a crash, never after its deliberate exits).

    python3 -I watchdog.py [ID] --label LABEL --dph QUOTED --cap-usd X --cap-hours H --dir RECORD_DIR
        [--profile matrix|rehearsal] [--every S] [--credit-floor 1.0] [--auto-finish] [--force-cap-after-min M]
    python3 -I watchdog.py --test RECORD.json [--now EPOCH] [--launch EPOCH] [--dph Q] [--cap-usd X] [--cap-hours H]

First the instance: the id given, else RECORD_DIR/instance_id.txt (create.sh writes it at once after the create), else
the label in `show instances` (a create whose answer was lost). Until one appears it waits and alerts every 15 minutes;
if none appears within the profile's label wait (2 h; rehearsal 30 min) it says so and ends (nothing to guard). If
create.sh reports the create's answer lost (CREATE-LOST), the instance found by the label is stopped at once.
Then, every --every seconds:
- the instance record (vast_api.py: named fields only; the API's output is never printed) gives this instance's cost:
  hours = max(now - start_date, now - the watchdog's launch, kept in DIR/launch_epoch); cost = hours x max(dph_total,
  quoted) + billed traffic (inet_*_billed in KILOBYTES, inet_*_cost in $/GB; a total no 10 Gb/s link could carry in
  the elapsed time is a unit error, dropped). A failed or unparsable call is unknown: retried (three tries), never over
  a cap; the local clock x the quoted rate still counts. An instance the API no longer has is gone.
- the account credit (unknown on failure), against --credit-floor;
- up.sh's progress: once the id is known, if up.sh failed (DIR/UP-FAILED), or ended without DIR/UP-DONE, or has not
  brought the box up within the profile's up deadline (1 h; rehearsal 30 min), the box is stopped;
- the box over SSH (DIR/ssh.env, once it exists): a heartbeat (out/guard/LAPTOP-HEARTBEAT) and `guard.sh status`;
  every --pull-every seconds a checked copy of the results so far (pull.sh --partial; skipped with an alert when the
  laptop's disk is short); every 30 minutes the use of the box into DIR/utilization.log, with an alert when slots stand
  idle while runs wait, the load is far below the running runs' threads, or a run outlives its limit.
It acts, and every exit of the watchdog raises an alert with the state of the box (a desktop notice and a line in
DIR/ALERTS.log, which the parent session reads); an uncaught exception alerts too (after the third, the box is stopped):
- at the hard cap in dollars or hours, or below the credit floor (or, in a rehearsal, --force-cap-after-min minutes
  after UP-DONE): copies the outputs back (one partial pull), stops the box, and keeps asking for the stop (alerting
  every 15 minutes) until the API reports the instance stopped: a network loss never ends the attempts. Never a
  destroy, never an extended cap. The stop point is the cap less a margin longer than the loop's worst case (three
  record readings, the credit, the box's status, its longest action: a finish under its time limit, which covers the
  finish's own retries, with auto-finish; else a pull with all its attempts), plus the stop itself; a loop that ever
  runs longer raises an alert and the margin with it.
- when the box reports PIPELINE-DONE: with --auto-finish and RENTAL.json's approval (the user's words, given before
  the create, of the exact form "rent offer <id>, cap $X / H h, auto-destroy" for the offer this instance was created
  from), runs finish_and_destroy.sh under its time limit; otherwise pulls everything and stops the box only once the
  copy is verified (rule 14), then asks for the destroy. A copy that is not verified leaves the box running, with an
  alert, and is tried again every --pull-every seconds; the box guard's idle limit stops a box whose copy never
  verifies (its results kept on its disk); the caps still hold.
- when the box reports PIPELINE-STOPPED, NEEDS-DECISION or a STOP-REQUEST, or when neither its guard nor its pipeline
  is alive (and no DONE marker) for 5 minutes: copies the outputs back and stops the box once the copy is verified
  (likewise retried, never destroyed).
- when the record says the container exited while the API still means it to run: it waits the profile's exited grace
  (10 min; the container's restart hook may act first), then tries one copy and stops it, with an alert.
- when the API reports the instance stopped, or gone: alerts (a stopped box bills its disk) and ends.
--test evaluates one saved record and prints the decision as JSON (no call, no stop).
"""
import argparse
import json
import math
import os
import signal
import subprocess
import sys
import time
import traceback
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.dont_write_bytecode = True
import vast_api as V  # noqa: E402
import rental_approval as RA  # noqa: E402

LINK_GBPS = 10.0
ALERT_EVERY_S = 900
# The two profiles: the matrix, and the rehearsal (a $2 / 2 h cap: every bound shorter, so the margin is about 21 min)
PROFILES = {
    'matrix': dict(every=300, retry_s=20, api_timeout=90, ssh_timeout=120, pull_limit=900, pull_tries=3,
                   pull_backoff=60, pull_every=1800, util_every=1800, dead_grace=300, up_deadline=3600, exited_grace=600,
                   complete_timeout=1800, ident_timeout=300, stop_confirm=900, label_wait=7200, wait_poll=15,
                   stop_tail=300),
    'rehearsal': dict(every=60, retry_s=5, api_timeout=30, ssh_timeout=60, pull_limit=240, pull_tries=2,
                      pull_backoff=30, pull_every=600, util_every=600, dead_grace=120, up_deadline=1800,
                      exited_grace=120, complete_timeout=300, ident_timeout=60, stop_confirm=300, label_wait=1800,
                      wait_poll=10, stop_tail=120),
}


def run_group(args, timeout, env=None):
    """A child in its own process group, killed whole on a timeout (subprocess.run would kill only the child itself,
    and an orphaned finish could still destroy a box the watchdog has decided to stop). (rc, output); raises
    subprocess.TimeoutExpired once the whole group is gone."""
    p = subprocess.Popen(args, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, env=env,
                         start_new_session=True)
    try:
        out, _ = p.communicate(timeout=timeout)
        return p.returncode, out
    except subprocess.TimeoutExpired:
        for sig, wait in ((signal.SIGTERM, 10), (signal.SIGKILL, 10)):
            try:
                os.killpg(p.pid, sig)
            except ProcessLookupError:
                break
            try:
                p.wait(timeout=wait)
                break
            except subprocess.TimeoutExpired:
                continue
        raise


def num(d, k):
    try:
        v = float(d.get(k))
        return v if math.isfinite(v) else math.nan
    except (TypeError, ValueError, AttributeError):
        return math.nan


def pull_limit_s(p, tries):
    """One call of pull.sh with this many attempts: each attempt's limit, the backoffs (tripled each time), a minute."""
    return tries * p['pull_limit'] + sum(p['pull_backoff'] * 3 ** k for k in range(tries - 1)) + 60


def finish_timeout_s(p):
    """finish_and_destroy.sh's own worst case under the limits this watchdog passes it: the pull with its attempts, the
    completeness check, the identity over SSH, three destroy requests, ten list readings, the spend, a verified stop."""
    call = p['api_timeout'] + p['retry_s']
    return (pull_limit_s(p, p['pull_tries']) + p['complete_timeout'] + p['ident_timeout'] + 3 * call + 10 * call
            + 2 * p['api_timeout'] + p['stop_confirm'] + 300)


def worst_loop_s(p, auto_finish, finish_timeout):
    longest = max(finish_timeout if auto_finish else 0, pull_limit_s(p, p['pull_tries']))
    return 3 * (p['api_timeout'] + p['retry_s']) + p['api_timeout'] + p['ssh_timeout'] + longest


def stop_window_s(p):
    return pull_limit_s(p, 1) + p['stop_tail']             # at a cap: one partial pull, then the stop confirmed


def evaluate(rec, now, launch, quoted, cap_usd, cap_hours, margin_s):
    gone = V.is_gone(rec)
    ok = isinstance(rec, dict) and not gone
    d = rec if ok else {}
    h_local = (now - launch) / 3600 if launch else math.nan
    start = num(d, 'start_date')
    h_api = (now - start) / 3600 if not math.isnan(start) else math.nan
    hs = [h for h in (h_local, h_api) if not math.isnan(h)]
    hours = max(hs) if hs else math.nan
    dph = num(d, 'dph_total')
    rates = [r for r in (quoted, dph) if not math.isnan(r)]
    rate = max(rates) if rates else math.nan
    notes, bw = [], 0.0
    for kind in ('down', 'up'):
        kb, c = num(d, f'inet_{kind}_billed'), num(d, f'inet_{kind}_cost')
        if math.isnan(kb) or math.isnan(c):
            continue
        gb = kb / 1e6
        if gb > LINK_GBPS / 8 * 3600 * max(hours if not math.isnan(hours) else 0, 0.01):
            notes.append(f'traffic {kind} {kb:.0f} KB is impossible in {hours:.3f} h: a unit error, dropped')
            ok = False
            continue
        bw += gb * c
    cost = hours * rate + bw if not (math.isnan(hours) or math.isnan(rate)) else math.nan
    margin_h = margin_s / 3600
    stop_usd = cap_usd - margin_h * rate if not math.isnan(rate) else math.nan
    stop_h = cap_hours - margin_h
    r4 = lambda x: None if isinstance(x, float) and math.isnan(x) else round(x, 4)
    return dict(status='gone' if gone else d.get('actual_status', 'unknown'), gone=gone,
                stopped=V.is_stopped(d) if ok else False, needs_stop=V.needs_stop(d) if ok else False,
                api_ok=bool(ok and not math.isnan(dph)), hours=r4(hours),
                rate_per_h=r4(rate), dph_total_api=r4(dph), traffic_usd=round(bw, 4), cost_usd=r4(cost),
                cap_usd=cap_usd, cap_hours=cap_hours, margin_s=int(margin_s), stop_at_usd=r4(stop_usd),
                stop_at_hours=r4(stop_h), over_cap_usd=bool(not math.isnan(cost) and cost >= stop_usd),
                over_cap_hours=bool(not math.isnan(hours) and hours >= stop_h), notes=notes)


def approval(record_dir, instance):
    """RENTAL.json's approval, of the exact form only (rental_approval.py): returns (ok, why)."""
    try:
        r = json.loads((Path(record_dir) / 'RENTAL.json').read_text())
    except (OSError, ValueError):
        return False, 'no RENTAL.json'
    if str(r.get('instance_id')) != str(instance):
        return False, f"RENTAL.json names instance {r.get('instance_id')}, not {instance}"
    if not RA.record_approves(r):
        return False, ('the approval words are not exactly "rent offer <id>, cap $X / H h, auto-destroy" for the '
                       f"offer {r.get('offer_id') or '(none recorded)'}")
    return True, f"the approval names offer {r.get('offer_id')} and says auto-destroy"


class Watch:
    def __init__(self, a):
        self.a = a
        self.p = a.p
        self.d = Path(a.dir)
        self.d.mkdir(parents=True, exist_ok=True)
        lf = self.d / 'launch_epoch'
        if not lf.exists():
            lf.write_text(str(int(time.time())))
        self.launch = float(lf.read_text())
        self.last_pull = self.last_util = time.time()
        self.next_retry = 0.0
        self.dead_since = self.exited_since = None
        self.util_bad = 0
        self.last_box = None
        self.loop_max = 0.0
        self.finish_timeout = a.finish_timeout_s or finish_timeout_s(self.p)
        self.worst = worst_loop_s(self.p, a.auto_finish, self.finish_timeout)
        self.data_alerted = self.disk_alerted = False
        self.id_known = None

    def margin_s(self):
        return self.a.every + max(self.worst, self.loop_max) + stop_window_s(self.p)

    def retry_due(self):
        return time.time() >= self.next_retry

    def say(self, msg):
        line = f'[{time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())}] {msg}'
        print(line, flush=True)
        with open(self.d / 'watchdog.log', 'a') as fh:
            fh.write(line + '\n')

    def alert(self, name, msg):
        self.say(msg)
        (self.d / name).write_text(msg + '\n')
        with open(self.d / 'ALERTS.log', 'a') as fh:
            fh.write(f'{time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())} {name}: {msg}\n')
        if not self.a.dry_run:
            subprocess.run(['notify-send', '-u', 'critical', f'box {self.a.label}', msg], capture_output=True,
                           timeout=10, check=False)

    def record(self, status, stopped=False):
        if not self.a.instance:
            return
        ledger = os.environ.get('VASTAI_LEDGER', str(HERE.parents[1] / 'notes' / 'benchmark' / 'VASTAI-LEDGER.md'))
        cr = V.credit()
        subprocess.run([sys.executable, '-I', str(HERE / 'rental_record.py'), '--record', str(self.d), '--instance',
                        str(self.a.instance), '--status', status[:160], '--ledger', ledger]
                       + (['--stopped'] if stopped else []) + (['--credit-after', str(cr)] if cr is not None else []),
                       capture_output=True, timeout=120)

    def exit_alert(self, code, why, destroyed=False, stopped=False):
        """Every exit: what happened and the state of the box, as the API and the box last reported it."""
        st = V.state(self.a.instance) if self.a.instance else None
        now = ('unknown (the API did not answer, or no instance)' if st is None else 'gone' if st['gone'] else
               'stopped' if st['stopped'] else f"{st['actual_status']} (intended {st['intended_status']})")
        box = ' '.join(f'{k}={v}' for k, v in (self.last_box or {}).items() if k.startswith(('marker', 'job_', 'guard_alive', 'pipeline_alive')))
        self.alert('WATCHDOG-EXIT', f'watchdog for {self.a.label} (instance {self.a.instance}) exits ({code}): {why}; '
                                    f'instance now {now}; box last seen: {box or "never reached"}')
        if not destroyed:                                  # finish_and_destroy.sh has filled the record already
            self.record(f'watchdog exit: {why}', stopped=stopped or bool(st and st['stopped']))
        return code

    def resolve(self):
        """The instance id: the argument, DIR/instance_id.txt, or the label in `show instances`."""
        t0, last_alert = time.time(), time.time()
        f = self.d / 'instance_id.txt'
        while True:
            iid = self.a.instance or (f.read_text().strip() if f.exists() else '')
            if not iid:
                hit = V.find_label(self.a.label)
                iid = str(hit['id']) if hit else ''
                if iid:
                    self.say(f'instance {iid} found by its label {self.a.label}')
            if iid:
                self.a.instance = iid
                if not f.exists():
                    f.write_text(iid + '\n')
                self.id_known = time.time()
                return True
            if time.time() - t0 >= self.p['label_wait']:
                self.alert('ALERT-NO-INSTANCE', f'no instance with the label {self.a.label} appeared within '
                                                f"{self.p['label_wait']} s: nothing was created, or check vastai show instances")
                return False
            if time.time() - last_alert >= ALERT_EVERY_S:
                self.alert('ALERT-WAITING', f'still no instance for the label {self.a.label} after {int(time.time() - t0)} s')
                last_alert = time.time()
            time.sleep(self.a.wait_poll_s)

    def instance(self):
        for i in range(3):
            rec = V.instance(self.a.instance)
            if rec is not None:
                return rec
            self.say(f'instance record unknown (try {i + 1} of 3)')
            time.sleep(self.a.retry_s)
        return None

    def ssh_cmd(self):
        env = self.d / 'ssh.env'
        if self.a.fake_box:
            return ['bash', '-c']                                  # the dry run: the "box" is a local folder
        if not env.exists():
            return None
        kv = dict(line.strip().split('=', 1) for line in env.read_text().splitlines() if '=' in line)
        return ['ssh', '-p', kv['PORT'], '-o', 'IdentitiesOnly=yes', '-i', str(Path.home() / '.ssh/id_ed25519'),
                '-o', 'ConnectTimeout=60', '-o', 'BatchMode=yes', '-o', 'ServerAliveInterval=30',
                '-o', f'UserKnownHostsFile={self.d}/vast_known_hosts', '-o', 'StrictHostKeyChecking=accept-new',
                f'root@{kv["HOST"]}']

    def box_status(self):
        ssh = self.ssh_cmd()
        if not ssh:
            return None
        box = self.a.fake_box or self.a.box
        cmd = (f'mkdir -p {box}/out/guard && touch {box}/out/guard/LAPTOP-HEARTBEAT && '
               f'bash {box}/capsule/benchmark/box/guard.sh status --box {box}')
        try:
            p = subprocess.run(ssh + [cmd], capture_output=True, text=True, timeout=self.p['ssh_timeout'])
        except subprocess.TimeoutExpired:
            return None
        if p.returncode != 0:
            return None
        return dict(line.split('=', 1) for line in p.stdout.splitlines() if '=' in line)

    def pull_env(self):
        return dict(os.environ, PULL_TIMEOUT_S=str(self.p['pull_limit'] - 30), PULL_BACKOFF_S=os.environ.get(
            'PULL_BACKOFF_S', str(self.p['pull_backoff'])), PULL_TRIES=str(self.p['pull_tries']))

    def pull(self, partial=True, tries=1):
        """pull.sh: True only when the copy is verified against the box's manifest (it then stamps out/guard/PULLED
        with the time the box wrote that manifest). Exit 5: the laptop's disk is short: an alert, no copy."""
        args = ['bash', str(HERE / 'pull.sh'), '--record', str(self.d), '--tries', str(tries)] + \
            (['--partial'] if partial else [])
        if self.a.fake_box:
            args += ['--fake-box', self.a.fake_box]
        limit = pull_limit_s(self.p, tries)
        try:
            rc, out = run_group(args, limit, self.pull_env())
            self.say(f'pull ({"partial" if partial else "full"}, {tries} attempt(s) at most): exit {rc}; '
                     f'{out.strip().splitlines()[-1] if out.strip() else ""}')
            if rc == 5 and not self.disk_alerted:
                self.disk_alerted = True
                self.alert('ALERT-LAPTOP-DISK', f'{self.a.label}: the laptop\'s disk is too full for the copy '
                                                f'({(out.strip().splitlines() or [""])[-1]}); free space here; the '
                                                f'box guard\'s idle limit stops a finished box with its results on its disk')
            return rc == 0
        except subprocess.TimeoutExpired:
            self.say(f'pull stopped after {limit} s')
            return False

    def stop_box(self, why):
        """Asks for the stop until the API reports the instance stopped (or gone); alerts every 15 minutes; never gives
        up."""
        self.say(f'STOPPING instance {self.a.instance}: {why}')
        t0, n, last_alert, wait = time.time(), 0, time.time(), max(self.a.retry_s, 0)
        while True:
            n += 1
            rc = V.stop(self.a.instance)
            st = V.state(self.a.instance)
            self.say(f'stop attempt {n}: request {"accepted" if rc == 0 else "not accepted"}; '
                     f'API: {"unknown" if st is None else st}')
            if st and (st['stopped'] or st['gone']):
                return True
            if time.time() - last_alert >= ALERT_EVERY_S or (self.a.dry_run and n == self.a.stop_alert_after):
                self.alert('ALERT-STOP-PENDING', f'instance {self.a.instance}: still not stopped after {n} attempts '
                                                 f'({int(time.time() - t0)} s; {why}); still trying')
                last_alert = time.time()
            if self.a.max_stop_attempts and n >= self.a.max_stop_attempts:      # tests only
                return False
            time.sleep(wait)
            wait = min(300, max(30, wait * 2)) if not self.a.dry_run else 0

    def stop_after_copy(self, why, code, partial=True):
        """Rule 14: the box is stopped only once the copy is verified. Not verified: an alert; the box stays up, and
        the copy is tried again at the next --pull-every (the caps and the box guard's idle limit still hold)."""
        if self.pull(partial=partial, tries=self.p['pull_tries']):
            ok = self.stop_box(why)
            return self.exit_alert(code, f'{why}; outputs copied and checked; box {"stopped" if ok else "NOT CONFIRMED STOPPED"}; not destroyed',
                                   stopped=ok)
        self.alert('ALERT-PULL', f'instance {self.a.instance}: {why}, but the copy of its outputs could not be verified '
                                 f"after {self.p['pull_tries']} attempts: the box is NOT stopped yet (rule 14); trying "
                                 f'again in {self.a.pull_every} s; the box guard stops it at its idle limit, with its '
                                 f'results on its disk; the caps still hold')
        self.next_retry = time.time() + self.a.pull_every
        return None

    def finish(self):
        args = ['bash', str(HERE / 'finish_and_destroy.sh'), str(self.a.instance), '--record', str(self.d)]
        if self.a.fake_box:
            args += ['--dry-run', '--fake-box', self.a.fake_box]
        env = dict(self.pull_env(), COMPLETE_TIMEOUT_S=str(self.p['complete_timeout']),
                   IDENT_TIMEOUT_S=str(self.p['ident_timeout']), STOP_CONFIRM_S=str(self.p['stop_confirm']),
                   VAST_CALL_TIMEOUT_S=str(self.p['api_timeout']),
                   FINISH_RETRY_S=os.environ.get('FINISH_RETRY_S', str(self.p['retry_s'])))
        try:
            rc, out = run_group(args, self.finish_timeout, env)
            (self.d / 'finish.out').write_text(out)
            self.say(f'finish_and_destroy.sh exit {rc}')
            return rc
        except subprocess.TimeoutExpired:
            self.say(f'finish_and_destroy.sh did not end within {self.finish_timeout} s: its whole process group stopped')
            return 6

    def utilization(self, box):
        """Rules, item 10: every 30 minutes, the box's use and its stragglers."""
        try:
            load, ncpu = float(box.get('load1', 0)), int(box.get('ncpu', 0) or 0)
            running, pending = int(box.get('job_running', 0)), int(box.get('job_pending', 0))
            slots = int(box.get('job_slots') or 0)
        except ValueError:
            return
        strag = box.get('job_stragglers', '')
        problems = []
        if pending and running < max(1, slots // 2):
            problems.append(f'{running} of {slots} slots busy while {pending} runs wait')
        if running and load < 0.25 * running * 8:
            problems.append(f'load {load} for {running} runs of 8 threads')
        if strag:
            problems.append(f'runs past their limit: {strag}')
        with open(self.d / 'utilization.log', 'a') as fh:
            fh.write(f'{time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())} load1={load} ncpu={ncpu} running={running} '
                     f'pending={pending} slots={slots} reserved_gib={box.get("job_reserved_gib")} '
                     f'{"; ".join(problems) or "ok"}\n')
        self.util_bad = self.util_bad + 1 if problems else 0
        if self.util_bad >= 2 or strag:
            self.alert('ALERT-UTILIZATION', f'instance {self.a.instance}: {"; ".join(problems)}')

    def up_problem(self):
        """up.sh's progress, once the instance id is known; and a create whose answer was lost (checked every loop)."""
        if (self.d / 'CREATE-LOST').exists():
            return f"the create's answer was lost: instance {self.a.instance}, found by its label {self.a.label}, is stopped"
        if (self.d / 'UP-DONE').exists():
            return None
        if (self.d / 'UP-FAILED').exists():
            return f"up.sh failed: {(self.d / 'UP-FAILED').read_text().strip()[:200]}"
        pidf = self.d / 'up.pid'
        if pidf.exists():
            try:
                pid, start = pidf.read_text().split()[:2]
                alive = Path(f'/proc/{pid}/stat').read_text().split(') ')[-1].split()[19] == start
            except (OSError, ValueError, IndexError):
                alive = False
            if not alive:
                return 'up.sh ended without bringing the box up (no UP-DONE)'
        if self.id_known and time.time() - self.id_known > self.p['up_deadline']:
            return f"the box was not brought up within {self.p['up_deadline']} s of the create (no UP-DONE)"
        return None

    def forced_cap_at(self):
        """A rehearsal's forced cap: --force-cap-after-min after UP-DONE (the cap path, exactly as at a real cap)."""
        u = self.d / 'UP-DONE'
        if not self.a.force_cap_after_min or not u.exists():
            return None
        return u.stat().st_mtime + 60 * self.a.force_cap_after_min

    def run(self):
        a = self.a
        try:
            rental = json.loads((self.d / 'RENTAL.json').read_text())
        except (OSError, ValueError):
            rental = {}
        if rental.get('status') == 'destroyed':
            self.say(f'{a.label} is recorded as destroyed: nothing to watch')
            return 0
        if not self.resolve():
            return 0
        os.environ['VAST_CALL_TIMEOUT_S'] = str(self.p['api_timeout'])
        self.auto = False
        if a.auto_finish:
            self.auto, why = approval(self.d, a.instance)
            if not self.auto:
                self.alert('ALERT-APPROVAL', f'instance {a.instance}: --auto-finish, but {why}: the box will be stopped '
                                             f'after a checked copy, never destroyed by the watchdog')
        self.say(f'watching instance {a.instance} ({a.label}; profile {a.profile}): caps ${a.cap_usd} and {a.cap_hours} h '
                 f'at quoted ${a.dph}/h; every {a.every} s; stop margin {int(self.margin_s())} s (worst loop '
                 f'{int(self.worst)} s; finish limit {self.finish_timeout} s); credit floor ${a.credit_floor}; '
                 f'auto-finish {"on" if self.auto else "off"}'
                 + (f'; forced cap {a.force_cap_after_min} min after UP-DONE (rehearsal)' if a.force_cap_after_min else '')
                 + '; never destroys at a cap')
        if (self.d / 'CREATE-LOST').exists():
            ok = self.stop_box("the create's answer was lost: the instance found by its label is stopped")
            return self.exit_alert(4, f"the create's answer was lost; instance {a.instance} found by its label {a.label} "
                                      f'and {"stopped" if ok else "NOT CONFIRMED STOPPED"}; not destroyed', stopped=ok)
        unknown, cycles = 0, 0
        while True:
            t_loop = time.time()
            cycles += 1
            rec = self.instance()
            now = a.now_override or time.time()
            e = evaluate(rec, now, self.launch, a.dph, a.cap_usd, a.cap_hours, self.margin_s())
            cr = V.credit()
            box = self.box_status()
            if box is not None:
                self.last_box = box
            self.say(f"status={e['status']} hours={e['hours']} cost=${e['cost_usd']} stop_at=${e['stop_at_usd']}/"
                     f"{e['stop_at_hours']} h api_ok={e['api_ok']} credit={'unknown' if cr is None else round(cr, 2)} "
                     f"box={'unknown' if box is None else ' '.join(f'{k}={v}' for k, v in box.items() if k.startswith(('marker', 'job_', 'data_', 'guard_alive', 'pipeline_alive', 'free_disk')))} "
                     + ' '.join(e['notes']))
            (self.d / 'heartbeat').write_text(str(int(time.time())))
            if e['gone']:
                return self.exit_alert(0, 'the API no longer has this instance (destroyed elsewhere?): nothing left to guard')
            unknown = 0 if e['api_ok'] else unknown + 1
            if unknown >= 3:
                self.alert('ALERT-UNKNOWN', f'three unknown readings in a row for instance {a.instance}; the box guard still holds the caps')
            low = cr is not None and cr < a.credit_floor
            fc = self.forced_cap_at()
            forced = fc is not None and time.time() >= fc
            if e['over_cap_usd'] or e['over_cap_hours'] or low or forced:
                why = (f"cost ${e['cost_usd']} reached ${e['stop_at_usd']} of the ${a.cap_usd} cap" if e['over_cap_usd'] else
                       f"{e['hours']} h reached {e['stop_at_hours']} h of the {a.cap_hours} h cap" if e['over_cap_hours'] else
                       f'account credit ${cr:.2f} below the floor ${a.credit_floor}' if low else
                       f'the rehearsal\'s forced cap, {a.force_cap_after_min} min after UP-DONE')
                self.pull(partial=True)
                ok = self.stop_box(why)
                return self.exit_alert(4, f'stopped at a cap ({why}); {"stopped" if ok else "NOT CONFIRMED STOPPED"}; not destroyed',
                                       stopped=ok)
            up = self.up_problem()
            if up:
                ok = self.stop_box(up)
                return self.exit_alert(5, f'{up}; box {"stopped" if ok else "NOT CONFIRMED STOPPED"}; not destroyed', stopped=ok)
            if rec is not None and e['needs_stop']:
                first = self.exited_since is None
                self.exited_since = self.exited_since or time.time()
                if time.time() - self.exited_since < self.p['exited_grace']:
                    if first:
                        self.alert('ALERT-EXITED', f'instance {a.instance}: the container exited while the API still means '
                                                   f'it to run; its restart hook may act first; stopped in '
                                                   f"{self.p['exited_grace']} s otherwise")
                else:
                    copied = self.pull(partial=True, tries=1)
                    ok = self.stop_box('the container exited by itself')
                    return self.exit_alert(5, f'the container exited by itself; a copy {"verified" if copied else "NOT verified (the box was not reachable)"}; '
                                              f'box {"stopped" if ok else "NOT CONFIRMED STOPPED"}; not destroyed', stopped=ok)
            else:
                self.exited_since = None
            if rec is not None and e['stopped']:
                return self.exit_alert(0, 'the API reports the instance stopped (stopped elsewhere, by the box guard, or a '
                                          'host event); its disk still bills until the user destroys it', stopped=True)
            if box:
                if box.get('data_failed', '0') not in ('0', '') and not self.data_alerted:
                    self.data_alerted = True
                    self.alert('ALERT-DATA', f'instance {a.instance}: {box.get("data_failed")} dataset(s) failed their fetch, '
                                             f'checksum or build (out/data/*.failed): the matrix will be incomplete, so it '
                                             f'will not be destroyed; the other runs go on')
                hold = fc is not None and time.time() < fc               # a rehearsal holds the box for its forced cap
                if box.get('marker_PIPELINE-DONE') and self.retry_due() and not hold:
                    if self.auto:
                        rc = self.finish()
                        if rc == 0:
                            return self.exit_alert(0, 'destroyed after a checked, complete return', destroyed=True)
                        if rc in (1, 7):       # the copy not verified, or the laptop's disk short: the box still runs
                            self.alert('ALERT-PULL', f'instance {a.instance}: the finish could not verify the copy (exit {rc}); '
                                                     f'the box is NOT stopped; trying again in {a.pull_every} s')
                            self.next_retry = time.time() + a.pull_every
                        else:
                            if rc == 6:
                                ok = self.stop_box('the finish did not end in time')
                                return self.exit_alert(6, f'the finish timed out; box {"stopped" if ok else "NOT CONFIRMED STOPPED"}; not destroyed', stopped=ok)
                            ok = self.stop_box(f'finish_and_destroy.sh exit {rc}')   # it stopped the box; confirm
                            return self.exit_alert(rc, f'finish_and_destroy.sh exit {rc}: box {"stopped" if ok else "NOT CONFIRMED STOPPED"}, '
                                                       f'not destroyed (DIR/FINISH-FAILED)', destroyed=True)
                    else:
                        rc = self.stop_after_copy('the job is done; no auto-destroy approved: ask the user for the destroy',
                                                  0, partial=False)
                        if rc is not None:
                            return rc
                bad = (box.get('marker_PIPELINE-STOPPED') or box.get('marker_xcheck_NEEDS-DECISION') or
                       box.get('marker_guard_STOP-REQUEST') or box.get('marker_guard_STOP-REASON'))
                if bad and not box.get('marker_PIPELINE-DONE') and self.retry_due() and not hold:
                    rc = self.stop_after_copy(f'the box reports: {bad}', 5)
                    if rc is not None:
                        return rc
                if box.get('guard_alive') == '0' and box.get('pipeline_alive') == '0' and not box.get('marker_PIPELINE-DONE'):
                    self.dead_since = self.dead_since or time.time()
                    if time.time() - self.dead_since >= a.dead_grace_s and self.retry_due():
                        rc = self.stop_after_copy('neither the box guard nor the pipeline is alive, and no DONE marker', 7)
                        if rc is not None:
                            return rc
                else:
                    self.dead_since = None
                if time.time() - self.last_pull >= a.pull_every:
                    self.pull(partial=True)
                    self.last_pull = time.time()
                if time.time() - self.last_util >= a.util_every:
                    self.utilization(box)
                    self.last_util = time.time()
            took = time.time() - t_loop
            if took > self.worst and took > self.loop_max:
                self.alert('ALERT-SLOW-LOOP', f'a loop took {int(took)} s, longer than the {int(self.worst)} s the stop '
                                              f'margin allowed for; the margin grows to {int(a.every + took + stop_window_s(self.p))} s')
            self.loop_max = max(self.loop_max, took)
            if a.max_cycles and cycles >= a.max_cycles:
                return self.exit_alert(0, f'--max-cycles {a.max_cycles} reached (dry run)')
            time.sleep(a.every)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('instance', nargs='?')
    ap.add_argument('--label', default='')
    ap.add_argument('--profile', choices=sorted(PROFILES), default='matrix')
    ap.add_argument('--dph', type=float, default=float('nan'))
    ap.add_argument('--cap-usd', type=float)
    ap.add_argument('--cap-hours', type=float)
    ap.add_argument('--dir', default='box-watchdog')
    ap.add_argument('--every', type=int)
    ap.add_argument('--retry-s', type=float)
    ap.add_argument('--credit-floor', type=float, default=1.0)
    ap.add_argument('--pull-every', type=int)
    ap.add_argument('--util-every', type=int)
    ap.add_argument('--dead-grace-s', type=int)
    ap.add_argument('--finish-timeout-s', type=int, default=0, help='default: the finish\'s own worst case')
    ap.add_argument('--wait-poll-s', type=float)
    ap.add_argument('--exited-grace-s', type=float)
    ap.add_argument('--label-wait-s', type=float)
    ap.add_argument('--box', default='/root/bench')
    ap.add_argument('--auto-finish', action='store_true', help="with RENTAL.json's approval of the exact form")
    ap.add_argument('--force-cap-after-min', type=float, default=0, help='rehearsal only')
    ap.add_argument('--test', metavar='RECORD.json')
    ap.add_argument('--now', type=float)
    ap.add_argument('--launch', type=float)
    ap.add_argument('--dry-run', action='store_true', help='with VASTAI_BIN pointing at a stand-in and --fake-box')
    ap.add_argument('--fake-box')
    ap.add_argument('--max-cycles', type=int, default=0)
    ap.add_argument('--max-stop-attempts', type=int, default=0, help='tests only')
    ap.add_argument('--stop-alert-after', type=int, default=3, help='tests only: alert after this many stop attempts')
    ap.add_argument('--now-override', type=float, default=0)
    ap.add_argument('--crash-test', action='store_true', help='tests only: raise inside the loop')
    a = ap.parse_args()
    a.p = dict(PROFILES[a.profile])
    for k, attr in (('every', 'every'), ('retry_s', 'retry_s'), ('pull_every', 'pull_every'), ('util_every', 'util_every'),
                    ('dead_grace', 'dead_grace_s'), ('wait_poll', 'wait_poll_s'), ('exited_grace', 'exited_grace_s'),
                    ('label_wait', 'label_wait_s')):
        v = getattr(a, attr)
        if v is None:
            setattr(a, attr, a.p[k])
        else:
            a.p[k] = v
    if a.test:
        try:
            rec = json.loads(Path(a.test).read_text())
        except (OSError, json.JSONDecodeError):
            rec = None
        if isinstance(rec, list):
            rec = rec[0] if rec else None
        start = num(rec, 'start_date') if isinstance(rec, dict) else math.nan
        dur = num(rec, 'duration') if isinstance(rec, dict) else math.nan
        now = a.now or (start + dur if not (math.isnan(start) or math.isnan(dur)) else time.time())
        ft = a.finish_timeout_s or finish_timeout_s(a.p)
        m = a.every + worst_loop_s(a.p, a.auto_finish, ft) + stop_window_s(a.p)
        print(json.dumps(dict(evaluate(rec, now, a.launch, a.dph, a.cap_usd or 25.0, a.cap_hours or 24.0, m),
                              finish_timeout_s=ft, record=os.path.basename(a.test), now=now)))
        return 0
    if not a.label or math.isnan(a.dph) or a.cap_usd is None or a.cap_hours is None:
        ap.error('--label, --dph, --cap-usd and --cap-hours are required unless --test is given')
    if a.force_cap_after_min and a.profile != 'rehearsal':
        ap.error('--force-cap-after-min is for the rehearsal profile only')
    if a.dry_run and ('vastai_replay' not in os.environ.get('VASTAI_BIN', '') or not a.fake_box):
        ap.error('--dry-run needs VASTAI_BIN pointing at tests/vastai_replay.py and --fake-box')
    w = None
    try:
        w = Watch(a)
        if a.crash_test:
            w.instance = lambda: 1 / 0
        return w.run()
    except Exception:                                       # an uncaught exception: an alert, a restart by systemd
        d = Path(a.dir)
        tb = traceback.format_exc().strip().splitlines()
        try:
            n = int((d / 'watchdog-crashes').read_text()) + 1 if (d / 'watchdog-crashes').exists() else 1
            (d / 'watchdog-crashes').write_text(str(n))
        except (OSError, ValueError):
            n = 1
        msg = (f'watchdog for {a.label} (instance {a.instance}) crashed ({n} of 3): {tb[-1][:200]}; '
               + ('systemd restarts it in 60 s' if n < 3 else 'stopping the box'))
        if w is None:                                       # it failed before it could alert: a line and a notice
            try:
                with open(d / 'ALERTS.log', 'a') as fh:
                    fh.write(f'{time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())} ALERT-CRASH: {msg}\n')
            except OSError:
                pass
            if not a.dry_run:
                subprocess.run(['notify-send', '-u', 'critical', f'box {a.label}', msg], capture_output=True, check=False)
            return 9
        try:
            w.alert('ALERT-CRASH', msg)
            with open(d / 'watchdog.log', 'a') as fh:
                fh.write('\n'.join(tb) + '\n')
            if n >= 3 and a.instance:
                ok = w.stop_box('the watchdog crashed three times')
                w.exit_alert(8, f'three crashes; box {"stopped" if ok else "NOT CONFIRMED STOPPED"}', stopped=ok)
                return 8
        except Exception:
            pass
        return 9


if __name__ == '__main__':
    sys.exit(main())
