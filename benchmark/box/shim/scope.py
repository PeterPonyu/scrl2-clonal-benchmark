"""Stand-in for `systemd-run --user --scope` on a box without systemd (a vast.ai container), so that
benchmark/stageb/run_capped.sh runs there unchanged. Called by shim/systemd-run, which run_capped.sh finds first on PATH
(box_env.sh puts benchmark/box/shim first). It accepts the wrapper's call:
    systemd-run --user --scope --unit=NAME -q -p MemoryMax=32G -p MemorySwapMax=0 CMD ...
and writes, for shim/journalctl, the lines the wrapper reads from the user journal:
    NAME.scope: Consumed 12.3s CPU time, 2.1G memory peak.
    NAME.scope: A process of this unit has been killed by the OOM killer.      (only when the cap was reached)
How the cap is held without a cgroup: CMD runs as a child; this process is a child subreaper, so every descendant,
orphaned or not, stays in its process tree. Every 0.25 s (0.05 s in the first 2 s) it sums the proportional set size (Pss, /proc/PID/smaps_rollup;
VmRSS where Pss is unreadable) over the tree; the largest sum is the run's memory peak, and a sum above MemoryMax kills
the whole tree with SIGKILL and is recorded as an OOM kill at the cap. Differences from a cgroup, recorded in every
journal: a peak shorter than the polling interval can pass unseen; page cache is not counted (a cgroup counts it, but
reclaims it before an OOM kill); swap is not controlled (the boxes have none). When CMD exits, any process it left
running is killed, so no run outlives its record. Exit status: CMD's, or 128 + the signal that ended it.
Writes only to the journal folder: $BOX_JOURNAL_DIR (default /root/bench/out/shim-journal).
"""
import ctypes
import os
import signal
import subprocess
import sys
import time

POLL_S = 0.25
UNITS = {'K': 2 ** 10, 'M': 2 ** 20, 'G': 2 ** 30, 'T': 2 ** 40}


def parse(argv):
    unit, props, i = None, {}, 0
    while i < len(argv):
        a = argv[i]
        if a in ('--user', '--scope', '-q', '--quiet', '--collect', '--same-dir'):
            i += 1
        elif a.startswith('--unit='):
            unit, i = a.split('=', 1)[1], i + 1
        elif a == '--unit':
            unit, i = argv[i + 1], i + 2
        elif a in ('-p', '--property'):
            k, v = argv[i + 1].split('=', 1)
            props[k], i = v, i + 2
        elif a.startswith('--property='):
            k, v = a.split('=', 1)[1].split('=', 1)
            props[k], i = v, i + 1
        elif a == '--':
            return unit, props, argv[i + 1:]
        elif a.startswith('-'):
            sys.exit(f'shim systemd-run: option {a} is not supported')
        else:
            return unit, props, argv[i:]
    sys.exit('shim systemd-run: no command')


def to_bytes(v):
    if v in (None, '', 'infinity'):
        return None
    return int(float(v[:-1]) * UNITS[v[-1]]) if v[-1] in UNITS else int(v)


def human(b):
    return f'{b / 2 ** 30:.1f}G' if b >= 2 ** 30 else f'{b / 2 ** 20:.1f}M'


def children(pid):
    try:
        out = []
        for t in os.listdir(f'/proc/{pid}/task'):
            with open(f'/proc/{pid}/task/{t}/children') as fh:
                out += [int(x) for x in fh.read().split()]
        return out
    except OSError:
        return []


def tree(root):
    seen, todo = set(), [root]
    while todo:
        p = todo.pop()
        if p not in seen:
            seen.add(p)
            todo += children(p)
    return seen


def mem_kb(pid):
    try:
        with open(f'/proc/{pid}/smaps_rollup') as fh:
            for line in fh:
                if line.startswith('Pss:'):
                    return int(line.split()[1])
    except OSError:
        pass
    try:
        with open(f'/proc/{pid}/status') as fh:
            for line in fh:
                if line.startswith('VmRSS:'):
                    return int(line.split()[1])
    except OSError:
        pass
    return 0


def main():
    unit, props, cmd = parse(sys.argv[1:])
    unit = (unit or f'run-{os.getpid()}') + ('' if (unit or '').endswith('.scope') else '.scope')
    jdir = os.environ.get('BOX_JOURNAL_DIR', '/root/bench/out/shim-journal')
    os.makedirs(jdir, exist_ok=True)
    jpath = os.path.join(jdir, unit + '.log')
    cap = to_bytes(props.get('MemoryMax'))
    me = os.getpid()
    try:                                                      # PR_SET_CHILD_SUBREAPER = 36: orphans stay in our tree
        ctypes.CDLL(None, use_errno=True).prctl(36, 1, 0, 0, 0)
    except (OSError, AttributeError):
        pass

    def log(msg):
        with open(jpath, 'a') as fh:
            fh.write(msg + '\n')

    log(f'Started {unit} - {" ".join(cmd)[:300]}'.replace('\n', ' '))
    log(f'{unit}: memory cap held by the box shim (no systemd): Pss of the process tree polled every {POLL_S} s, '
        f'MemoryMax={props.get("MemoryMax", "none")}, swap not controlled')
    t0 = time.time()
    child = subprocess.Popen(cmd)
    peak, oom = 0, False
    while True:
        rc = child.poll()
        if rc is not None:
            break
        procs = tree(child.pid)
        total = sum(mem_kb(p) for p in procs) * 1024
        peak = max(peak, total)
        if cap is not None and total > cap and not oom:
            oom = True
            for p in sorted(procs, reverse=True):
                try:
                    os.kill(p, signal.SIGKILL)
                except OSError:
                    pass
        try:                                                  # reap orphans that were reparented to us
            while os.waitpid(-1, os.WNOHANG)[0] > 0:
                pass
        except ChildProcessError:
            pass
        time.sleep(POLL_S if time.time() - t0 > 2 else 0.05)      # finer at the start, for short runs' peaks
    left = tree(me) - {me}
    for p in left:
        try:
            os.kill(p, signal.SIGKILL)
        except OSError:
            pass
    usage = os.times()
    cpu = usage.children_user + usage.children_system
    if oom:
        log(f'{unit}: A process of this unit has been killed by the OOM killer.')
        log(f"{unit}: Failed with result 'oom-kill'.")
    if left:
        log(f'{unit}: {len(left)} process(es) left running by the command were stopped.')
    log(f'{unit}: Consumed {cpu:.1f}s CPU time, {human(peak)} memory peak.')
    log(f'{unit}: wall {time.time() - t0:.1f}s')
    sys.exit(rc if rc >= 0 else 128 - rc)


if __name__ == '__main__':
    main()
