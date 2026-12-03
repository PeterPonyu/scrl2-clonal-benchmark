"""The machine during a window's part, for the morning report (the coordinating session's request of 2026-11-27: whether
any attempt of a run whose time is a result ran while anything else of ours or of the other study was going, and the
desktop kills during the part). From a start time until the part ends, every 30 seconds, one line: the time; the
available memory; the user service's memory pressure (some and full, avg10, as benchmark/stageb/run_capped.sh records
it and as systemd-oomd reads it); the benchmark's run scopes running (bench-*); every shell running a driver of the
benchmark (benchmark/stagec/machine_state.py drivers: during the part the window's own window.sh, run_real.sh,
run_capped.sh and slot.sh belong there, and anything else is listed as other); and the other study's jobs
(machine_state.py study, the folder window.sh waits for). At the end: systemd-oomd's kills in the journal over the
watched span. Reads /proc, the cgroup files and the journal only; sends no signal to anything. A Python script, so the
window's own check for drivers (shells running a driver script) never counts it.
Usage  env/matrix/bin/python -I benchmark/staged/window_watch.py --from <YYYY-MM-DD HH:MM> --part timed
       [--unit scrl2-evening-timed-20261127] [--log results/benchmark/staged/window_watch_timed.log]
"""
import datetime
import os
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'benchmark', 'stagec'))
import machine_state as MS  # noqa: E402

STUDY = '/home/zeyufu/Desktop/labs/active/scrl3-design/code'      # as benchmark/stagec/window.sh waits for it
OURS = ('benchmark/stagec/window.sh', 'benchmark/staged/run_real.sh', 'benchmark/stageb/run_capped.sh',
        'benchmark/stageb/slot.sh')
PSI = f'/sys/fs/cgroup/user.slice/user-{os.getuid()}.slice/user@{os.getuid()}.service/memory.pressure'


def pressure():
    try:
        out = {}
        for line in open(PSI):
            kind, *fields = line.split()
            out[kind] = dict(f.split('=') for f in fields)['avg10']
        return f"some {out.get('some')} full {out.get('full')}"
    except OSError:
        return 'unknown'


def scopes():
    r = subprocess.run(['systemctl', '--user', 'list-units', 'bench-*', '--state=running', '--no-legend', '--plain'],
                       capture_output=True, text=True)
    return [line.split()[0].rsplit('-', 3)[0].replace('bench-', '') for line in r.stdout.splitlines() if line.strip()]


def line_now():
    drivers = MS.drivers()
    other = [d for d in drivers if not any(o in d for o in OURS)]
    return (f"{time.strftime('%Y-%m-%d %H:%M:%S')}  available {MS.mem_available_kib() / 1048576:.1f} GiB; pressure "
            f"{pressure()}; runs {scopes() or 'none'}; our drivers {len(drivers) - len(other)}; other drivers "
            f"{[d[:120] for d in other] or 'none'}; the other study {[s[:120] for s in MS.study(STUDY)] or 'none'}")


def ended(part, since, unit):
    """Whether the evening's part is over: the evening has finished its tries (benchmark/staged/evening.sh removes the
    stop file after the last one) or its unit runs no more. A try that ends with a refused run, or before its first run,
    is tried again 15 minutes later, up to 8 times, so its line "the window's part '<part>' ended" is not the end (the
    watch stopped there before)."""
    try:
        for line in open(os.path.join(ROOT, 'results', 'benchmark', 'staged', 'evening.log')):
            if line[:19] >= since and ('the stop file removed' in line or f'evening ({part}): done' in line):
                return True
    except OSError:
        pass
    r = subprocess.run(['systemctl', '--user', 'is-active', unit], capture_output=True, text=True)
    return r.stdout.strip() not in ('active', 'activating')


def main(argv):
    start = argv[argv.index('--from') + 1]
    part = argv[argv.index('--part') + 1]
    unit = argv[argv.index('--unit') + 1] if '--unit' in argv else f'scrl2-evening-{part}-{start[:10].replace("-", "")}'
    path = argv[argv.index('--log') + 1] if '--log' in argv else os.path.join(ROOT, 'results', 'benchmark', 'staged',
                                                                               f'window_watch_{part}.log')
    t0 = datetime.datetime.strptime(start, '%Y-%m-%d %H:%M')
    while datetime.datetime.now() < t0:
        time.sleep(30)
    with open(path, 'a') as fh:
        fh.write(f"{time.strftime('%Y-%m-%d %H:%M:%S')}  watch of the part '{part}' begins (unit {unit})\n")
    since = time.strftime('%Y-%m-%d %H:%M:%S')
    deadline = time.time() + 12 * 3600
    while not ended(part, since, unit) and time.time() < deadline:
        with open(path, 'a') as fh:
            fh.write(line_now() + '\n')
        time.sleep(30)
    r = subprocess.run(['journalctl', '--since', since, '--no-pager', '-o', 'short-iso'], capture_output=True, text=True)
    kills = [l for l in r.stdout.splitlines() if 'systemd-oomd' in l and 'Killed' in l]
    with open(path, 'a') as fh:
        fh.write(line_now() + '\n')
        fh.write(f"{time.strftime('%Y-%m-%d %H:%M:%S')}  watch ends; systemd-oomd kills in the journal since {since}: "
                 f"{len(kills)}\n")
        for k in kills:
            fh.write('    ' + k[:300] + '\n')
    return 0


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))
