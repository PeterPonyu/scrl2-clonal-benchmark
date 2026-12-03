"""Who else is on the machine, for the opening of benchmark/stagec/window.sh (plan, sections 20 and 25 to 27). Every
check reads /proc and looks at exact arguments, never at a pattern over a command line: a shell's command string that
merely mentions a script's name (an echo, a log message) is not that script running.

- `drivers [--exclude PID ...]`: the shells running one of the benchmark's drivers, the script being the shell's own
  argument (benchmark/stageb/dryrun.sh, dryrun_perturbed.sh, run_capped.sh, slot.sh; every script of benchmark/stagec/
  and of benchmark/staged/, stage D's evening script excepted, which opens the window and runs nothing else). The window
  needs the machine to itself.
- `study DIR`: the shells running a script under DIR, the script's argument resolved against the process's working
  directory. Another study's job on this machine stops itself at its next unit boundary once a window is open
  (its own check, scrl3-design/code/machine.py, looks for a shell running benchmark/stagec/window.sh).
- `wait-study DIR --timeout S --log FILE`: waits until `study DIR` finds nothing, polling every 10 s, and writes the wait
  to FILE; exit 1 if something is still there after S seconds. It sends no signal to anything.
- `memory --min-gib G`: exit 1, with the figure, if MemAvailable is below G GiB (the capped wrapper starts a heavy run
  only with at least its 32 GiB cap plus 8 GiB available).
Each prints one 'pid argv' line per process found and exits 0 when there is none.
Usage  env/matrix/bin/python -I benchmark/stagec/machine_state.py <drivers|study|wait-study|memory> ...
"""
import os
import re
import sys
import time

SHELLS = ('bash', 'sh', 'dash')
# Every driver of the benchmark: stage B's, every script of stage C (the window excludes its own process) and of stage D
# but stage D's evening script, which opens the window and runs nothing of the matrix itself.
DRIVER = re.compile(r'(^|/)benchmark/(stageb/(dryrun|dryrun_perturbed|run_capped|slot)\.sh|'
                    r'stagec/[a-z0-9_]+\.sh|staged/(?!evening\.sh$)[a-z0-9_]+\.sh)$')
OPTS_WITH_VALUE = ('-o', '+o', '-O', '+O', '--rcfile', '--init-file')


def script_of(argv):
    """The script a shell runs: its first argument that is not an option; None for a command string (-c), for a shell
    reading standard input, or for anything that is not a shell."""
    if not argv or os.path.basename(argv[0]) not in SHELLS:
        return None
    i = 1
    while i < len(argv):
        a = argv[i]
        if a in ('-c', '-s'):
            return None
        if a in OPTS_WITH_VALUE:
            i += 2
            continue
        if a == '--':
            return argv[i + 1] if i + 1 < len(argv) else None
        if a.startswith(('-', '+')) and len(a) > 1:
            i += 1
            continue
        return a if ' ' not in a else None
    return None


def processes():
    for d in os.listdir('/proc'):
        if not d.isdigit():
            continue
        try:
            with open(f'/proc/{d}/cmdline', 'rb') as fh:
                argv = [a.decode('utf-8', 'replace') for a in fh.read().split(b'\0') if a]
            cwd = os.readlink(f'/proc/{d}/cwd')
        except OSError:
            continue
        yield int(d), argv, cwd


def drivers(exclude=()):
    found = []
    for pid, argv, _ in processes():
        s = script_of(argv)
        if pid not in exclude and s and DRIVER.search(s):
            found.append(f"{pid} {' '.join(argv)[:200]}")
    return found


def study(folder):
    folder = os.path.realpath(folder).rstrip('/') + '/'
    found = []
    for pid, argv, cwd in processes():
        s = script_of(argv)
        if s and os.path.realpath(os.path.join(cwd, s)).startswith(folder):
            found.append(f"{pid} {' '.join(argv)[:200]} (cwd {cwd})")
    return found


def mem_available_kib():
    with open('/proc/meminfo') as fh:
        for line in fh:
            if line.startswith('MemAvailable:'):
                return int(line.split()[1])
    raise RuntimeError('no MemAvailable in /proc/meminfo')


def span(t):
    return f'{t / 60:.0f} min' if t >= 60 else f'{t:.0f} s'


def log(path, msg):
    line = f"{time.strftime('%F %T')}  {msg}"
    if path:
        with open(path, 'a') as fh:
            fh.write(line + '\n')
    print(line, flush=True)


def main(a):
    cmd = a[0] if a else ''
    if cmd == 'drivers':
        ex = {int(x) for x in a[a.index('--exclude') + 1:]} if '--exclude' in a else set()
        found = drivers(ex)
    elif cmd == 'study':
        found = study(a[1])
    elif cmd == 'wait-study':
        folder, timeout = a[1], float(a[a.index('--timeout') + 1])
        path = a[a.index('--log') + 1] if '--log' in a else None
        t0 = time.time()
        found = study(folder)
        if found:
            log(path, f"waiting, up to {span(timeout)}, for the other study's job to stop at its unit boundary: "
                      + '; '.join(found))
        while found and time.time() - t0 < timeout:
            time.sleep(10)
            found = study(folder)
        if found:
            log(path, f"stopped: the other study's job is still running after {span(timeout)}: "
                      + '; '.join(found))
            return 1
        log(path, f"the other study's job has left (waited {span(time.time() - t0)})" if time.time() - t0 > 1
            else "no other study's job on the machine")
        return 0
    elif cmd == 'memory':
        need = float(a[a.index('--min-gib') + 1])
        have = mem_available_kib() / 2 ** 20
        print(f'{have:.1f} GiB available (MemAvailable); a heavy run needs {need:.0f} GiB')
        return 0 if have >= need else 1
    else:
        print(__doc__)
        return 2
    for line in found:
        print(line)
    return 1 if found else 0


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))
