"""Known answers for benchmark/stagec/machine_state.py, the checks at the opening of the laptop's window: a shell counts
only by its own script argument (a command string that mentions a driver's name never counts); the other study's job
is found by its script's path resolved against its working directory; the wait ends when it leaves and stops at its
time limit. Live checks use dummy scripts in a temporary folder (never named window.sh, which another study's job on
this machine watches for, and never with BENCH_WINDOW set).

Usage  env/matrix/bin/python -I -m pytest -q benchmark/tests/test_machine_state.py
"""
import os
import subprocess
import sys
import tempfile
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'benchmark', 'stagec'))
import machine_state as MS  # noqa: E402


def test_script_of():
    s = MS.script_of
    assert s(['bash', 'benchmark/stageb/run_capped.sh', 'pba', '--', 'x']) == 'benchmark/stageb/run_capped.sh'
    assert s(['/bin/bash', '-o', 'pipefail', '/r/benchmark/stagec/draws_c3.sh', 'larry']) == '/r/benchmark/stagec/draws_c3.sh'
    assert s(['/bin/bash', '-c', 'echo "a job of benchmark/stageb/run_capped.sh"; sleep 1']) is None
    assert s(['bash', '-c', 'benchmark/stageb/run_capped.sh']) is None
    assert s(['python3', 'benchmark/stageb/run_capped.sh']) is None
    assert s(['bash']) is None and s([]) is None
    assert s(['bash', '-x', '--', 'code/run_test_b.sh']) == 'code/run_test_b.sh'


def test_driver_pattern():
    d = MS.DRIVER.search
    for a in ('benchmark/stageb/dryrun.sh', '/x/benchmark/stageb/dryrun_perturbed.sh', 'benchmark/stageb/run_capped.sh',
              'benchmark/stageb/slot.sh', 'benchmark/stagec/native.sh', 'benchmark/stagec/window.sh',
              'benchmark/stagec/draws_sims.sh', 'benchmark/stagec/draws_dryrun.sh', 'benchmark/stagec/dev_triplets.sh',
              'benchmark/stagec/claim1_dev.sh', 'benchmark/staged/sims.sh', '/x/benchmark/staged/run_real.sh'):
        assert d(a), a
    for a in ('benchmark/stageb/run_capped.sh.bak', 'benchmark/box/job.sh', 'code/run_test_b.sh',
              'benchmark/stagec/window.sh.new', 'benchmark/tests/test_run_capped.sh', 'benchmark/staged/evening.sh',
              'benchmark/staged/sims.sh.new'):
        assert not d(a), a


def _spawn(cwd, argv):
    return subprocess.Popen(argv, cwd=cwd, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL,
                            env={k: v for k, v in os.environ.items() if k != 'BENCH_WINDOW'})


def test_live_drivers_and_study():
    with tempfile.TemporaryDirectory() as tmp:
        for rel in ('benchmark/stageb/run_capped.sh', 'study/code/job.sh'):
            os.makedirs(os.path.dirname(os.path.join(tmp, rel)), exist_ok=True)
            with open(os.path.join(tmp, rel), 'w') as fh:
                fh.write('sleep 30\n')
        driver = _spawn(tmp, ['bash', 'benchmark/stageb/run_capped.sh'])
        talker = _spawn(tmp, ['bash', '-c', 'echo benchmark/stageb/run_capped.sh code/job.sh; sleep 30'])
        job = _spawn(os.path.join(tmp, 'study'), ['bash', 'code/job.sh'])
        try:
            time.sleep(0.5)
            found = {int(x.split()[0]) for x in MS.drivers()}
            assert driver.pid in found and talker.pid not in found and job.pid not in found
            assert driver.pid not in {int(x.split()[0]) for x in MS.drivers(exclude={driver.pid})}
            st = {int(x.split()[0]) for x in MS.study(os.path.join(tmp, 'study', 'code'))}
            assert st == {job.pid}
        finally:
            for p in (driver, talker, job):
                p.kill()
                p.wait()


def test_wait_study_ends_and_times_out():
    with tempfile.TemporaryDirectory() as tmp:
        os.makedirs(os.path.join(tmp, 'study', 'code'))
        for name, secs in (('short.sh', 12), ('long.sh', 60)):
            with open(os.path.join(tmp, 'study', 'code', name), 'w') as fh:
                fh.write(f'sleep {secs}\n')
        logf = os.path.join(tmp, 'window.log')
        tool = [sys.executable, '-I', os.path.join(ROOT, 'benchmark', 'stagec', 'machine_state.py')]
        short = _spawn(os.path.join(tmp, 'study'), ['bash', 'code/short.sh'])
        t0 = time.time()
        r = subprocess.run(tool + ['wait-study', os.path.join(tmp, 'study', 'code'), '--timeout', '60', '--log', logf],
                           capture_output=True, text=True)
        short.wait()
        assert r.returncode == 0 and 10 <= time.time() - t0 < 40, (r.returncode, time.time() - t0)
        long_ = _spawn(os.path.join(tmp, 'study'), ['bash', 'code/long.sh'])
        try:
            r = subprocess.run(tool + ['wait-study', os.path.join(tmp, 'study', 'code'), '--timeout', '15', '--log',
                                       logf], capture_output=True, text=True)
            assert r.returncode == 1
        finally:
            long_.kill()
            long_.wait()
        text = open(logf).read()
        assert 'waiting, up to 1 min' in text and 'has left' in text and 'still running after 15 s' in text


def test_memory_threshold():
    have = MS.mem_available_kib() / 2 ** 20
    tool = [sys.executable, '-I', os.path.join(ROOT, 'benchmark', 'stagec', 'machine_state.py'), 'memory', '--min-gib']
    assert subprocess.run(tool + [str(have + 50)], capture_output=True).returncode == 1
    assert subprocess.run(tool + ['0'], capture_output=True).returncode == 0


if __name__ == '__main__':
    for t in (test_script_of, test_driver_pattern, test_live_drivers_and_study, test_wait_study_ends_and_times_out,
              test_memory_threshold):
        t()
        print('ok ', t.__name__)
