"""Stage D's driver of the perturbed runs on real data (benchmark/staged/real.sh tier1) in a scratch tree, with a planner,
a run driver and a slot that only record what they are given (no tool runs): Palantir's pseudotime asked for on every
snapshot; each listed run made once through run_real.sh, three at a time; a pass that lists the same runs again waits
(memory short), one that lists nothing while runs wait looks again later, and one that lists nothing with nothing
waiting ends the stage; the method's own seeds asked for once run_real.sh runs seeded names; the stop file stops it.
Usage  env/matrix/bin/python -I benchmark/tests/test_real_stage.py
"""
import os
import subprocess
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))

PLANNER = r'''import os, sys
here = os.path.dirname(os.path.abspath(__file__))
n_path = os.path.join(here, 'calls.txt')
n = int(open(n_path).read()) if os.path.exists(n_path) else 0
open(n_path, 'w').write(str(n + 1))
open(os.path.join(here, 'planner_args.txt'), 'a').write(' '.join(sys.argv[1:]) + '\n')
if '--further' in sys.argv:
    sys.exit(0)
script = open(os.path.join(here, 'script.txt')).read().split('\n---\n')
step = script[min(n, len(script) - 1)]
out, err = step.split('|') if '|' in step else (step, '')
if out.strip():
    print(out.strip().replace(';', '\n'))
print('phase: test', file=sys.stderr)
if err.strip():
    print(err.strip(), file=sys.stderr)
'''
RUN_REAL = '''#!/usr/bin/env bash
echo "$@" >> "$(dirname "$0")/runs.txt"
printf '{"tool": "%s", "verdict": "finished", "elapsed": "0:01", "scheduling_cap_gib": 4}\\n' "$4"
'''
SLOT = '''#!/usr/bin/env bash
echo "$@" >> "$(dirname "$0")/slot_calls.txt"
exit 0
'''


def tree(tmp, script, seeds=False):
    for d in ('benchmark/staged', 'benchmark/stageb', 'results/benchmark/staged'):
        os.makedirs(os.path.join(tmp, d), exist_ok=True)
    os.symlink(os.path.join(ROOT, 'env'), os.path.join(tmp, 'env'))
    staged = os.path.join(tmp, 'benchmark', 'staged')
    open(os.path.join(staged, 'real.sh'), 'w').write(open(os.path.join(ROOT, 'benchmark', 'staged', 'real.sh')).read())
    open(os.path.join(staged, 'real_plan.py'), 'w').write(PLANNER)
    open(os.path.join(staged, 'run_real.sh'), 'w').write(RUN_REAL + ('# BENCH_SEED\n' if seeds else ''))
    open(os.path.join(staged, 'script.txt'), 'w').write(script)
    open(os.path.join(tmp, 'benchmark', 'stageb', 'slot.sh'), 'w').write(SLOT)
    return staged


def stage(tmp, timeout=120):
    env = dict(os.environ, STAGED_INHIBITED='1')
    return subprocess.run(['bash', os.path.join(tmp, 'benchmark', 'staged', 'real.sh'), 'tier1'], env=env,
                          capture_output=True, text=True, timeout=timeout, cwd=tmp)


def test_stage():
    with tempfile.TemporaryDirectory() as tmp:
        staged = tree(tmp, 'C2 in/a out/a cellrank;C2 in/a out/a pba;C3 in/b out/b wot\n---\n|')
        r = stage(tmp)
        assert r.returncode == 0, r.stderr
        log = open(os.path.join(tmp, 'results', 'benchmark', 'staged', 'real.log')).read()
        runs = open(os.path.join(staged, 'runs.txt')).read().splitlines()
        assert sorted(runs) == sorted(['C2 in/a out/a cellrank', 'C2 in/a out/a pba', 'C3 in/b out/b wot'])
        assert 'tier1: a pass of 3 runs' in log and 'tier1: done' in log
        assert log.count(': finished; 0:01; cap 4') == 3
        slot = open(os.path.join(tmp, 'benchmark', 'stageb', 'slot_calls.txt')).read()
        assert slot.count('pseudotime_palantir.py') == 7                         # every snapshot
        assert '--seeds' not in open(os.path.join(staged, 'planner_args.txt')).read()
    with tempfile.TemporaryDirectory() as tmp:                                  # seeds; a pass that waits
        staged = tree(tmp, '|waiting: C2: the input keep_0.9_0@pca not yet built\n---\nC2 in/a out/a palantir_seed1\n---\n|',
                      seeds=True)
        # the wait between looks is 10 minutes: cut it short by making `sleep` immediate in the scratch tree
        bindir = os.path.join(tmp, 'bin')
        os.makedirs(bindir)
        open(os.path.join(bindir, 'sleep'), 'w').write('#!/bin/sh\nexit 0\n')
        os.chmod(os.path.join(bindir, 'sleep'), 0o755)
        env = dict(os.environ, STAGED_INHIBITED='1', PATH=bindir + ':' + os.environ['PATH'])
        r = subprocess.run(['bash', os.path.join(staged, 'real.sh'), 'tier1'], env=env, capture_output=True,
                           text=True, timeout=120, cwd=tmp)
        assert r.returncode == 0, r.stderr
        log = open(os.path.join(tmp, 'results', 'benchmark', 'staged', 'real.log')).read()
        assert 'nothing to make now' in log and 'tier1: a pass of 1 runs' in log and 'tier1: done' in log
        assert open(os.path.join(staged, 'runs.txt')).read().split() == ['C2', 'in/a', 'out/a', 'palantir_seed1']
        assert '--seeds' in open(os.path.join(staged, 'planner_args.txt')).read()
    with tempfile.TemporaryDirectory() as tmp:                                  # the stop file
        staged = tree(tmp, 'C2 in/a out/a cellrank\n---\n|')
        open(os.path.join(tmp, 'results', 'benchmark', 'staged', 'STOP'), 'w').close()
        r = stage(tmp)
        assert r.returncode == 0
        assert not os.path.exists(os.path.join(staged, 'runs.txt'))
        assert 'stopped at the stop file' in open(os.path.join(tmp, 'results', 'benchmark', 'staged', 'real.log')).read()


if __name__ == '__main__':
    test_stage()
    print('ok  test_stage')
