"""The output folder of a run (benchmark/stageb/include/shared.out_dir): a run with the method's own seed set
(BENCH_SEED) writes to <tool>_seed<k>, the folder benchmark/stageb/dryrun_perturbed.sh names for it, and never to the
folder of the run at the defaults.

Usage  env/matrix/bin/python -I benchmark/tests/test_out_dir.py
       env/matrix/bin/python -I -m pytest -q benchmark/tests/test_out_dir.py
"""
import json
import os
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
INCLUDE = os.path.abspath(os.path.join(HERE, '..', 'stageb', 'include'))


def folder(tool, seed):
    """The folder out_dir(tool) gives, relative to BENCH_OUT, in a fresh interpreter with BENCH_SEED set or unset."""
    with tempfile.TemporaryDirectory() as tmp:
        inp = os.path.join(tmp, 'inputs')
        os.makedirs(inp)
        with open(os.path.join(inp, 'manifest.json'), 'w') as fh:
            json.dump({'ends': ['A', 'B']}, fh)
        env = dict(os.environ, BENCH_INPUTS_DIR=inp, BENCH_OUT=os.path.join(tmp, 'out'))
        env.pop('BENCH_SEED', None)
        if seed is not None:
            env['BENCH_SEED'] = str(seed)
        code = f'import sys; sys.path.insert(0, {INCLUDE!r}); import shared as S; print(S.out_dir({tool!r}))'
        out = subprocess.run([sys.executable, '-I', '-c', code], env=env, capture_output=True, text=True,
                             check=True).stdout.strip()
        return os.path.relpath(out, os.path.join(tmp, 'out'))


def test_out_dir():
    assert folder('palantir', None) == 'palantir'
    assert folder('palantir', 2) == 'palantir_seed2'
    assert folder('palantir_fallback', 1) == 'palantir_fallback_seed1'
    assert folder('scrl', 0) == 'scrl_seed0'
    assert folder('fatecompass', 2) == 'fatecompass_seed2'


if __name__ == '__main__':
    test_out_dir()
    print('ok  out_dir: a seeded run writes to <tool>_seed<k>')
