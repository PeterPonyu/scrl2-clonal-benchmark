"""The inputs a runner reads (benchmark/stageb/include/shared.py): where BENCH_INPUTS_DIR is set, that folder alone names
the inputs and the partition, whatever BENCH_DATASET holds, a confirmation dataset's name (not in shared.DATASETS)
included; where it is not set, the dataset's name picks its folder, and a name without a folder stops the run.

Usage  env/matrix/bin/python -I benchmark/tests/test_inputs_dir.py
       env/matrix/bin/python -I -m pytest -q benchmark/tests/test_inputs_dir.py
"""
import json
import os
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
INCLUDE = os.path.join(ROOT, 'benchmark', 'stageb', 'include')


def read(dataset, inputs_dir):
    """(INP, PART, FATES) as a fresh interpreter's shared.py reads them, or None where it stops."""
    env = dict(os.environ)
    for k in ('BENCH_DATASET', 'BENCH_INPUTS_DIR'):
        env.pop(k, None)
    if dataset is not None:
        env['BENCH_DATASET'] = dataset
    if inputs_dir is not None:
        env['BENCH_INPUTS_DIR'] = inputs_dir
    code = (f'import sys, json; sys.path.insert(0, {INCLUDE!r}); import shared as S; '
            'print(json.dumps([S.INP, S.PART, list(S.FATES)]))')
    r = subprocess.run([sys.executable, '-I', '-c', code], env=env, capture_output=True, text=True)
    return json.loads(r.stdout) if r.returncode == 0 else None


def test_inputs_dir():
    with tempfile.TemporaryDirectory() as tmp:
        with open(os.path.join(tmp, 'manifest.json'), 'w') as fh:
            json.dump({'ends': ['Mo', 'Neu']}, fh)
        part = os.path.join(tmp, 'partition.csv')
        # a confirmation dataset: its name is not in DATASETS, its folder names its inputs
        assert read('C2', tmp) == [tmp, part, ['Mo', 'Neu']]
        # a discovery dataset's or a simulated member's name with a folder: the folder, as before
        assert read('larry', tmp) == [tmp, part, ['Mo', 'Neu']]
        assert read('sim', tmp) == [tmp, part, ['Mo', 'Neu']]
    # no folder: the dataset's name picks its folder
    larry = read('larry', None)
    assert larry is not None and larry[0] == os.path.join(ROOT, 'results', 'benchmark', 'stageb', 'inputs', 'larry')
    assert larry[1] == os.path.join(ROOT, 'results', 'benchmark', 'stageb', 'inputs', 'larry', 'partition.csv')
    # no folder and a name without one: the run stops
    assert read('C2', None) is None


if __name__ == '__main__':
    test_inputs_dir()
    print('ok')
