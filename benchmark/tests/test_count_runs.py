"""Stage D's run counter (benchmark/staged/count_runs.py) on a synthetic tree: only the matrix's parts count (runs,
scale, timed, real; a superseded folder never), and a record of a run not started or recorded as not run is no run made.
Usage  env/matrix/bin/python -I benchmark/tests/test_count_runs.py
"""
import io
import json
import os
import sys
import tempfile
from contextlib import redirect_stdout

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'staged'))
import count_runs as CR  # noqa: E402


def rec(base, rel, verdict):
    os.makedirs(os.path.join(base, rel), exist_ok=True)
    json.dump(dict(verdict=verdict, elapsed='0:10'), open(os.path.join(base, rel, 'run_status.json'), 'w'))


def test_count():
    with tempfile.TemporaryDirectory() as tmp:
        CR.STAGED = tmp
        rec(tmp, 'runs/m1/cellrank', 'finished')
        rec(tmp, 'runs/m1/wot', 'failed (exit 1)')
        rec(tmp, 'real/C2/keep_0.9_0@pca/pba', 'finished')
        rec(tmp, 'real/T1/snapshot/moscot', 'not run: no sampling times (deviation 5)')
        rec(tmp, 'real/C2/keep_0.9_0@pca/statot', 'not started: machine busy')
        rec(tmp, 'runs_superseded_depths/m1/moscot', 'failed (exit 1)')
        rec(tmp, 'real_superseded/C2/keep_0.9_0@pca/fatecompass', 'finished')
        out = io.StringIO()
        with redirect_stdout(out):
            CR.main(['--json'])
        r = json.loads(out.getvalue())
        assert r['runs_made'] == 3, r
        assert set(r['by_part']) == {'simulations', 'confirmation data outside the window'}, r['by_part']
        assert r['of'] == 10042


if __name__ == '__main__':
    test_count()
    print('ok  test_count')
