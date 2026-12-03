"""The shared partition's rule for small groups (benchmark/stageb/data/merge_small_groups.py; correction C7): the groups of
the other cells (Leiden labels, 'c<k>') with fewer than 50 cells are labelled '-1'; the start group and every end group
are never changed, whatever their names. The rule before C7 marked every small group whose name begins with 'c', so that
an end population named cDC (the cytokine experiment's G-csf medium: 38 cells at L) lost its group.
- mark_small with and without the mask of the other cells, on a partition with an end group named cDC of 38 cells;
- main() on a folder (partition.csv rebuilt from its Leiden labels and obs.csv): cDC kept, the small Leiden group marked;
- the version before the correction (benchmark/stageb/data/merge_small_groups.py at the parent of C7's commit, or at the
  commit given with --before) marks cDC.
Usage  env/matrix/bin/python -I benchmark/tests/test_merge_small_groups.py [--before <commit>]
"""
import importlib.util
import json
import os
import subprocess
import sys
import tempfile

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'benchmark', 'stageb', 'data'))
import merge_small_groups as M  # noqa: E402

BEFORE_C7 = '09b883cf'                        # the last commit before correction C7


def toy_folder(tmp):
    n_start, n_cdc, n_mo = 60, 38, 80
    leiden = np.r_[np.zeros(n_start), np.zeros(n_cdc), np.ones(18), np.full(70, 2), np.zeros(n_mo)].astype(int)
    end = [''] * n_start + ['cDC'] * n_cdc + [''] * 88 + ['Mo'] * n_mo
    start = [True] * n_start + [False] * (len(end) - n_start)
    n = len(end)
    pd.DataFrame(dict(cell=np.arange(n), is_start=start, end=end)).to_csv(os.path.join(tmp, 'obs.csv'), index=False)
    pd.DataFrame(dict(cell=np.arange(n), leiden=leiden, group='x')).to_csv(os.path.join(tmp, 'partition.csv'),
                                                                         index=False)
    return n


def test_end_groups_kept():
    g = np.array(['start'] * 60 + ['cDC'] * 38 + ['c1'] * 18 + ['c2'] * 70 + ['Mo'] * 80, dtype=object)
    other = np.r_[np.zeros(98, bool), np.ones(88, bool), np.zeros(80, bool)]
    for mask in (None, other):
        new, small = M.mark_small(g, other=mask)
        assert small == {'c1': 18}, small
        assert (new[60:98] == 'cDC').all() and (new[:60] == 'start').all() and (new[-80:] == 'Mo').all()
        assert (new[98:116] == '-1').all() and (new[116:186] == 'c2').all()
    with tempfile.TemporaryDirectory() as tmp:
        toy_folder(tmp)
        M.main(tmp)
        p = pd.read_csv(os.path.join(tmp, 'partition.csv'), keep_default_na=False)
        assert (p['group'] == 'cDC').sum() == 38 and (p['group'] == '-1').sum() == 18, p['group'].value_counts()
        rec = json.load(open(os.path.join(tmp, 'partition_merge.json')))
        assert rec['marked'] == {'c1': 18}


def test_before(commit=BEFORE_C7):
    src = subprocess.run(['git', '-C', ROOT, 'show', f'{commit}:benchmark/stageb/data/merge_small_groups.py'],
                         capture_output=True, text=True, check=True).stdout
    with tempfile.TemporaryDirectory() as tmp:
        path = os.path.join(tmp, 'merge_before.py')
        open(path, 'w').write(src)
        spec = importlib.util.spec_from_file_location('merge_before', path)
        old = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(old)
        g = np.array(['start'] * 60 + ['cDC'] * 38 + ['c1'] * 18 + ['Mo'] * 80, dtype=object)
        new, small = old.mark_small(g)
        assert 'cDC' in small and (new[60:98] == '-1').all(), small        # the fault: the end group lost


if __name__ == '__main__':
    test_end_groups_kept()
    print('ok  test_end_groups_kept')
    test_before(sys.argv[sys.argv.index('--before') + 1] if '--before' in sys.argv else BEFORE_C7)
    print('ok  test_before (the rule before C7 marks the end group cDC)')
