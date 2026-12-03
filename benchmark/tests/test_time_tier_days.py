"""Correction C3 (notes/benchmark/DEVIATIONS.md, deviation 3 and the corrections of code): the time tier's days in a file
of each LineageSim member (benchmark/sims/time_tier_days.py), read by the three time-tier runners only
(benchmark/stageb/include/shared.py, time_tier_days).
- The file: on a LineageSim development member (ls_r0_base_b040, read only; written into a copy), every cell up to and
  including the early depth (6) has day 6 and every later cell the member's last depth (17); written again, it is left
  as it is; a Wright-Fisher member is refused.
- The reader: on that copy, the file's days; on a LineageSim member without the file, the run stops; on a Wright-Fisher
  member and on two real-data folders (the culture's snapshot at L and the cytokine experiment's), obs.csv's 'day' itself,
  the very array every runner reads, so the three runners' inputs there are what they were.
- No other runner opens it: among the runners (benchmark/stageb/include, benchmark/stageb/entrants,
  benchmark/stagec/native), only moscot's, Waddington-OT's and PRESCIENT's call shared.time_tier_days, and only
  shared.py and the writer name the file.
- With --runs <commit> (made in an 8-core slot, after the window's part): moscot and Waddington-OT on the copy, from a git
  archive of benchmark/ at <commit> (before the correction) and from this tree: before, neither gives an estimate for
  any of the early sample's cells (each stops); after, both finish with estimates for at least 90% of them (the counts
  printed).
Usage  env/matrix/bin/python -I -W ignore benchmark/tests/test_time_tier_days.py [--runs <commit before the correction>]
       env/matrix/bin/python -I -m pytest -q benchmark/tests/test_time_tier_days.py   (test_runs skipped unless
       BENCH_TEST_RUNS_COMMIT names the commit before the correction)
"""
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'benchmark', 'sims'))
import time_tier_days as TT  # noqa: E402

LS = os.path.join(ROOT, 'results', 'benchmark', 'sims', 'lineagesim', 'ls_r0_base_b040')
WF = os.path.join(ROOT, 'results', 'benchmark', 'sims', 'wf', 'wf_M100_K3_r0_base_s000')
REAL = [os.path.join(ROOT, 'results', 'benchmark', 'stageb', 'perturbed', 'larry', 'limit_12000_0@pca'),
        os.path.join(ROOT, 'results', 'benchmark', 'confirm', 'inputs', 'C2_12000')]
LAYOUT = ('obs.csv', 'manifest.json', 'partition.csv', 'pca50.npy', 'X_hvg_log1p.npz', 'X_hvg_stored.npz',
          'genes_hvg.txt', 'knn15_connectivities.npz', 'knn15_distances.npz', 'dpt.npy', 'umap2d.npy', 'umap3d.npy')


def copy_member(src, dst, files=LAYOUT):
    os.makedirs(dst)
    for f in files:
        if os.path.exists(os.path.join(src, f)):
            shutil.copy2(os.path.join(src, f), dst)
    return dst


def reader(folder, root=ROOT):
    """(the days shared.time_tier_days gives, obs.csv's days, whether they are the same array) in a fresh interpreter,
    or the error's last line."""
    inc = os.path.join(root, 'benchmark', 'stageb', 'include')
    code = (f'import sys, json; sys.path.insert(0, {inc!r}); import shared as S; o = S.obs(); d = S.time_tier_days(o); '
            "print(json.dumps([[float(x) for x in d], [float(x) for x in o['day']], d is o['day']]))")
    env = dict(os.environ, BENCH_DATASET='sim', BENCH_INPUTS_DIR=folder)
    r = subprocess.run([sys.executable, '-I', '-c', code], env=env, capture_output=True, text=True)
    return json.loads(r.stdout) if r.returncode == 0 else r.stderr.strip().splitlines()[-1]


def test_file():
    with tempfile.TemporaryDirectory() as tmp:
        m = copy_member(LS, os.path.join(tmp, 'ls'), ('obs.csv', 'manifest.json'))
        r = TT.write(m)
        assert r['written'] and r['early_depth'] == 6 and r['last_depth'] == 17, r
        t = pd.read_csv(os.path.join(m, TT.NAME))
        o = pd.read_csv(os.path.join(m, 'obs.csv'), keep_default_na=False)
        assert list(t.columns) == ['cell', 'day'] and np.array_equal(t['cell'], o['cell'])
        assert np.array_equal(t['day'], np.where(o['day'] <= 6, 6, 17))
        assert r['early_cells'] == int((o['day'] <= 6).sum()) and r['later_cells'] == int((o['day'] > 6).sum())
        assert not TT.write(m)['written']                       # the same contents: left as it is
        w = copy_member(WF, os.path.join(tmp, 'wf'), ('obs.csv', 'manifest.json'))
        try:
            TT.write(w)
        except SystemExit:
            pass
        else:
            raise AssertionError('a Wright-Fisher member was written')
        assert not os.path.exists(os.path.join(w, TT.NAME))


def test_reader():
    with tempfile.TemporaryDirectory() as tmp:
        m = copy_member(LS, os.path.join(tmp, 'ls'))
        got = reader(m)                                          # a LineageSim member without the file: stops
        assert isinstance(got, str) and 'without its time-tier days' in got, got
        TT.write(m)
        d, day, same = reader(m)
        assert d == [6.0 if x <= 6 else 17.0 for x in day] and not same
        assert set(d) == {6.0, 17.0}
    for folder in [WF] + REAL:                                    # elsewhere: obs.csv's own array, unchanged
        assert not os.path.exists(os.path.join(folder, TT.NAME)), folder
        d, day, same = reader(folder)
        assert same and d == day, folder


def test_only_the_time_tier_reads_it():
    callers, naming = set(), set()
    for base in ('benchmark/stageb/include', 'benchmark/stageb/entrants', 'benchmark/stagec/native'):
        for dirpath, _, files in os.walk(os.path.join(ROOT, base)):
            for f in files:
                if f.endswith(('.py', '.R', '.r', '.sh')):
                    p = os.path.join(dirpath, f)
                    s = open(p, errors='replace').read()
                    rel = os.path.relpath(p, ROOT)
                    if re.search(r'time_tier_days\s*\(', s) and not rel.endswith('include/shared.py'):
                        callers.add(rel)
                    if 'time_tier_days.csv' in s or 'TIME_TIER_DAYS' in s:
                        naming.add(rel)
    assert callers == {'benchmark/stageb/include/moscot/run.py', 'benchmark/stageb/entrants/wot/run.py',
                       'benchmark/stageb/entrants/prescient/run.py'}, callers
    assert naming == {'benchmark/stageb/include/shared.py'}, naming
    others = set()
    for dirpath, _, files in os.walk(os.path.join(ROOT, 'benchmark')):
        if os.path.relpath(dirpath, ROOT).startswith('benchmark/tests'):
            continue                                    # the tests name it
        for f in files:
            p = os.path.join(dirpath, f)
            if f.endswith(('.py', '.R', '.sh')) and 'time_tier_days.csv' in open(p, errors='replace').read():
                others.add(os.path.relpath(p, ROOT))
    assert others <= {'benchmark/stageb/include/shared.py', 'benchmark/sims/time_tier_days.py'}, others


RUNNERS = {'moscot': ('env/bench-moscot/bin/python', 'benchmark/stageb/include/moscot/run.py'),
           'wot': ('env/bench-wot/bin/python', 'benchmark/stageb/entrants/wot/run.py')}


def run(tool, tree, member, out):
    py, script = RUNNERS[tool]
    env = dict(os.environ, BENCH_DATASET='sim', BENCH_INPUTS_DIR=member, BENCH_INPUTS=member,
               BENCH_PARTITION=os.path.join(member, 'partition.csv'), BENCH_OUT=out, BENCH_RUN_DIR=out,
               BENCH_OUT_DIR=os.path.join(out, tool), OMP_NUM_THREADS='8')
    r = subprocess.run(['timeout', '1800', os.path.join(ROOT, py), '-I', os.path.join(tree, script)], env=env,
                       capture_output=True, text=True, cwd=tree)
    f = os.path.join(out, tool, 'shares.npz')
    early = pd.read_csv(os.path.join(member, 'obs.csv'))['day'].to_numpy() <= 6
    if r.returncode != 0 or not os.path.exists(f):
        return dict(exit=r.returncode, message=(r.stderr.strip().splitlines() or [''])[-1][:200], early_with_estimate=0)
    S = np.load(f)['shares']
    est = np.all(np.isfinite(S), 1)
    return dict(exit=0, early_cells=int(early.sum()), early_with_estimate=int((est & early).sum()))


def test_runs():
    """Under pytest: the before-and-after runs need the commit before the correction (BENCH_TEST_RUNS_COMMIT, or
    --runs <commit> when this file is run as a script); without it the test is skipped, not failed."""
    commit = os.environ.get('BENCH_TEST_RUNS_COMMIT')
    if not commit:
        import pytest
        pytest.skip('the runs before and after need the commit before the correction (BENCH_TEST_RUNS_COMMIT)')
    runs_before_after(commit)


def runs_before_after(commit):
    with tempfile.TemporaryDirectory() as tmp:
        m = copy_member(LS, os.path.join(tmp, 'ls'))
        TT.write(m)
        before = os.path.join(tmp, 'before')               # benchmark/ as it was at <commit>
        os.makedirs(before)
        arc = subprocess.run(['git', '-C', ROOT, 'archive', commit, 'benchmark'], check=True, capture_output=True)
        subprocess.run(['tar', '-x', '-C', before], input=arc.stdout, check=True)
        res = {}
        for tool in RUNNERS:
            res[tool] = dict(before=run(tool, before, m, os.path.join(tmp, 'out_before')),
                             after=run(tool, ROOT, m, os.path.join(tmp, 'out_after')))
        print(json.dumps(res, indent=1))
        for tool, r in res.items():
            assert r['before']['early_with_estimate'] == 0, (tool, 'before', r['before'])
            a = r['after']
            assert a['exit'] == 0 and a['early_with_estimate'] >= 0.9 * a['early_cells'], (tool, 'after', a)


if __name__ == '__main__':
    for t in (test_file, test_reader, test_only_the_time_tier_reads_it):
        t()
        print('ok ', t.__name__, flush=True)
    if '--runs' in sys.argv:
        runs_before_after(sys.argv[sys.argv.index('--runs') + 1])
        print('ok  test_runs (before: no estimate for the early sample; after: estimates for it)')
