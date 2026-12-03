"""Correction C10: CellRank's fate probabilities read by each end's exact name in the Lineage's names (fate_columns), in
both CellRank runners (benchmark/stageb/include/cellrank/run.py, the matched-input arm; benchmark/stagec/native/
cellrank/run.py, the native arm). CellRank's Lineage indexing by name reads a name that holds a comma as a mixture of
lineages: lineage[['Granule cells, Glut+']] is not that end's column but a mixture, and lineage[list(ends)] stops with
'Found overlapping keys' where another end is one of its parts (B6_12000, the only input with such names; its native
remedied run stopped so after its solve had finished).

On a synthetic graph only, in CellRank's own environment (bench-main), no dataset read: a root line whose last cell goes
to one branch per end with its own probability w_b, each branch a line ending in an absorbing cell, the last cells of
each branch that end's terminal state. The fate probability of every root cell for end b is then w_b, a signal planted
per end; the w_b are an offset Sidon sequence over its total, so that every end's signal, and every sum of two ends'
signals, differs from every other and from any one end's, and a column read is shown to be its end's own or else
named as the mixture it is (none merged, dropped or swapped):
- with four names of which two hold a comma, and with B6's 30 end names (commas, '+', parentheses, '_', a double space
  beside a single one, 'Optic Tectum Gaba+++' beside 'Optic Tectum Gaba +++'): CellRank keeps every name as its own
  terminal state and fate; both runners' fate_columns return each end's own column; the reading before the correction
  stops with B6's error, and its column for 'Granule cells, Glut+' is the case it got wrong: no single end's, but the
  sum of the columns of 'Granule cells' and of 'Granule cells, Glut+';
- with names that hold no comma: the columns read equal the reading before the correction exactly, in the order given
  (not CellRank's);
- an end without a column, and a column that is no end, each stop the run;
and both runners read through fate_columns, with no lookup by name left.
Usage  env/matrix/bin/python -I -W ignore benchmark/tests/test_cellrank_names.py
"""
import json
import os
import shutil
import subprocess
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
TREE = os.path.abspath(os.path.join(HERE, '..', '..'))            # the tree under test (the two runners)
MAIN = '/home/zeyufu/Desktop/labs/active/scrl2-paper'               # the environments
PY = os.path.join(MAIN, 'env', 'bench-main', 'bin', 'python')
RUNNERS = {'matched': 'benchmark/stageb/include/cellrank/run.py', 'native': 'benchmark/stagec/native/cellrank/run.py'}
COMMA = ['Granule cells', 'Granule cells, Glut+', 'Hyp', 'Hyp, Gaba+']
B6 = ['Cholinergic cells', 'Cranial ganglion', 'Diencephalon', 'Dorsal Habenula', 'Ependymal cells', 'Gaba+ Hindbrain',
      'Granule  cells', 'Granule cell', 'Granule cells', 'Granule cells, Glut+', 'Hyp', 'Hyp, Gaba+', 'Hyp_POA',
      'Midbrain', 'Midbrain Glut+', 'Midbrain_Thalamus', 'Oligodendrocyte', 'Optic Tectum', 'Optic Tectum Gaba +++',
      'Optic Tectum Gaba+', 'Optic Tectum Gaba+++', 'Pallium', 'Pallium (Glut+)', 'Phox2+ Hindbrain cells',
      'Purkinje cells', 'Subpallium Gaba+', 'Telencephalon, Glut+', 'Torus Longitudinalis',
      'Ventral Forebrain, Gaba+++, Glut+', 'Ventral Habenula']                # B6_12000's manifest, in its order
PLAIN = ['Granule cells', 'Hyp', 'Neurons', 'Glia']

CHILD = r'''
import importlib.util, json, os, sys
import numpy as np, scipy.sparse as sp, anndata as ad, pandas as pd, cellrank as cr
tree, lists = sys.argv[1], json.loads(sys.argv[2])
mods = {}
for arm, rel in json.loads(sys.argv[3]).items():
    spec = importlib.util.spec_from_file_location('cellrank_' + arm, os.path.join(tree, rel))
    m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m); mods[arm] = m

ROOT, BR, TERM = 30, 12, 4
def sidon(k):
    # the greedy Sidon sequence (Mian-Chowla): every sum of two of its terms, a term with itself included, differs
    s, sums, x = [], set(), 1
    while len(s) < k:
        new = {x + y for y in s} | {2 * x}
        if not new & sums:
            s.append(x); sums |= new
        x += 1
    return s

def planted(k):
    # w_b for end b: M + s_b over the total, with s a Sidon sequence and M above its largest term, so that every end's
    # signal differs, every sum of two ends' signals differs, and no sum of two or more equals any one end's signal
    s = sidon(k)
    w = np.array([s[-1] + 1 + x for x in s], dtype=float)
    return w / w.sum()

def lineage(names):
    k = len(names)
    w = planted(k)
    n = ROOT + BR * k
    rows, cols, vals = [], [], []
    for i in range(ROOT - 1):
        rows += [i, i]; cols += [i, i + 1]; vals += [0.1, 0.9]
    for b in range(k):
        rows.append(ROOT - 1); cols.append(ROOT + b * BR); vals.append(w[b])
    for b in range(k):
        s = ROOT + b * BR
        for j in range(s, s + BR - 1):
            rows += [j, j]; cols += [j, j + 1]; vals += [0.1, 0.9]
        rows.append(s + BR - 1); cols.append(s + BR - 1); vals.append(1.0)
    T = sp.csr_matrix((vals, (rows, cols)), shape=(n, n))
    cells = np.array([f'cell{i}' for i in range(n)])
    g = cr.estimators.GPCCA(cr.kernels.PrecomputedKernel(T, adata=ad.AnnData(obs=pd.DataFrame(index=cells))))
    g.set_terminal_states({f: list(cells[ROOT + (b + 1) * BR - TERM: ROOT + (b + 1) * BR]) for b, f in enumerate(names)})
    g.compute_fate_probabilities(solver='direct', use_petsc=False, show_progress_bar=False)
    return g, w

def own(P, w, names):
    # every column k carries end k's planted signal on the root cells and 1 on end k's terminal cells
    ok = []
    for k in range(len(names)):
        term = slice(ROOT + (k + 1) * BR - TERM, ROOT + (k + 1) * BR)
        ok.append(bool(np.allclose(P[:ROOT - 1, k], w[k], atol=1e-9) and np.allclose(P[term, k], 1.0, atol=1e-9)))
    return ok

def stops(f, *a):
    try:
        f(*a)
        return 'no stop'
    except SystemExit as e:
        return str(e)

out = {}
w30 = planted(30)                                                     # the design itself: singles and pair sums apart
vals = sorted(list(w30) + [w30[a] + w30[b] for a in range(30) for b in range(a + 1, 30)])
out['design_min_gap'] = float(min(y - x for x, y in zip(vals, vals[1:])))
for label, names in lists.items():
    g, w = lineage(names)
    fp = g.fate_probabilities
    r = dict(states=[str(x) for x in g.terminal_states.cat.categories], fate_names=[str(x) for x in fp.names])
    for arm, m in mods.items():
        r['own_' + arm] = own(m.fate_columns(fp, names), w, names)
    try:
        fp[list(names)]
        r['before_all'] = 'no error'
    except ValueError as e:
        r['before_all'] = str(e)
    if 'Granule cells, Glut+' in names:                               # the old reading's column for that end
        col = np.asarray(fp[['Granule cells, Glut+']].X)[:ROOT - 1, 0]
        r['before_column_of'] = [names[k] for k in range(len(names)) if np.allclose(col, w[k], atol=1e-9)]
        r['before_sum_of'] = [[names[a], names[b]] for a in range(len(names)) for b in range(a + 1, len(names))
                              if np.allclose(col, w[a] + w[b], atol=1e-9)]
    out[label] = r
g, w = lineage(lists['plain'])
fp = g.fate_probabilities
plain, rev = lists['plain'], lists['plain'][::-1]
for arm, m in mods.items():
    out['plain']['equal_before_' + arm] = bool(np.array_equal(m.fate_columns(fp, plain), np.asarray(fp[list(plain)].X)))
    out['plain']['order_given_' + arm] = bool(np.array_equal(m.fate_columns(fp, rev), np.asarray(fp[list(rev)].X)))
    out['plain']['missing_' + arm] = stops(m.fate_columns, fp, plain[:-1] + ['not an end'])
    out['plain']['extra_' + arm] = stops(m.fate_columns, fp, plain[:-1])
print(json.dumps(out))
'''


def run_child():
    d = tempfile.mkdtemp(prefix='test_cellrank_names_')
    try:
        with open(os.path.join(d, 'manifest.json'), 'w') as fh:     # shared.py reads the ends' manifest at import
            json.dump({'ends': B6, 'cells': 400}, fh)
        env = dict(os.environ, BENCH_INPUTS_DIR=d, BENCH_OUT=d, OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1',
                   MKL_NUM_THREADS='1', NUMBA_NUM_THREADS='1')
        lists = {'comma': COMMA, 'B6': B6, 'plain': PLAIN}
        r = subprocess.run([PY, '-I', '-W', 'ignore', '-c', CHILD, TREE, json.dumps(lists), json.dumps(RUNNERS)],
                           env=env, capture_output=True, text=True, timeout=900)
        assert r.returncode == 0, r.stderr[-3000:]
        return json.loads(r.stdout.strip().splitlines()[-1])
    finally:
        shutil.rmtree(d, ignore_errors=True)


def test_fate_columns():
    out = run_child()
    assert out['design_min_gap'] > 1e-6, out['design_min_gap']        # every single and pair sum told apart
    for label, names in (('comma', COMMA), ('B6', B6)):
        r = out[label]
        assert sorted(r['states']) == sorted(names) and sorted(r['fate_names']) == sorted(names), (label, r)
        assert len(set(r['fate_names'])) == len(names), (label, r)        # no two ends merged by CellRank
        for arm in RUNNERS:
            assert r['own_' + arm] == [True] * len(names), (label, arm, r['own_' + arm])
        assert 'Found overlapping keys' in r['before_all'], (label, r['before_all'])
        # the case the old reading got wrong: its column for 'Granule cells, Glut+' is no single end's, but the sum of
        # that end's column and the column of 'Granule cells' (the name read as a mixture)
        assert r['before_column_of'] == [], (label, r['before_column_of'])
        assert r['before_sum_of'] == [['Granule cells', 'Granule cells, Glut+']], (label, r['before_sum_of'])
    p = out['plain']
    for arm in RUNNERS:
        assert p['equal_before_' + arm] and p['order_given_' + arm], (arm, p)
        assert 'not an end' in p['missing_' + arm], (arm, p)
        assert p['extra_' + arm] != 'no stop' and 'are not the ends' in p['extra_' + arm], (arm, p)


def test_both_runners_read_through_it():
    for arm, rel in RUNNERS.items():
        src = open(os.path.join(TREE, rel)).read()
        assert 'def fate_columns(' in src and 'P = fate_columns(' in src, rel
        # the lookups by name before the correction, in either runner, are gone
        assert 'fp[list(S.FATES)]' not in src and 'fate_probabilities[list(S.FATES)]' not in src, rel


if __name__ == '__main__':
    test_fate_columns()
    print('ok  test_fate_columns')
    test_both_runners_read_through_it()
    print('ok  test_both_runners_read_through_it')
