"""The analyses beside the frozen verdicts (benchmark/beside/): the pieces they add to the scorer's own functions.

- The constant's folds are the reference's own (truth.clone_reference's training rows, read through a recorder).
- The constant is the mean of the other folds' clones, each clone once.
- The paired difference is the difference of the two skills, over the same draws.
- The levels count each clone once.
- The flag of rows that are not probabilities finds planted rows and passes float32's rounding.
"""
import os
import sys
import types

import numpy as np
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'beside'))
import common as C  # noqa: E402
import constant as K  # noqa: E402
import references as R  # noqa: E402


def toy_truth(seed=0, clones=23, ends=3):
    rng = np.random.default_rng(seed)
    sizes = rng.integers(1, 5, clones)
    clone = np.repeat(np.arange(clones), sizes)
    counts = np.repeat(rng.integers(0, 9, (clones, ends)) + 1, sizes, axis=0).astype(float)
    keys = np.array([f'A|{c}' for c in clone], dtype=object)
    return dict(rows=np.arange(len(clone)), counts=counts, clone_of_row=clone, clone_key_of_row=keys,
                n=counts.sum(1))


def test_folds_are_the_references(monkeypatch):
    """truth.clone_reference's training rows in each fold are the rows whose fold (common.folds_of) is not that fold."""
    t = toy_truth()
    n = len(t['rows'])
    X = np.arange(n, dtype=float)[:, None]            # each row's coordinate is its index: the fit reveals the rows
    seen = []

    class Recorder:
        def __init__(self, n_neighbors):
            self.k = n_neighbors

        def fit(self, Xtr):
            seen.append(set(Xtr[:, 0].astype(int)))
            self.Xtr = Xtr
            return self

        def kneighbors(self, Xte, return_distance=False):
            return np.zeros((len(Xte), self.k), int)

    import sklearn.neighbors
    monkeypatch.setattr(sklearn.neighbors, 'NearestNeighbors', Recorder)
    y = t['counts'] / t['counts'].sum(1, keepdims=True)
    C.T.clone_reference(X, y, t['clone_of_row'])
    f = C.folds_of(t['clone_of_row'])
    assert seen == [set(np.flatnonzero(f != q)) for q in range(5)]


def test_constant_is_the_other_folds_clone_mean():
    t = toy_truth(1)
    P, inside, const = K.constant_shares(t, t)
    f = C.folds_of(t['clone_of_row'])
    y = t['counts'] / t['counts'].sum(1, keepdims=True)
    for q in range(5):
        train = np.unique(t['clone_of_row'][f != q])
        want = np.mean([y[t['clone_of_row'] == c][0] for c in train], axis=0)      # each clone once
        assert np.allclose(const[q], want)
        assert np.allclose(P[f == q], want)
    assert np.allclose(inside[0], np.mean([y[t['clone_of_row'] == c][0] for c in np.unique(t['clone_of_row'])], 0))
    assert np.allclose(P.sum(1), 1)


def test_constant_refuses_a_clone_outside_the_primary_minimum():
    t = toy_truth(2)
    t5 = dict(t, clone_key_of_row=np.array(['B|x'] * len(t['rows']), dtype=object))
    with pytest.raises(ValueError):
        K.constant_shares(t, t5)


def fake_acc(t, ends=3, seed=0):
    y = t['counts'] / t['counts'].sum(1, keepdims=True)
    floor = np.full(ends, 1.0 / ends)
    plug = np.full(len(y), 0.01)
    sf = ((floor[None, :] - y) ** 2).sum(1) - plug
    ucl = np.unique(t['clone_of_row'])
    boot = np.random.default_rng(seed).integers(0, len(ucl), (200, len(ucl)))
    return types.SimpleNamespace(y=y, plug=plug, sf=sf, clone=np.asarray(t['clone_of_row']), floor_row=floor,
                                 boot=boot, ends=[f'e{k}' for k in range(ends)])


def skill_of(acc, P):
    Pf, _ = C.T.fill_missing(P, acc.floor_row)
    sm = ((Pf - acc.y) ** 2).sum(1) - acc.plug
    _, mm = C.S.by_clone(sm, acc.clone)
    _, mf = C.S.by_clone(acc.sf, acc.clone)
    return 1 - mm.mean() / mf.mean()


def test_paired_difference_is_the_difference_of_the_skills(monkeypatch):
    monkeypatch.setattr(C.SC, 'REPS', 200)
    t = toy_truth(3)
    acc = fake_acc(t)
    rng = np.random.default_rng(5)
    A = rng.dirichlet(np.ones(3), len(acc.y))
    B = np.tile(acc.y.mean(0), (len(acc.y), 1))
    A[3] = np.nan                                      # a cell without an estimate: the floor's shares
    d = C.paired_difference(acc, A, B)
    assert np.isclose(d['difference'], skill_of(acc, A) - skill_of(acc, B))
    assert d['ci95'][0] <= d['difference'] <= d['ci95'][1]
    e = C.paired_difference(acc, B, A)
    assert np.isclose(e['difference'], -d['difference'])
    assert np.allclose(e['ci95'], [-d['ci95'][1], -d['ci95'][0]])


def test_levels_count_each_clone_once():
    t = dict(rows=np.arange(4), counts=np.array([[1., 0.], [1., 0.], [1., 0.], [0., 1.]]),
             clone_of_row=np.array([0, 0, 0, 1]), clone_key_of_row=np.array(['a', 'a', 'a', 'b'], dtype=object))
    acc = fake_acc(t, ends=2)
    P = np.array([[1., 0.], [1., 0.], [1., 0.], [0., 1.]])
    lv = C.levels(acc, P)
    assert np.isclose(lv['e0']['truth'], 0.5) and np.isclose(lv['e0']['share'], 0.5)     # not 0.75: clones once


def test_the_flag_finds_rows_that_are_not_probabilities(tmp_path, monkeypatch):
    n, ends = 6, ['x', 'y']
    folder = tmp_path / 'timed'

    def run(name, X):
        d = folder / name
        d.mkdir(parents=True)
        np.savez(d / 'shares.npz', shares=np.asarray(X, float), fates=np.array(ends))

    good = np.array([[0.2, 0.8]] * n, np.float32)       # float32's rounding stays below the tolerance
    bad = np.array([[0.2, 0.8], [1.5, 1.07], [0., 0.], [0.3, -0.1], [0.5, 0.5], [0.02, 0.0265]])
    run('fine', good)
    run('fallback', bad)
    acc = types.SimpleNamespace(ends=ends, r=np.arange(n), snap=types.SimpleNamespace(n=n))
    monkeypatch.setattr(R.C, 'frozen', lambda ds: {})
    ctx = dict(acc=acc, inputs=None, t=None, timed=str(folder), grid=str(tmp_path / 'none'))
    out = R.probability_flags('C9', ctx)
    assert [f['run'] for f in out] == ['fallback']
    f = out[0]
    assert f['rows_with_estimate'] == 5                 # the zero row is a cell without an estimate (deviation 7)
    assert f['rows_sum_off_1'] == 3 and f['rows_with_value_below_0'] == 1 and f['rows_with_value_above_1'] == 1
    assert np.isclose(f['sum_range_of_off_rows'][0], 0.0465) and np.isclose(f['sum_range_of_off_rows'][1], 2.57)


def test_common_fates_divide_by_the_sum_over_L_fates():
    import sizes as Z
    P = np.array([[0.2, 0.5, 0.3], [0.0, 1.0, 0.0], [np.nan, np.nan, np.nan], [0.5, 0.0, 0.5]])
    Q, left = Z.common_fates(P, ['a', 'x', 'b'], ['a', 'b'])
    assert np.allclose(Q[0], [0.4, 0.6]) and np.allclose(Q[3], [0.5, 0.5])
    assert np.all(np.isnan(Q[1])) and np.all(np.isnan(Q[2]))      # nothing on L's fates: no estimate
    assert np.isclose(left, (0.5 + 1.0 + 0.0) / 3)


def test_used_runs_hold_the_tuned_setting_and_the_grids_rows():
    """The review's finding 1: the grid's rows (its range) and the tuned setting are runs the frozen scores read."""
    fz = {'min2': {'entrants': {'palantir': {'run': 'palantir_fallback'}},
                   'native': {'palantir': {'run': 'palantir_native_fallback'}}},
          'grid': {'tuned': {'palantir': {'setting': 'PAL-4'}},
                   'rows': {'palantir': [{'setting': 'PAL-1', 'run': 'palantir_fallback', 'scores': {'skill': 0.1}},
                                         {'setting': 'PAL-4', 'run': 'palantir_fallback_PAL-4', 'scores': {'skill': -.5}},
                                         {'setting': 'PAL-5', 'run': 'palantir_PAL-5', 'scores': None}]}}}
    u = R.used_runs(fz)
    assert u[('defaults', 'palantir_fallback')] == ['matched palantir', 'grid palantir PAL-1']
    assert u[('grid', 'palantir_fallback_PAL-4')] == ['grid palantir PAL-4 (tuned)']
    assert ('grid', 'palantir_PAL-5') not in u                # a row without scores feeds no range
    assert R.frozen_grid_skill(fz, 'palantir_fallback_PAL-4') == -.5


def test_the_coverage_flag_holds_runs_without_any_estimate(monkeypatch):
    """The review's finding 5: a run with no estimate for any scored cell is covered 0% (rule 2: no score)."""
    fz = {'min2': {'entrants': {'fatecompass': {'run': None, 'verdict': 'fatecompass: finished; no estimate for any '
                                                                        'scored cell'},
                                'stemnet': {'run': 'stemnet', 'row': {'coverage': 0.3, 'skill': -0.1}}},
                   'native': {}}}
    monkeypatch.setattr(R.C, 'frozen', lambda ds: fz)
    out = {f['entrant']: f for f in R.coverage_flags('C9')}
    assert out['fatecompass']['coverage'] == 0.0 and out['fatecompass']['skill'] is None
    assert out['stemnet']['coverage'] == 0.3


def test_c2_brief_says_why_a_value_is_empty():
    """The review's finding 4: fewer than 10 cells, and c_ref undefined where Cov(reference, y) is not above 0."""
    assert 'fewer than 10' in R.c2_brief(None, 0.2)['why'] and R.c2_brief(None, 0.2)['below_half']
    b = R.c2_brief(dict(cells=64, clones=40, c_ref=float('nan'), c_ref_ci95=[np.nan, np.nan], cov_my=-0.002,
                        cov_my_ci95=[-0.01, 0.004], reading='not readable'), 1.0)
    assert 'Cov(reference, y)' in b['why'] and '64 cells' in b['why'] and b['cov_my'] == -0.002
    ok = R.c2_brief(dict(cells=64, clones=40, c_ref=0.5, c_ref_ci95=[0.2, 0.8], cov_my=0.01, cov_my_ci95=[0.005, 0.02],
                         reading='later'), 0.9)
    assert 'why' not in ok and not ok['below_half'] and ok['cov_my_ci95'] == [0.005, 0.02]


def test_both_sides_divide_by_the_same_fates():
    import sizes as Z
    P = np.array([[0.49, 0.49], [0.3, 0.7], [np.nan, np.nan]])
    Q, _ = Z.common_fates(P, ['a', 'b'], ['a', 'b'])
    assert np.allclose(Q[0], [0.5, 0.5]) and np.allclose(Q[1], [0.3, 0.7]) and np.all(np.isnan(Q[2]))


def test_the_in_sample_constant_is_the_minimums_own():
    t = toy_truth(4)
    keep = np.isin(t['clone_of_row'], np.unique(t['clone_of_row'])[::2])
    t5 = {k: (v[keep] if isinstance(v, np.ndarray) and len(v) == len(keep) else v) for k, v in t.items()}
    _, inside, _ = K.constant_shares(t, t5)
    _, Y5 = K.clone_compositions(t5)
    assert np.allclose(inside[0], Y5.mean(0))


def test_relative_paths():
    assert C.relative('x /home/u/.cache/wt/results/benchmark/a b') == 'x results/benchmark/a b'
    assert C.relative('/tmp/s/benchmark/stageb/run.py') == 'benchmark/stageb/run.py'


def test_claim1_more_lists_every_run_it_reads(monkeypatch, tmp_path):
    """The review's finding 2: the Dataset carries the list of the runs claim 1 reads, so a missing input or run is
    NotAResultYet (the scorer's M1 and H1), never a draw without a value."""
    import claim1_more as M
    monkeypatch.setattr(M.SC, 'read_manifest', lambda inputs: {'tier': '1', 'ends': ['a', 'b']})
    monkeypatch.setattr(M.SC, 'truth', lambda *a, **k: {'rows': np.arange(3), 'clone_of_row': np.arange(3)})
    monkeypatch.setattr(M.SC, 'defaults_folder', lambda ds, tier: str(tmp_path / 'timed' / ds))
    ir, rr = tmp_path / 'inputs', tmp_path / 'runs'
    ir.mkdir()
    rr.mkdir()
    D = M.dataset_of('C9', str(ir), str(rr), ['keep_0.9_0@pca2', 'full@pca2'])
    assert D.in_matrix('keep_0.9_0@pca2', 'cellrank') and not D.in_matrix('keep_0.9_1@pca2', 'cellrank')
    with pytest.raises(M.SC.NotAResultYet):
        D.at('keep_0.9_0@pca2', 'cellrank')            # named, its input not built (M1)
    (ir / 'full@pca2').mkdir()
    (ir / 'full@pca2' / 'obs.csv').write_text('cell\n')
    with pytest.raises(M.SC.NotAResultYet):
        D.at('full@pca2', 'palantir')                  # named, its run without a folder (H1)


def snapshot(folder, cells, ends, full_cell):
    import json as _json
    folder.mkdir(parents=True)
    (folder / 'manifest.json').write_text(_json.dumps({'cells': cells, 'ends': ends}))
    (folder / 'obs.csv').write_text('full_cell\n' + '\n'.join(str(x) for x in full_cell) + '\n')
    return str(folder)


def test_the_box_snapshot_must_be_the_laptops(tmp_path):
    import sizes as Z
    lap = snapshot(tmp_path / 'lap', 3, ['a', 'b'], [0, 1, 2])
    Z.box_snapshot_check(lap, snapshot(tmp_path / 'box_same', 3, ['a', 'b'], [0, 1, 2]))
    with pytest.raises(ValueError):
        Z.box_snapshot_check(lap, snapshot(tmp_path / 'box_fates', 3, ['a', 'c'], [0, 1, 2]))
    with pytest.raises(ValueError):
        Z.box_snapshot_check(lap, snapshot(tmp_path / 'box_cells', 3, ['a', 'b'], [0, 2, 1]))


def test_the_larger_run_is_the_laptops_unless_it_is_no_result(monkeypatch, tmp_path):
    """Option B: an entrant's laptop run when it is a result; the box's where the laptop's is none and the box made
    one; the laptop's verdict where neither."""
    import sizes as Z
    box = tmp_path / 'box'
    (box / 'pba').mkdir(parents=True)

    def fake_shares_at(inputs, runs, tl, rows, ends):
        if runs == 'lap' and tl == 'statot':
            return dict(P=np.ones((2, 2)) / 2, run='statot', verdict='finished')
        if runs == 'lap':
            raise Z.SC.NotAResultYet(f'{runs}/{tl}: not yet made (stopped at the scheduling cap of 12G)')
        return dict(P=np.ones((2, 2)) / 2, run=tl, verdict='finished')
    monkeypatch.setattr(Z.SC, 'shares_at', fake_shares_at)
    ch, where = Z.larger_run('big', 'lap', str(box), 'statot', None, None)
    assert where == 'laptop' and ch['run'] == 'statot'
    ch, where = Z.larger_run('big', 'lap', str(box), 'pba', None, None)
    assert where == 'box' and 'stopped at the scheduling cap' in ch['laptop_verdict']
    ch, where = Z.larger_run('big', 'lap', str(box), 'wot', None, None)      # the box made no wot run
    assert where == 'laptop' and ch['P'] is None and 'stopped at the scheduling cap' in ch['verdict']
    ch, where = Z.larger_run('big', 'lap', None, 'pba', None, None)          # no box: the laptop's reason
    assert where == 'laptop' and ch['P'] is None and 'not a result' in ch['verdict']
