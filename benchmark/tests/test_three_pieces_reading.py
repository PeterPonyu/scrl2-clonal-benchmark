"""The independent reading's tests of three pieces (2026-11-29; benchmark/confirm/transfer_check.py, score.claim3_variance
and decision.claim3_real, score.inclusion and decision.outside_every_verdict), adopted from the reading: its 20
surviving faults of 54 are caught by these, each passing on the code and failing under its fault. Synthetic inputs
only."""
import json
import os
import sys
import tempfile

import numpy as np
import pandas as pd
import pytest
import scipy.sparse as sp

W = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))
sys.path.insert(0, os.path.join(W, 'benchmark', 'confirm'))
sys.path.insert(0, os.path.join(W, 'benchmark'))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import decision as DN  # noqa: E402
DN.INCLUSION_DIR = None   # synthetic results: the scorer's recomputation stands in for the ledgered record (H8)
import score as SC  # noqa: E402
import test_claim3_variance as TV  # noqa: E402
import test_confirm_score as TC  # noqa: E402
import test_decision as TD  # noqa: E402
import transfer_check as TR  # noqa: E402


# ------------------------------------------------------------------------------------------------ piece 1
def lay(folder, full, X, genes, man):
    os.makedirs(folder)
    pd.DataFrame(dict(cell=np.arange(len(full)), full_cell=full, end='')).to_csv(os.path.join(folder, 'obs.csv'),
                                                                                index=False)
    sp.save_npz(os.path.join(folder, 'X_hvg_stored.npz'), sp.csr_matrix(X))
    with open(os.path.join(folder, 'genes_hvg.txt'), 'w') as fh:
        fh.write('\n'.join(genes) + '\n')
    with open(os.path.join(folder, 'manifest.json'), 'w') as fh:
        json.dump(man, fh)


def snapshot_at_L(tmp, X, genes, man):
    """A snapshot that holds file rows 100..139 in a shuffled order (a snapshot at L keeps a subset of the file)."""
    full = np.random.default_rng(1).permutation(np.arange(100, 100 + len(X)))
    lay(os.path.join(tmp, 'snap'), full, X, genes, man)
    return os.path.join(tmp, 'snap'), full


def test_P1_03_snapshot_rows_by_its_full_cell():
    rng = np.random.default_rng(0)
    X = rng.poisson(2.0, (40, 6)).astype(float)
    G = [f'g{i}' for i in range(6)]
    man = dict(source='f.h5ad', dataset='d')
    with tempfile.TemporaryDirectory() as tmp:
        snap, full = snapshot_at_L(tmp, X, G, man)
        rows = full[:10]                                          # the scored cells, in the file's numbering
        keep = np.r_[np.arange(10), np.arange(10, 40)[::2]]
        lay(os.path.join(tmp, 'pert', 'deplete_E_0.5_0@pca'), full[keep], X[keep], G, man)
        r = TR.check(snap, os.path.join(tmp, 'pert'), rows)
        assert r['all_hold'] and r['inputs'][0]['max_abs_difference'] == 0.0


def test_P1_05_source_not_the_dataset_name():
    X = np.ones((12, 3))
    G = ['a', 'b', 'c']
    with tempfile.TemporaryDirectory() as tmp:
        lay(os.path.join(tmp, 'snap'), np.arange(12), X, G, dict(dataset='invivo', source='one.mtx'))
        lay(os.path.join(tmp, 'pert', 'deplete_E_0.5_0@pca'), np.arange(12), X, G, dict(dataset='invivo',
                                                                                        source='another.mtx'))
        r = TR.check(os.path.join(tmp, 'snap'), os.path.join(tmp, 'pert'), np.arange(4))
        assert not r['all_hold'] and r['inputs'][0]['why_not'] == 'another source'


def test_P1_06_no_depleted_input_does_not_hold():
    X = np.ones((12, 3))
    with tempfile.TemporaryDirectory() as tmp:
        lay(os.path.join(tmp, 'snap'), np.arange(12), X, ['a', 'b', 'c'], dict(source='s'))
        lay(os.path.join(tmp, 'pert', 'keep_0.9_0@pca'), np.arange(12), X, ['a', 'b', 'c'], dict(source='s'))
        r = TR.check(os.path.join(tmp, 'snap'), os.path.join(tmp, 'pert'), np.arange(4))
        assert r['inputs'] == [] and r['all_hold'] is False


def test_P1_07_a_zero_count_made_nonzero():
    X = np.zeros((12, 3))
    X[:, 0] = 2.0
    with tempfile.TemporaryDirectory() as tmp:
        lay(os.path.join(tmp, 'snap'), np.arange(12), X, ['a', 'b', 'c'], dict(source='s'))
        Y = X.copy()
        Y[1, 2] = 1.0                                             # a zero of the snapshot, nonzero in the input
        lay(os.path.join(tmp, 'pert', 'deplete_E_0.5_0@pca'), np.arange(12), Y, ['a', 'b', 'c'], dict(source='s'))
        r = TR.check(os.path.join(tmp, 'snap'), os.path.join(tmp, 'pert'), np.arange(4))
        assert r['inputs'][0]['why_not'] == "the scored cells' counts differ"


def test_P1_09_an_input_not_built_is_not_read():
    X = np.ones((12, 3))
    with tempfile.TemporaryDirectory() as tmp:
        lay(os.path.join(tmp, 'snap'), np.arange(12), X, ['a', 'b', 'c'], dict(source='s'))
        lay(os.path.join(tmp, 'pert', 'deplete_E_0.5_0@pca'), np.arange(12), X, ['a', 'b', 'c'], dict(source='s'))
        os.makedirs(os.path.join(tmp, 'pert', 'deplete_E_0.5_1@pca'))      # not built (no obs.csv)
        r = TR.check(os.path.join(tmp, 'snap'), os.path.join(tmp, 'pert'), np.arange(4))
        assert [x['input'] for x in r['inputs']] == ['deplete_E_0.5_0@pca'] and r['all_hold']


def test_P1_12_one_count_off_among_large_counts():
    X = np.full((12, 3), 5000.0)
    with tempfile.TemporaryDirectory() as tmp:
        lay(os.path.join(tmp, 'snap'), np.arange(12), X, ['a', 'b', 'c'], dict(source='s'))
        Y = X.copy()
        Y[2, 1] += 1.0
        lay(os.path.join(tmp, 'pert', 'deplete_E_0.5_0@pca'), np.arange(12), Y, ['a', 'b', 'c'], dict(source='s'))
        r = TR.check(os.path.join(tmp, 'snap'), os.path.join(tmp, 'pert'), np.arange(4))
        assert r['inputs'][0]['why_not'] == "the scored cells' counts differ"


# ------------------------------------------------------------------------------------------------ piece 2
def drop_run(tmp, tag, tool):
    """The tool's run on that input recorded as failed (a draw without a run: left out of its condition)."""
    TC.write_run(os.path.join(tmp, 'runs', tag), tool, 'failed (exit 1)')


def by_formula(D, res, tool, reps):
    uc = np.unique(D.clone)
    idx = np.random.default_rng(0).integers(0, len(uc), (reps, len(uc)))
    at = np.searchsorted(uc, D.clone)
    return [TV.brute_RB(D, res, tool, np.bincount(idx[b], minlength=len(uc))[at]) for b in range(reps)]


def test_P2_02_P2_08_a_draw_left_out():
    """One draw of one condition without a run: that condition is the mean over its two draws, R_B the mean over the
    conditions, n = 2 defined per-draw means."""
    with tempfile.TemporaryDirectory() as tmp:
        D, _ = TV.tree(tmp)
        drop_run(tmp, 'deplete_E2_0.5_1@pca', 'palantir')
        res = SC.claim3(D, [('deplete', e) for e in TV.ENDS])
        r = res['palantir']
        assert r['per_condition']['deplete:E2'][1] is None and r['per_draw_mean'][1] is None
        want = np.mean([np.mean([x for x in p if x is not None]) for p in r['per_condition'].values()])
        assert np.isclose(r['R_B'], want)
        v = SC.claim3_variance(D, res, reps=20)
        Rb = by_formula(D, res, 'palantir', 20)
        assert np.isclose(v['palantir']['variance'], np.var(Rb, ddof=1) + r['s_d'] ** 2 / 2, rtol=1e-9)


def test_P2_07_kept_fraction_not_one_half():
    with tempfile.TemporaryDirectory() as tmp:
        D, _ = TV.tree(tmp, n_end=61)                          # 30 of 61 removed: f = 31/61
        res = SC.claim3(D, [('deplete', e) for e in TV.ENDS])
        assert not np.isclose(D.kept_fraction('deplete_E1_0.5_0@pca', 'E1')[0], 0.5)
        v = SC.claim3_variance(D, res, reps=20)
        assert np.isclose(v['palantir']['SE_c'] ** 2, np.var(by_formula(D, res, 'palantir', 20), ddof=1), rtol=1e-9)


def test_P2_09_no_s_d_no_variance():
    """Draw 1 left out in E1 and draw 2 in E2: one defined per-draw mean, s_d undefined, so no variance (SE_c given)."""
    with tempfile.TemporaryDirectory() as tmp:
        D, _ = TV.tree(tmp)
        drop_run(tmp, 'deplete_E1_0.5_1@pca', 'palantir')
        drop_run(tmp, 'deplete_E2_0.5_2@pca', 'palantir')
        res = SC.claim3(D, [('deplete', e) for e in TV.ENDS])
        assert res['palantir']['R_B'] is not None and res['palantir']['s_d'] is None
        v = SC.claim3_variance(D, res, reps=20)
        assert v['palantir']['SE_c'] is not None and v['palantir']['variance'] is None


def c3_scores(n_with=None, draws=None):
    rng = np.random.default_rng(2)
    scores = {}
    for i, ds in enumerate(DN.TIER1 + DN.TIER2):
        c3, var = {}, {}
        for k, e in enumerate(SC.CLAIM23):
            if k < (n_with or {}).get(ds, 7):
                per = {'deplete:E1': list(0.5 + 0.1 * rng.normal(size=3))}
                if (draws or {}).get(ds):
                    per['branch:E1'] = draws[ds]
                c3[e] = dict(R_B=float(np.mean([np.mean([x for x in p if x is not None]) for p in per.values()])),
                             per_condition=per,       # R14: as score.claim3 writes it, over R_B's conditions and draws
                             mean_abs_index=float(np.mean([np.mean([abs(x) for x in p if x is not None])
                                                           for p in per.values()])))
                var[e] = dict(variance=0.01 * (1 + i))
            else:
                c3[e] = dict(R_B=None, per_condition={})
        scores[ds] = dict(claim3=c3, claim3_variance=var)
    return scores


def test_P2_15_five_of_seven_is_eligible():
    r = DN.claim3_real(c3_scores(n_with={'C4': 5}), DN.TIER1 + DN.TIER2)
    assert 'C4' in r['datasets']


def test_P2_16_mean_abs_index_over_datasets():
    sc = c3_scores(draws={'C1': [2.0, -2.0, 2.0], 'C2': [None, None, -4.0]})
    r = DN.claim3_real(sc, DN.TIER1 + DN.TIER2)
    e = r['entrants']['palantir']
    # R14 (the coordinating session, 2026-11-29): each dataset's mean |index| over R_B's own conditions and draws
    per = [np.mean([np.mean([abs(x) for x in p if x is not None])
                    for p in sc[d]['claim3']['palantir']['per_condition'].values()]) for d in r['datasets']]
    assert np.isclose(e['mean_abs_index'], np.mean(per))


def test_P2_17_the_decisions_claim3_reads_tier_2():
    sc, sims = TD.scores(), TD.simulations()
    for d in sc:
        sc[d]['claim3'] = {e: dict(R_B=0.5, per_condition={'deplete:E1': [0.5]}) for e in SC.CLAIM23}
    res = DN.decision(sc, sims)
    assert set(DN.TIER2) <= set(res['claim3_real']['datasets'])


# ------------------------------------------------------------------------------------------------ piece 3
def test_P3_01_P3_02_P3_10_interval_not_point():
    """A reference moved by 0.2 towards the truth on 60% of the clones and away from it on the others: skill 0.085,
    95% interval -0.034 to 0.208 (straddling 0), so the condition is not met; the cells are the scored rows."""
    t = TC.toy_truth()
    y = t['counts'] / t['n'][:, None]
    with tempfile.TemporaryDirectory() as tmp:
        TC.toy_inputs(tmp, len(t['rows']), {'E1': 50, 'E2': 30, 'E3': 20})
        snap = SC.Snapshot(tmp)
        floor = snap.floor(t['ends'])
        cl = t['clone_of_row']
        uc = np.unique(cl)
        good = np.isin(cl, np.random.default_rng(0).choice(uc, 90, replace=False))
        m = floor + np.where(good[:, None], 0.2, -0.2) * (y - floor)
        r = SC.inclusion(SC.Accuracy(t, snap, m))
        assert r['skill'] > 0 and r['ci95'][0] < 0 < r['ci95'][1]
        assert not r['condition_met']
        assert r['cells'] == len(t['rows']) and r['clones'] == len(uc)


def fake_truth_env(monkeypatch, tmp):
    """score.truth_report on a synthetic dataset: truth at 2 holds every clone, at 5 a subset."""
    t2 = TC.toy_truth()
    keep5 = t2['n'] >= 5
    t5 = {k: (v[keep5] if isinstance(v, np.ndarray) and len(v) == len(keep5) else v) for k, v in t2.items()}
    t5['strata_counts'] = {s: c[keep5] for s, c in t2['strata_counts'].items()}
    t5['rows'] = t2['rows'][keep5]
    for t in (t2, t5):
        t.update(name='toy', scored_cells=int(len(t['rows'])), scored_clones=int(len(np.unique(t['clone_of_row']))),
                 not_fates={}, checks={}, strata_counts=t['strata_counts'])
    TC.toy_inputs(os.path.join(tmp, 'X_12000'), len(t2['rows']), {'E1': 50, 'E2': 30, 'E3': 20})
    with open(os.path.join(tmp, 'X_12000', 'manifest.json'), 'w') as fh:
        json.dump(dict(tier='1 beside'), fh)
    monkeypatch.setitem(SC.PATHS, 'inputs', tmp)
    monkeypatch.setattr(SC, 'truth', lambda ds, ml=2, inputs=None, medium=None, strata=None: t2 if ml == 2 else t5)
    return t2, t5


def test_P3_07_P3_08_truth_report_at_the_primary_minimum(monkeypatch):
    with tempfile.TemporaryDirectory() as tmp:
        t2, t5 = fake_truth_env(monkeypatch, tmp)
        assert len(t5['rows']) < len(t2['rows'])
        out = SC.truth_report('X')
        assert out['inclusion']['cells'] == len(t2['rows'])
        assert 'inclusion' not in SC.truth_report('X', medium='a medium')


def test_P2_23_P2_24_confirmations_claim3_calls():
    """confirmation() reads the confirmation data, so its wiring is read from its source, as test_wired_before_any_run
    does for the inclusion record: the Dataset of claims 1 and 3 on the primary minimum's truth, claim3_variance at the
    protocol's 2,000 draws (its default)."""
    import inspect
    src = inspect.getsource(SC.confirmation)
    assert "rows, clone = tp['rows'], tp['clone_of_row']" in src
    assert "out['claim3_variance'] = claim3_variance(D, out['claim3'])" in src
    assert inspect.signature(SC.claim3_variance).parameters['reps'].default == SC.REPS == 2000
