"""The second independent reading's tests (2026-11-29) of the report's pieces (claim 2's intervals, CREST's line, the
3-D UMAP and claim 3 beside, claim 2's readings, claim 1's embedding seed, the transfer check up to the totals, the
minimum of 5, the stability medians), adopted from the reading: its surviving faults are caught by these, each
passing on the code and failing under its fault. Synthetic inputs only."""
import copy
import inspect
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
import simulations as SIM  # noqa: E402
import test_claim2_dataset as TCD  # noqa: E402
import test_decision as TD  # noqa: E402
import test_simulations as TS  # noqa: E402
import transfer_check as TR  # noqa: E402

DEC = SC.DEC


# --------------------------------------------------------------------------------------- piece 1 (b59039d1)
def test_A02_a_few_undefined_draws_keep_the_interval():
    """Section 5.7's rule: with fewer than 50 of 2,000 draws undefined the interval exists (and is the variance's)."""
    acc = TCD.synthetic(n_clones=60, per=8, early_cells=4)
    records, shares = TCD.dataset(acc, TCD.SPECS)
    P = np.full(acc.y.shape, np.nan)
    few = np.flatnonzero(np.isin(acc.clone, list(range(3, 11))) & acc.early)   # 8 clones: 14 of 2,000 undefined
    P[few] = shares['scrl'][few]
    rec = TCD.record_of(acc, P, 'scrl')
    rec['row'] = dict(rec['row'], coverage_early_third=0.9)
    records['scrl'], shares['scrl'] = rec, P
    out = SC.claim2(acc, TCD.HOLDS, records, shares, reps=2000)
    n = out['variance']['draws_undefined']['D']
    assert 0 < n < 50, n
    lo, hi = out['variance']['ci95_D']
    assert np.isclose(((hi - lo) / 3.92) ** 2, out['variance']['var_D'], rtol=1e-12)


def test_A05_an_interval_not_the_variances_stops_the_scorer(monkeypatch):
    acc = TCD.synthetic(n_clones=60)
    records, shares = TCD.dataset(acc, TCD.SPECS)
    monkeypatch.setattr(SC, 'claim2_interval', lambda boot, ents: [0.0, 1.0])
    with pytest.raises(SC.ScorerError):
        SC.claim2(acc, TCD.HOLDS, records, shares, reps=100)


def test_A12_the_3D_UMAP_over_claim_1s_eligible_datasets():
    sc, sims = TD.scores(), TD.simulations()
    for e in DEC.CLAIM1[:2]:                       # C2: two of the four entrants without runs, not eligible
        sc['C2']['claim1']['inputs']['runs'][e] = dict(pca=False, umap=False, spread_pca=None, spread_umap=None)
    for ds in DN.TIER1 + DN.TIER2:
        sc[ds]['claim1_umap3_beside'] = dict(decision=dict(L=0.5))
    res = DN.decision(sc, sims)
    assert 'C2' not in res['claim1']['eligible'] and 'C2' not in res['beside']['claim1_umap3']['L']


def test_A16_A17_the_levels_beside_are_section_2_8s():
    assert SIM.CLAIM3_BESIDE == {('diffusion', 'calibrated'): range(1001, 1046),
                                 ('diffusion', 'hidden'): range(1001, 1011), ('wf', 'higher'): range(1001, 1011),
                                 ('diffusion', 'higher'): range(1001, 1011), ('lineagesim', 'higher'): range(1001, 1011),
                                 ('lineagesim', 'beta 0'): range(1001, 1011)}


def test_A20_main_writes_the_levels_beside(monkeypatch):
    with tempfile.TemporaryDirectory() as tmp:
        cal = os.path.join(tmp, 'scores', 'calibrated')
        for s in (1001, 1002):
            TS.score_file(cal, f'diff_K2_r{s}_base_v059', s, [TS.ent(e) for e in DEC.CLAIM23])
            TS.score_file(cal, f'wf_M100_K3_r{s}_base_s039', s, [TS.ent(e) for e in DEC.CLAIM23])
        monkeypatch.setattr(SIM, 'OUT', os.path.join(tmp, 'simulations.json'))
        monkeypatch.setattr(SIM, 'PARTIAL', os.path.join(tmp, 'simulations_partial.json'))
        monkeypatch.setattr(SIM, 'STAGED', tmp)
        monkeypatch.setattr(SIM, 'claim1', lambda *a: (dict(simulations={'wf': [], 'lineagesim': []},
                                                            seeds=dict(wf=0, lineagesim=0)), {}))
        SIM.main()
        part = json.load(open(SIM.PARTIAL))
        assert part['claim3_beside']['diffusion at the calibrated level']['without_a_score'] == list(range(1003, 1046))


# --------------------------------------------------------------------------------------- piece 2 (8cdc5512)
def with_rows(sc, names, reading='later'):
    for ds in names:
        sc[ds]['min2'] = dict(entrants={e: dict(run=e, row=dict(c2_early_third=dict(reading=reading, b=1.2,
                                                                                     b_ci95=[1.0, 1.4])))
                                        for e in DEC.CLAIM23})


def test_B02_E08_watermelon_in_the_run_beside():
    sc, sims = TD.scores(), TD.simulations()
    with_rows(sc, DN.TIER1 + ('C7',))
    sc['C7']['beside_min5'] = dict(scored_cells=100, claim1=dict(decision=dict(L=0.2)), claim3={})
    wb = DN.decision(sc, sims, with_beside=True)
    assert 'C7' in wb['beside']['claim2_readings'] and 'C7' in wb['beside']['minimum_5']


def test_B03_E06_a_dataset_outside_every_verdict_is_not_beside():
    sc, sims = TD.scores(), TD.simulations()
    with_rows(sc, DN.TIER1)
    sc['C3']['beside_min5'] = dict(scored_cells=100, claim1=dict(decision=dict(L=0.2)), claim3={})
    sc['C3']['inclusion'] = dict(condition_met=False, skill=-0.01, ci95=[-0.05, 0.03])
    res = DN.decision(sc, sims)
    assert 'C3' in res['datasets']['outside_every_verdict']
    assert 'C3' not in res['beside']['claim2_readings'] and 'C3' not in res['beside']['minimum_5']


def test_B05_a_run_without_a_row():
    sc = {'C1': dict(claim2=dict(c_ref={}), min2=dict(entrants={e: dict(run=e) for e in DEC.CLAIM23}))}
    r = DN.claim2_readings(sc, ('C1',))
    assert r['C1']['palantir']['run'] == 'palantir' and 'block' in r['C1']['palantir']['why']


def test_B06_a_dataset_without_claim_2_has_no_readings():
    sc, sims = TD.scores(), TD.simulations()
    with_rows(sc, DN.TIER1)
    del sc['C3']['claim2']
    assert 'C3' not in DN.decision(sc, sims)['beside']['claim2_readings']


# --------------------------------------------------------------------------------------- piece 4 (5ed1de05)
def lay(folder, full, X, genes, man):
    os.makedirs(folder)
    pd.DataFrame(dict(cell=np.arange(len(full)), full_cell=full, end='')).to_csv(os.path.join(folder, 'obs.csv'),
                                                                                index=False)
    sp.save_npz(os.path.join(folder, 'X_hvg_stored.npz'), sp.csr_matrix(np.asarray(X, np.float32)))
    with open(os.path.join(folder, 'genes_hvg.txt'), 'w') as fh:
        fh.write('\n'.join(genes) + '\n')
    with open(os.path.join(folder, 'manifest.json'), 'w') as fh:
        json.dump(man, fh)


def totals_case(tmp, change):
    rng = np.random.default_rng(3)
    n, g = 40, 8
    base = rng.gamma(2.0, 1.0, (n, g)) * (rng.random((n, g)) < 0.6)
    base[:, 0] += 1e5                                   # a dominant gene: the others far below their totals
    tot = base.sum(1, keepdims=True)
    ts, tp = 2363.854, 2363.862
    G = [f'g{i}' for i in range(g)]
    lay(os.path.join(tmp, 'snap'), np.arange(n), base / tot * ts, G, dict(source='s', storage=dict(target_total=ts)))
    X = base / tot * tp
    change(X)
    lay(os.path.join(tmp, 'pert', 'deplete_E_0.5_0@pca'), np.arange(n), X, G,
        dict(source='s', storage=dict(target_total=ts), expression_target_total=tp))
    return TR.check(os.path.join(tmp, 'snap'), os.path.join(tmp, 'pert'), np.arange(10))['inputs'][0], base


def test_D02_a_zero_made_nonzero_up_to_the_totals():
    with tempfile.TemporaryDirectory() as tmp:
        def change(X):
            j = int(np.flatnonzero(X[2] == 0)[0])
            X[2, j] = 5.0
        r, _ = totals_case(tmp, change)
        assert r['compared'] == "up to each input's total" and not r['response_0_by_construction']


def test_D05_a_small_value_changed_by_one_percent():
    with tempfile.TemporaryDirectory() as tmp:
        def change(X):
            j = int(np.argmin(np.where(X[2] > 0, X[2], np.inf)))
            X[2, :] = X[2, :]
            X[2, j] *= 1.01                             # 1% of a value far below its cell's total
        r, base = totals_case(tmp, change)
        assert not r['response_0_by_construction'] and r['max_relative_difference_up_to_the_totals'] > 1e-3


# --------------------------------------------------------------------------------------- piece 5 (4e37dbca)
def test_E01_the_cells_at_5_are_t5s():
    src = inspect.getsource(SC.confirmation)
    assert "scored_cells=int(len(t5['rows']))" in src


# --------------------------------------------------------------------------------------- piece 6 (d8341693)
def rec(tag, tool, v, cov=0.9):
    return dict(perturbation=tag, tool=tool, scale_free_change=v, covered_in_both=cov)


def test_G02_the_median_over_three_entrants():
    pert = [rec(f'keep_0.9_{s}@pca', e, v) for e, v in (('palantir', 0.1), ('stemnet', 0.2), ('scrl', 0.9))
            for s in range(10)]
    out = SC.stability(pert, '1')['keep 0.9 @pca']
    assert np.isclose(out['median'], 0.2)


def test_G04_watermelon_at_tier_1s_counts():
    pert = [rec('root_1@pca', 'palantir', 0.3)]          # 1 of the 4 roots: fewer than half, no value
    assert SC.stability(pert, '1 beside')['root']['entrants']['palantir']['value'] is None


def test_G11_the_time_tier_in_the_median_of_the_cells_kept():
    pert = [rec(f'keep_0.9_{s}@pca', e, v) for e, v in (('palantir', 0.1), ('moscot', 0.5), ('wot', 0.7))
            for s in range(10)]
    out = SC.stability(pert, '1')['keep 0.9 @pca']
    assert out['entrants_in_the_median'] == ['moscot', 'palantir', 'wot'] and np.isclose(out['median'], 0.5)


# --------------------------------------------------------------------------------------- piece 3 (20a5e5d8)
def test_C01_each_change_against_the_embeddings_run_on_all_cells():
    """The run on all cells on the principal components and on the 2-D UMAP differ here (in test_claim1_variance's
    FakeDataset they are one array, so a change taken against the wrong one passes)."""
    import test_claim1_variance as TCV
    ds = TCV.FakeDataset(seed=4)
    rng = np.random.default_rng(11)
    for e in SC.CLAIM1:
        U = ds.store[('full@umap2', e)]['P']
        Pc = np.clip(U + 0.2 * rng.normal(size=U.shape), 1e-4, None)
        ds.store[(None, e)] = dict(P=Pc / Pc.sum(1, keepdims=True), kept=np.ones(ds.n, bool), run=e, verdict='finished')
        for k in SC.UMAP_SEEDS:
            B = np.clip(U + 0.02 * k * rng.normal(size=U.shape), 1e-4, None)
            ds.store[(f'full@umap2_{k}', e)] = dict(P=B / B.sum(1, keepdims=True), kept=np.ones(ds.n, bool), run=e,
                                                   verdict='finished')
    out = SC.claim1_beside(ds, draws=TCV.DRAWS)
    for e in SC.CLAIM1:
        A = ds.store[('full@umap2', e)]['P']
        sp = SC.S.spread(A)
        want = np.mean([SC.S.tv(A, ds.store[(f'full@umap2_{k}', e)]['P']).mean() / sp for k in SC.UMAP_SEEDS])
        assert np.isclose(out[e]['seed_alone'], want, rtol=1e-12), e
