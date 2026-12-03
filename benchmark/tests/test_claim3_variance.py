"""R_B's variance beside claim 3's real-data estimates (benchmark/confirm/score.py: claim3_variance; sections 6.3, 7
and 9.3) and the estimates across datasets (benchmark/confirm/decision.py: claim3_real), on a synthetic tree in a
temporary folder and synthetic per-dataset results: no dataset and no run of the benchmark is read.
- every bootstrap draw's R_B against the response index written out here: over the cells covered in both runs whose
  share of the depleted end has a reference and whose reference change exceeds 0.01, each with its point weight (1
  over its clone's cells among them) times its clone's multiplicity in the draw; each condition the mean over its draws
  left at the point estimate, R_B the mean over the conditions;
- SE_c^2 + s_d^2 / n; tier 2 s_d^2 / n; the point check refuses an R_B not the shares';
- across datasets: a dataset with fewer than five of seven entrants with an R_B is not eligible, the mean and its t
  interval by hand, the summary beside, the mean |index|."""
import json
import os
import sys
import tempfile

import numpy as np
import pandas as pd
import pytest

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'benchmark', 'confirm'))
sys.path.insert(0, os.path.join(ROOT, 'benchmark'))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import score as SC  # noqa: E402
import test_confirm_score as TC  # noqa: E402

ENDS = ['E1', 'E2', 'E3']


def tree(tmp, n_clones=30, per=3, n_end=60, seed=0, tools=('palantir', 'stemnet')):
    rng = np.random.default_rng(seed)
    n_sc = n_clones * per
    end = np.array([''] * n_sc + [e for e in ENDS for _ in range(n_end)])
    n = len(end)
    snap = os.path.join(tmp, 'snapshot')
    os.makedirs(snap)
    pd.DataFrame(dict(cell=np.arange(n), full_cell=np.arange(n), end=end)).to_csv(os.path.join(snap, 'obs.csv'),
                                                                                  index=False)
    rows = np.arange(n_sc)
    clone = np.repeat(np.arange(n_clones) * 7 + 3, per)   # labels not 0 to n - 1
    A = {t: rng.dirichlet(np.ones(3) * 2, n) for t in tools}
    for t in tools:
        TC.write_run(os.path.join(tmp, 'defaults'), t, 'finished', A[t], ENDS)
    for e in ENDS:
        cells = np.flatnonzero(end == e)
        for s in range(3):
            keep = np.ones(n, bool)
            keep[rng.choice(cells, len(cells) // 2, replace=False)] = False
            tag = f'deplete_{e}_0.5_{s}@pca'
            d = os.path.join(tmp, 'perturbed', tag)
            os.makedirs(d)
            idx = np.flatnonzero(keep)
            pd.DataFrame(dict(cell=np.arange(len(idx)), full_cell=idx, end=end[idx])).to_csv(
                os.path.join(d, 'obs.csv'), index=False)
            with open(os.path.join(d, 'manifest.json'), 'w') as fh:
                json.dump(dict(end_cells={x: int((end[idx] == x).sum()) for x in ENDS}), fh)
            j = ENDS.index(e)
            for t in tools:
                B = A[t].copy()
                B[:, j] *= 0.6 + 0.3 * rng.random(n)        # a partial response, varying by cell
                B = B / B.sum(1, keepdims=True)
                TC.write_run(os.path.join(tmp, 'runs', tag), t, 'finished', B[idx], ENDS)
    D = SC.Dataset(snap, os.path.join(tmp, 'defaults'), os.path.join(tmp, 'perturbed'), os.path.join(tmp, 'runs'),
                   rows, clone, ENDS)
    return D, A


def brute_RB(D, res, tool, mult):
    """R_B at one bootstrap draw (mult: each row's clone's multiplicity), by the formula."""
    vals = []
    for key, per in res[tool]['per_condition'].items():
        form, end = key.split(':', 1)
        j = D.ends.index(end)
        xs = []
        for k, v in enumerate(per):
            if v is None:
                continue
            tag = f'{form}_{end}_0.5_{k}@pca'
            A, B = D.at(None, tool), D.at(tag, tool)
            f = D.kept_fraction(tag, end)[0]
            a, b = A['P'][:, j], B['P'][:, j]
            both = B['kept'] & np.all(np.isfinite(A['P']), 1) & np.all(np.isfinite(B['P']), 1)
            ok = both & (a >= -1e-6) & (a <= 1 + 1e-6)
            ref = np.where(ok, f * a / (1 - (1 - f) * a), np.nan)
            d_ref = ref - a
            use = ok & (np.abs(d_ref) > 0.01)
            cl = np.asarray(D.clone)[use]
            w = np.array([1.0 / (cl == c).sum() for c in cl])
            m = mult[use]
            xs.append((m * w * np.sign(d_ref[use]) * (b[use] - a[use])).sum() / (m * w * np.abs(d_ref[use])).sum())
        vals.append(np.mean(xs))
    return float(np.mean(vals))


def test_bootstrap_draws_against_the_formula():
    with tempfile.TemporaryDirectory() as tmp:
        D, _ = tree(tmp)
        res = SC.claim3(D, [('deplete', e) for e in ENDS])
        reps = 30
        v = SC.claim3_variance(D, res, reps=reps)
        uc = np.unique(D.clone)
        idx = np.random.default_rng(0).integers(0, len(uc), (reps, len(uc)))
        at = np.searchsorted(uc, D.clone)
        for tool in ('palantir', 'stemnet'):
            assert res[tool]['R_B'] is not None
            assert np.isclose(brute_RB(D, res, tool, np.ones(len(D.rows))), res[tool]['R_B'], rtol=1e-12)
            Rb = [brute_RB(D, res, tool, np.bincount(idx[b], minlength=len(uc))[at]) for b in range(reps)]
            assert np.isclose(v[tool]['SE_c'] ** 2, np.var(Rb, ddof=1), rtol=1e-9), tool
            n = len([x for x in res[tool]['per_draw_mean'] if x is not None])
            assert np.isclose(v[tool]['variance'], np.var(Rb, ddof=1) + res[tool]['s_d'] ** 2 / n, rtol=1e-9)
            assert np.allclose(v[tool]['ci95_clones_draws_held_fixed'], SC.S.percentile_interval(np.asarray(Rb), 0.95),
                               rtol=1e-9)                                              # R9
        assert v['cellrank']['why'] == 'no R_B'


def test_tier_2_and_the_point_check():
    with tempfile.TemporaryDirectory() as tmp:
        D, _ = tree(tmp)
        res = SC.claim3(D, [('deplete', e) for e in ENDS])
        bad = {t: dict(r) for t, r in res.items()}
        bad['palantir'] = dict(bad['palantir'], R_B=bad['palantir']['R_B'] * (1 + 1e-6))
        with pytest.raises(SC.ScorerError):
            SC.claim3_variance(D, bad, reps=5)
        D.clone = None
        v = SC.claim3_variance(D, res, reps=5)
        n = len([x for x in res['palantir']['per_draw_mean'] if x is not None])
        assert v['palantir']['SE_c'] is None and np.isclose(v['palantir']['variance'], res['palantir']['s_d'] ** 2 / n)


def test_across_datasets():
    import decision as DN
    rng = np.random.default_rng(1)
    scores = {}
    for i, ds in enumerate(DN.TIER1 + DN.TIER2):
        n_with = 4 if ds == 'C4' else 7                  # C4: four entrants with an R_B, not eligible
        c3, var = {}, {}
        for k, e in enumerate(SC.CLAIM23):
            if k < n_with:
                per = {'deplete:E1': list(0.5 + 0.1 * rng.normal(size=3)), 'branch:E1': [0.4, None, -0.2]}
                c3[e] = dict(R_B=float(np.mean([np.mean([x for x in p if x is not None]) for p in per.values()])),
                             per_condition=per,     # R14: the mean |index| over R_B's conditions and draws, as written
                             mean_abs_index=float(np.mean([np.mean([abs(x) for x in p if x is not None])
                                                           for p in per.values()])))
                var[e] = dict(variance=0.01 * (1 + i))
            else:
                c3[e] = dict(R_B=None, per_condition={})
        scores[ds] = dict(claim3=c3, claim3_variance=var)
    scores['C1']['mixing'] = dict(entrants={})
    r = DN.claim3_real(scores, DN.TIER1 + DN.TIER2)
    assert 'C4' not in r['datasets'] and 'fewer than five' in r['not_eligible']['C4']
    e = r['entrants']['palantir']
    vals = [scores[d]['claim3']['palantir']['R_B'] for d in r['datasets']]
    assert np.isclose(e['mean'], np.mean(vals)) and np.isclose(e['t_test']['mu'], np.mean(vals))
    want = DN.BS.random_effects(vals, [scores[d]['claim3_variance']['palantir']['variance'] for d in r['datasets']])
    assert np.isclose(e['beside']['random_effects']['mu'], want['mu'])
    ab = [np.mean([np.mean([abs(x) for x in p if x is not None])          # R14: per condition, then over them
                   for p in scores[d]['claim3']['palantir']['per_condition'].values()]) for d in r['datasets']]
    assert np.isclose(e['mean_abs_index'], np.mean(ab))
    assert list(r['mixing_index']) == ['C1'] and r['R_P'] == 'the cytokine experiment (C2) has no R_P scored'
    scores['C2']['cytokine'] = dict(entrants={'palantir': dict(R_P=0.3, pairs_with_a_slope=3)}, pairs=[['a', 'b']],
                                    media_out={'Epo': 'below 50'})
    r = DN.claim3_real(scores, DN.TIER1 + DN.TIER2)
    assert r['R_P']['entrants']['palantir'] == dict(R_P=0.3, pairs_with_a_slope=3, beside_pairs_with_a_slope=None,
                                                    pairs={})
    assert r['R_P']['entrants']['cellrank'] == dict(R_P=None, pairs_with_a_slope=None, beside_pairs_with_a_slope=None,
                                                    pairs={})
    scores['C2']['cytokine']['entrants']['palantir']['pairs'] = {'a | b': dict(slope=0.3, slope_uncorrected=0.2,
                                                                              cells=90, clones=60, fates=['x', 'y'],
                                                                              beside=dict(pooled_without_renormalising=0.25))}
    r = DN.claim3_real(scores, DN.TIER1 + DN.TIER2)
    assert r['R_P']['entrants']['palantir']['pairs']['a | b'] == dict(slope=0.3, slope_uncorrected=0.2, cells=90,
                                                                       clones=60, fates=['x', 'y'], why=None,
                                                                       pooled_without_renormalising=0.25)
