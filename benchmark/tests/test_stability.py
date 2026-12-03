"""Section 6.1's stability values per source of instability (benchmark/confirm/score.py: stability, stability_kind,
STABILITY_DRAWS), on synthetic records: no dataset and no run is read.
- each source's draws at section 8.1's numbers, the same as benchmark/confirm/perturb.py's specs in tiers 1 and 2;
- per entrant, the mean scale-free change over the draws left (a run not finished, coverage below one half, an
  undefined change, a draw without a record), no value with fewer than half left (exactly half keeps one);
- per source, the median over the entrants with a value; depletions and runs on all cells are no source here."""
import os
import sys
from collections import Counter

import numpy as np
import pytest

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'benchmark', 'confirm'))
import score as SC  # noqa: E402


def test_the_draws_are_perturbs():
    import perturb as PB
    for tier in ('1', '2'):
        man = dict(tier=tier, ends=['A', 'B', 'C', 'D'], end_cells=dict(A=50, B=40, C=30, D=20))
        got = Counter(k for k in (SC.stability_kind(dict(perturbation=PB.tag(sp))) for sp in PB.specs(man)) if k)
        want = {k: v for k, v in SC.STABILITY_DRAWS[tier].items() if k != 'method seeds'}
        assert dict(got) == want, tier


def rec(tag, tool, v, cov=0.9, note=None):
    r = dict(perturbation=tag, tool=tool, scale_free_change=v, covered_in_both=cov)
    if note:
        r['note'] = note
    return r


def test_values_and_medians():
    pert = [rec(f'keep_0.9_{s}@pca', 'palantir', 0.1 * (s + 1)) for s in range(10)]
    pert += [rec(f'keep_0.9_{s}@pca', 'stemnet', 0.5) for s in range(5)]            # 5 of 10 records: exactly half
    pert += [rec(f'keep_0.9_{s}@pca', 'pba', 0.2) for s in range(4)]                # 4 of 10: no value
    pert += [rec(f'keep_0.9_{s}@pca', 'cellrank', 0.3, cov=0.4 if s < 6 else 0.9) for s in range(10)]   # 6 uncovered
    pert += [rec(f'full@umap2_{k}', 'scrl', 0.05 * k) for k in range(1, 5)]
    pert += [rec('full@umap2', 'scrl', 0.0), rec('deplete_A_0.5_0@pca', 'scrl', 0.3)]        # no source here
    pert += [rec(f'method seed {k}', 'palantir', 0.01 * k) for k in range(1, 5)]
    pert += [rec(f'root_{k}@pca', 'palantir', None if k == 1 else 0.2, note='no finished run' if k == 2 else None)
             for k in range(1, 5)]
    out = SC.stability(pert, '1')
    k9 = out['keep 0.9 @pca']
    assert np.isclose(k9['entrants']['palantir']['value'], np.mean([0.1 * (s + 1) for s in range(10)]))
    assert k9['entrants']['stemnet']['value'] == 0.5 and k9['entrants']['stemnet']['draws'] == 10
    assert k9['entrants']['pba']['value'] is None and 'not made' in k9['entrants']['pba']['left_out'][9]
    assert k9['entrants']['cellrank']['value'] is None and 'fewer than half' in k9['entrants']['cellrank']['left_out'][0]
    assert k9['entrants_in_the_median'] == ['palantir', 'stemnet']
    assert np.isclose(k9['median'], np.median([np.mean([0.1 * (s + 1) for s in range(10)]), 0.5]))
    assert np.isclose(out['UMAP seeds @umap2']['median'], np.mean([0.05 * k for k in range(1, 5)]))
    assert set(out) == {'keep 0.9 @pca', 'UMAP seeds @umap2', 'method seeds', 'root'}
    r = out['root']['entrants']['palantir']
    assert r['value'] == 0.2 and set(r['left_out']) == {0, 1}           # undefined, and not finished
    assert np.isclose(out['method seeds']['entrants']['palantir']['value'], 0.025)
    with pytest.raises(SC.ScorerError):
        SC.stability(pert + [rec('keep_0.9_10@pca', 'palantir', 0.1)], '1')
    t2 = SC.stability([rec(f'keep_0.9_{s}@umap2', 'stemnet', 0.3) for s in range(10)], '2')
    assert t2['keep 0.9 @umap2']['draws'] == 10 and np.isclose(t2['keep 0.9 @umap2']['median'], 0.3)


def test_wired():
    import inspect
    src = inspect.getsource(SC.confirmation)
    assert src.index("out['perturbed'] = pert") < src.index("out['stability'] = stability(pert, man['tier'], named=True)")


def test_the_median_over_the_entrants_not_flat():
    """R15 (the coordinating session, 2026-11-29): beside each median of the scale-free change, the same median over the
    entrants whose spread on all cells is at least 0.01, the flat ones named with their spreads."""
    def r(tag, tool, v, spread):
        return dict(rec(tag, tool, v), spread_all=spread)
    pert = [r(f'keep_0.9_{s}@pca', 'palantir', 0.9, 0.004) for s in range(10)]           # flat: spread below 0.01
    pert += [r(f'keep_0.9_{s}@pca', 'pba', 0.2, 0.2) for s in range(10)]
    pert += [r(f'keep_0.9_{s}@pca', 'statot', 0.4, 0.01) for s in range(10)]           # exactly 0.01: not flat
    pert += [rec(f'keep_0.9_{s}@pca', 'stemnet', 0.6) for s in range(10)]              # no spread recorded
    k9 = SC.stability(pert, '1')['keep 0.9 @pca']
    assert np.isclose(k9['median'], np.median([0.9, 0.2, 0.4, 0.6]))                  # every entrant with a value
    b = k9['beside_spread_at_least_0_01']
    assert b['entrants'] == ['pba', 'statot'] and np.isclose(b['median'], 0.3)
    assert b['flat'] == {'palantir': 0.004} and b['spread_not_recorded'] == ['stemnet']
    assert k9['entrants']['palantir']['spread_all'] == 0.004
