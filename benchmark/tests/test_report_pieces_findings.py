"""The second independent reading's findings (2026-11-29), each failing at d8341693 and passing once fixed: CREST's
line with an undefined draw of claim 1 (the decision stopped), CREST's R_B with its standard error, section 6.1's
half rule in claim 1's embedding seed beside, and the clones at the minimum of 5 (section 2.3, point 3). Synthetic
inputs only."""
import os
import sys

import numpy as np

W = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))
sys.path.insert(0, os.path.join(W, 'benchmark', 'confirm'))
sys.path.insert(0, os.path.join(W, 'benchmark'))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import decision as DN  # noqa: E402
DN.INCLUSION_DIR = None   # synthetic results: the scorer's recomputation stands in for the ledgered record (H8)
import score as SC  # noqa: E402
import test_claim1_variance as TCV  # noqa: E402
import test_decision as TD  # noqa: E402

DEC = SC.DEC


def test_crest_with_an_undefined_draw_of_claim_1():
    """decision.crest_line compares decide's claim-1 dict for CREST with its own by ==; a draw left undefined (NaN in
    per_draw, two different NaN objects) makes them unequal, and the assertion stops the decision."""
    sc, sims = TD.scores(), TD.simulations()
    sc['C5']['claim1']['inputs']['ratios']['palantir'][3] = float('nan')      # one entrant without a ratio in draw 3
    res = DN.decision(sc, sims)
    assert res['crest']['claim1']['L'] == res['claim1']['datasets']['C5']['L']


def test_crests_R_B_with_its_standard_error():
    """crest_line's docstring (and the commit): L and each entrant's R_B 'with their variances and standard errors'."""
    sc, sims = TD.scores(), TD.simulations()
    sc['C5']['claim3'] = {e: dict(R_B=0.4, per_condition={'deplete:E1': [0.4]}) for e in DEC.CLAIM23}
    sc['C5']['claim3_variance'] = {e: dict(variance=0.04) for e in DEC.CLAIM23}
    r = DN.decision(sc, sims)['crest']['claim3_R_B']['palantir']
    assert np.isclose(r.get('se', np.nan), 0.2)


def test_claim1_beside_half_of_a_kinds_draws():
    """Section 6.1: an entrant with fewer than half of a kind's draws left has no value for that kind (claim1_beside
    takes the mean over whatever seeds have a value: here one of four)."""
    ds = TCV.FakeDataset(seed=4)
    for e in SC.CLAIM1:
        A = ds.store[('full@umap2', e)]['P']
        for k in SC.UMAP_SEEDS:
            ds.store[(f'full@umap2_{k}', e)] = (dict(P=A * 1.0, kept=np.ones(ds.n, bool), run=e, verdict='finished')
                                                if k == 1 else dict(P=None, kept=np.ones(ds.n, bool), run=None,
                                                                    verdict='no run'))
    out = SC.claim1_beside(ds, draws=TCV.DRAWS)
    assert out['palantir']['seeds_with_a_value'] == 1 and out['palantir']['seed_alone'] is None


def test_the_minimum_of_5_with_its_clones():
    """Section 2.3, point 3: the sensitivity analysis at 5 'with each dataset's number of clones at 5 printed beside its
    results' (minimum_5 prints the scored cells)."""
    sc = {'C2': dict(beside_min5=dict(scored_cells=381, scored_clones=120, claim1=dict(decision=dict(L=0.3)),
                                      claim3={}))}
    m = DN.minimum_5(sc, ('C2',))
    assert m['C2'].get('scored_clones') == 120
