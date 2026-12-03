"""The analyses beside the frozen verdicts, round 2 (benchmark/beside/horizons.py, lineageot_fair.py, cytokine.py and
pairs.py): the pieces they add to the scorer's own functions.

- The last-time truth with every later time point is score.truth's own truth, key by key (C1, with its stated
  sampling design, and C8).
- The last-time truth keeps only the last time point's cells: its counts and strata are those cells' alone, counted
  here from meta.py's reading, and the pooled counts less them are the earlier time point's.
- The two truths' skills are paired over the same draws, each with its own floor score.
- The fair reference is trained on the development clones' rows alone: no held-out clone among its training rows.
- The identical-pairs L equals a hand computation on a toy.
- The cytokine copies equal the frozen block and T9d; a changed copy is refused.
- A pair's slope in per-cell terms, and the bootstrap at one weight per clone, give score.media_pair's slope.
"""
import copy as copy_
import json
import os
import sys
import types
from collections import Counter

import numpy as np
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'beside'))
import common as C  # noqa: E402
import cytokine as CY  # noqa: E402
import horizons as H  # noqa: E402
import lineageot_fair as F  # noqa: E402
import pairs as PR  # noqa: E402

SC, S = C.SC, C.S


# ------------------------------------------------------------------------------------------------- item 1: horizons
@pytest.mark.parametrize('ds', ['C1', 'C8'])
def test_truth_at_every_later_time_is_score_truth(ds):
    """truth_at with every later time point (None, or the list) reproduces score.truth exactly; C1 carries the stated
    sampling design's weighted counts."""
    want = SC.truth(ds)
    later = SC.reading(SC.NAME_OF[ds])['later_days']
    for days in (None, later):
        got = H.truth_at(ds, days)
        assert H.same_truth(got, want) == []
        assert set(got) == set(want) | {'days'}
    if ds == 'C1':
        assert 'weighted_counts' in want


def test_truth_at_the_last_time_keeps_only_its_cells():
    """C8's last-time truth (day 17): each row's counts are its clone's end-state cells on day 17 over the fates,
    counted here from meta.py's reading; its strata are day 17's; its rows are the scored cells whose clones keep the
    primary minimum there; and the pooled counts less them are the day-10 cells."""
    ds, last, early = 'C8', 17.0, 10.0
    m = SC.reading(SC.NAME_OF[ds])
    tp, tl = SC.truth(ds), H.truth_at(ds, [last])
    fates = list(tl['ends'])
    key = SC.SNAP.clone_key(m).astype(str)
    end = m['end_of'](m['label']).astype(str)
    day = np.asarray(m['day'], float)
    by_day = {d: Counter(zip(key[(day == d) & (key != '')], end[(day == d) & (key != '')])) for d in (last, early)}

    def hand(d, keys):
        return np.array([[by_day[d].get((k, e), 0) for e in fates] for k in keys], float)
    assert np.array_equal(tl['counts'], hand(last, tl['clone_key_of_row']))
    assert all(s.startswith(f'{last}|') for s in tl['strata_counts'])
    assert np.array_equal(sum(np.asarray(v) for v in tl['strata_counts'].values()), tl['counts'])
    at = {int(r): i for i, r in enumerate(tp['rows'])}
    sel = np.array([at[int(r)] for r in tl['rows']])
    assert np.array_equal(tp['counts'][sel] - tl['counts'], hand(early, tl['clone_key_of_row']))
    keep = hand(last, tp['clone_key_of_row']).sum(1) >= SC.PRIMARY
    assert np.array_equal(tl['rows'], tp['rows'][keep])
    assert 0 < len(tl['rows']) < len(tp['rows'])


def test_truth_at_refuses_a_time_that_is_not_later():
    with pytest.raises(ValueError):
        H.truth_at('C8', [3])


def fake_acc(y, clone, plug, floor, boot):
    sf = ((floor[None, :] - y) ** 2).sum(1) - plug
    return types.SimpleNamespace(y=y, plug=plug, sf=sf, clone=np.asarray(clone), floor_row=floor, boot=boot)


def skill_of(acc, P):
    Pf, _ = C.T.fill_missing(P, acc.floor_row)
    _, mm = S.by_clone(((Pf - acc.y) ** 2).sum(1) - acc.plug, acc.clone)
    _, mf = S.by_clone(acc.sf, acc.clone)
    return 1 - mm.mean() / mf.mean()


def test_the_two_truths_are_paired_over_the_same_draws():
    """Each truth's skill with its own floor score, and the difference over the same draws of clones."""
    rng = np.random.default_rng(3)
    clone = np.repeat(np.arange(20), rng.integers(1, 4, 20))
    ya, yb = rng.dirichlet(np.ones(3), 20)[clone], rng.dirichlet(np.ones(3), 20)[clone]
    floor = np.array([0.5, 0.3, 0.2])
    boot = np.random.default_rng(0).integers(0, 20, (200, 20))
    A = fake_acc(ya, clone, np.full(len(clone), 0.01), floor, boot)
    B = fake_acc(yb, clone, np.full(len(clone), 0.02), floor, boot)
    P = rng.dirichlet(np.ones(3), len(clone))
    P[2] = np.nan                                          # a cell without an estimate: the floor's shares in both
    r = H.two_truths(C.per_row_scores(A, P), C.per_row_scores(B, P))
    assert np.isclose(r['a']['skill'], skill_of(A, P)) and np.isclose(r['b']['skill'], skill_of(B, P))
    assert np.isclose(r['b_minus_a']['difference'], skill_of(B, P) - skill_of(A, P))
    lo, hi = r['b_minus_a']['ci95']
    assert lo <= r['b_minus_a']['difference'] <= hi
    with pytest.raises(C.Mismatch):                         # other draws: not paired
        H.two_truths(C.per_row_scores(A, P), C.per_row_scores(fake_acc(yb, clone, B.plug, floor, boot[::-1]), P))


# ------------------------------------------------------------------------------------- item 2: the fair reference
def test_the_fair_reference_is_trained_on_the_development_cells_only(monkeypatch):
    """The regression's training rows are exactly the development clones' rows (no held-out clone among them); the
    held-out rows get the mean of their neighbours' compositions, the development rows nothing."""
    rng = np.random.default_rng(1)
    clone = np.repeat(np.arange(30), rng.integers(1, 4, 30))
    keys = np.array([f'|{c}' for c in clone], dtype=object)
    dev = {f'|{c}' for c in range(0, 30, 3)} | {'|29'}
    n = len(clone)
    X = (np.arange(n) + 0.1 * rng.random(n))[:, None]       # each row's coordinate is its index (and no tie): the fit
    y = rng.dirichlet(np.ones(3), 30)[clone]                # shows the rows
    seen = []

    class Recorder:
        def __init__(self, n_neighbors):
            self.k = n_neighbors

        def fit(self, Xtr):
            seen.append(Xtr[:, 0].astype(int))
            return self

        def kneighbors(self, Xte, return_distance=False):
            return np.zeros((len(Xte), self.k), int)

    import sklearn.neighbors
    monkeypatch.setattr(sklearn.neighbors, 'NearestNeighbors', Recorder)
    _, train = F.fair_reference(X, y, keys, dev)
    rows = np.flatnonzero(np.isin(keys, sorted(dev)))
    assert len(seen) == 1 and np.array_equal(seen[0], rows) and np.array_equal(train, rows)
    assert set(keys[seen[0]]) == dev                        # every development clone, and no held-out clone
    monkeypatch.undo()
    P, _ = F.fair_reference(X, y, keys, dev, k=4)
    held = np.setdiff1d(np.arange(n), rows)
    assert np.all(np.isnan(P[rows])) and np.all(np.isfinite(P[held]))
    for i in held:                                          # the 4 nearest training rows, by hand
        near = rows[np.argsort(np.abs(X[rows, 0] - X[i, 0]))[:4]]
        assert np.allclose(P[i], y[near].mean(0))


# -------------------------------------------------------------------------------------- item 5: identical pairs
def test_the_identical_pairs_L_by_hand():
    nan = float('nan')
    umap = dict(cellrank=[2, 4, nan, 1, nan], palantir=[1, nan, 3, 2, nan], pba=[8, 2, 5, nan, nan],
                statot=[0, 3, 2, 4, nan])
    pca2 = dict(cellrank=[1, 1, 1, 1, 1], palantir=[2, 2, nan, 2, 2], pba=[4, 1, 1, 1, 1], statot=[1, 1, 1, 0.5, 1])
    r = PR.matched_L(umap, pca2, ['cellrank', 'palantir', 'pba', 'statot'])
    lu = [np.log(2), np.log(3), (np.log(5) + np.log(2)) / 2, np.log(2)]     # draw 4 has no pair: left out
    lp = [np.log(2), 0.0, 0.0, 0.0]
    assert [p['entrants'] for p in r['per_draw']] == [['cellrank', 'palantir', 'pba'], ['cellrank', 'pba', 'statot'],
                                                     ['pba', 'statot'], ['cellrank', 'palantir', 'statot'], []]
    assert np.isclose(r['L_umap2'], np.mean(lu)) and np.isclose(r['L_pca2'], np.mean(lp))
    assert np.isclose(r['L_umap2_minus_L_pca2'], np.mean(lu) - np.mean(lp))
    assert r['pairs'] == 11 and r['draws_with_a_pair'] == 4 and r['draws'] == 5 and not r['fewer_than_three_entrants']
    two = PR.matched_L(umap, pca2, ['palantir', 'statot'])
    assert two['fewer_than_three_entrants'] and two['entrants'] == ['palantir', 'statot']


def test_the_identical_pairs_L_by_decides_rule():
    """strict_L: a draw in which one qualifying entrant has no ratio in either space is undefined in both (section
    9.1), so the two L's are over the same draws; by hand on the toy, and eligibility as decide gives it."""
    nan = float('nan')
    umap = dict(cellrank=[2, 4, nan, 1, nan], palantir=[1, nan, 3, 2, nan], pba=[8, 2, 5, nan, nan],
                statot=[0, 3, 2, 4, nan])
    pca2 = dict(cellrank=[1, 1, 1, 1, 1], palantir=[2, 2, nan, 2, 2], pba=[4, 1, 1, 1, 1], statot=[1, 1, 1, 0.5, 1])
    r = PR.strict_L(umap, pca2, ['cellrank', 'pba', 'statot'])
    # only draw 1 has all three defined in both spaces (draw 0: statot's UMAP ratio is 0; 2: cellrank's is missing;
    # 3: pba's; 4: none)
    assert r['defined'] == 1 and np.isclose(r['L_umap2'], np.log(3)) and np.isclose(r['L_pca2'], 0.0)
    assert np.isclose(r['L_umap2_minus_L_pca2'], np.log(3))
    assert [np.isfinite(v) for v in r['per_draw']['umap2']] == [np.isfinite(v) for v in r['per_draw']['pca2']]
    assert not r['eligible'] and not r['fewer_than_three_entrants']         # three entrants, one draw of five
    two = PR.strict_L(umap, pca2, ['cellrank', 'pba'])
    lu = np.mean([(np.log(2) + np.log(8)) / 2, (np.log(4) + np.log(2)) / 2])  # draws 0 and 1
    lp = np.mean([(np.log(1) + np.log(4)) / 2, 0.0])
    assert two['defined'] == 2 and np.isclose(two['L_umap2'], lu) and np.isclose(two['L_pca2'], lp)
    assert two['fewer_than_three_entrants'] and not two['eligible']


# -------------------------------------------------------------------------------------------- item 4: the cytokine
def frozen_block():
    with open(os.path.join(C.SCORES, 'C2.json')) as fh:
        return json.load(fh)['cytokine']


def test_the_cytokine_copies_equal_the_block():
    block = frozen_block()
    cp = CY.block_copy(block)
    assert CY.check_copy(cp, block) > 0
    assert cp['media_in'] == block['media_in'] and cp['pairs'] == block['pairs']
    for tool, e in block['entrants'].items():
        assert cp['entrants'][tool]['R_P'] == e['R_P'] and cp['entrants'][tool]['runs'] == e['runs']
        for key, p in e['pairs'].items():
            got = cp['entrants'][tool]['pairs'][key]
            assert got['slope'] == p.get('slope') and got['slope_uncorrected'] == p.get('slope_uncorrected')
            assert got['cells'] == p['cells'] and got['clones'] == p['clones'] and got['fates'] == p['fates']
    assert CY.check_t9d(cp, CY.t9d_rows()) > 0
    bad = copy_.deepcopy(cp)
    tool = next(iter(bad['entrants']))
    key = next(iter(bad['entrants'][tool]['pairs']))
    bad['entrants'][tool]['pairs'][key]['slope'] = 0.5
    with pytest.raises(C.Mismatch):
        CY.check_copy(bad, block)
    with pytest.raises(C.Mismatch):
        CY.check_t9d(bad, CY.t9d_rows())


def test_a_pair_unbounded_for_every_entrant():
    """unbounded_everywhere: true only where every entrant with a slope has both ends unbounded; an entrant without a
    slope does not count."""
    def rec(ivs):
        return dict(entrants={t: dict(pairs={'a | b': dict(frozen=dict(slope=None if iv is None else 0.1),
                                                            interval=iv)}) for t, iv in zip(CY.ENTRANTS, ivs)})
    both, low = dict(unbounded=[True, True]), dict(unbounded=[True, False])
    n = len(CY.ENTRANTS)
    assert CY.unbounded_everywhere(rec([both] * n), 'a | b')
    assert CY.unbounded_everywhere(rec([None] + [both] * (n - 1)), 'a | b')
    assert not CY.unbounded_everywhere(rec([low] + [both] * (n - 1)), 'a | b')
    assert not CY.unbounded_everywhere(rec([None] * n), 'a | b')


def toy_media(seed=0):
    rng = np.random.default_rng(seed)
    clones = 25
    rows = np.arange(40)
    clone = np.sort(rng.integers(0, clones, len(rows)))
    keys = np.array([f'|{c}' for c in clone], dtype=object)

    def medium(ends, name):
        strata = {f'{d}|lib': rng.integers(0, 15, (clones, len(ends))).astype(float)[clone] for d in (4, 6)}
        counts = sum(strata.values())
        counts[counts.sum(1) == 0, 0] = 2                   # every clone keeps later cells
        strata['4|lib'] = counts - strata['6|lib']
        return dict(ends=ends, rows=rows, counts=counts, clone_key_of_row=keys, strata_counts=strata, medium=name,
                    scored_clones=clones, scored_cells=len(rows))
    ta, tb = medium(['x', 'y', 'z'], 'a'), medium(['y', 'x'], 'b')
    Pa, Pb = rng.dirichlet(np.ones(3), len(rows)), rng.dirichlet(np.ones(2), len(rows))
    Pa[5] = np.nan                                          # a cell without an estimate in one medium
    return ta, tb, Pa, Pb


def test_the_slope_in_cell_terms_and_at_one_weight_is_media_pairs():
    ta, tb, Pa, Pb = toy_media()
    want = SC.media_pair(ta, tb, Pa, Pb)
    keys, num, den = CY.slope_terms(ta, tb, Pa, Pb)
    assert want['slope'] is not None and len(np.unique(keys)) == want['clones_used']
    assert np.isclose(num.sum() / den.sum(), want['slope'], rtol=1e-12, atol=0)
    iv = CY.slope_interval(keys, num, den, reps=300)
    assert np.isclose(iv['slope_at_one_weight'], want['slope'], rtol=1e-12, atol=0)
    assert iv['clones'] == want['clones_used'] and iv['draws'] == 300
    if iv['ci95'][0] is not None and iv['ci95'][1] is not None:
        assert iv['ci95'][0] <= iv['ci95'][1]
