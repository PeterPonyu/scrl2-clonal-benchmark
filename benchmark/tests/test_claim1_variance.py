"""Claim 1's variance beside its test in the confirmation scorer (benchmark/confirm/score.py: claim1_bootstrap_L,
claim1_variance; sections 6.1, 7 and 9.1), on synthetic shares only: no dataset and no run is read.
- each bootstrap draw's L against a brute-force computation written here: the scored cells resampled clone by clone
  (a clone drawn k times contributes its cells k times; clone labels of any kind), each entrant's change (the mean
  total variation over the kept cells covered in both runs) and spread (the mean total variation from the mean shares
  over the run on all cells' covered cells) recomputed on the resampled cells, the paired ratio, the per-draw median of
  the log ratios over the median's entrants (the mean of the two middle ones for an even number), and L the mean over
  the draws defined at the point estimate; with rows missing on either side, an entrant near the flat floor and a
  flat entrant outside the median;
- a draw undefined at the point estimate stays out of every bootstrap draw (and n counts the defined draws); a ratio of
  0 or infinity in a bootstrap draw (a change of 0 on one side) makes that draw undefined, and any undefined draw gives
  no SE_c, however few;
- the variance is SE_c^2 + s_d^2 / n; tier 2 gives s_d^2 / n; the defaults are 2,000 draws and seed 0;
- the checks: ratios, medians or L that are not the shares' (to 1e-9) are refused, and so is a draw keeping other
  cells on the embedding than on the principal components;
- confirmation() records it once, beside claim 1's decision."""
import inspect
import os
import sys

import numpy as np
import pytest

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'benchmark', 'confirm'))
import score as SC  # noqa: E402

DEC = SC.DEC
DRAWS = (0, 1, 2)
TAGS = dict(pca_tag='keep_0.9_{s}@pca', umap_tag='keep_0.9_{s}@{space}')


def tv(a, b):
    return 0.5 * np.abs(a - b).sum(1)


class FakeDataset:
    """The Dataset interface claim1 and claim1_variance use: at(tag, tool) -> dict(P, kept, run, verdict). Each draw
    keeps the same cells in both spaces (section 9.1)."""

    def in_matrix(self, tag, tool):
        """A dataset without the matrix's list: every run is read (score.Dataset.in_matrix's rule; K1)."""
        return True

    def __init__(self, n_clones=30, per=5, k=3, seed=0, ents=SC.CLAIM1, labels=None, holes=0.0):
        rng = np.random.default_rng(seed)
        idx = np.repeat(np.arange(n_clones), per)
        self.clone = np.array([labels(i) for i in idx]) if labels else idx
        n = len(idx)
        self.n, self.k = n, k
        self.space_refs = {'umap2': 'full@umap2'}
        self.store = {}
        self.kept = {s: rng.random(n) < 0.9 for s in DRAWS}
        base = rng.dirichlet(np.ones(k), n)
        for j, e in enumerate(ents):
            for space, scale in (('pca', 0.03), ('umap', 0.06 + 0.02 * j)):
                A = base.copy()
                if holes:
                    A[rng.random(n) < holes] = np.nan                # the run on all cells without some rows
                tag_all = None if space == 'pca' else 'full@umap2'
                self.store[(tag_all, e)] = dict(P=A, kept=np.ones(n, bool), run=e, verdict='finished')
                for s in DRAWS:
                    B = np.clip(np.nan_to_num(A, nan=1 / k) + scale * rng.normal(size=A.shape), 1e-4, None)
                    B = B / B.sum(1, keepdims=True)
                    B[~self.kept[s]] = np.nan
                    if holes:
                        B[rng.random(n) < holes] = np.nan            # the perturbed run without some kept rows
                    self.set(self.tag(s, space), e, B)

    @staticmethod
    def tag(s, space):
        return f'keep_0.9_{s}@pca' if space == 'pca' else f'keep_0.9_{s}@umap2'

    def set(self, tag, e, P):
        s = int(tag.split('_')[2].split('@')[0])
        self.store[(tag, e)] = dict(P=P, kept=self.kept[s], run=e, verdict='finished')

    def at(self, tag, tool):
        return self.store[(tag, tool)]


def brute_L(ds, ents, keep, multiplicity):
    """L at one bootstrap draw (multiplicity: {clone label: times drawn}), by resampling the cells."""
    labels = np.unique(ds.clone)
    cells = np.concatenate([np.repeat(np.flatnonzero(ds.clone == c), int(multiplicity.get(c, 0))) for c in labels])
    per = []
    for s in [DRAWS[i] for i in keep]:
        logs = []
        for e in ents:
            sf = {}
            for space, tag_all in (('pca', None), ('umap', 'full@umap2')):
                A, B = ds.at(tag_all, e), ds.at(ds.tag(s, space), e)
                a, b, kept = A['P'][cells], B['P'][cells], B['kept'][cells]
                ca = np.all(np.isfinite(a), 1)
                both = kept & ca & np.all(np.isfinite(b), 1)
                change = tv(a[both], b[both]).mean() if both.any() else np.nan
                spread = tv(a[ca], np.tile(a[ca].mean(0), (ca.sum(), 1))).mean()
                sf[space] = change / spread
            r = sf['umap'] / sf['pca']
            logs.append(np.log(r) if np.isfinite(r) and r > 0 else np.nan)
        if any(np.isnan(x) for x in logs):
            return np.nan
        logs = sorted(logs)
        m = len(logs)
        per.append(logs[m // 2] if m % 2 else 0.5 * (logs[m // 2 - 1] + logs[m // 2]))
    return float(np.mean(per))


def ratios_of(ds, ents):
    """claim1's ratios computed through compare, for any set of entrants."""
    out = {}
    for e in ents:
        r = []
        for s in DRAWS:
            cp = SC.compare(ds.at(None, e), ds.at(ds.tag(s, 'pca'), e))
            cu = SC.compare(ds.at('full@umap2', e), ds.at(ds.tag(s, 'umap'), e))
            x, y, c = cp['scale_free_change'], cu['scale_free_change'], min(cp['covered_in_both'],
                                                                             cu['covered_in_both'])
            r.append(y / x if x is not None and y is not None and x > 0 and c >= 0.5 else np.nan)
        out[e] = r
    return out


def point(ds, ents=SC.CLAIM1):
    ratios = ratios_of(ds, ents)
    if tuple(ents) == SC.CLAIM1:
        runs = {e: dict(pca=True, umap=True, spread_pca=SC.S.spread(ds.at(None, e)['P'][np.all(np.isfinite(
            ds.at(None, e)['P']), 1)]), spread_umap=SC.S.spread(ds.at('full@umap2', e)['P'][np.all(np.isfinite(
                ds.at('full@umap2', e)['P']), 1)])) for e in ents}
        return ratios, DEC.claim1_dataset(ratios, runs)
    return ratios, DEC.claim1_dataset(ratios, entrants=list(ents))


def check_against_brute(ds, ratios, dec, reps=25):
    Lb = SC.claim1_bootstrap_L(ds, ratios, dec, DRAWS, reps=reps, **TAGS)
    labels = np.unique(ds.clone)
    idx = np.random.default_rng(0).integers(0, len(labels), (reps, len(labels)))
    keep = [i for i in range(len(DRAWS)) if np.isfinite(dec['per_draw'][i])]
    for b in range(reps):
        mult = dict(zip(labels, np.bincount(idx[b], minlength=len(labels))))
        want = brute_L(ds, dec['entrants'], keep, mult)
        assert np.isclose(Lb[b], want, rtol=1e-10, atol=1e-12, equal_nan=True), (b, Lb[b], want)
    return Lb


def test_bootstrap_draws_against_brute_force():
    for ents in (SC.CLAIM1, SC.CLAIM1[:3]):              # four entrants (an even number) and three
        ds = FakeDataset(ents=ents, holes=0.05, labels=lambda i: 7 * i + 100)   # labels not 0 to n-1, rows missing
        ratios, dec = point(ds, ents)
        assert dec['entrants'] == list(ents) and dec['defined'] == 3
        check_against_brute(ds, ratios, dec)


def test_the_whole_chain_at_one_weight_per_clone():
    ds = FakeDataset()
    ratios, dec = point(ds)
    SC.claim1_bootstrap_L(ds, ratios, dec, DRAWS, reps=5, **TAGS)         # its own check passes
    bad = dict(dec, L=dec['L'] * (1 + 1e-6))
    with pytest.raises(SC.ScorerError):
        SC.claim1_bootstrap_L(ds, ratios, bad, DRAWS, reps=5, **TAGS)
    bad = dict(dec, per_draw=[dec['per_draw'][0] + 1e-6] + dec['per_draw'][1:])
    with pytest.raises(SC.ScorerError):
        SC.claim1_bootstrap_L(ds, ratios, bad, DRAWS, reps=5, **TAGS)
    off = {e: list(r) for e, r in ratios.items()}
    off[dec['entrants'][1]][2] *= 1 + 1e-6                                 # a ratio off by 1e-6: refused
    with pytest.raises(SC.ScorerError):
        SC.claim1_bootstrap_L(ds, off, dec, DRAWS, reps=5, **TAGS)


def test_variance_is_se_c_squared_plus_s_d_squared_over_n():
    ds = FakeDataset()
    ratios, dec = point(ds)
    v = SC.claim1_variance(ds, ratios, dec, DRAWS, reps=300, **TAGS)
    Lb = check_against_brute(ds, ratios, dec, reps=300)[:300]
    assert v['bootstrap_draws_undefined'] == 0
    assert np.isclose(v['SE_c'] ** 2, np.var(Lb, ddof=1), rtol=1e-12)
    assert np.isclose(v['variance'], np.var(Lb, ddof=1) + dec['s_d'] ** 2 / dec['defined'], rtol=1e-12)
    assert v['entrants'] == dec['entrants'] and v['draws_defined'] == dec['defined'] == 3
    # R9: the percentile interval over the clones' bootstrap with the draws held fixed, beside the variance
    assert np.allclose(v['ci95_clones_draws_held_fixed'], SC.S.percentile_interval(np.asarray(Lb), 0.95), rtol=1e-12)


def test_a_draw_undefined_at_the_point_stays_out():
    ds = FakeDataset()
    # a median entrant's run on the embedding in draw 0 covers 40% of the scored cells it keeps: no ratio there, so
    # draw 0 is undefined at the point estimate and in no bootstrap draw
    e = SC.CLAIM1[1]
    B = ds.at(ds.tag(0, 'umap'), e)['P'].copy()
    kept = np.flatnonzero(ds.kept[0])
    B[kept[: int(0.6 * len(kept))]] = np.nan
    ds.set(ds.tag(0, 'umap'), e, B)
    ratios, dec = point(ds)
    assert not np.isfinite(dec['per_draw'][0]) and dec['defined'] == 2 and e in dec['entrants']
    check_against_brute(ds, ratios, dec)
    v = SC.claim1_variance(ds, ratios, dec, DRAWS, reps=200, **TAGS)
    Lb = SC.claim1_bootstrap_L(ds, ratios, dec, DRAWS, reps=200, **TAGS)
    assert np.isclose(v['variance'], np.var(Lb, ddof=1) + dec['s_d'] ** 2 / 2, rtol=1e-12)


def plant_zero_change(ds, e, space, clones, draw=0):
    """The entrant's run on draw `draw` in `space` equal to its run on all cells but on the given clones' cells."""
    A = ds.at(None if space == 'pca' else 'full@umap2', e)['P']
    P = A.copy()
    on = np.isin(ds.clone, clones)
    P[on] = A[on] * 0.8 + 0.2 / ds.k
    P[~ds.kept[draw]] = np.nan
    ds.set(ds.tag(draw, space), e, P)


@pytest.mark.parametrize('space', ['pca', 'umap'])
def test_a_ratio_of_0_or_infinity_in_a_bootstrap_draw(space):
    ds = FakeDataset(n_clones=12)
    plant_zero_change(ds, SC.CLAIM1[0], space, [0])
    ratios, dec = point(ds)
    assert np.isfinite(dec['per_draw']).all()
    Lb = check_against_brute(ds, ratios, dec, reps=60)
    missing = ~(np.random.default_rng(0).integers(0, 12, (60, 12)) == 0).any(1)
    assert np.isnan(Lb[missing]).all() and np.isfinite(Lb[~missing]).all() and missing.any()
    v = SC.claim1_variance(ds, ratios, dec, DRAWS, reps=60, **TAGS)
    assert v['bootstrap_draws_undefined'] == int(missing.sum()) and v['SE_c'] is None and v['variance'] is None


def test_few_undefined_draws_still_give_no_se_c():
    ds = FakeDataset(n_clones=40, per=3)
    plant_zero_change(ds, SC.CLAIM1[2], 'pca', [0, 1, 2, 3])            # about 1.5% of the draws miss all four
    ratios, dec = point(ds)
    v = SC.claim1_variance(ds, ratios, dec, DRAWS, **TAGS)               # the default 2,000 draws
    hit = np.random.default_rng(0).integers(0, 40, (2000, 40))
    missing = ~np.isin(hit, [0, 1, 2, 3]).any(1)
    assert 0 < missing.sum() < 50 and v['bootstrap_draws_undefined'] == int(missing.sum()) and v['SE_c'] is None


def test_an_entrant_near_the_floor_and_a_flat_one_outside():
    ds = FakeDataset()
    # near the floor: one median entrant's run on all cells on the principal components with a spread of 0.0104
    e = SC.CLAIM1[3]
    A = ds.at(None, e)['P']
    mu = A.mean(0)
    d = A - mu
    d -= d.mean(0)
    sp = SC.S.spread(mu + d)
    ds.store[(None, e)] = dict(ds.at(None, e), P=mu + d * (0.0104 / sp))
    for s in DRAWS:
        B = ds.at(None, e)['P'] + 0.0005 * np.random.default_rng(s).normal(size=A.shape)
        B[~ds.kept[s]] = np.nan
        ds.set(ds.tag(s, 'pca'), e, B)
    ratios, dec = point(ds)
    assert e in dec['entrants'] and abs(SC.S.spread(ds.at(None, e)['P']) - 0.0104) < 1e-9
    check_against_brute(ds, ratios, dec, reps=40)
    # flat: its spread 0.005 on the principal components, its ratios finite, outside the median
    ds = FakeDataset()
    ds.store[(None, e)] = dict(ds.at(None, e), P=mu + d * (0.005 / sp))
    ratios, dec = point(ds)
    assert e not in dec['entrants'] and np.isfinite(ratios[e]).all() and 'flat' in dec['no_value'][e]
    check_against_brute(ds, ratios, dec, reps=40)


def test_tier_2_has_no_clones():
    ds = FakeDataset()
    ratios, dec = point(ds)
    ds.clone = None
    v = SC.claim1_variance(ds, ratios, dec, DRAWS, **TAGS)
    assert v['SE_c'] is None and np.isclose(v['variance'], dec['s_d'] ** 2 / dec['defined'])


def test_a_draw_with_other_cells_on_the_embedding_is_refused():
    ds = FakeDataset()
    other = ds.kept[1].copy()
    other[np.flatnonzero(other)[:3]] = False             # the embedding's draw 1 keeps three cells fewer
    for f in SC.CLAIM1:
        B = ds.at(ds.tag(1, 'umap'), f)['P'].copy()
        B[~other] = np.nan
        ds.store[(ds.tag(1, 'umap'), f)] = dict(ds.at(ds.tag(1, 'umap'), f), P=B, kept=other)
    ratios, dec = point(ds)                              # the point estimate from these inputs: consistent with them
    assert np.isfinite(dec['per_draw']).all()
    with pytest.raises(SC.ScorerError, match='not the same cells'):
        SC.claim1_bootstrap_L(ds, ratios, dec, DRAWS, reps=5, **TAGS)


def test_defaults_and_recorded_once():
    for f in (SC.claim1_variance, SC.claim1_bootstrap_L):
        p = inspect.signature(f).parameters
        assert p['reps'].default == SC.REPS == 2000 and p['seed'].default == 0
    src = inspect.getsource(SC.confirmation)
    assert src.count("out['claim1']['variance'] =") == 1
    assert "out['claim1']['variance'] = claim1_variance(D, ratios, out['claim1']['decision'])" in src
    body = inspect.getsource(SC.claim1_bootstrap_L) + inspect.getsource(SC._boot_change) + \
        inspect.getsource(SC._boot_spread) + inspect.getsource(SC.claim1_variance)
    assert 'open(' not in body and 'np.load' not in body and 'run_of(' not in body   # shares through ds.at only


if __name__ == '__main__':
    sys.exit(pytest.main([__file__, '-q', '-p', 'no:cacheprovider']))


def test_the_decisions_inputs_are_its_own_calls():
    """confirmation() records decide's claim-1 inputs from the one call (2-D UMAP, its draws) that gives the decision and
    the variance, never from the 3-D UMAP's call beside."""
    import inspect
    src = inspect.getsource(SC.confirmation)
    block = ("        ratios, runs, detail = claim1(D)\n"         # under K1's gate: the 2-D UMAP's runs named
             "        out['claim1'] = dict(entrants=detail, decision=DEC.claim1_dataset(ratios, runs),\n"
             "                             inputs=dict(ratios=ratios, runs=runs))")
    assert block in src and src.index(block) < src.index("claim1(D, DRAWS_UMAP3, 'umap3')")
    assert "claim1_variance(D, ratios, out['claim1']['decision'])" in src


def test_beside_the_embeddings_seed():
    """Section 9.1, beside claim 1: per entrant, the mean scale-free change of each UMAP seed's run on all cells against
    seed 0's, minus the mean change at 90% on the same embedding; a seed without a value (no estimate, or coverage
    below one half) left out and counted."""
    ds = FakeDataset(seed=4)
    rng = np.random.default_rng(9)
    for e in SC.CLAIM1:
        A = ds.store[('full@umap2', e)]['P']
        for k in SC.UMAP_SEEDS:
            B = np.clip(A + 0.02 * k * rng.normal(size=A.shape), 1e-4, None)
            B = B / B.sum(1, keepdims=True)
            if e == 'pba' and k == 4:
                B[rng.random(len(B)) < 0.6] = np.nan          # covers 40%: no value
            ds.store[(f'full@umap2_{k}', e)] = dict(P=B, kept=np.ones(ds.n, bool), run=e, verdict='finished')
    ds.store[('full@umap2_3', 'statot')] = dict(P=None, kept=np.ones(ds.n, bool), run=None, verdict='no run')
    out = SC.claim1_beside(ds, draws=DRAWS)
    sp = lambda X: SC.S.spread(X[np.all(np.isfinite(X), 1)])          # noqa: E731
    for e in SC.CLAIM1:
        A = ds.store[('full@umap2', e)]['P']
        def ch(B, kept):
            both = kept & np.all(np.isfinite(A), 1) & np.all(np.isfinite(B), 1)
            return tv(A[both], B[both]).mean() / sp(A) if both[kept].mean() >= 0.5 else None
        seeds = [ch(ds.store[(f'full@umap2_{k}', e)]['P'], np.ones(ds.n, bool))
                 if ds.store[(f'full@umap2_{k}', e)]['P'] is not None else None for k in SC.UMAP_SEEDS]
        draws = [ch(ds.store[(FakeDataset.tag(s, 'umap'), e)]['P'], ds.kept[s]) for s in DRAWS]
        ms = np.mean([v for v in seeds if v is not None])
        mk = np.mean([v for v in draws if v is not None])
        assert np.isclose(out[e]['seed_alone'], ms, rtol=1e-12) and np.isclose(out[e]['at_90'], mk, rtol=1e-12)
        assert np.isclose(out[e]['difference'], ms - mk, rtol=1e-12)
    assert out['pba']['seeds_with_a_value'] == 3 and out['statot']['seeds_with_a_value'] == 3
    assert out['cellrank']['seeds_with_a_value'] == 4 and out['cellrank']['draws_with_a_value'] == len(DRAWS)
    import inspect
    assert "out['claim1']['beside'] = claim1_beside(D)" in inspect.getsource(SC.confirmation)



def test_the_neighbour_graphs_overlap():
    """R12 (the coordinating session, 2026-11-29): of a scored cell's neighbours on all cells that the draw keeps, the
    share that are its neighbours in the draw's graph, each clone once; a cell with no kept neighbour counted and left
    out; a folder without its graph builds nothing and is named."""
    import scipy.sparse as sp
    import pandas as pd
    import tempfile

    def folder(path, full_cell, edges, n):
        os.makedirs(path)
        pd.DataFrame(dict(cell=np.arange(n), full_cell=full_cell, end=[''] * n)).to_csv(os.path.join(path, 'obs.csv'),
                                                                                     index=False)
        if edges is not None:
            r, c = zip(*edges)
            M = sp.csr_matrix((np.ones(len(r)), (r, c)), shape=(n, n))
            sp.save_npz(os.path.join(path, SC.GRAPH), M + M.T)
    with tempfile.TemporaryDirectory() as tmp:
        # all cells 0..5; the draw keeps 0, 1, 2, 4, 5 (drops 3); scored rows 0, 1, 2, clones 0, 0, 1
        folder(os.path.join(tmp, 'all'), np.arange(6), [(0, 1), (0, 3), (0, 4), (1, 2), (2, 5)], 6)
        keep = np.array([0, 1, 2, 4, 5])
        folder(os.path.join(tmp, 'draw'), keep, [(0, 1), (1, 2)], 5)      # in draw numbering: 0-1, 1-2 (1, 2 kept)
        r = SC.graph_overlap(os.path.join(tmp, 'all'), os.path.join(tmp, 'draw'), np.array([0, 1, 2]),
                             np.array([0, 0, 1]))
        # cell 0: kept neighbours 1, 4 (3 dropped); in the draw 1 only -> 1/2; cell 1: 0, 2 -> both -> 1;
        # cell 2: 1, 5 -> 1 only -> 1/2; weights 1/2, 1/2, 1
        assert np.isclose(r['share'], (0.5 * 0.5 + 0.5 * 1 + 1 * 0.5) / 2) and r['cells'] == 3
        assert r['no_kept_neighbour'] == 0
        plain = SC.graph_overlap(os.path.join(tmp, 'all'), os.path.join(tmp, 'draw'), np.array([0, 1, 2]), None)
        assert np.isclose(plain['share'], (0.5 + 1 + 0.5) / 3) and plain['weights'].startswith('plain')
        folder(os.path.join(tmp, 'lonely'), np.array([0, 1, 2, 4, 5]), [(1, 2)], 5)    # cell 0 has no kept neighbour
        folder(os.path.join(tmp, 'all2'), np.arange(6), [(0, 3), (1, 2)], 6)
        r = SC.graph_overlap(os.path.join(tmp, 'all2'), os.path.join(tmp, 'lonely'), np.array([0, 1]), None)
        assert r['no_kept_neighbour'] == 1 and r['cells'] == 1 and r['share'] == 1.0
        folder(os.path.join(tmp, 'nograph'), keep, None, 5)
        r = SC.graph_overlap(os.path.join(tmp, 'all'), os.path.join(tmp, 'nograph'), np.array([0]), None)
        assert r['share'] is None and 'not built' in r['why']
