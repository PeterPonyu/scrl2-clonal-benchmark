"""The independent reading's tests (2026-11-29) of the coordinating session's rulings (1) to (4) (DEVIATIONS, readings 4
to 7: the cytokine slope over the shared fates, undefined draws, the mixing index's fate and its reference for rows
not summing to 1), adopted from the reading: its 27 surviving faults of 68 are caught by these, each passing on the
code and failing under its fault. Synthetic data only."""
import os
import sys
import tempfile

import numpy as np
import pytest

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'benchmark', 'confirm'))
sys.path.insert(0, os.path.join(ROOT, 'benchmark'))
sys.path.insert(0, os.path.join(ROOT, 'benchmark', 'tests'))
import score as SC  # noqa: E402
import test_confirm_score as TC  # noqa: E402
import test_mixing_index as MX  # noqa: E402
import test_mixing_index_reading as MR  # noqa: E402

S = SC.S


# ------------------------------------------------------------------------------------------- (1) R_P, by hand
def strata_var(strata):
    """Section 5.2 within strata, a one-cell stratum taking the clone's pooled composition with n / (n - 1)."""
    mats = list(strata.values())
    N = sum(m.sum(1) for m in mats)
    pooled = sum(mats)
    out = np.zeros(len(N))
    for i in range(len(N)):
        n = N[i]
        yb = pooled[i] / n
        vp = (yb * (1 - yb)).sum() * n / (n - 1)
        for m in mats:
            ns = m[i].sum()
            if ns >= 2:
                ys = m[i] / ns
                out[i] += (ns / n) ** 2 * (ys * (1 - ys)).sum() / (ns - 1)
            elif ns == 1:
                out[i] += (1 / n) ** 2 * vp
    return out


def pair_by_hand(ta, tb, Pa, Pb):
    """Reading 4 written out: the shared fates, each row divided by its sum there (no estimate where it is not
    positive or a value there is not finite), the minimum of 2 later cells over the shared fates in each medium, the
    slope through the origin with each clone counting once, the denominator less each medium's strata variance."""
    shared = [e for e in ta['ends'] if e in tb['ends']]
    ia = [ta['ends'].index(e) for e in shared]
    ib = [tb['ends'].index(e) for e in shared]
    ra = {int(r): i for i, r in enumerate(ta['rows'])}
    rb = {int(r): i for i, r in enumerate(tb['rows'])}
    sel = [(ra[r], rb[r]) for r in sorted(set(ra) & set(rb))
           if ta['counts'][ra[r]][ia].sum() >= 2 and tb['counts'][rb[r]][ib].sum() >= 2]
    I, K = np.array([s[0] for s in sel], int), np.array([s[1] for s in sel], int)
    keys = np.asarray(ta['clone_key_of_row'])[I]

    def foot(P, idx):
        Q = np.asarray(P, float)[:, idx]
        out = np.full(Q.shape, np.nan)
        for r in range(len(Q)):
            if np.all(np.isfinite(Q[r])) and Q[r].sum() > 0:
                out[r] = Q[r] / Q[r].sum()
        return out
    qa, qb = foot(np.asarray(Pa)[I], ia), foot(np.asarray(Pb)[K], ib)
    ca, cb = np.asarray(ta['counts'], float)[I][:, ia], np.asarray(tb['counts'], float)[K][:, ib]
    va = strata_var({s: np.asarray(v, float)[I][:, ia] for s, v in ta['strata_counts'].items()})
    vb = strata_var({s: np.asarray(v, float)[K][:, ib] for s, v in tb['strata_counts'].items()})
    use = np.all(np.isfinite(qa), 1) & np.all(np.isfinite(qb), 1)
    _, inv, cnt = np.unique(keys[use], return_inverse=True, return_counts=True)
    w = 1.0 / cnt[inv]
    dp, dy = (qb - qa)[use], (cb / cb.sum(1, keepdims=True) - ca / ca.sum(1, keepdims=True))[use]
    den = (w * (dy * dy).sum(1)).sum() - (w * (va + vb)[use]).sum()
    return dict(slope=float((w * (dp * dy).sum(1)).sum() / den) if den > 0 else None, cells=len(I),
                cells_used=int(use.sum()), used=use, kept_rows=np.asarray(ta['rows'])[I])


def a_medium(rng, rows, keys, ends, strata=2):
    """A medium's truth: the day-2 cells (rows) with their clones' later counts over its ends in each stratum (each
    clone's counts the same for its every cell)."""
    uk = sorted(set(keys))
    comp = {k: rng.dirichlet(np.ones(len(ends))) for k in uk}
    per = [{k: rng.multinomial(int(rng.integers(1, 4)), comp[k]) for k in uk} for _ in range(strata)]
    st = {f'4|w{s}': np.array([per[s][k] for k in keys], float) for s in range(strata)}
    counts = sum(st.values())
    return dict(rows=np.asarray(rows), counts=counts, n=counts.sum(1), ends=list(ends),
                clone_key_of_row=np.array(keys), strata_counts=st, scored_clones=len(uk), scored_cells=len(rows))


def test_pair_footing_with_ends_in_another_order():
    """Medium b lists the shared fates in another order and has a fate of its own; a row with a negative value whose
    sum over the shared fates is positive is used as it is (nothing clipped); a row whose sum there is negative has no
    estimate in the pair (faults: b's columns taken at a's positions; negatives clipped; a negative sum divided by)."""
    rng = np.random.default_rng(11)
    n = 120
    rows = np.arange(300, 300 + n)
    keys = [f'c{i // 3}' for i in range(n)]
    a = a_medium(rng, rows, keys, ['Ba', 'Er', 'Mo', 'Neu', 'Eos'])
    b = a_medium(rng, rows, keys, ['Neu', 'cDC', 'Mo', 'Ba', 'Er'])
    mates = np.arange(3, 9)                                     # the clones of rows 4 and 7 meet the minimum there
    for t, idx in ((a, [0, 1, 2, 3]), (b, [0, 2, 3, 4])):
        for s, st in t['strata_counts'].items():
            st[mates] = 0
            st[mates, idx[0]] = 1
            st[mates, idx[2]] = 1
        t['counts'] = sum(t['strata_counts'].values())
        t['n'] = t['counts'].sum(1)
    Pa = rng.dirichlet(np.ones(5), n)
    Pb = rng.dirichlet(np.ones(5), n) * 1.05
    Pa[4] = [-0.1, 0.5, 0.3, 0.3, 0.0]                         # a negative value, positive sum over the shared fates
    Pa[7] = [-0.6, 0.1, 0.1, 0.1, 1.3]                         # its sum over the shared fates is -0.3: no estimate
    r = SC.media_pair(dict(a, medium='a'), dict(b, medium='b'), Pa, Pb)
    want = pair_by_hand(a, b, Pa, Pb)
    used = dict(zip(want['kept_rows'].tolist(), want['used'].tolist()))
    assert used[304] and not used[307]                          # precondition: both rows are kept by the minimum
    assert r['fates'] == ['Ba', 'Er', 'Mo', 'Neu'] and r['cells'] == want['cells']
    assert r['cells_used'] == want['cells_used']
    assert np.isclose(r['slope'], want['slope'], rtol=1e-10, atol=0)


def block(monkeypatch, tmp, T, P, runs_missing=(), entrants=('scrl', 'fatecompass')):
    """cytokine_block over truths T and shares P by medium (runs_missing: (entrant, medium) without a run)."""
    for m in SC.MEDIA:
        d = os.path.join(tmp, f"C2_{m.replace(' ', '_')}_{SC.L}")
        os.makedirs(d)
        open(os.path.join(d, 'manifest.json'), 'w').write('{}')
    monkeypatch.setitem(SC.PATHS, 'inputs', tmp)
    monkeypatch.setattr(SC, 'truth', lambda ds, ml, medium=None, **k: dict(T[medium], medium=medium))
    med_of = {os.path.join(tmp, f"C2_{m.replace(' ', '_')}_{SC.L}"): m for m in SC.MEDIA}

    def shares(inputs, runs, tool, r, e):
        m = med_of[inputs]
        if (tool, m) in runs_missing:
            return dict(P=None, run=None, verdict='no run')
        return dict(P=P[m], run=tool)
    monkeypatch.setattr(SC, 'shares_at', shares)
    return SC.cytokine_block(entrants=entrants)


def test_block_at_fifty_without_a_run_and_a_pair_without_a_slope(monkeypatch):
    """G-csf holds exactly 50 analysed clones (in: the minimum is met); its truth is the full cocktail's, so that pair's
    change of composition is 0 and its slope undefined; FateCompass has no run on M-csf. R_P is the mean over the pairs
    with a slope; a pair without a run has no slope and says why (faults: 50 left out; a pair without a slope counted
    as 0; a missing run passed to media_pair)."""
    rng = np.random.default_rng(7)
    n = 160
    rows = np.arange(n)
    keys = [f'c{i // 2}' for i in range(n)]
    ends = ['Ba', 'Er', 'Mo', 'Neu']
    T = {m: a_medium(rng, rows, keys, ends) for m in SC.MEDIA}
    T['G-csf'] = dict(T['full cocktail'], scored_clones=50)
    T['Epo'] = dict(T['Epo'], scored_clones=49)
    T['SCF'] = dict(T['SCF'], ends=['Ba'])
    P = {m: rng.dirichlet(np.ones(4), n) for m in SC.MEDIA}
    with tempfile.TemporaryDirectory() as tmp:
        out = block(monkeypatch, tmp, T, P, runs_missing={('fatecompass', 'M-csf')})
    assert out['media_in'] == ['full cocktail', 'G-csf', 'M-csf'] and set(out['media_out']) == {'Epo', 'SCF'}
    want = {(x, y): pair_by_hand(T[x], T[y], P[x], P[y])['slope'] for x, y in out['pairs']}
    assert want[('full cocktail', 'G-csf')] is None and None not in (want[('full cocktail', 'M-csf')],
                                                                     want[('G-csf', 'M-csf')])   # precondition
    s = out['entrants']['scrl']
    assert s['pairs_with_a_slope'] == 2 and s['pairs']['full cocktail | G-csf']['slope'] is None
    # R_P in R14's form (the coordinating session, 2026-11-29): a pair without a slope leaves no R_P; the mean over
    # the pairs with a slope is beside, with the pair that lacks one and why
    assert s['R_P'] is None and 'denominator not above 0' in s['beside_pairs_with_a_slope']['without'][
        'full cocktail | G-csf']
    assert np.isclose(s['beside_pairs_with_a_slope']['mean'],
                      np.mean([want[('full cocktail', 'M-csf')], want[('G-csf', 'M-csf')]]), rtol=1e-10)
    f = out['entrants']['fatecompass']
    assert f['R_P'] is None and f['pairs_with_a_slope'] == 0
    assert f['pairs']['full cocktail | M-csf']['slope'] is None and 'no run' in f['pairs']['full cocktail | M-csf']['why']


def test_claim3_real_prints_the_media_left_out():
    """decision.claim3_real's R_P carries the media that enter no estimate, with their counts (section 2.5: "printed
    with their counts"), and the pairs (fault: the media left out dropped)."""
    import decision as DN
    cy = dict(media_in=['full cocktail', 'G-csf', 'M-csf'], pairs=[['full cocktail', 'G-csf']],
              media_out={'Epo': '47 analysed clones and 6 fates: no estimate (section 2.5)',
                         'SCF': '33 analysed clones and 5 fates: no estimate (section 2.5)'},
              entrants={'scrl': dict(R_P=0.2, pairs_with_a_slope=1)})
    r = DN.claim3_real({'C2': {'cytokine': cy}}, [])
    assert r['R_P']['media_out'] == cy['media_out'] and r['R_P']['pairs'] == cy['pairs']
    assert r['R_P']['entrants']['scrl'] == dict(R_P=0.2, pairs_with_a_slope=1, beside_pairs_with_a_slope=None,
                                                pairs={})     # each pair beside since


# ------------------------------------------------------------------------------------------- (2) undefined draws
def test_an_undefined_draw_below_half_coverage_fails():
    """Section 6.1 before 6.3: a draw covering fewer than half of the scored cells it keeps fails whatever its value,
    undefined included, so one draw of three is left and the kind has no value (fault: undefined tested first)."""
    v, kept, why = SC.draws_value([(None, 0.4, None), (np.nan, 0.3, None), (0.2, 1.0, None)])
    assert v is None and kept == [None, None, 0.2]
    assert 'fewer than half' in why[0] and 'fewer than half' in why[1]


def test_stability_undefined_draws():
    """Stability over records written by hand: of ten draws of 90% on the principal components, four with a value,
    two undefined, four not made; six are left by section 6.1, so the value is the mean of the four defined and four
    are counted defined (faults: an undefined change passed on as a failing draw; the draws defined counted as those
    left)."""
    pert = []
    for s, v in enumerate([0.1, 0.2, 0.3, 0.4, None, None]):
        pert.append(dict(perturbation=f'keep_0.9_{s}@pca', tool='palantir', scale_free_change=v, covered_in_both=1.0))
    out = SC.stability(pert, '1')['keep 0.9 @pca']['entrants']['palantir']
    assert out['value'] == pytest.approx(0.25) and out['draws_defined'] == 4
    assert out['left_out'][4] == out['left_out'][5] == 'undefined (section 6.3)'
    assert out['per_draw'][:6] == [0.1, 0.2, 0.3, 0.4, None, None]


def test_mixing_index_undefined_draw():
    """The mixing index at one fraction: draw 0 thins the first end (an index), draw 1 thins nothing (no reference
    change above 0.01: undefined), draw 2 has no run. Two draws of three are left by section 6.1 and one is defined:
    the value is draw 0's index, one draw defined (faults: an undefined index passed on as a failing draw; every draw
    counted defined)."""
    with tempfile.TemporaryDirectory() as tmp:
        t = MX.tree(tmp, seed=4)
        A_file = t['rng'].dirichlet(np.ones(3) * 2, t['n'])
        TC.write_run(os.path.join(tmp, 'defaults'), 'scrl', 'finished', A_file, MX.ENDS)
        D = MX.dataset(tmp, t)
        rng = np.random.default_rng(2)
        for s, keep in ((0, {MX.ENDS[0]: 0.3}), (1, {})):
            tag = f'mix_0.25_{s}@pca'
            idx = MX.ends_thinned(t, tmp, tag, keep, seed=s)
            TC.write_run(os.path.join(tmp, 'runs', tag), 'scrl', 'finished',
                         np.clip(A_file + 0.03 * rng.normal(size=A_file.shape), 1e-3, None)[idx], MX.ENDS)
        r0 = SC.mixing_draw(D, 'mix_0.25_0@pca', 'scrl')
        r1 = SC.mixing_draw(D, 'mix_0.25_1@pca', 'scrl')
        assert r0['mixing_index'] is not None and r1['mixing_index'] is None and r1['covered_in_both'] == 1.0
        out = SC.mixing_index(D, fractions=(0.25,), entrants=('scrl',))['scrl']['0.25']
    assert out['value'] == pytest.approx(r0['mixing_index']) and out['per_draw'] == [r0['mixing_index'], None, None]
    assert out['left_out'] == {1: 'undefined (section 6.3)', 2: 'no run'} and out['draws_defined'] == 1


class FlatDS:
    """Claim 1's four entrants with a run on all cells on the 2-D UMAP whose shares are the same for every cell (spread
    0: the scale-free change is not defined), and every seed's and draw's run covering every scored cell."""
    space_refs = {'umap2': 'full@umap2'}

    def __init__(self, n=30, seed=0):
        rng = np.random.default_rng(seed)
        self.flat = dict(P=np.tile([0.5, 0.3, 0.2], (n, 1)), kept=np.ones(n, bool), run='x', verdict='finished')
        self.other = dict(P=rng.dirichlet(np.ones(3), n), kept=np.ones(n, bool), run='x', verdict='finished')

    def at(self, tag, tool):
        return self.flat if tag == 'full@umap2' else self.other

    def in_matrix(self, tag, tool):
        """A dataset without the matrix's list: every run is read (score.Dataset.in_matrix's rule; K1)."""
        return True


def test_claim1_beside_reports_undefined():
    """claim1_beside on an entrant flat on the embedding: each seed and draw is reported as undefined (section 6.3's
    words, reading 5), not as a draw that fails (fault: an undefined change passed on as a failing draw)."""
    out = SC.claim1_beside(FlatDS())
    for tool in SC.CLAIM1:
        lo = out[tool]['left_out']
        assert set(lo['seeds'].values()) == {'undefined (section 6.3)'} and len(lo['seeds']) == len(SC.UMAP_SEEDS)
        assert set(lo['draws'].values()) == {'undefined (section 6.3)'}
        assert out[tool]['seed_alone'] is None and 'flat' in out[tool]['why']


# ------------------------------------------------------------------------------------------- (3) the fate beside
def choice(A, w_k, clone, thr=None):
    """The choice of section 6.3 written out: the fate with the largest clone-weighted sum of |p' - p|."""
    d = np.abs(S.mixing_reference(A, w_k) - A)
    if thr is not None:
        d = np.where(d > thr, d, 0.0)
    return int(np.argmax((MR.S.clone_weights(clone)[:, None] * d).sum(0)))


def test_fate_beside_clone_weighted():
    """One clone of 20 cells changing most on Neu, ten one-cell clones changing most on Ery, every cell covered: the
    choice over every scored cell with a reference is Ery clone-weighted (Neu unweighted), as the fate chosen (fault:
    the choice beside without clone weights)."""
    A = np.array([[0.6, 0.2, 0.2]] * 20 + [[0.05, 0.25, 0.7]] * 10)
    clone = np.array([0] * 20 + list(range(1, 11)))
    counts = (50, 80, 100)
    w = MR.wk(counts)
    assert choice(A, w, clone) == 2 and choice(A, w, np.arange(len(A))) == 0          # precondition
    with tempfile.TemporaryDirectory() as tmp:
        D = MR.build(tmp, A, MR.noisy(A, 1), counts, clone)[0]
        r = SC.mixing_draw(D, MR.TAG, 'pba')
    assert r['fate'] == r['fate_over_cells_with_a_reference'] == 'Ery' and r['fate_differs'] is False


def test_fate_beside_over_the_scored_population():
    """Twenty scored cells outside the scored population (the mask) change most on Neu, the population's ten on Ery:
    the choice beside is over the population's cells alone, Ery (fault: over every scored cell, Neu)."""
    A = np.array([[0.6, 0.2, 0.2]] * 20 + [[0.05, 0.25, 0.7]] * 10)
    clone = np.arange(len(A))
    cells = np.arange(len(A)) >= 20
    counts = (50, 80, 100)
    w = MR.wk(counts)
    assert choice(A[cells], w, clone[cells]) == 2 and choice(A, w, clone) == 0          # precondition
    with tempfile.TemporaryDirectory() as tmp:
        D = MR.build(tmp, A, MR.noisy(A, 2), counts, clone)[0]
        r = SC.mixing_draw(D, MR.TAG, 'pba', cells)
    assert r['fate'] == r['fate_over_cells_with_a_reference'] == 'Ery' and r['fate_differs'] is False


def test_fate_beside_without_a_threshold():
    """test_P13c's cells (100 cells changing by 0.005 on Neu or Mono, two by 0.167 on Ery or Baso): the choice beside
    sums every cell's change, as the fate chosen does, so it is Neu or Mono (fault: only the changes above 0.01)."""
    ends4 = ['Neu', 'Mono', 'Ery', 'Baso']
    A = np.array([[0.5, 0.5, 0.0, 0.0]] * 100 + [[0.0, 0.0, 0.5, 0.5]] * 2)
    counts = (98, 100, 50, 100)
    clone = np.arange(len(A))
    w = MR.wk(counts)
    j, jt = choice(A, w, clone), choice(A, w, clone, thr=0.01)
    assert j in (0, 1) and jt in (2, 3)                                                # precondition
    with tempfile.TemporaryDirectory() as tmp:
        D = MR.build(tmp, A, MR.noisy(A, 3), counts, clone, ends=ends4)[0]
        r = SC.mixing_draw(D, MR.TAG, 'pba')
    assert r['fate_over_cells_with_a_reference'] == ends4[j] == r['fate'] and r['fate_differs'] is False


# ------------------------------------------------------------------------------------------- (4) rows as returned
def reading7_by_hand(A, B, clone, counts):
    """Reading 7 written out over the cells covered in both runs: the protocol's reference, the fate chosen, the
    index's cells (reference change above 0.01) and clone weights among them; the part of the denominator the row sums
    alone give and the row-sum range over those cells; the reference that keeps each row's sum, its fate chosen by the
    same rule and its index (threshold 0.01, clone weights among the cells above it)."""
    w_k = np.array(counts) / float(MR.N_END)
    both = np.all(np.isfinite(A), 1) & np.all(np.isfinite(B), 1)
    p, q, cl = A[both], B[both], np.asarray(clone)[both]

    def cwt(c):
        _, inv, cnt = np.unique(c, return_inverse=True, return_counts=True)
        return 1.0 / cnt[inv]
    ref = p * w_k / (p * w_k).sum(1, keepdims=True)
    j = int(np.argmax((cwt(cl)[:, None] * np.abs(ref - p)).sum(0)))
    use = np.abs(ref[:, j] - p[:, j]) > 0.01
    rs = p.sum(1)
    w = cwt(cl[use])
    part = (w * np.abs(p[use, j] / rs[use] - p[use, j])).sum() / (w * np.abs(ref[use, j] - p[use, j])).sum()
    ref2 = p * w_k * rs[:, None] / (p * w_k).sum(1, keepdims=True)
    j2 = int(np.argmax((cwt(cl)[:, None] * np.abs(ref2 - p)).sum(0)))
    d2 = ref2[:, j2] - p[:, j2]
    u2 = np.abs(d2) > 0.01
    w2 = cwt(cl[u2])
    idx2 = (w2 * np.sign(d2[u2]) * (q[u2, j2] - p[u2, j2])).sum() / (w2 * np.abs(d2[u2])).sum()
    return dict(j=j, part=part, range=[rs[use].min(), rs[use].max()], idx2=idx2, j2=j2, use=use, u2=u2, d2=d2,
                rs=rs, cl=cl, both=both)


def seed16():
    rng = np.random.default_rng(16)
    sizes = rng.integers(1, 5, 18)
    clone = np.repeat(np.arange(len(sizes)), sizes)
    n = len(clone)
    A = rng.dirichlet(np.ones(3), n) * rng.uniform(0.6, 1.4, (n, 1))
    A[rng.random(n) < 0.2, 0] = 0.002                      # cells with almost no share of Neu
    B = np.clip(A + 0.05 * rng.normal(size=A.shape), 1e-3, None)
    B[rng.random(n) < 0.1] = np.nan                         # cells not covered on the mixing input
    return A, B, clone, (35, 90, 100)


def test_rows_as_returned_each_over_its_own_cells():
    """Rows summing from 0.22 to 1.30 (PBA's, returned as is), clones of one to four cells, some covered cells outside
    the index's cells: the part of the denominator and the row-sum range over the index's cells with their clone
    weights; the index with the row sum kept on its own fate (here not the protocol's), over the cells whose change
    exceeds 0.01, clone-weighted (faults: the part over every covered cell, or unweighted; the range over every covered
    cell; the fate not chosen again; the index unweighted or without the threshold; Palantir alone given the beside)."""
    A, B, clone, counts = seed16()
    h = reading7_by_hand(A, B, clone, counts)
    rs_all = h['rs']
    assert (~h['use']).any() and [rs_all.min(), rs_all.max()] != h['range']           # preconditions
    assert len(set(np.unique(h['cl'][h['use']], return_counts=True)[1])) > 1
    assert h['j2'] != h['j'] and ((np.abs(h['d2']) > 0) & ~h['u2']).any()
    with tempfile.TemporaryDirectory() as tmp:
        D = MR.build(tmp, A, B, counts, clone)[0]
        r = SC.mixing_draw(D, MR.TAG, 'pba')
    x = r['rows_as_returned']
    assert r['fate'] == MR.ENDS[h['j']]
    assert np.isclose(x['row_sum_part_of_the_denominator'], h['part'], rtol=1e-12, atol=0)
    assert np.allclose(x['row_sum_range'], h['range'], rtol=1e-14, atol=0)
    assert x['fate_with_the_row_sum_kept'] == MR.ENDS[h['j2']]
    assert np.isclose(x['index_with_the_row_sum_kept'], h['idx2'], rtol=1e-12, atol=0)


@pytest.mark.parametrize('tool', ['cellrank', 'stemnet', 'pba', 'palantir'])
def test_rows_as_returned_for_every_such_entrant(tool):
    """The beside for each entrant whose rows are returned as is (section 3.7: CellRank, Palantir, PBA, STEMNET),
    and for none other (fault: Palantir alone)."""
    A, B, clone, counts = seed16()
    with tempfile.TemporaryDirectory() as tmp:
        D = MR.build(tmp, A, B, counts, clone, tool=tool)[0]
        r = SC.mixing_draw(D, MR.TAG, tool)
    assert 'rows_as_returned' in r and r['rows_as_returned']['row_sum_part_of_the_denominator'] is not None


def test_rows_as_returned_threshold_strict():
    """test_P06's one cell whose reference change is 0.01 exactly (in floating point): it is not among the index's
    cells (the index undefined), so the beside has no part of the denominator and no row-sum range, and the index with
    the row sum kept (the same reference: the row sums to 1) is undefined too (faults: the index's cells taken at
    >= 0.01; the index with the row sum kept without the threshold)."""
    w = MR.wk((50, 100, 100))
    p0 = 0.505 - np.sqrt(0.235025)
    A = None
    for k in range(-20000, 20000):
        p = p0 + k * np.spacing(p0)
        X = np.array([[p, (1 - p) / 2, (1 - p) / 2]])
        if abs((S.mixing_reference(X, w) - X)[0, 0]) == 0.01:
            A = X
            break
    assert A is not None, 'no share found whose reference change is 0.01 exactly'
    B = A + np.array([[-0.005, 0.0025, 0.0025]])
    with tempfile.TemporaryDirectory() as tmp:
        D = MR.build(tmp, A, B, (50, 100, 100), np.arange(1))[0]
        r = SC.mixing_draw(D, MR.TAG, 'pba')
    x = r['rows_as_returned']
    assert r['fate'] == 'Neu' and r['mixing_index'] is None
    assert x['row_sum_part_of_the_denominator'] is None and x['row_sum_range'] is None
    assert x['index_with_the_row_sum_kept'] is None


def test_block_counts_the_draws():
    """Two draws of one entrant (Palantir at 0.5) in each of which the choice over every scored cell with a reference
    differs from the fate chosen over the cells covered in both: the block counts two draws and names both (fault: the
    entrants with a differing draw counted, one)."""
    with tempfile.TemporaryDirectory() as tmp:
        t = MX.tree(tmp, seed=5)
        A_file = np.tile([1 / 3, 1 / 3, 1 / 3], (t['n'], 1))
        A_file[t['rows'][:60]] = [0.9, 0.05, 0.05]
        A_file[t['rows'][60:]] = np.array([0.05, 0.9, 0.05]) * 0.9
        TC.write_run(os.path.join(tmp, 'defaults'), 'palantir', 'finished', A_file, MX.ENDS)
        D = MX.dataset(tmp, t)
        rng = np.random.default_rng(3)
        for s in (0, 1):
            tag = f'mix_0.5_{s}@pca'
            ix = MX.ends_thinned(t, tmp, tag, {MX.ENDS[0]: 0.3, MX.ENDS[1]: 0.6}, seed=s)
            B = np.clip(A_file + 0.03 * rng.normal(size=A_file.shape), 1e-3, None)[ix]
            B[np.isin(ix, t['rows'][:60])] = np.nan              # the cells leaning to the first end not covered
            TC.write_run(os.path.join(tmp, 'runs', tag), 'palantir', 'finished', B, MX.ENDS)
        d = [SC.mixing_draw(D, f'mix_0.5_{s}@pca', 'palantir') for s in (0, 1)]
        assert all(x['fate_differs'] for x in d)                               # precondition
        b = SC.mixing_block(D, t['snap'], t['rows'], t['clone'])
    c = b['fate_choice_over_cells_with_a_reference_differs']
    assert c['draws'] == 2 and sorted(x[2] for x in c['which']) == ['mix_0.5_0@pca', 'mix_0.5_1@pca']


def test_fate_beside_weights_over_the_cells_with_a_reference():
    """Clone 0 holds ten of the population's cells, nine without an estimate at the defaults; its one cell with an
    estimate weighs 1 among the cells with a reference (1/10 if its clone's cells without one were counted), and
    with it the choice beside, as the fate chosen, is Ery; at 1/10 the two one-cell clones would make it Mono
    (fault: the weights over the population's cells, those without a reference included)."""
    A = np.array([[np.nan] * 3] * 9 + [[0.39, 0.09, 0.52]] + [[0.2, 0.67, 0.13]] * 2)
    clone = np.array([0] * 10 + [1, 2])
    counts = (60, 80, 30)
    w = MR.wk(counts)
    ok = np.all(np.isfinite(A), 1)
    d = np.abs(S.mixing_reference(A[ok], w) - A[ok])
    right = int(np.argmax((MR.S.clone_weights(clone[ok])[:, None] * d).sum(0)))
    wrong = int(np.argmax((MR.S.clone_weights(clone)[ok][:, None] * d).sum(0)))
    assert right == 2 and wrong == 1                                                    # precondition
    with tempfile.TemporaryDirectory() as tmp:
        D = MR.build(tmp, A, MR.noisy(np.nan_to_num(A, nan=1 / 3), 4), counts, clone)[0]
        r = SC.mixing_draw(D, MR.TAG, 'pba')
    assert r['fate_over_cells_with_a_reference'] == 'Ery' == r['fate'] and r['fate_differs'] is False


def test_media_left_out_with_their_counts(monkeypatch):
    """A medium that enters no estimate is printed with its analysed clones and its fates (section 2.5: "printed with
    their counts"; fault: the reason alone)."""
    rng = np.random.default_rng(8)
    n = 120
    rows = np.arange(n)
    keys = [f'c{i // 2}' for i in range(n)]
    T = {m: a_medium(rng, rows, keys, ['Ba', 'Er', 'Mo', 'Neu']) for m in SC.MEDIA}
    T['Epo'] = dict(T['Epo'], scored_clones=47)
    T['SCF'] = dict(T['SCF'], scored_clones=33, ends=['Ba', 'Er', 'Mo'])
    P = {m: rng.dirichlet(np.ones(4), n) for m in SC.MEDIA}
    with tempfile.TemporaryDirectory() as tmp:
        out = block(monkeypatch, tmp, T, P, entrants=('scrl',))
    assert '47 analysed clones' in out['media_out']['Epo'] and '4 fates' in out['media_out']['Epo']
    assert '33 analysed clones' in out['media_out']['SCF'] and '3 fates' in out['media_out']['SCF']
