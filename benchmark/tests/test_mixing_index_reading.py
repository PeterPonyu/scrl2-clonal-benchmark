"""The mixing ratio's index: the probe tests of its independent reading (2026-11-29; the reading's own tests, adopted
whole), each passing on the code and failing on a fault planted in it that benchmark/tests/test_mixing_index.py and
score_check's mixing_culture let pass: the fate chosen with clone weights and over the cells covered in both runs, with
no threshold (the reading of section 6.3's "over the scored cells" that stage C's counts.py made; to change with any
ruling of it), the population mask on a snapshot whose full_cell is not the identity, the strict 0.01, the signed index
with mixed signs, shares above 1 kept as returned (deviation 8), a draw covering exactly half kept, perturb.py's twelve
tags found, rule 1 on each side by its own runs. Synthetic files in a temporary folder only."""
import json
import os
import sys
import tempfile

import numpy as np
import pandas as pd

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'benchmark', 'confirm'))
sys.path.insert(0, os.path.join(ROOT, 'benchmark', 'tests'))
import score as SC  # noqa: E402
import scores as S  # noqa: E402
import test_confirm_score as TC  # noqa: E402

ENDS = ['Neu', 'Mono', 'Ery']
N_END = 100                                   # cells per end population in the snapshot
TAG = 'mix_0.5_0@pca'


def build(tmp, A_sc, B_sc, kept_counts, clone, cohorts=None, tool='pba', tag=TAG, full_offset=0, extra_runs=(),
          ends=ENDS, nan_cols_default=()):
    """A snapshot: the scored cells (shares A_sc at the defaults, B_sc on the mixing input; NaN rows allowed) and
    N_END unscored cells per end; a mixing input keeping every cell, whose manifest gives kept_counts end cells (so
    w_k = kept_counts / N_END). extra_runs: (side 'A' or 'B', name, verdict, scored shares) written beside.
    nan_cols_default: columns of the default run on the snapshot left NaN for every cell (an end not estimated)."""
    n_sc, K = A_sc.shape
    cohorts = ['A'] * n_sc if cohorts is None else list(cohorts)
    end = [''] * n_sc + [e for e in ends for _ in range(N_END)]
    coh = cohorts + ['LK'] * (len(ends) * N_END)
    n = len(end)
    full = full_offset + np.arange(n)[::-1] if full_offset else np.arange(n)
    snap = os.path.join(tmp, 'snapshot')
    inp = os.path.join(tmp, 'perturbed', tag)
    for d in (snap, inp):
        os.makedirs(d)
        pd.DataFrame(dict(cell=np.arange(n), full_cell=full, end=end, cohort=coh)).to_csv(os.path.join(d, 'obs.csv'),
                                                                                        index=False)
    with open(os.path.join(inp, 'manifest.json'), 'w') as fh:
        json.dump(dict(end_cells={e: int(k) for e, k in zip(ends, kept_counts)}, mix_thinned_population='Lin-Kit'), fh)
    fill = np.tile(np.ones(K) / K, (n - n_sc, 1))

    def whole(Psc, nan_cols=()):
        X = np.vstack([Psc, fill])
        for c in nan_cols:
            X[:, c] = np.nan
        return X
    TC.write_run(os.path.join(tmp, 'defaults'), tool, 'finished', whole(A_sc, nan_cols_default), ends)
    TC.write_run(os.path.join(tmp, 'runs', tag), tool, 'finished', whole(B_sc), ends)
    for side, name, verdict, Psc in extra_runs:
        TC.write_run(os.path.join(tmp, 'defaults') if side == 'A' else os.path.join(tmp, 'runs', tag), name, verdict,
                     whole(Psc), ends)
    rows = full[:n_sc]
    D = SC.Dataset(snap, os.path.join(tmp, 'defaults'), os.path.join(tmp, 'perturbed'), os.path.join(tmp, 'runs'),
                   rows, np.asarray(clone), ends)
    return D, snap, rows, whole


def wk(counts):
    return np.array(counts) / float(N_END)


def hand(A, B, w, clone):
    """Section 6.3 written out: the reference, the fate with the largest clone-weighted sum of |p' - p| over the rows,
    the signed index over the cells whose reference change exceeds 0.01, clone weights among them."""
    ref = A * w[None, :]
    ref = ref / ref.sum(1, keepdims=True)
    d = ref - A
    cw = S.clone_weights(clone)
    j = int(np.argmax((cw[:, None] * np.abs(d)).sum(0)))
    u = np.abs(d[:, j]) > 0.01
    if not u.any():
        return None, j
    ww = S.clone_weights(np.asarray(clone)[u])
    return float((ww * np.sign(d[u, j]) * (B[u, j] - A[u, j])).sum() / (ww * np.abs(d[u, j])).sum()), j


def noisy(A, seed, sd=0.03):
    return np.clip(A + sd * np.random.default_rng(seed).normal(size=A.shape), 1e-3, None)


def test_P02_fate_clone_weighted():
    """One clone of 20 cells changing most on Neu, ten one-cell clones changing most on Ery: clone-weighted, Ery."""
    A = np.array([[0.6, 0.2, 0.2]] * 20 + [[0.05, 0.25, 0.7]] * 10)
    clone = np.array([0] * 20 + list(range(1, 11)))
    counts = (50, 80, 100)
    B = noisy(A, 1)
    d = np.abs(S.mixing_reference(A, wk(counts)) - A)
    assert int(np.argmax(d.sum(0))) != int(np.argmax((S.clone_weights(clone)[:, None] * d).sum(0)))   # precondition
    with tempfile.TemporaryDirectory() as tmp:
        D = build(tmp, A, B, counts, clone)[0]
        r = SC.mixing_draw(D, TAG, 'pba')
    want, j = hand(A, B, wk(counts), clone)
    assert r['fate'] == ENDS[j] == 'Ery' and np.isclose(r['mixing_index'], want, rtol=1e-12)


def test_P03_fate_over_cells_covered_in_both():
    """20 cells not covered on the mixing input would make Neu the fate; over the 22 cells covered in both it is Ery
    (coverage 22/42, above one half)."""
    A = np.array([[0.6, 0.2, 0.2]] * 20 + [[0.05, 0.25, 0.7]] * 22)
    clone = np.arange(42)
    counts = (40, 80, 100)
    B = noisy(A, 2)
    B[:20] = np.nan
    d = np.abs(S.mixing_reference(A, wk(counts)) - A)
    assert int(np.argmax(d.sum(0))) != int(np.argmax(d[20:].sum(0)))    # precondition
    with tempfile.TemporaryDirectory() as tmp:
        D = build(tmp, A, B, counts, clone)[0]
        r = SC.mixing_draw(D, TAG, 'pba')
    want, j = hand(A[20:], B[20:], wk(counts), clone[20:])
    assert r['fate'] == ENDS[j] == 'Ery' and np.isclose(r['mixing_index'], want, rtol=1e-12)
    assert np.isclose(r['covered_in_both'], 22 / 42)


def test_P13c_fate_sum_without_threshold():
    """Four ends. 100 cells split between Neu (kept 0.98) and Mono (kept 1), each changing by 0.005, below 0.01; two
    cells split between Ery (kept 0.5) and Baso (kept 1), changing by 0.167. The sum over every covered cell gives
    Neu or Mono (whose index is then undefined: no cell above 0.01 there); the sums over the cells above 0.01 alone
    would give Ery or Baso, with an index."""
    ends4 = ['Neu', 'Mono', 'Ery', 'Baso']
    A = np.array([[0.5, 0.5, 0.0, 0.0]] * 100 + [[0.0, 0.0, 0.5, 0.5]] * 2)
    counts = (98, 100, 50, 100)
    clone = np.arange(len(A))
    B = noisy(A, 3)
    d = np.abs(S.mixing_reference(A, wk(counts)) - A)
    assert int(np.argmax(d.sum(0))) in (0, 1) and int(np.argmax(np.where(d > 0.01, d, 0).sum(0))) in (2, 3)
    with tempfile.TemporaryDirectory() as tmp:
        D = build(tmp, A, B, counts, clone, ends=ends4)[0]
        r = SC.mixing_draw(D, TAG, 'pba')
    want, j = hand(A, B, wk(counts), clone)
    assert want is None and r['fate'] == ends4[j] and r['mixing_index'] is None


def test_P05a_P20_population_mask():
    """mixing_cells: a scored cell of the thinned population (cohort LK) is not the population's, and each row's
    cohort is read at its position in the snapshot (full_cell not the identity)."""
    A = np.full((6, 3), 1 / 3)
    with tempfile.TemporaryDirectory() as tmp:
        _, snap, rows, _ = build(tmp, A, A, (50, 100, 100), np.arange(6), cohorts=['A', 'LK', 'B', 'A', 'LK', 'B'],
                                 full_offset=1000)
        cells = SC.mixing_cells(snap, rows, 'Lin-Kit')
    assert cells.tolist() == [True, False, True, True, False, True]


def test_P06_threshold_strict():
    """A cell whose reference change is 0.01 exactly (in floating point) is not used: the index is undefined."""
    w = wk((50, 100, 100))
    p0 = 0.505 - np.sqrt(0.235025)          # 0.5 p (1 - p) = 0.01 (1 - p / 2): |p' - p| = 0.01 on Neu at w = (0.5, 1, 1)
    found = None
    for k in range(-20000, 20000):
        p = p0 + k * np.spacing(p0)
        A = np.array([[p, (1 - p) / 2, (1 - p) / 2]])
        d = S.mixing_reference(A, w) - A
        if abs(d[0, 0]) == 0.01:
            found = A
            break
    assert found is not None, 'no share found whose reference change is 0.01 exactly'
    A = found
    B = A + np.array([[-0.005, 0.0025, 0.0025]])
    with tempfile.TemporaryDirectory() as tmp:
        D = build(tmp, A, B, (50, 100, 100), np.arange(1))[0]
        r = SC.mixing_draw(D, TAG, 'pba')
    assert r['fate'] == 'Neu' and r['mixing_index'] is None


def test_P07b_signed_index_with_mixed_signs():
    """Mono (kept 0.75, between Neu's 0.5 and Ery's 1) changes up in cells without Ery and down in cells without Neu,
    and has the largest sum of |p' - p|; only the first group follows the reference: the signed index is sum |d| over
    the first group over sum |d| over both (0.583), not the ratio of the signed sums (3.5)."""
    A = np.array([[0.5, 0.5, 0.0]] * 10 + [[0.0, 0.5, 0.5]] * 10)
    counts = (50, 75, 100)
    ref = S.mixing_reference(A, wk(counts))
    B = np.vstack([ref[:10], A[10:]])
    clone = np.arange(20)
    with tempfile.TemporaryDirectory() as tmp:
        D = build(tmp, A, B, counts, clone)[0]
        r = SC.mixing_draw(D, TAG, 'pba')
    d = ref[:, 1] - A[:, 1]
    assert r['fate'] == 'Mono'
    assert np.isclose(r['mixing_index'], np.abs(d[:10]).sum() / np.abs(d).sum(), rtol=1e-12)
    assert not np.isclose(r['mixing_index'], d[:10].sum() / d.sum())                          # precondition


def test_P18_shares_as_returned_in_the_index():
    """Covered scored cells with a share above 1, and a row summing to 1.3, enter the mixing index as returned
    (deviation 8): the index equals the computation over every covered cell."""
    A = np.random.default_rng(4).dirichlet(np.ones(3) * 2, 30)
    A[0] = [1.2, 0.3, 0.1]
    A[1] = [0.1, 1.15, 0.05]
    A[2] *= 1.3
    B = noisy(A, 5, 0.05)
    counts = (50, 80, 100)
    clone = np.arange(30) // 2
    with tempfile.TemporaryDirectory() as tmp:
        D = build(tmp, A, B, counts, clone)[0]
        r = SC.mixing_draw(D, TAG, 'pba')
    want, j = hand(A, B, wk(counts), clone)
    assert r['fate'] == ENDS[j] and np.isclose(r['mixing_index'], want, rtol=1e-12)
    assert r['covered_in_both'] == 1.0


def test_P21_coverage_exactly_half_kept():
    """A draw covering exactly half of the scored cells it keeps is kept (section 6.1: fewer than half is left out)."""
    A = np.random.default_rng(6).dirichlet(np.ones(3) * 2, 20)
    B = noisy(A, 7, 0.05)
    B[:10] = np.nan
    with tempfile.TemporaryDirectory() as tmp:
        D, _, _, whole = build(tmp, A, B, (50, 80, 100), np.arange(20), tag='mix_0.1_0@pca')
        for s in (1, 2):
            tg = f'mix_0.1_{s}@pca'
            os.symlink(os.path.join(tmp, 'perturbed', 'mix_0.1_0@pca'), os.path.join(tmp, 'perturbed', tg))
            TC.write_run(os.path.join(tmp, 'runs', tg), 'pba', 'finished', whole(np.where(np.isnan(B), A, B)), ENDS)
        out = SC.mixing_index(D, fractions=(0.1,), entrants=('pba',))['pba']['0.1']
    assert out['draws'][0]['covered_in_both'] == 0.5 and out['per_draw'][0] is not None


def test_P09b_P10_tags_are_perturb_pys():
    """mixing_index looks up exactly perturb.py's twelve mixing inputs (its tag() of mixing_specs()): three draws per
    fraction, every one found."""
    import perturb as PT
    A = np.random.default_rng(8).dirichlet(np.ones(3) * 2, 12)
    B = noisy(A, 9, 0.05)
    tags = [PT.tag(s) for s in PT.mixing_specs()]
    with tempfile.TemporaryDirectory() as tmp:
        D, _, _, whole = build(tmp, A, B, (50, 80, 100), np.arange(12), tag=tags[0])
        for tg in tags[1:]:
            os.symlink(os.path.join(tmp, 'perturbed', tags[0]), os.path.join(tmp, 'perturbed', tg))
            TC.write_run(os.path.join(tmp, 'runs', tg), 'pba', 'finished', whole(B), ENDS)
        out = SC.mixing_index(D, entrants=('pba',))['pba']
    assert sorted(out) == sorted(str(f) for f in PT.MIX_FRACTIONS)
    for f, rec in out.items():
        assert [d['perturbation'] for d in rec['draws']] == [t for t in tags if t.startswith(f'mix_{f}_')]
        assert not rec['left_out'] and len(rec['per_draw']) == 3


def _palantir_tree(tmp, snap_default_ok):
    """Palantir with its fallback made on both sides; on the mixing input the default estimates every end; on the
    snapshot it does too, or estimates no share of Ery for any cell (rule 3: the fallback stands)."""
    rng = np.random.default_rng(10)
    A = rng.dirichlet(np.ones(3) * 2, 20)
    Af = rng.dirichlet(np.ones(3) * 2, 20)                 # the fallback's shares: other numbers
    B = noisy(A, 11, 0.05)
    Bf = noisy(Af, 12, 0.05)
    D = build(tmp, A, B, (50, 80, 100), np.arange(20), tool='palantir',
              extra_runs=[('A', 'palantir_fallback', 'finished', Af), ('B', 'palantir_fallback', 'finished', Bf)],
              nan_cols_default=() if snap_default_ok else (2,))[0]
    return D, A, Af, B, Bf


def test_P12_remedy_only_where_rule_1_gives_it():
    """Palantir's default finished with every end on both sides: its fallback, made, is read on neither side."""
    with tempfile.TemporaryDirectory() as tmp:
        D, A, Af, B, Bf = _palantir_tree(tmp, True)
        r = SC.mixing_draw(D, TAG, 'palantir')
    assert r['run_all'] == 'palantir' and r['run_perturbed'] == 'palantir'
    want, _ = hand(A, B, wk((50, 80, 100)), np.arange(20))
    assert np.isclose(r['mixing_index'], want, rtol=1e-12)


def test_P12b_each_side_its_own_rule_1():
    """On the snapshot Palantir's default estimates no Ery (rule 3: its fallback stands); on the mixing input its
    default estimates every end: the mixing side reads its default, not the fallback made there."""
    with tempfile.TemporaryDirectory() as tmp:
        D, A, Af, B, Bf = _palantir_tree(tmp, False)
        r = SC.mixing_draw(D, TAG, 'palantir')
    assert r['run_all'] == 'palantir_fallback' and r['run_perturbed'] == 'palantir'
    want, _ = hand(Af, B, wk((50, 80, 100)), np.arange(20))
    assert np.isclose(r['mixing_index'], want, rtol=1e-12)
