"""What each score function does with a share above 1 (the coordinating session's request (e) of 2026-11-28, before
it decides anything on such values; Palantir's fallback in the native arm returns rows summing to up to 6.05 on B6).
Planted tests, one for each function that reads shares, recording the frozen code's behaviour; nothing is changed.
No function clips a share to [0, 1] or leaves one out for lying outside it:
- the calibration (section 5.6): the reliability curve's ten bins are bins of equal weight in the order of the
  predicted share, not intervals of [0, 1], so a share above 1 (or below 0) falls in the top (bottom) bin and moves
  its mean predicted share above 1 (below 0); none falls out. The pooled slope and the per-fate slope and intercept
  take the value with its full leverage;
- the Brier score (sections 5.1 to 5.3; every skill), squared, with no clip;
- Spearman's correlation per fate (section 5.5): by rank only, the magnitude does not enter;
- the neutrophil-or-monocyte task (section 5.5): p_Neu / (p_Neu + p_Mono), the same for a row and for that row times 6;
- claim 2's quantities (section 5.7: Cov(p, y), c_ref, the spread ratio, b): linear and quadratic in the value;
- the change, the spread and the scale-free change (section 6.1): total variation, with no clip, so above 1 possible;
- the response index (section 6.3): the abundance reference f p / (1 - (1 - f) p) is infinite at p = 1 / (1 - f) and
  negative beyond it (f = 0.5: p = 2, inf; p = 3, -3), and one such cell drives the index to 0;
- the mixing ratio's index (section 6.3): its reference divides each row by its sum, so a row summing to 6 has the
  reference of that row over 6, and its reference change, measured from the row as returned, is large in every fate;
- claim 3's cytokine slope (section 9.3): the change of shares enters linearly.
Usage  env/matrix/bin/python -I -W ignore benchmark/tests/test_shares_above_one.py
"""
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'benchmark'))
sys.path.insert(0, os.path.join(ROOT, 'benchmark', 'stageb'))
import scores as S  # noqa: E402
import score_dryrun as SD  # noqa: E402


def test_reliability_bins_keep_every_value():
    p = np.array([[0.0], [0.1], [0.2], [0.3], [0.4], [0.5], [0.6], [0.7], [0.8], [1.6]])
    y = np.linspace(0, 1, 10)[:, None]
    curve = S.reliability(p, y, bins=10)[0]
    assert sum(b[2] for b in curve) == 10 and len(curve) == 10            # every cell in a bin, none left out
    assert abs(curve[-1][0] - 1.6) < 1e-12                                 # the top bin's mean share above 1
    curve5 = S.reliability(p, y, bins=5)[0]
    assert sum(b[2] for b in curve5) == 10 and abs(curve5[-1][0] - 1.2) < 1e-12   # (0.8 + 1.6) / 2
    q = p.copy()
    q[0, 0] = -0.4
    assert abs(S.reliability(q, y, bins=10)[0][0][0] + 0.4) < 1e-12        # below 0: the bottom bin
    w = np.array([1, 1, 1, 1, 1, 1, 1, 1, 1, 3.0])                         # weighted bins: the same rule
    cw = S.reliability(p, y, bins=10, w=w)[0]
    assert abs(sum(b[3] for b in cw) - w.sum()) < 1e-12 and abs(cw[-1][0] - 1.6) < 1e-12


def test_calibration_slopes_take_the_value_whole():
    p = np.array([[0.1, 0.9], [0.2, 0.8], [0.3, 0.7], [4.0, 0.6]])         # 4.0 in place of 0.4
    y = np.array([[0.1, 0.9], [0.2, 0.8], [0.3, 0.7], [0.4, 0.6]])
    pc, yc = p - p.mean(0), y - y.mean(0)
    assert abs(S.calibration_slope(p, y) - (pc * yc).sum() / (pc * pc).sum()) < 1e-12
    clipped = np.minimum(p, 1.0)
    cc = clipped - clipped.mean(0)
    assert abs(S.calibration_slope(p, y) - (cc * yc).sum() / (cc * cc).sum()) > 0.1   # not clipped to 1
    by = SD.calibration_by_fate(p, y, ['A', 'B'])
    b0, a0 = np.polyfit(p[:, 0], y[:, 0], 1)                               # the ordinary slope with the value whole
    assert abs(by['A']['slope'] - b0) < 1e-12 and abs(by['A']['intercept'] - a0) < 1e-12


def test_brier_squared_unclipped():
    assert S.brier(np.array([[6.0, 0.0, 0.0]]), np.array([[1.0, 0.0, 0.0]]))[0] == 25.0
    assert S.brier(np.array([[1.2, 0.0]]), np.array([[1.0, 0.0]]))[0] == (1.2 - 1.0) ** 2
    counts = np.array([[3.0, 1.0]])
    corrected, raw = S.corrected_brier(np.array([[6.0, 0.0]]), counts)
    assert raw[0] == (6 - 0.75) ** 2 + 0.25 ** 2 and corrected[0] == raw[0] - S.correction_pooled(
        counts / counts.sum(1, keepdims=True), counts.sum(1))[0]


def test_spearman_by_rank_only():
    rng = np.random.default_rng(0)
    y = rng.random((30, 2))
    p = rng.random((30, 2))
    q = p.copy()
    q[np.argmax(p[:, 0]), 0] = 6.0                                         # the largest share made 6: its rank stays
    assert SD.spearman_macro(p, y) == SD.spearman_macro(q, y)


def test_neutrophil_or_monocyte_ratio():
    rng = np.random.default_rng(1)
    n = 40
    P = rng.dirichlet([1, 1, 1], n)
    counts = rng.integers(1, 6, (n, 3)).astype(float)
    Q = P.copy()
    Q[:10] *= 6.0                                                          # rows summing to 6, the same proportions
    ends = ['Neutrophil', 'Monocyte', 'Other']
    early = np.zeros(n, bool)
    early[:20] = True
    a, b = SD.neu_mono_block(P, counts, ends, early), SD.neu_mono_block(Q, counts, ends, early)
    for part in ('scored', 'earliest_third'):                              # the same to rounding (6a / (6a + 6b))
        assert a[part]['cells'] == b[part]['cells'] and a[part]['clones'] == b[part]['clones']
        assert abs(a[part]['pearson'] - b[part]['pearson']) < 1e-12 and abs(a[part]['auroc'] - b[part]['auroc']) < 1e-12


def test_claim2_quantities_linear_and_quadratic():
    p = np.array([[0.1, 0.9], [0.2, 0.8], [0.3, 0.7], [4.0, 0.6]])
    y = np.array([[0.1, 0.9], [0.3, 0.7], [0.2, 0.8], [0.4, 0.6]])
    m = np.array([[0.2, 0.8], [0.25, 0.75], [0.3, 0.7], [0.35, 0.65]])
    cov_py, c_ref, sd_ratio, cov_my, b = SD.c2_quantities(p, y, m)
    pc, yc, mc = p - p.mean(0), y - y.mean(0), m - m.mean(0)
    W = len(p)
    assert abs(cov_py - (pc * yc).sum() / W) < 1e-12 and abs(cov_my - (mc * yc).sum() / W) < 1e-12
    assert abs(c_ref - cov_py / cov_my) < 1e-12
    assert abs(sd_ratio - np.sqrt((pc * pc).sum() / (mc * mc).sum())) < 1e-12
    assert abs(b - cov_py / ((pc * pc).sum() / W)) < 1e-12
    assert abs(S.c_ref(p, y, m) - c_ref) < 1e-12


def test_change_and_spread_unclipped():
    a = np.array([[6.0, 0.0], [1.0, 0.0]])
    b = np.array([[1.0, 0.0], [1.0, 0.0]])
    assert S.tv(a, b)[0] == 2.5 and S.tv(a, b)[1] == 0.0                   # a total variation above 1
    assert S.spread(a) == 1.25                                             # each row 0.5 |row - mean row| = 1.25


def test_response_index_reference_above_one():
    f = 0.5
    with np.errstate(divide='ignore', invalid='ignore'):
        ref = S.abundance_reference(np.array([0.5, 1.0, 1.5, 2.0, 3.0]), f)
    assert abs(ref[0] - 1 / 3) < 1e-12 and ref[1] == 1.0 and abs(ref[2] - 3.0) < 1e-12
    assert np.isinf(ref[3]) and abs(ref[4] + 3.0) < 1e-12                  # infinite at 1 / (1 - f), negative beyond
    before, after = np.array([0.5, 0.6]), np.array([0.4, 0.5])
    with np.errstate(divide='ignore', invalid='ignore'):
        r_ok = S.response_index(before, after, S.abundance_reference(before, f))
        b2, a2 = np.array([0.5, 2.0]), np.array([0.4, 1.0])
        r_bad = S.response_index(b2, a2, S.abundance_reference(b2, f))
    assert np.isfinite(r_ok) and r_ok > 0
    assert r_bad == 0.0                                                    # one cell at p = 2: the index is 0


def test_mixing_reference_divides_each_row_by_its_sum():
    kept = np.array([1.0, 0.5])
    p = np.array([[0.5, 0.5], [3.0, 3.0]])                                 # the second row sums to 6
    ref = S.mixing_reference(p, kept)
    assert np.allclose(ref[0], ref[1]) and np.allclose(ref[0], [2 / 3, 1 / 3])
    d_ref = ref - p
    assert np.allclose(d_ref[0], [1 / 6, -1 / 6]) and np.allclose(d_ref[1], [2 / 3 - 3, 1 / 3 - 3])
    idx, j = S.mixing_response_index(p, p, kept)                           # unchanged shares: index 0
    assert j == 1 and abs(idx) < 1e-12                                     # the fate with the largest change: the
    # second, its reference change led by the row summing to 6


def test_cytokine_slope_linear_in_the_change():
    p_a = np.array([[0.5, 0.5], [0.2, 0.8], [3.0, 0.0]])                   # a share of 3 in medium a
    p_b = np.array([[0.6, 0.4], [0.3, 0.7], [1.0, 0.0]])
    counts_a = np.array([[50.0, 50.0], [20.0, 80.0], [80.0, 20.0]])        # 100 later cells a clone: the corrected
    counts_b = np.array([[90.0, 10.0], [60.0, 40.0], [30.0, 70.0]])        # denominator is above 0
    r = S.cytokine_slope(p_a, p_b, counts_a, counts_b)
    y_a, y_b = counts_a / 100.0, counts_b / 100.0
    dp, dy = p_b - p_a, y_b - y_a
    v = S.correction_pooled(y_a, counts_a.sum(1)) + S.correction_pooled(y_b, counts_b.sum(1))
    assert (dy * dy).sum() - v.sum() > 0
    assert abs(r['slope'] - (dp * dy).sum() / ((dy * dy).sum() - v.sum())) < 1e-12   # dp of the share 3 as is
    assert abs(r['slope_uncorrected'] - (dp * dy).sum() / (dy * dy).sum()) < 1e-12


if __name__ == '__main__':
    for t in (test_reliability_bins_keep_every_value, test_calibration_slopes_take_the_value_whole,
              test_brier_squared_unclipped, test_spearman_by_rank_only, test_neutrophil_or_monocyte_ratio,
              test_claim2_quantities_linear_and_quadratic, test_change_and_spread_unclipped,
              test_response_index_reference_above_one, test_mixing_reference_divides_each_row_by_its_sum,
              test_cytokine_slope_linear_in_the_change):
        t()
        print('ok ', t.__name__, flush=True)
