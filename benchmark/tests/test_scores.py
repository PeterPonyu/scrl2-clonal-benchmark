"""Known-answer tests of benchmark/scores.py (stage B, item 2 of plan section 8). Synthetic numbers only.

Usage  <python> -I benchmark/tests/test_scores.py      (prints each check; exits 1 on a failure)
"""
import itertools
import os
import sys
from math import factorial

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
import scores as S  # noqa: E402

FAIL = []


def check(name, ok, detail=''):
    print(f"{'ok  ' if ok else 'FAIL'} {name} {detail}")
    if not ok:
        FAIL.append(name)


def exact_expectation_pooled(p, pi, n):
    """E[corrected Brier] under Multinomial(n, pi), by enumerating every outcome."""
    K = len(pi)
    e = 0.0
    for c in itertools.product(range(n + 1), repeat=K):
        if sum(c) != n:
            continue
        c = np.array(c, float)
        prob = factorial(n) / np.prod([factorial(int(x)) for x in c]) * np.prod(pi ** c)
        y = c / n
        e += prob * (((p - y) ** 2).sum() - (y * (1 - y)).sum() / (n - 1))
    return e


def test_pooled_exact():
    rng = np.random.default_rng(1)
    worst = 0.0
    for _ in range(200):
        K = rng.integers(2, 5)
        pi = rng.dirichlet(np.ones(K))
        p = rng.dirichlet(np.ones(K))
        for n in (2, 3, 6):
            worst = max(worst, abs(exact_expectation_pooled(p, pi, n) - ((p - pi) ** 2).sum()))
    check('pooled correction exactly unbiased (n = 2, 3, 6; K = 2-4)', worst < 1e-12, f'max error {worst:.1e}')


def test_strata():
    """Stratified sampling: the within-stratum correction is unbiased for sum_k (p_k - pi_k)^2 with
    pi = sum_s (n_s/n) pi_s; the pooled one over-corrects by n/(n-1) * sum_s (n_s/n)|pi_s - pi|^2 / n."""
    rng = np.random.default_rng(2)
    K, reps = 3, 200_000
    pis = [np.array([0.7, 0.2, 0.1]), np.array([0.1, 0.3, 0.6])]
    ns = [4, 6]
    n = sum(ns)
    pi = sum((m / n) * q for m, q in zip(ns, pis))
    p = np.array([0.3, 0.3, 0.4])
    c1 = rng.multinomial(ns[0], pis[0], size=reps)
    c2 = rng.multinomial(ns[1], pis[1], size=reps)
    counts = c1 + c2
    P = np.tile(p, (reps, 1))
    within, _ = S.corrected_brier(P, counts, {'a': c1, 'b': c2})
    pooled, _ = S.corrected_brier(P, counts)
    target = ((p - pi) ** 2).sum()
    between = sum((m / n) * ((q - pi) ** 2).sum() for m, q in zip(ns, pis)) / n
    se = within.std() / np.sqrt(reps)
    check('within-stratum correction unbiased', abs(within.mean() - target) < 4 * se,
          f'mean - target {within.mean() - target:+.5f} (se {se:.5f})')
    over = target - pooled.mean()
    check('pooled correction over-corrects by n/(n-1) x the between-stratum term',
          abs(over - n / (n - 1) * between) < 4 * pooled.std() / np.sqrt(reps),
          f'over {over:.5f} vs predicted {n / (n - 1) * between:.5f}')


def test_strata_single_cell_rows():
    c1 = np.array([[1, 0], [2, 1]])
    c2 = np.array([[3, 1], [0, 0]])
    out = S.correction_strata({'a': c1, 'b': c2})
    check('a stratum with one cell leaves the row without a correction (NaN)', np.isnan(out[0]) and np.isfinite(out[1]))


def test_slope_and_cref():
    rng = np.random.default_rng(3)
    N = 400_000
    m = rng.normal(size=N) * 0.1 + 0.5
    y1 = m + rng.normal(scale=0.08, size=N) + rng.normal(scale=0.07, size=N)
    Y = np.column_stack([y1, 1 - y1])
    c, lam = 0.5, 0.8
    p1 = 0.5 + c * (m - 0.5) + rng.normal(scale=0.03, size=N)
    mh1 = 0.5 + lam * (m - 0.5) + rng.normal(scale=0.02, size=N)
    P = np.column_stack([p1, 1 - p1])
    Mh = np.column_stack([mh1, 1 - mh1])
    var_m = 0.01
    b_expected = c * var_m / (c * c * var_m + 0.03 ** 2)
    b = S.calibration_slope(P, Y)
    check('calibration slope b = c Var(m) / (c^2 Var(m) + Var(nu))', abs(b - b_expected) < 0.02,
          f'b {b:.3f} vs {b_expected:.3f}')
    cr = S.c_ref(P, Y, Mh)
    check('c_ref = c / lambda', abs(cr - c / lam) < 0.02, f'{cr:.3f} vs {c / lam:.3f}')
    ideal = S.calibration_slope(np.column_stack([m, 1 - m]), Y)
    check('the ideal state reader has slope 1', abs(ideal - 1) < 0.02, f'{ideal:.3f}')


def test_readings():
    check('reading: later', S.c2_reading((0.1, 0.2), (0.3, 0.7), (0.4, 0.8), (0.2, 0.3)) == 'later')
    # Gate 3, S4: c_ref bounds c from above only, so reading 4 no longer says "earlier".
    check('reading: c_ref above 1: not later', S.c2_reading((0.1, 0.2), (1.2, 1.5), (1.1, 1.4), (0.2, 0.3))
          == 'c_ref above 1: not later')
    check('reading: wrong rather than late', S.c2_reading((0.1, 0.2), (0.3, 0.7), (1.1, 1.6), (0.2, 0.3))
          == 'wrong rather than late')
    check('reading: not readable (reference)', S.c2_reading((0.1, 0.2), (0.3, 0.7), (0.4, 0.8), (-0.1, 0.3))
          == 'not readable')
    check('reading: not readable (method)', S.c2_reading((-0.1, 0.2), (0.3, 0.7), (0.4, 0.8), (0.2, 0.3))
          == 'not readable')


def test_response_and_reference():
    p = np.array([0.2, 0.5, 0.8])
    f = 0.2
    ref = S.abundance_reference(p, f)
    direct = f * p / (f * p + 1 - p)
    check('abundance reference p\' = f p / (1 - (1 - f) p)', np.allclose(ref, direct))
    check('response index 1 for a full abundance follower', abs(S.response_index(p, ref, ref) - 1) < 1e-12)
    check('response index 0 for a method that does not move', S.response_index(p, p, ref) == 0)
    half = p + 0.5 * (ref - p)
    check('response index 0.5 for half the reference change', abs(S.response_index(p, half, ref) - 0.5) < 1e-12)


def test_tv_and_truth():
    P = np.array([[0.2, 0.8], [0.5, 0.5]])
    Q = np.array([[0.4, 0.6], [0.5, 0.5]])
    check('total variation', np.allclose(S.tv(P, Q), [0.2, 0.0]))
    clone = np.array([0, 0, 0, 1, 1, -1])
    label = np.array(['prog', 'A', 'B', 'prog', 'A', 'A'])
    later = np.array([False, True, True, False, True, True])
    counts, _ = S.clone_composition(clone, label, later, ['A', 'B'], np.array([0, 3]))
    check('clone composition counts later end-state cells of the clone only', (counts == [[1, 1], [1, 0]]).all())


def test_composition_keys():
    """The confirmation data's clones are keys (cohort|label, '' for none): the composition is the same as with the
    integer labels they stand for, per stratum too, and no key is read as an integer."""
    rng = np.random.default_rng(4)
    n = 400
    num = rng.integers(-1, 30, n)
    keys = np.array(['' if c < 0 else f'{"AB"[c % 2]}|{c * 7 + 1000}' for c in num], dtype=object)
    label = rng.choice(['prog', 'A', 'B', 'C'], n)
    later = rng.random(n) < 0.6
    strata = rng.choice(['d6|s1', 'd6|s2'], n)
    rows = np.flatnonzero(~later)
    a, pa = S.clone_composition(num, label, later, ['A', 'B'], rows, strata)
    b, pb = S.clone_composition(keys, label, later, ['A', 'B'], rows, strata)
    check('clone composition: keys as their integer labels', np.array_equal(a, b))
    check('clone composition: keys as their integer labels, per stratum',
          sorted(pa) == sorted(pb) and all(np.array_equal(pa[s], pb[s]) for s in pa))
    check("clone composition: a cell without a clone ('') counts nothing",
          np.all(b[keys[rows] == ''] == 0) and np.all(b[keys[rows] != ''].sum(1) >= 0))
    check('clone codes: integers kept as given', np.array_equal(S.clone_codes(num), num))
    codes = S.clone_codes(np.array(['B|2', '', 'A|10', 'B|2', None], dtype=object))
    check("clone codes: keys by their sorted order, '' and None none", list(codes) == [2, -1, 1, 2, -1])
    try:
        S.clone_codes(np.array([1.0, 2.0]))
    except TypeError:
        check('clone codes: floats refused', True)
    else:
        check('clone codes: floats refused', False)


def main():
    for t in (test_pooled_exact, test_strata, test_strata_single_cell_rows, test_slope_and_cref, test_readings,
              test_response_and_reference, test_tv_and_truth, test_composition_keys):
        t()
    print('FAILED: ' + ', '.join(FAIL) if FAIL else 'all checks passed')
    return 1 if FAIL else 0


if __name__ == '__main__':
    sys.exit(main())
