"""Known-answer tests for benchmark/stats.py: the random-effects summary with the Hartung-Knapp correction, Holm, and
leave-one-source-out.
Run: env/matrix/bin/python -I -m pytest -q benchmark/tests/test_stats.py
"""
import os
import sys

import numpy as np
from scipy import stats as sps

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
import stats as S  # noqa: E402


def test_equal_variances_reduce_to_the_one_sample_t_test():
    """With equal within-dataset variances the weights are equal, so the Hartung-Knapp summary is the one-sample t-test
    of the effects, exactly, whatever the between-dataset variance estimator."""
    rng = np.random.default_rng(0)
    for k in (3, 6, 10):
        for _ in range(20):
            y = rng.normal(0.1, 0.2, k)
            v = np.full(k, rng.uniform(0.001, 0.1))
            ref = sps.ttest_1samp(y, 0.0, alternative='greater')
            for method in ('REML', 'DL'):
                r = S.random_effects(y, v, method=method)
                assert abs(r['mu'] - y.mean()) < 1e-10
                assert abs(r['t'] - ref.statistic) < 1e-6 * max(1, abs(ref.statistic))
                assert abs(r['p_greater'] - ref.pvalue) < 1e-7


def test_between_variance_with_equal_variances_is_s2_minus_v():
    """With equal variances v, REML and DerSimonian-Laird both give max(0, s^2 - v)."""
    rng = np.random.default_rng(1)
    for _ in range(50):
        k = int(rng.integers(3, 12))
        y = rng.normal(0, rng.uniform(0.05, 0.5), k)
        v = np.full(k, rng.uniform(0.001, 0.2))
        want = max(0.0, y.var(ddof=1) - v[0])
        assert abs(S.tau2_dl(y, v) - want) < 1e-10
        assert abs(S.tau2_reml(y, v) - want) < 1e-6 * max(1.0, want)


def test_reml_matches_a_grid_maximum_with_unequal_variances():
    """REML against an independent maximisation of the restricted likelihood on a fine grid."""
    rng = np.random.default_rng(2)
    for _ in range(20):
        k = int(rng.integers(4, 10))
        v = rng.uniform(0.002, 0.05, k)
        y = rng.normal(0.1, np.sqrt(v + rng.uniform(0, 0.05)))
        grid = np.linspace(0, 1.0, 200001)
        ll = np.array([S.restricted_loglik(t, y, v) for t in grid[::100]])
        coarse = grid[::100][ll.argmax()]
        fine = np.linspace(max(0, coarse - 0.01), coarse + 0.01, 20001)
        best = fine[np.argmax([S.restricted_loglik(t, y, v) for t in fine])]
        assert abs(S.tau2_reml(y, v) - best) < 2e-6


def test_one_sided_test_holds_its_level_and_has_power():
    """Six datasets with unequal variances and real heterogeneity: at mu = 0 the one-sided 5% test rejects about 5% of
    the time (Hartung-Knapp is near nominal here). At mu = 0.15 it rejects well above that level: the noncentral-t
    power at the mean total variance, 0.62, is a rough guide (inverse-variance weights do somewhat better)."""
    rng = np.random.default_rng(3)
    k, t2, n = 6, 0.01, 4000
    rej0 = rej1 = 0
    for _ in range(n):
        v = rng.uniform(0.002, 0.03, k)
        e = rng.normal(0, np.sqrt(v + t2))
        rej0 += S.random_effects(e, v)['p_greater'] < 0.05
        rej1 += S.random_effects(e + 0.15, v)['p_greater'] < 0.05
    level = rej0 / n
    assert abs(level - 0.05) < 4 * np.sqrt(0.05 * 0.95 / n), level
    assert 0.57 < rej1 / n < 0.8, rej1 / n


def test_hk_floor_never_narrows_the_interval():
    rng = np.random.default_rng(4)
    for _ in range(50):
        v = rng.uniform(0.01, 0.05, 5)
        y = rng.normal(0, 0.01, 5)                      # less spread than the variances imply: q < 1
        a, b = S.random_effects(y, v), S.random_effects(y, v, hk_floor=True)
        assert b['se'] >= a['se'] - 1e-15


def test_holm_by_hand():
    assert np.allclose(S.holm([0.01, 0.04, 0.03]), [0.03, 0.06, 0.06])
    assert np.allclose(S.holm([0.5, 0.01, 0.02]), [0.5, 0.03, 0.04])
    assert np.allclose(S.holm([0.9, 0.8]), [1.0, 1.0])


def test_leave_one_source_out():
    y = np.array([0.1, 0.2, 0.15, 0.3, 0.05, 0.12])
    v = np.full(6, 0.01)
    src = np.array(['Weinreb', 'Weinreb', 'Jindal', 'Jindal', 'Xie', 'cord blood'])
    out = S.leave_one_source_out(y, v, src)
    assert set(out) == {'Weinreb', 'Jindal', 'Xie', 'cord blood'}
    # gate 3, S2: the t-test with the weighted summary beside it, for each source left out
    for part in ('t_test', 'random_effects'):
        assert abs(out['Weinreb'][part]['mu'] - y[2:].mean()) < 1e-10
        assert out['Weinreb'][part]['k'] == 4 and out['Xie'][part]['k'] == 5
    ref = sps.ttest_1samp(y[2:], 0.0, alternative='greater')
    assert abs(out['Weinreb']['t_test']['p_greater'] - ref.pvalue) < 1e-12
