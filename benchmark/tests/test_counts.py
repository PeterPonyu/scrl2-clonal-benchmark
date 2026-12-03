"""Known-answer tests of the counts' rule (benchmark/stagec/counts.py, plan section 21). Synthetic numbers.

Usage  env/matrix/bin/python -I benchmark/tests/test_counts.py       (prints each check; exits 1 on a failure)
       env/matrix/bin/python -I -m pytest -q benchmark/tests
"""
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..'))
sys.path.insert(0, os.path.join(HERE, '..', 'stagec'))
import scores as S  # noqa: E402
import counts as C  # noqa: E402

FAIL = []


def check(name, ok, detail=''):
    print(f"{'ok  ' if ok else 'FAIL'} {name} {detail}")
    if not ok:
        FAIL.append(name)


def shares(rng, n, k):
    return rng.dirichlet(np.ones(k), n)


def test_counts_needed():
    """sqrt(se^2 + sd^2/n) < 1.25 se: no variation needs one draw; sd = se needs 2 (n > 1.78); the upper bound of sd
    from 5 draws is sd sqrt(4 / chi2_0.10(4)) = 1.939 sd, which needs 7 (n > 6.68)."""
    check('no variation between draws: one draw', C.counts_needed(0.0, 1.0, 5) == (1, 1), str(C.counts_needed(0, 1, 5)))
    check('sd = se: 2 draws, 7 at the upper bound from 5 draws', C.counts_needed(1.0, 1.0, 5) == (2, 7),
          str(C.counts_needed(1.0, 1.0, 5)))
    n, _ = C.counts_needed(0.31, 0.1, 5)
    check('the count meets the rule and one fewer does not',
          math.sqrt(0.01 + 0.0961 / n) < 1.25 * 0.1 <= math.sqrt(0.01 + 0.0961 / (n - 1)) and n == 18, str(n))
    check('one draw gives no count', C.counts_needed(1.0, 1.0, 1) == (None, None))


def test_weighted_change_matches_scorer():
    """With unit weights, the scale-free change equals the perturbed scorer's (mean TV over rows covered in both, over
    the spread of the covered full-data rows); with integer weights it equals the change on rows repeated that often."""
    rng = np.random.default_rng(1)
    F, Q = shares(rng, 300, 3), shares(rng, 300, 3)
    F[:10] = np.nan
    Q[5:20] = np.nan
    both = np.all(np.isfinite(F), 1) & np.all(np.isfinite(Q), 1)
    cf = np.all(np.isfinite(F), 1)
    ref = S.tv(F[both], Q[both]).mean() / S.spread(F[cf])
    got = C.weighted_change(F, Q, np.ones(300))
    check('unit weights: the scorer\'s scale-free change', abs(got - ref) < 1e-12, f'{got:.6f} vs {ref:.6f}')
    w = rng.integers(0, 4, 300).astype(float)
    idx = np.repeat(np.arange(300), w.astype(int))
    rep = C.weighted_change(F[idx], Q[idx], np.ones(len(idx)))
    got = C.weighted_change(F, Q, w)
    check('integer weights: rows repeated', abs(got - rep) < 1e-12, f'{got:.6f} vs {rep:.6f}')
    flat = np.tile([0.2, 0.3, 0.5], (300, 1))
    check('no spread (the abundance floor): not defined', np.isnan(C.weighted_change(flat, Q, np.ones(300))))


def test_weighted_response_matches_scorer():
    """The response index with bootstrap multiplicities: 1 for a share following abundance, 0 for none, and with unit
    multiplicities exactly the scorer's (scores.response_index: signed, each clone counting once)."""
    rng = np.random.default_rng(2)
    F = shares(rng, 400, 3)
    clone = rng.integers(0, 60, 400)
    Q = F.copy()
    Q[:, 1] = S.abundance_reference(F[:, 1], 0.5)          # a full response
    Q[:, [0, 2]] = F[:, [0, 2]] * ((1 - Q[:, 1]) / (1 - F[:, 1]))[:, None]
    got = C.weighted_response(F, Q, 1, 0.5, np.ones(400), clone)
    check('a share following abundance: response 1', abs(got - 1) < 1e-12, f'{got:.6f}')
    check('no change: response 0', abs(C.weighted_response(F, F, 1, 0.5, np.ones(400), clone)) < 1e-12)
    Q2 = shares(rng, 400, 3)
    Q2[:30] = np.nan
    both = np.all(np.isfinite(Q2), 1)
    ref = S.response_index(F[both, 1], Q2[both, 1], S.abundance_reference(F[both, 1], 0.5), clone=clone[both])
    got = C.weighted_response(F, Q2, 1, 0.5, np.ones(400), clone)
    check('unit multiplicities: the scorer\'s response index', abs(got - ref) < 1e-12, f'{got:.6f} vs {ref:.6f}')
    # a clone drawn twice in a bootstrap counts twice, each copy once: the same as listing its cells twice
    w = np.ones(400)
    w[clone == 3] = 2
    twice = np.concatenate([np.flatnonzero(both), np.flatnonzero(both & (clone == 3))])
    lab = np.concatenate([clone[both], np.full((both & (clone == 3)).sum(), 1000)])
    ref2 = S.response_index(F[twice, 1], Q2[twice, 1], S.abundance_reference(F[twice, 1], 0.5), clone=lab)
    got2 = C.weighted_response(F, Q2, 1, 0.5, w, clone)
    check('a clone drawn twice: each copy counts once', abs(got2 - ref2) < 1e-12, f'{got2:.6f} vs {ref2:.6f}')


def test_mixing_response():
    """The mixing ratio's index: shares that follow every end population's kept fraction give 1; unchanged shares 0;
    with one lineage thinned it equals the depletion index; with unit multiplicities, the scorer's."""
    rng = np.random.default_rng(3)
    F = shares(rng, 300, 3)
    clone = rng.integers(0, 50, 300)
    wk = np.array([0.5, 0.9, 1.0])
    Q = F * wk
    Q /= Q.sum(1, keepdims=True)
    cells = np.ones(300, bool)
    got = C.weighted_mixing_response(F, Q, wk, cells, np.ones(300), clone)
    check('shares following abundance: index 1', abs(got - 1) < 1e-12, f'{got:.6f}')
    check('no change: index 0', abs(C.weighted_mixing_response(F, F, wk, cells, np.ones(300), clone)) < 1e-12)
    w1 = np.array([1.0, 0.5, 1.0])
    Q2 = shares(rng, 300, 3)
    a = C.weighted_mixing_response(F, Q2, w1, cells, np.ones(300), clone)
    b = C.weighted_response(F, Q2, 1, 0.5, np.ones(300), clone)
    check('one lineage thinned: the depletion index', abs(a - b) < 1e-12, f'{a:.6f} vs {b:.6f}')
    ref, _ = S.mixing_response_index(F, Q2, wk, clone=clone)
    got = C.weighted_mixing_response(F, Q2, wk, cells, np.ones(300), clone)
    check('unit multiplicities: the scorer\'s mixing index', abs(got - ref) < 1e-12, f'{got:.6f} vs {ref:.6f}')


def test_clone_weights():
    clone = np.array([0, 0, 1, 2, 2, 2])
    ws = list(C.clone_weights(clone, reps=50, seed=0))
    same = all(len(set(w[clone == c])) == 1 for w in ws for c in range(3))
    check('a clone\'s cells share its weight', same)
    check('the clones drawn sum to the number of clones', all(w[[0, 2, 3]].sum() == 3 for w in ws))
    again = list(C.clone_weights(clone, reps=50, seed=0))
    check('the same resamplings for every quantity', all(np.array_equal(a, b) for a, b in zip(ws, again)))


if __name__ == '__main__':
    for name, fn in list(globals().items()):
        if name.startswith('test_'):
            fn()
    print(f'{len(FAIL)} failed' if FAIL else 'all checks pass')
    sys.exit(1 if FAIL else 0)
