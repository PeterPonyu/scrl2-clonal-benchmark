"""Known-answer tests of benchmark/checks/sampling_check.py. Synthetic numbers only.

Usage  <python> -I benchmark/tests/test_sampling_check.py      (prints each check; exits 1 on a failure)
"""
import itertools
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'checks'))
import sampling_check as SC  # noqa: E402

FAIL = []


def check(name, ok, detail=''):
    print(f"{'ok  ' if ok else 'FAIL'} {name} {detail}")
    if not ok:
        FAIL.append(name)


def b_direct(units, labels):
    """B from its definition, sum_l n_l sum_k (y_lk - ybar_k)^2, written independently of the module."""
    ks = np.unique(labels)
    ybar = np.array([(labels == k).mean() for k in ks])
    out = 0.0
    for u in np.unique(units):
        m = units == u
        y = np.array([(labels[m] == k).mean() for k in ks])
        out += m.sum() * ((y - ybar) ** 2).sum()
    return out


def test_expectation_exact():
    """E[B] under random splitting equals the closed form, by enumerating every split of small instances."""
    worst = 0.0
    for sizes, labels in (((3, 4), np.array([0, 0, 1, 1, 1, 2, 0])), ((2, 2, 2), np.array([0, 1, 1, 0, 2, 2])),
                          ((5, 2), np.array([0, 0, 0, 0, 1, 1, 1]))):
        n = len(labels)
        units0 = np.repeat(np.arange(len(sizes)), sizes)
        vals = [b_direct(units0[list(p)], labels) for p in itertools.permutations(range(n))]
        B, E, perm = SC.stat(units0, labels, np.random.default_rng(0))
        worst = max(worst, abs(np.mean(vals) - E), abs(B - b_direct(units0, labels)))
    check('E[B] exact over every split; B equals its definition', worst < 1e-12, f'max error {worst:.1e}')
    rng = np.random.default_rng(1)
    units = np.array([0] * 5 + [1] * 3 + [2] * 4)
    labels = rng.choice(['a', 'b', 'c'], size=len(units), p=[0.5, 0.3, 0.2])
    B, E, perm = SC.stat(units, labels, rng)
    se = perm.std() / np.sqrt(len(perm))
    check('the permutation replicates average to E[B]', abs(perm.mean() - E) < 4 * se,
          f'{perm.mean():.4f} vs {E:.4f} (se {se:.4f})')


def test_random_splits_give_one():
    rng = np.random.default_rng(2)
    stats, inst = [], []
    for c in range(400):
        pi = rng.dirichlet(np.ones(3))
        n = rng.integers(4, 20)
        labels = rng.choice(3, size=n, p=pi)
        units = rng.integers(0, 2, n)
        if np.bincount(units, minlength=2).min() < 2:
            continue
        inst.append((('X', c, 6, 1), units, labels))
        stats.append(SC.stat(units, labels, rng))
    out = SC.summarise(inst, stats, rng)
    lo, hi = out['R_ci95']
    check('random splits: R near 1 and inside its interval', lo <= 1 <= hi, f"R {out['R']:.3f} [{lo:.3f}, {hi:.3f}]")


def test_library_effect_detected():
    rng = np.random.default_rng(3)
    stats, inst = [], []
    for c in range(400):
        pa, pb = np.array([0.7, 0.2, 0.1]), np.array([0.3, 0.4, 0.3])
        na, nb = rng.integers(3, 10, 2)
        labels = np.r_[rng.choice(3, size=na, p=pa), rng.choice(3, size=nb, p=pb)]
        units = np.r_[np.zeros(na, int), np.ones(nb, int)]
        inst.append((('X', c, 6, 1), units, labels))
        stats.append(SC.stat(units, labels, rng))
    out = SC.summarise(inst, stats, rng)
    check('libraries drawn from different compositions: R above 1, p small', out['R_ci95'][0] > 1 and
          out['p_permutation'] < 0.01, f"R {out['R']:.2f}, p {out['p_permutation']:.4f}")


def main():
    for t in (test_expectation_exact, test_random_splits_give_one, test_library_effect_detected):
        t()
    print('FAILED: ' + ', '.join(FAIL) if FAIL else 'all checks passed')
    return 1 if FAIL else 0


if __name__ == '__main__':
    sys.exit(main())
