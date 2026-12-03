"""Numerical checks of the derivations in notes/benchmark/A0_CHALLENGE.md (stage A, before any benchmark run).

Synthetic numbers only: no dataset is read. Writes results/benchmark/checks/challenge_checks.json.

1. C2: the slope b of the clonal outcome on the prediction equals c Var(m) / (c^2 Var(m) + Var(nu)) and is at most 1/c;
   the reference-scaled compression c_ref = Cov(p, y) / Cov(mhat, y) equals c / lambda and does not depend on the
   prediction's own noise; against the true probabilities x (with a hidden part), the ideal state reader m shows
   Cov(m, x) / Var(x) = Var(m) / Var(x) < 1.
2. The noise-corrected Brier score B - sum_k y_k (1 - y_k) / (n - 1) is unbiased for sum_k (p_k - pi_k)^2 from n = 2
   under multinomial sampling, and biased upward when the sampled cells are over-dispersed; a random split of a clone's
   observed cells into halves gives the same statistic in both cases (the split-half check cannot tell them apart).
3. The one-sided sign test over n datasets against Holm's thresholds for three claims.

Usage  env/matrix/bin/python -I benchmark/checks/challenge_checks.py
"""
import json
import os
from math import comb

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, '..', '..', 'results', 'benchmark', 'checks')


def c2_slope(rng, N=400_000):
    out = []
    for c, sd_nu, lam, sd_e in ((0.5, 0.0, 1.0, 0.0), (0.5, 0.6, 1.0, 0.3), (0.5, 1.2, 0.8, 0.5),
                                (1.0, 0.6, 0.8, 0.5), (1.5, 0.3, 1.0, 0.3)):
        m = rng.normal(size=N)                       # state-predictable part of the clonal outcome, Var(m) = 1
        eta = rng.normal(scale=0.8, size=N)          # clones in one state differing from each other
        eps = rng.normal(scale=0.7, size=N)          # sampling noise of the clonal fraction
        y = m + eta + eps
        p = 0.2 + c * m + rng.normal(scale=sd_nu, size=N)
        mhat = lam * m + rng.normal(scale=sd_e, size=N)      # cross-fitted reference, shrunk by lambda
        b = np.cov(y, p)[0, 1] / p.var()
        c_ref = np.cov(p, y)[0, 1] / np.cov(mhat, y)[0, 1]
        out.append(dict(c=c, sd_nu=sd_nu, lam=lam, b=round(float(b), 4),
                        b_formula=round(c / (c * c + sd_nu ** 2), 4), upper_1_over_c=round(1 / c, 4),
                        c_ref=round(float(c_ref), 4), c_over_lambda=round(c / lam, 4)))
    # the hidden part: x = m + h; the ideal state reader m against the true probabilities x
    m = rng.normal(size=N)
    h = rng.normal(scale=0.7, size=N)
    x = m + h
    hidden = dict(var_m_over_var_x=round(float(m.var() / x.var()), 4),
                  cov_m_x_over_var_x=round(float(np.cov(m, x)[0, 1] / x.var()), 4),
                  slope_x_on_m=round(float(np.cov(x, m)[0, 1] / m.var()), 4))
    return dict(cases=out, hidden_part=hidden)


def brier_noise(rng, clones=200_000):
    K = 3
    pi = rng.dirichlet(np.ones(K), size=clones)
    p = 0.6 * pi + 0.4 / K                           # any prediction
    target = ((p - pi) ** 2).sum(1).mean()
    res = {}
    for n in (2, 5, 20):
        full = rng.multinomial(n, pi) / n                    # all clones, multinomial: the tight unbiasedness check
        corr_full = ((p - full) ** 2).sum(1) - (full * (1 - full)).sum(1) / (n - 1)
        diff = corr_full - ((p - pi) ** 2).sum(1)
        res[f'n={n}_all_clones'] = dict(clones=int(len(pi)), corrected_minus_target=round(float(diff.mean()), 5),
                                        se=round(float(diff.std() / np.sqrt(len(diff))), 5))
        multi = full[:20_000]
        # over-dispersed: the n sampled cells come in sub-clones of 2 sharing one draw from a Dirichlet around pi
        sub = np.zeros((20_000, K))
        for i, q in enumerate(pi[:20_000]):
            groups = max(n // 2, 1)
            draws = rng.dirichlet(q * 4 + 1e-3, size=groups)
            cnt = np.zeros(K)
            for g in range(groups):
                cnt += rng.multinomial(n // groups if g < groups - 1 else n - (n // groups) * (groups - 1), draws[g])
            sub[i] = cnt / n
        row = {}
        for name, y in (('multinomial', multi), ('overdispersed', sub)):
            pp, tt = p[:20_000], pi[:20_000]
            corr = ((pp - y) ** 2).sum(1) - (y * (1 - y)).sum(1) / (n - 1)
            dd = corr - ((pp - tt) ** 2).sum(1)
            row[name] = dict(corrected_minus_target=round(float(dd.mean()), 5),
                             se=round(float(dd.std() / np.sqrt(len(dd))), 5))
            if n >= 4:                                # split-half statistic, given the observed cells
                nA = n // 2
                nB = n - nA
                stat = []
                for yi in y[:4000]:
                    cells = np.repeat(np.arange(K), np.rint(yi * n).astype(int))
                    rng.shuffle(cells)
                    a = np.bincount(cells[:nA], minlength=K) / nA
                    bb = np.bincount(cells[nA:], minlength=K) / nB
                    expected = (yi * (1 - yi)).sum() * n / (n - 1) * (1 / nA + 1 / nB)
                    stat.append(((a - bb) ** 2).sum() - expected)
                row[name]['split_half_excess'] = round(float(np.mean(stat)), 5)
                row[name]['split_half_se'] = round(float(np.std(stat) / np.sqrt(len(stat))), 5)
        res[f'n={n}'] = row
    return dict(target_mean=round(float(target), 5), by_n=res)


def brier_exact(rng, clones=50_000, K=3):
    """Exact expectation of the corrected score under multinomial sampling, by enumerating every outcome."""
    import itertools
    from math import factorial
    pi = rng.dirichlet(np.ones(K), size=clones)
    p = 0.6 * pi + 0.4 / K
    out = {}
    for n in (2, 3, 5):
        e = np.zeros(clones)
        for c in itertools.product(range(n + 1), repeat=K):
            if sum(c) != n:
                continue
            c = np.array(c)
            prob = factorial(n) / np.prod([factorial(x) for x in c]) * np.prod(pi ** c, axis=1)
            y = c / n
            e += prob * (((p - y) ** 2).sum(1) - (y * (1 - y)).sum() / (n - 1))
        out[f'n={n}'] = float(np.abs(e - ((p - pi) ** 2).sum(1)).max())
    return dict(max_abs_error_over_clones=out)


def sign_rule():
    holm = [0.05 / 3, 0.05 / 2, 0.05]
    rows = []
    for n in range(4, 10):
        for k in (n, n - 1):
            p = sum(comb(n, j) for j in range(k, n + 1)) / 2 ** n
            rows.append(dict(n=n, agree=k, p_one_sided=round(p, 5), passes_first_holm=p <= holm[0],
                             passes_second=p <= holm[1], passes_third=p <= holm[2]))
    return dict(holm_thresholds=[round(h, 5) for h in holm], rows=rows)


def main():
    rng = np.random.default_rng(20261124)
    res = dict(c2=c2_slope(rng), brier=brier_noise(rng), brier_exact=brier_exact(rng), sign=sign_rule())
    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, 'challenge_checks.json'), 'w') as fh:
        json.dump(res, fh, indent=1)
    print(json.dumps(res, indent=1))


if __name__ == '__main__':
    main()
