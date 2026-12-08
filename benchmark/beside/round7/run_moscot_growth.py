"""A5 Part 1: Growth-informed moscot 0.5.2 runner (post hoc, outside protocol).

Runs in env/bench-moscot. Reads the matched-input 2,000-HVG log1p matrix and the shared
per-snapshot proliferation/apoptosis scores from growth_scores/<cid>.npz, prepares the
TemporalProblem with birth-death source marginals (a=True, b=True), solves with either:
  - moscot_growth:            epsilon=1e-3, tau_a=1.0,  tau_b=1.0,  scale_cost='mean'
  - moscot_growth_unbalanced: epsilon=1e-3, tau_a=0.95, tau_b=0.95, scale_cost='mean'
and pulls fate probabilities identically to benchmark/stageb/include/moscot/run.py.
"""
import argparse
import os
import sys

ROOT = '.'
sys.path.insert(0, os.path.join(ROOT, 'benchmark', 'stageb', 'include'))
import shared as S  # noqa: E402

import anndata as ad  # noqa: E402
import moscot  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from moscot.problems.time import TemporalProblem  # noqa: E402

VARIANTS = {
    'moscot_growth': dict(epsilon=1e-3, tau_a=1.0, tau_b=1.0, scale_cost='mean'),
    'moscot_growth_unbalanced': dict(epsilon=1e-3, tau_a=0.95, tau_b=0.95, scale_cost='mean'),
}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--cohort', required=True)
    ap.add_argument('--variant', required=True, choices=list(VARIANTS))
    ap.add_argument('--growth-npz', required=True)
    args = ap.parse_args()

    solve_kw = VARIANTS[args.variant]
    o = S.obs()
    day = S.time_tier_days(o)
    n = len(o['cell'])
    names = np.array([str(i) for i in range(n)])
    days = sorted(float(d) for d in set(day))
    day_cat = pd.Categorical(day, categories=days, ordered=True)
    end = pd.Categorical(np.where(np.isin(o['end'], S.FATES), o['end'], np.nan), categories=list(S.FATES))

    g = np.load(args.growth_npz)
    prolif = np.asarray(g['proliferation'], dtype=np.float64)
    apop = np.asarray(g['apoptosis'], dtype=np.float64)
    assert len(prolif) == n and len(apop) == n

    a = ad.AnnData(
        X=S.x_log1p().astype(np.float32),
        obs=pd.DataFrame(
            {'day': day_cat, 'end': end, 'proliferation': prolif, 'apoptosis': apop},
            index=names,
        ),
    )
    S.stamp(args.cohort, args.variant, 'cells', n, '; days', days, '; moscot', moscot.__version__)
    tp = TemporalProblem(a)
    tp.proliferation_key = 'proliferation'
    tp.apoptosis_key = 'apoptosis'
    tp = tp.prepare(time_key='day')

    # Verify non-uniform growth marginals were actually constructed on each source day
    marginal_stats = {}
    for k, sub in tp.problems.items():
        ma = np.asarray(sub.a, dtype=float)
        marginal_stats[f'{k[0]}->{k[1]}'] = dict(
            a_sum=float(ma.sum()), a_min=float(ma.min()), a_max=float(ma.max()), a_std=float(ma.std()),
            prior_growth_mean=float(np.mean(sub.prior_growth_rates)),
        )
    S.stamp('prepared growth marginals:', marginal_stats)

    tp = tp.solve(**solve_kw)
    converged = {f'{k[0]}->{k[1]}': bool(sol.converged) for k, sol in tp.solutions.items()}
    S.stamp('solved', len(tp.problems), 'day pairs; converged:', converged)

    pulled = {}
    for f in S.FATES:
        res = tp.pull(source=days[0], target=days[-1], data='end', subset=f, return_all=True, key_added=None)
        pulled[f] = res
        S.stamp('pulled', f, {k: np.shape(v) for k, v in res.items()})

    M = np.full((n, len(S.FATES)), np.nan)
    for t in days[:-1]:
        idx = np.flatnonzero(day == t)
        for j, f in enumerate(S.FATES):
            v = np.asarray(pulled[f][t], dtype=float).ravel()
            assert len(v) == len(idx), (t, len(v), len(idx))
            M[idx, j] = v

    S.save_shares(
        args.variant,
        S.renorm(M),
        note=(
            f'A5 Part 1 ({args.variant}, post hoc outside protocol): moscot TemporalProblem with shared '
            'proliferation/apoptosis birth-death source marginals; pulls from last day end cells renormalised '
            'over S.FATES'
        ),
        versions=dict(moscot=moscot.__version__, anndata=ad.__version__, numpy=np.__version__),
        settings=dict(
            post_hoc_outside_protocol=True,
            variant=args.variant,
            prepare="time_key='day', proliferation_key='proliferation', apoptosis_key='apoptosis', a=True, b=True",
            solve=solve_kw,
            converged=converged,
            marginal_stats=marginal_stats,
            days=days,
            growth_source=args.growth_npz,
        ),
        raw=dict(pulled=M),
    )


if __name__ == '__main__':
    main()
