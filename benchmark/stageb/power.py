"""Stage B, power (plan, section 8, stage B step 4; sections 12, 13 and 17): the precision the discovery data give, from
the dry run's scores (score_dryrun.py: per_clone_scores*.npz and per_cell*.npz).

One run per entrant: its run at the defaults, or the remedied run where its own check stopped the default (gate-2
proposal, rule 1); a run that did not finish has no scores and is left out (rule 2), and so is a run that covers fewer
than half the scored cells (under the fill rule its skill is pulled toward 0 by what it leaves out; independent
review, finding 4). Floors and references are not entrants.

1. Skill. For each pair of entrants, the skill difference is -(mean over clones of the per-clone score difference) /
   (mean floor score); its standard error comes from 2,000 bootstrap draws of clones. The smallest separable
   difference is (z_0.975 + z_0.8) x se = 2.80 se (two-sided 5%, power 80%). Also each entrant's own skill interval.
2. C2's endpoint. Over the covered scored cells in the earliest third of the shared pseudotime: the half-width of the
   95% bootstrap interval of c_ref (1,000 draws of clones), and whether the reference's covariance with the clonal
   outcome has its interval above 0 (the condition for a dataset to enter C2; plan, section 12). Each clone counts
   once (gate 3, S7) and undefined draws follow section 5.7's rule per quantity, as in score_dryrun.c2_block.
Both are recomputed on random subsets of the clones (10 subsets at each of 20, 30, 40, 50, 75, 100, 150, 200 and 300
clones, where the dataset has that many, and once on all clones): the curve against the number of clones that the
proposed minimum number of clones and the set-aside's cost rest on (sections 13 and 17).
3. The minimum number of later cells (section 12: chosen by precision, from 2 upward): the same at full size for each
   scored set that score_dryrun.py wrote (--min-later k).

Writes results/benchmark/stageb/dryrun/power.json and prints a summary.
Usage  env/matrix/bin/python -I benchmark/stageb/power.py celltag larry
"""
import itertools
import json
import os
import re
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'benchmark'))
sys.path.insert(0, HERE)
import scores as S  # noqa: E402
from score_dryrun import c2_quantities  # noqa: E402

BASE = os.path.join(ROOT, 'results', 'benchmark', 'stageb', 'dryrun')
REPS = 2000
REPS_C2 = 1000
SUBSETS = 10
Z = 1.959964 + 0.841621
COUNTS = (20, 30, 40, 50, 75, 100, 150, 200, 300)
ENTRANTS = ('cellrank', 'palantir', 'pba', 'fatecompass', 'statot', 'stemnet', 'slingshot', 'scrl', 'moscot', 'wot',
            'prescient')
REMEDIED = {'cellrank': 'cellrank_remedy_direct', 'palantir': 'palantir_fallback'}
MIN_COVERAGE = 0.5


def entrant_runs(available, coverage):
    """{entrant: run}: the run at the defaults, or the remedied run where the default was stopped (no scores, or no
    estimate for any scored cell; second review, N6); kept if it covers at least MIN_COVERAGE of the scored cells."""
    out = {}
    for t in ENTRANTS:
        r = t if t in available and coverage.get(t, 0.0) > 0 else None
        if r is None and REMEDIED.get(t) in available:
            r = REMEDIED[t]
        if r is not None and coverage.get(r, 0.0) >= MIN_COVERAGE:
            out[t] = r
    return out


def pair_se(a, b, floor, idx, seed=0):
    """Bootstrap standard error of the skill difference (a minus b) over the clones idx, and the difference."""
    rng = np.random.default_rng(seed)
    d, f = (a - b)[idx], floor[idx]
    draws = rng.integers(0, len(idx), (REPS, len(idx)))
    diff = -d[draws].mean(1) / f[draws].mean(1)
    return float(diff.std(ddof=1)), float(-d.mean() / f.mean())


def skill_ci_halfwidth(a, floor, idx, seed=0):
    rng = np.random.default_rng(seed)
    m, f = a[idx], floor[idx]
    draws = rng.integers(0, len(idx), (REPS, len(idx)))
    b = 1 - m[draws].mean(1) / f[draws].mean(1)
    return float((np.quantile(b, 0.975) - np.quantile(b, 0.025)) / 2)


def c2_precision(P, y, mhat, clone, mask, keep_clones, seed=0):
    """c_ref's 95% interval half-width and the reference covariance's interval, over the cells in mask whose clone is
    in keep_clones, as score_dryrun.c2_block computes them: each cell weighted by 1 over its clone's number of cells
    in that set, a clone drawn several times contributing each copy with its own weights (gate 3, S7), and each
    quantity's interval under section 5.7's rule for undefined draws (gate 3, S3 and S13; c_ref is undefined where
    Cov(mhat, y) <= 0). An infinite half-width: c_ref's interval is undefined, no precision."""
    sub = np.flatnonzero(mask & np.isin(clone, keep_clones))
    uc, inv = np.unique(clone[sub], return_inverse=True)
    if len(uc) < 5:
        return None
    members = [sub[inv == j] for j in range(len(uc))]
    w = np.zeros(len(clone))
    w[sub] = S.clone_weights(clone[sub])
    rng = np.random.default_rng(seed)
    vals = np.array([c2_quantities(P[idx], y[idx], mhat[idx], w[idx])
                     for idx in (np.concatenate([members[j] for j in d])
                                 for d in rng.integers(0, len(uc), (REPS_C2, len(uc))))])
    lo, hi = S.percentile_interval(vals, 0.95, 'unbounded')
    undefined = (~np.isfinite(vals)).mean(0)
    return dict(c_ref_halfwidth=float((hi[1] - lo[1]) / 2), cov_my_ci95=[float(lo[3]), float(hi[3])],
                draws_undefined=dict(c_ref=float(undefined[1]), cov_my=float(undefined[3])),
                reference_positive=bool(np.isfinite(lo[3]) and lo[3] > 0), clones=int(len(uc)), cells=int(len(sub)))


def summarise_set(ds, suffix):
    z = np.load(os.path.join(BASE, ds, f'per_clone_scores{suffix}.npz'), allow_pickle=False)
    c = np.load(os.path.join(BASE, ds, f'per_cell{suffix}.npz'), allow_pickle=False)
    floor = z['floor']
    with open(os.path.join(BASE, ds, f'scores{suffix}.json')) as fh:
        coverage = {r['tool']: r.get('coverage', 0.0) for r in json.load(fh)['results']}
    runs = entrant_runs(set(z.files), coverage)
    y, mhat, clone, early = c['y'], c['mhat'], c['clone'], c['early']
    ucl = z['clones']
    n = len(ucl)
    rng = np.random.default_rng(1)
    per_frac = {}
    for m in [c for c in COUNTS if c < n] + [n]:
        subsets = [np.arange(n)] if m == n else [np.sort(rng.choice(n, m, replace=False)) for _ in range(SUBSETS)]
        sep, half, cref_half, ref_pos = [], [], [], []
        for idx in subsets:
            ses = [pair_se(z[runs[a]], z[runs[b]], floor, idx)[0] for a, b in itertools.combinations(runs, 2)]
            if ses:
                sep.append(np.median(ses) * Z)
            half.append(np.median([skill_ci_halfwidth(z[r], floor, idx) for r in runs.values()]))
            cp = [c2_precision(c[f'P__{r}'], y, mhat, clone,
                               early & np.all(np.isfinite(c[f'P__{r}']), 1), ucl[idx]) for r in runs.values()]
            cp = [x for x in cp if x]
            if cp:
                cref_half.append(np.median([x['c_ref_halfwidth'] for x in cp]))
                ref_pos.append(np.mean([x['reference_positive'] for x in cp]))
        per_frac[str(m)] = dict(clones=int(m), subsets=len(subsets),
                                 separable_skill_difference=float(np.mean(sep)) if sep else None,
                                 skill_ci_halfwidth=float(np.mean(half)) if half else None,
                                 c_ref_ci_halfwidth=float(np.mean(cref_half)) if cref_half else None,
                                 reference_covariance_above_0=float(np.mean(ref_pos)) if ref_pos else None)
    pairs = []
    for a, b in itertools.combinations(runs, 2):
        se, d = pair_se(z[runs[a]], z[runs[b]], floor, np.arange(n))
        pairs.append(dict(a=a, b=b, difference=d, se=se, separable=Z * se, separated=bool(abs(d) > 1.96 * se)))
    left_out = {t: coverage.get(REMEDIED.get(t, t), coverage.get(t)) for t in ENTRANTS if t not in runs}
    return dict(clones=int(n), entrants=runs, left_out_coverage=left_out, by_clones=per_frac, pairs=pairs)


def main(datasets):
    out = {}
    for ds in datasets:
        sets = sorted(f for f in os.listdir(os.path.join(BASE, ds)) if re.fullmatch(r'per_clone_scores(_min\d+)?\.npz', f))
        out[ds] = {}
        for f in sets:
            suffix = f[len('per_clone_scores'):-len('.npz')]
            label = 'registered (5)' if not suffix else f'min_later {suffix[4:]}'
            r = summarise_set(ds, suffix)
            out[ds][label] = r
            print(f'{ds}, scored set {label}: {r["clones"]} clones, entrants {", ".join(r["entrants"])}')
            for m, v in r['by_clones'].items():
                print(f"  {v['clones']:>4} clones: separable skill difference "
                      f"{v['separable_skill_difference'] if v['separable_skill_difference'] is None else round(v['separable_skill_difference'], 3)}"
                      f"; skill CI half-width {v['skill_ci_halfwidth']:.3f}; c_ref CI half-width "
                      f"{v['c_ref_ci_halfwidth'] if v['c_ref_ci_halfwidth'] is None else round(v['c_ref_ci_halfwidth'], 3)}"
                      f"; reference covariance above 0 in {v['reference_covariance_above_0']}")
    with open(os.path.join(BASE, 'power.json'), 'w') as fh:
        json.dump(out, fh, indent=1)


if __name__ == '__main__':
    main(sys.argv[1:])
