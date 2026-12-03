"""The check that the mixing-ratio experiment needs before it is used (plan, section 12): on the discovery culture, does
the starting population add anything to the reference trained on clones beyond cell state?

The culture pools two sorted starting populations, Lin-Kit+Sca1+ (cohort LSK) and Lin-Kit+ (cohorts LK and LK2, two
experiments), read from each cell's library (benchmark/stageb/data/prepare_larry.py). Two references, both k-nearest-
neighbour regressions (k = 15) from the shared principal components to the clonal composition, cross-fitted by clone in
five folds (seed 0), on the scored cells at the primary minimum of later end-state cells (2):
  A: the reference trained on clones (truth.clone_reference): neighbours among all training cells;
  B: the same, with neighbours only among training cells of the same starting population.
If B does not beat A (the paired difference in skill has its 95% interval reaching 0 or below), the starting population
adds nothing beyond state, and the mixing ratio can serve C3 as an abundance change. Skill as everywhere: the
noise-corrected Brier score per clone against the abundance floor's; 2,000 bootstrap draws of clones (seed 0).
Writes results/benchmark/stagec/mixing_check.json and prints the result.
Usage  env/matrix/bin/python -I benchmark/stagec/mixing_check.py
"""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'benchmark'))
import scores as S  # noqa: E402
import truth as T  # noqa: E402


def stratified_reference(X, y, clone, group, folds=5, k=15, seed=0):
    """As truth.clone_reference, with neighbours only among training cells of the same group."""
    from sklearn.neighbors import NearestNeighbors
    u = np.unique(clone)
    fold_of = dict(zip(np.random.default_rng(seed).permutation(u), np.arange(len(u)) % folds))
    f = np.array([fold_of[c] for c in clone])
    out = np.full_like(y, np.nan)
    for q in range(folds):
        for g in np.unique(group):
            tr, te = (f != q) & (group == g), (f == q) & (group == g)
            if not te.any():
                continue
            nn = NearestNeighbors(n_neighbors=min(k, int(tr.sum()))).fit(X[tr])
            idx = nn.kneighbors(X[te], return_distance=False)
            out[te] = y[tr][idx].mean(1)
    return out


def main():
    t = T.load('larry', T.PRIMARY_MIN_LATER)
    rows, clone = t['rows'], t['clone_of_row']
    y = t['counts'] / t['counts'].sum(1, keepdims=True)
    cohort = T.read_obs('larry')['cohort'][rows]
    group = np.where(cohort == 'LSK', 'LSK', np.where(np.isin(cohort, ['LK', 'LK2']), 'LK', ''))
    keep = group != ''
    X = np.load(os.path.join(T.inputs_dir('larry'), 'pca50.npy')).astype(float)[rows]
    floor_row = t['end_cells'] / t['end_cells'].sum()
    plug = S.correction_strata_plugin(t['strata_counts'])
    sf = ((floor_row[None, :] - y) ** 2).sum(1) - plug
    A = T.clone_reference(X[keep], y[keep], clone[keep])
    B = stratified_reference(X[keep], y[keep], clone[keep], group[keep])
    sa = ((A - y[keep]) ** 2).sum(1) - plug[keep]
    sb = ((B - y[keep]) ** 2).sum(1) - plug[keep]
    cl = clone[keep]
    _, ma = S.by_clone(sa, cl)
    _, mb = S.by_clone(sb, cl)
    _, mf = S.by_clone(sf[keep], cl)
    skill = lambda m, f: 1 - m.mean() / f.mean()
    draws = np.random.default_rng(0).integers(0, len(mf), (2000, len(mf)))
    d = np.array([skill(mb[i], mf[i]) - skill(ma[i], mf[i]) for i in draws])
    out = dict(scored_cells=int(keep.sum()), clones=int(len(mf)),
               cells_by_population={g: int((group[keep] == g).sum()) for g in ('LSK', 'LK')},
               skill_state=float(skill(ma, mf)), skill_state_and_population=float(skill(mb, mf)),
               difference=float(skill(mb, mf) - skill(ma, mf)),
               difference_ci95=[float(np.quantile(d, 0.025)), float(np.quantile(d, 0.975))])
    out['population_adds_nothing_beyond_state'] = bool(out['difference_ci95'][0] <= 0)
    path = os.path.join(ROOT, 'results', 'benchmark', 'stagec', 'mixing_check.json')
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, 'w') as fh:
        json.dump(out, fh, indent=1)
    print(json.dumps(out, indent=1))


if __name__ == '__main__':
    main()
