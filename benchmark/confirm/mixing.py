"""Section 6.3's comparison before the mixing ratio's runs (notes/benchmark/PROTOCOL.md, section 6.3; the coordinating
session's request of 2026-11-27): does the starting population add anything to the reference trained on clones beyond
cell state, on the in vivo experiment's analysed clones? It reads no entrant's run: only the truth, the snapshot's
principal components and each cell's starting population.

Two references, k-nearest-neighbour regressions (k = 15) from the snapshot's principal components to the clonal
composition, cross-fitted by clone in five folds (seed 0), on the scored cells at the primary minimum (section 3.3: the
analysed clones less the set-aside):
  A: the reference trained on clones (benchmark/truth.py, clone_reference): neighbours among all training cells;
  B: the same, with neighbours only among the training cells of the same starting population.
Skill as everywhere (section 5.3): the noise-corrected Brier score within strata with the plug-in rule, per clone,
against the abundance floor (the snapshot's own end populations); the paired difference B - A with its 95% percentile
interval over 2,000 bootstrap draws of clones (seed 0; a draw in which either skill is undefined makes the interval
undefined). Section 6.3's rule: if the upper end of the interval is below 0.02, the population is taken to add
nothing, and a method's movement under the mixing ratio is its response to sampling; otherwise each method's movement
is set against the reference trained on clones retrained on the remaining clones at each ratio.
On the culture (the discovery data, at full size, as stage C ran it, benchmark/stagec/mixing_check.py) the same code
gives -0.013 (-0.028 to 0.002), the figure section 6.3 cites (benchmark/tests/test_confirm_mixing.py).

The in vivo experiment's starting populations (section 14): the two Lin-Kit+Sca1hi cultures (cohorts A and B) and the
Lin-Kit culture (LK), the loader having checked that the cells of cohort LK are exactly those whose "Starting
population" is Lin-Kit (benchmark/confirm/meta.py).
Usage
  env/matrix/bin/python -I -W ignore benchmark/confirm/mixing.py culture
      stage C's comparison on the culture, by this code (results/benchmark/confirm/mixing_culture.json)
  env/matrix/bin/python -I -W ignore benchmark/confirm/mixing.py C1 --cleared
      the comparison on the in vivo experiment at L (results/benchmark/confirm/scores/mixing_C1.json); refused without
      --cleared: it waits for the coordinating session's word on the scorer
"""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, HERE)
import score as SC  # noqa: E402

S, T = SC.S, SC.T
REPS = 2000
ADDS_NOTHING_BELOW = 0.02                    # section 6.3: the upper end of the interval below 0.02
# Where the scored cells hold one starting population, the comparison cannot fail and is no evidence either way
# (notes/benchmark/DEVIATIONS.md, deviation 6; correction C12): the record says so in place of the rule's reading.
NOT_INFORMATIVE = 'comparison not informative: one population among the scored cells'


def stratified_reference(X, y, clone, group, folds=5, k=15, seed=0):
    """As truth.clone_reference (the same folds of clones, seed 0), with neighbours only among the training cells of
    the same group."""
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


def comparison(t, X, group, floor_row, reps=REPS, seed=0):
    """The comparison on truth t (rows, counts, strata_counts, clone_of_row), principal components X at t's rows, each
    row's starting population (group; '' for none, left out) and the abundance floor's row. Returns the record."""
    keep = np.asarray(group) != ''
    counts = np.asarray(t['counts'], float)[keep]
    y = counts / counts.sum(1, keepdims=True)
    cl = np.asarray(t['clone_of_row'])[keep]
    g = np.asarray(group)[keep]
    Xk = np.asarray(X, float)[keep]
    strata = {s: np.asarray(v, float)[keep] for s, v in t['strata_counts'].items()}
    plug = S.correction_strata_plugin(strata)
    sf = ((np.asarray(floor_row, float)[None, :] - y) ** 2).sum(1) - plug
    A = T.clone_reference(Xk, y, cl)
    B = stratified_reference(Xk, y, cl, g)
    sa = ((A - y) ** 2).sum(1) - plug
    sb = ((B - y) ** 2).sum(1) - plug
    _, ma = S.by_clone(sa, cl)
    _, mb = S.by_clone(sb, cl)
    _, mf = S.by_clone(sf, cl)

    def skill(m, f):
        return 1 - m.mean() / f.mean() if f.mean() > 0 else np.nan
    draws = np.random.default_rng(seed).integers(0, len(mf), (reps, len(mf)))
    d = np.array([skill(mb[i], mf[i]) - skill(ma[i], mf[i]) for i in draws])
    lo, hi = S.percentile_interval(d, 0.95, 'void')
    out = dict(scored_cells=int(keep.sum()), clones=int(len(mf)), rows_without_a_population=int((~keep).sum()),
               cells_by_population={str(k): int((g == k).sum()) for k in np.unique(g)},
               clones_by_population={str(k): int(len(np.unique(cl[g == k]))) for k in np.unique(g)},
               skill_state=float(skill(ma, mf)), skill_state_and_population=float(skill(mb, mf)),
               difference=float(skill(mb, mf) - skill(ma, mf)), difference_ci95=[lo, hi],
               rule=f'section 6.3: the population adds nothing where the upper end is below {ADDS_NOTHING_BELOW}')
    if len(np.unique(g)) < 2:
        # one starting population among the scored cells: reference B is reference A by construction and the interval
        # cannot be anything but [0, 0], so the comparison shows nothing (deviation 6, correction C12)
        out['informative'] = False
        out['population_adds_nothing'] = NOT_INFORMATIVE
    else:
        out['informative'] = True
        out['population_adds_nothing'] = bool(np.isfinite(hi) and hi < ADDS_NOTHING_BELOW)
    return out


def culture():
    """Stage C's comparison on the culture (benchmark/stagec/mixing_check.py's inputs): the discovery truth at the
    primary minimum, the culture's principal components at full size, the populations from each cell's cohort
    (Lin-Kit+Sca1+ LSK; Lin-Kit+ LK and LK2), the floor of the full data's end populations."""
    t = T.load('larry', T.PRIMARY_MIN_LATER)
    rows = t['rows']
    cohort = T.read_obs('larry')['cohort'][rows]
    group = np.where(cohort == 'LSK', 'LSK', np.where(np.isin(cohort, ['LK', 'LK2']), 'LK', ''))
    X = np.load(os.path.join(T.inputs_dir('larry'), 'pca50.npy')).astype(float)[rows]
    return comparison(t, X, group, t['end_cells'] / t['end_cells'].sum())


def invivo(cleared=False):
    """The comparison on the in vivo experiment (C1) at L: its truth (score.truth), the snapshot's principal
    components, the starting populations from the cohorts (A and B: Lin-Kit+Sca1hi; LK: Lin-Kit), the snapshot's own
    abundance floor (section 3.3). Refused unless cleared."""
    if not cleared:
        raise SC.ScorerError("section 6.3's comparison on C1 waits for the coordinating session's word on the scorer "
                             '(pass --cleared once it has)')
    t = SC.truth('C1', SC.PRIMARY)
    snap = SC.Snapshot(t['inputs'])
    r = snap.pos(t['rows'])
    assert (r >= 0).all(), 'every scored cell is kept in the snapshot'
    X = snap.array('pca50.npy')[r]
    cohort = np.array([k.split('|', 1)[0] for k in t['clone_key_of_row']])
    group = np.where(np.isin(cohort, ['A', 'B']), 'Lin-Kit+Sca1hi', np.where(cohort == 'LK', 'Lin-Kit', ''))
    out = comparison(t, X, group, snap.floor(t['ends']))
    out.update(dataset='C1', snapshot=os.path.relpath(t['inputs'], ROOT), populations='cohorts A and B: Lin-Kit+Sca1hi; '
               'LK: Lin-Kit (section 14)')
    return out


if __name__ == '__main__':
    a = sys.argv[1:]
    if a[:1] == ['culture']:
        res = culture()
        path = os.path.join(ROOT, 'results', 'benchmark', 'confirm', 'mixing_culture.json')
    elif a[:1] == ['C1']:
        res = invivo(cleared='--cleared' in a)
        path = os.path.join(SC.PATHS['out'], 'mixing_C1.json')
    else:
        sys.exit(__doc__)
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, 'w') as fh:
        json.dump(SC.jsonable(res), fh, indent=1)
    print(json.dumps(SC.jsonable(res), indent=1))
