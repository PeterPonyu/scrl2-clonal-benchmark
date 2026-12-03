"""Truth of the benchmark (plan sections 6, 12, 15, 17 and 19): for each scored cell, the composition of its clone's
later end-state cells over the dataset's ends, with clones defined within a cohort and the strata of the noise
correction. The clone column of a dataset's obs.csv is read here and in the references only, never by an entrant.

The scored sets are the registered definitions (notes/PREREGISTRATION.md, section 1.6), the starting rule until the
protocol fixes each dataset's set (stage C):
- LARRY: day-2 cells not in an end cluster, whose clone has at least 5 end-state cells on days 4 and 6 (E1p).
- CellTag: cells of days 6 to 15 not in an end population, whose clone has at least 5 end-state cells on days 21 and
  28.
Strata of the noise correction: day and well where wells exist (the culture; section 17), otherwise day.

    T = load('larry')      # dict: rows, counts, n, clone_of_row, strata_counts, ends, end_cells, ...
"""
import csv
import json
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..'))
DATASETS = {
    'larry': dict(inputs='results/benchmark/stageb/inputs/larry', early_days=(2,), later_days=(4, 6), min_later=5,
                  strata=('day', 'well'), cohort='cohort'),
    'celltag': dict(inputs='results/benchmark/gate1b/inputs/celltag', early_days=(6, 9, 12, 15), later_days=(21, 28),
                    min_later=5, strata=('day',), cohort=None),
}


def inputs_dir(name):
    return os.path.join(ROOT, DATASETS[name]['inputs'])


def manifest(name):
    with open(os.path.join(inputs_dir(name), 'manifest.json')) as fh:
        return json.load(fh)


def read_obs(name):
    with open(os.path.join(inputs_dir(name), 'obs.csv'), newline='') as fh:
        rows = list(csv.DictReader(fh))
    out = {k: np.array([r[k] for r in rows]) for k in rows[0]}
    out['cell'] = out['cell'].astype(int)
    out['day'] = out['day'].astype(float).astype(int)
    out['clone'] = out['clone'].astype(int)
    if 'well' in out:
        out['well'] = out['well'].astype(int)
    assert np.array_equal(out['cell'], np.arange(len(rows)))
    return out


def cohort_clones(clone, cohort):
    """Clones within a cohort: a clone label shared by two cohorts (separate cultures) is two clones. Cells without a
    cohort take their clone's commonest cohort."""
    clone = np.asarray(clone)
    if cohort is None:
        return clone.copy(), 0
    cohort = np.asarray(cohort).astype(str).copy()
    has = clone >= 0
    for c in np.unique(clone[has & (cohort == '')]):
        vals, cnt = np.unique(cohort[(clone == c) & (cohort != '')], return_counts=True)
        if len(vals):
            cohort[(clone == c) & (cohort == '')] = vals[cnt.argmax()]
    key = np.where(has, np.char.add(np.char.add(cohort, '|'), clone.astype(str)), '')
    u, inv = np.unique(key, return_inverse=True)
    new = np.where(has, inv, -1)
    if '' in u:                                                   # keep -1 for cells without a clone
        blank = int(np.flatnonzero(u == '')[0])
        new = np.where(inv == blank, -1, np.where(inv > blank, inv - 1, inv))
    split = int(len(np.unique(new[has])) - len(np.unique(clone[has])))
    return new, split


def load(name, min_later=None):
    """The scored set and its truth. min_later overrides the registered minimum of later end-state cells per clone
    (plan section 12: the minimum is chosen by precision, from 2 upward)."""
    cfg = dict(DATASETS[name])
    if min_later is not None:
        cfg['min_later'] = int(min_later)
    man = manifest(name)
    ends = list(man['ends'])
    o = read_obs(name)
    clone, split = cohort_clones(o['clone'], o.get(cfg['cohort']) if cfg['cohort'] else None)
    later = np.isin(o['day'], cfg['later_days']) & np.isin(o['end'], ends) & (clone >= 0)
    K = len(ends)
    top = int(clone.max()) + 2
    tot = np.zeros((top, K))
    for j, e in enumerate(ends):
        np.add.at(tot[:, j], clone[later & (o['end'] == e)], 1)
    n_clone = tot.sum(1)
    early = np.isin(o['day'], cfg['early_days']) & ~np.isin(o['end'], ends) & (clone >= 0)
    rows = np.flatnonzero(early & (n_clone[np.clip(clone, 0, None)] >= cfg['min_later']))
    counts = tot[clone[rows]]
    keys = np.array(['|'.join(str(o[s][i]) for s in cfg['strata']) for i in range(len(o['cell']))])
    strata = {}
    for s in np.unique(keys[later]):
        E = np.zeros((top, K))
        sel = later & (keys == s)
        for j, e in enumerate(ends):
            np.add.at(E[:, j], clone[sel & (o['end'] == e)], 1)
        strata[s] = E[clone[rows]]
    return dict(dataset=name, ends=ends, rows=rows, counts=counts, n=counts.sum(1), clone_of_row=clone[rows],
                strata_counts=strata, strata=cfg['strata'], clones_split_by_cohort=split,
                end_cells=np.array([(o['end'] == e).sum() for e in ends], float),
                scored_cells=int(len(rows)), scored_clones=int(len(np.unique(clone[rows]))),
                rule=dict(early_days=cfg['early_days'], later_days=cfg['later_days'], min_later=cfg['min_later']))


def load_same_sample(name, day, min_end=None):
    """Tier 1b (single-time designs, plan section 5): the truth of a progenitor-state cell is the end-state composition
    of its clone-mates in the same sample. On a discovery dataset one time point stands for such a design: the scored
    cells are the cells of that day without an end annotation, in a clone (within its cohort) with at least min_end
    (default: the primary minimum) end-state cells of that day; their truth is the clone's end-state cells of that day.
    The scored cell itself has no end annotation, so it never counts towards its own truth. The noise correction's
    strata are the dataset's strata within that day (LARRY: the well; CellTag: none, so pooled). The abundance floor
    reads the end populations of that day's snapshot (end_cells). Returns the layout of load()."""
    cfg = dict(DATASETS[name])
    min_end = int(PRIMARY_MIN_LATER if min_end is None else min_end)
    man = manifest(name)
    ends = list(man['ends'])
    o = read_obs(name)
    clone, split = cohort_clones(o['clone'], o.get(cfg['cohort']) if cfg['cohort'] else None)
    today = o['day'] == int(day)
    later = today & np.isin(o['end'], ends) & (clone >= 0)
    K = len(ends)
    top = int(clone.max()) + 2
    tot = np.zeros((top, K))
    for j, e in enumerate(ends):
        np.add.at(tot[:, j], clone[later & (o['end'] == e)], 1)
    n_clone = tot.sum(1)
    early = today & ~np.isin(o['end'], ends) & (clone >= 0)
    rows = np.flatnonzero(early & (n_clone[np.clip(clone, 0, None)] >= min_end))
    counts = tot[clone[rows]]
    strata_cols = [c for c in cfg['strata'] if c != 'day']
    keys = np.array(['|'.join(str(o[c][i]) for c in strata_cols) for i in range(len(o['cell']))])
    strata = {}
    for k in np.unique(keys[later]):
        E = np.zeros((top, K))
        sel = later & (keys == k)
        for j, e in enumerate(ends):
            np.add.at(E[:, j], clone[sel & (o['end'] == e)], 1)
        strata[k] = E[clone[rows]]
    return dict(dataset=name, ends=ends, rows=rows, counts=counts, n=counts.sum(1), clone_of_row=clone[rows],
                strata_counts=strata, strata=tuple(strata_cols), clones_split_by_cohort=split,
                end_cells=np.array([((o['end'] == e) & today).sum() for e in ends], float),
                scored_cells=int(len(rows)), scored_clones=int(len(np.unique(clone[rows]))),
                rule=dict(design='same sample', day=int(day), min_end=min_end))


def fill_missing(P, floor_row):
    """Section 19's primary rule: a scored cell without an estimate (a row with any non-finite share) receives the
    abundance reference. Returns the filled shares and the mask of cells the tool covers."""
    P = np.asarray(P, float).copy()
    covered = np.all(np.isfinite(P), axis=1)
    P[~covered] = np.asarray(floor_row, float)
    return P, covered


PRIMARY_MIN_LATER = 2                              # plan, section 21: the primary minimum of later end-state cells


def primary_reference(name, rows):
    """The reference trained on clones (clone_reference), trained on the scored set at the primary minimum of later
    cells (plan, section 21, on 5.4) and cross-fitted by clone there, returned for the given scored rows (cell
    indices; every row of a set at a higher minimum is a row of the primary set)."""
    t = load(name, PRIMARY_MIN_LATER)
    X = np.load(os.path.join(inputs_dir(name), 'pca50.npy')).astype(float)[t['rows']]
    y = t['counts'] / t['counts'].sum(1, keepdims=True)
    m = clone_reference(X, y, t['clone_of_row'])
    pos = {int(c): i for i, c in enumerate(t['rows'])}
    missing = [int(r) for r in rows if int(r) not in pos]
    assert not missing, f'{len(missing)} rows are not in the primary scored set'
    return m[[pos[int(r)] for r in rows]]


def clone_reference(X, y, clone_of_row, folds=5, k=15, seed=0):
    """The reference trained on clones (plan section 4): what cell state alone allows. For each fold of clones, a
    k-nearest-neighbour regression on cell state (X, e.g. the shared PCs) from the scored cells of the other folds to
    their clonal compositions y; predictions for the held-out fold. Cross-fitted by clone, so no cell's own clone
    informs its prediction (STAGE_B_TODO.md)."""
    from sklearn.neighbors import NearestNeighbors
    X = np.asarray(X, float)
    y = np.asarray(y, float)
    u = np.unique(clone_of_row)
    fold_of = dict(zip(np.random.default_rng(seed).permutation(u), np.arange(len(u)) % folds))
    f = np.array([fold_of[c] for c in clone_of_row])
    out = np.full_like(y, np.nan)
    for q in range(folds):
        tr, te = f != q, f == q
        if not te.any():
            continue
        nn = NearestNeighbors(n_neighbors=min(k, int(tr.sum()))).fit(X[tr])
        idx = nn.kneighbors(X[te], return_distance=False)
        out[te] = y[tr][idx].mean(1)
    return out
