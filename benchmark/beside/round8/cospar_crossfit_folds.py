"""Round 8 (post hoc; results/benchmark/beside/round8/cospar_crossfit/PLAN.md): the folds of CoSpar's cross-fitted
reference trained on clones, exactly the reference's folds.

For each eligible cohort at 12,000 cells, the truth at the primary minimum (score.truth through common.setup: open
clones only, the set-aside clones excluded by the scorer) gives the scored cells and their clones. The clones are split
into five folds as truth.clone_reference draws them (common.folds_of: the clones permuted with seed 0, a clone's fold
its position modulo 5). Check first: the nearest-neighbour reference rebuilt with these folds equals the scorer's
reference (score.reference) to 1e-12 on every scored cell; a difference stops the script.

Writes results/benchmark/beside/round8/cospar_crossfit/folds/<id>.json: per fold, the training clones (the other four
folds' clone keys, as obs.csv's column 'clone' holds them) and the held-out scored cells (snapshot positions).

  env/matrix/bin/python -I benchmark/beside/round8/cospar_crossfit_folds.py
"""
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..'))
import common as C  # noqa: E402

SC, T = C.SC, C.T
OUT = os.path.join(C.OUT, 'round8', 'cospar_crossfit', 'folds')
COHORTS = ('C4', 'C8', 'C2', 'C3', 'C5')


def knn_reference(X, y, fold, k=15):
    from sklearn.neighbors import NearestNeighbors
    out = np.full_like(y, np.nan)
    for q in range(5):
        tr, te = fold != q, fold == q
        nn = NearestNeighbors(n_neighbors=min(k, int(tr.sum()))).fit(X[tr])
        out[te] = y[tr][nn.kneighbors(X[te], return_distance=False)].mean(1)
    return out


def main():
    for cid in COHORTS:
        ctx = C.setup(cid, SC.PRIMARY)
        t, snap, acc = ctx['t'], ctx['snap'], ctx['acc']
        obs = SC.read_obs(ctx['inputs'])
        assert not (obs['scored'].to_numpy() & obs['set_aside'].to_numpy()).any(), f'{cid}: a scored cell set aside'
        pos = snap.pos(t['rows'])
        assert (pos >= 0).all()
        fold = C.folds_of(t['clone_of_row'])
        X = snap.array('pca50.npy')[pos]
        y = t['counts'] / t['counts'].sum(1, keepdims=True)
        diff = float(np.abs(knn_reference(X, y, fold) - acc.mhat).max())
        if diff > 1e-12:
            raise C.Mismatch(f'{cid}: the reference rebuilt with these folds differs from the scorer\'s by {diff}')
        keys = np.asarray(t['clone_key_of_row']).astype(str)
        folds = []
        for q in range(5):
            train = sorted(set(keys[fold != q]))
            test = sorted(set(keys[fold == q]))
            assert not set(train) & set(test)
            folds.append(dict(fold=q, train_clones=train, test_clones=test,
                              test_cells=[int(x) for x in pos[fold == q]], test_rows=[int(x) for x in t['rows'][fold == q]]))
        rec = dict(cohort=cid, dataset=ctx['name'], minimum=SC.PRIMARY, scored_cells=int(len(t['rows'])),
                   scored_clones=int(len(np.unique(keys))), ends=list(t['ends']), folds=folds,
                   reference_rebuilt_max_abs_difference=diff, reserved_clones_read=False,
                   note='training clones are the scored clones of the other four folds (open clones at the primary '
                        'minimum); set-aside clones are never among them (asserted)')
        C.write_json(os.path.join(OUT, f'{cid}.json'), rec)
        print(cid, 'scored', len(t['rows']), 'clones', rec['scored_clones'], 'fold sizes',
              [len(f['test_cells']) for f in folds], 'reference check', diff)


if __name__ == '__main__':
    main()
