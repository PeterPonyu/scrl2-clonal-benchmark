"""Stage B: the floors (plan, section 4: references never ranked with the entrants), on the shared inputs of the dataset
named by BENCH_DATASET, written like an entrant's shares (results/<BENCH_OUT>/floor_<name>/).

- floor_abundance: every cell gets the end populations' relative sizes (the abundance reference; skill 0 by
  construction, and the fill of section 19 for cells without an estimate).
- floor_centroid: every cell gets share 1 for the end population whose centroid in the shared PCs is nearest.
- floor_absorption: undirected absorption. A random walk on the shared 15-NN graph (connectivity weights, symmetric,
  no direction from pseudotime), row-normalised; the end cells absorb; the share of each end is the probability of
  being absorbed there first, by a sparse direct solve.
Usage  BENCH_DATASET=<dataset> BENCH_OUT=<dir> env/bench-main/bin/python -I benchmark/stageb/floors.py
"""
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), 'include'))
import shared as S  # noqa: E402

import numpy as np  # noqa: E402
import scipy  # noqa: E402
import scipy.sparse as sp  # noqa: E402
import scipy.sparse.linalg as spla  # noqa: E402


def main():
    o = S.obs()
    n = len(o['cell'])
    K = len(S.FATES)
    end_of = np.array([S.FATES.index(e) if e in S.FATES else -1 for e in o['end']])
    counts = np.bincount(end_of[end_of >= 0], minlength=K).astype(float)
    versions = dict(numpy=np.__version__, scipy=scipy.__version__)
    S.save_shares('floor_abundance', np.tile(counts / counts.sum(), (n, 1)),
                  note='the end populations\' relative sizes for every cell', versions=versions,
                  settings=dict(end_cells={f: int(c) for f, c in zip(S.FATES, counts)}))

    X = S.pca().astype(np.float64)
    cent = np.stack([X[end_of == j].mean(0) for j in range(K)])
    d = ((X[:, None, :] - cent[None, :, :]) ** 2).sum(-1)
    P = np.zeros((n, K))
    P[np.arange(n), d.argmin(1)] = 1.0
    S.save_shares('floor_centroid', P, note='share 1 for the end population with the nearest centroid in the shared '
                                            'PCs', versions=versions, settings=dict(space='shared 50 PCs'))

    W, _ = S.graph()
    W = sp.csr_matrix(W.maximum(W.T), dtype=np.float64)
    deg = np.asarray(W.sum(1)).ravel()
    T = sp.diags(1.0 / np.where(deg > 0, deg, 1.0)) @ W
    ends = end_of >= 0
    tr = np.flatnonzero(~ends)
    Q = T[tr][:, tr].tocsc()
    R = T[tr][:, np.flatnonzero(ends)]
    onehot = sp.csr_matrix((np.ones(int(ends.sum())), (np.arange(int(ends.sum())), end_of[ends])),
                           shape=(int(ends.sum()), K))
    B = (R @ onehot).toarray()
    lu = spla.splu((sp.identity(len(tr), format='csc') - Q))
    H = lu.solve(B)
    A = np.zeros((n, K))
    A[tr] = H
    A[ends] = onehot.toarray()
    reach = A[tr].sum(1)
    S.save_shares('floor_absorption', S.renorm(A), note='undirected absorption on the shared 15-NN graph; rows '
                                                        'renormalised over the ends', versions=versions,
                  settings=dict(graph='shared 15-NN connectivities, symmetrised', absorbing='the end cells',
                                transient_cells=int(len(tr)), absorbed_mass_min=float(reach.min())))


if __name__ == '__main__':
    main()
