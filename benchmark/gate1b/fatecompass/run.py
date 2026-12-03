"""Gate 1b, try tool 5: FateCompass, one run on the shared CellTag inputs.

Feasibility only (notes/benchmark/GATE1B.md): no score, no truth read, and the clone column of obs.csv is never read
(only the columns named in KEEP are kept from each row).

Tool: github.com/sarajimenez/fatecompass at dd0af70 (last commit, 2023-12-04), fatecompass.py imported from the
repository root (the README: "The FateCompass module is provided in the fatecompass.py file"). No change to the code.

The differentiation-potential path (tutorials/fatecompass_basics_differentiation_potential.ipynb), as the tutorial
calls it:
  graph_fatecompass(adata, mode='potential', basis='umap', components=10, n_neighbors=50)
      # no defaults; the tutorial's values. basis 'umap' runs sc.tl.umap(n_components=10) on adata.uns['neighbors'],
      # here the shared 15-NN graph on the 50 PCs.
  diff_potential_driven_stochastic_simulations(adata, cell_types_key='state', mode='prior_knowledge_indices',
                                               initial_fate=[], end_fates=[], numiter=1000, numsimcells=1000)
      # numiter and numsimcells default to 1e3, a float that np.zeros and range() reject, so the same value is passed
      # as an int (the tutorial passes 2000 and 1000).
  fate_probabilities(adata, cell_types_key='state')          -> adata.uns['fate_pbbs']
Prior knowledge ('prior_knowledge_indices', adata.uns['nodes_fatecompass']): the root cell (is_root) first, then the
end nodes chosen by FateCompass's own 'cell_types' rule for this size: the first den cells of each end type, den =
1/0.02 = 50 when n_obs > 1e4 (each end node carries 1/den of the sink charge in either mode).
cell_types_key 'state' = the dataset's state_info (Failed, Others, Reprogrammed); the end types are Reprogrammed and
Failed.

Output: results/benchmark/gate1b/fatecompass/shares.npz
  raw, raw_columns: fate_pbbs as returned (count/(count+1) per category, all cells);
  raw_rownorm_all: raw normalised by row over all categories;
  shares, cells: Reprogrammed and Failed normalised by row over the two, for the cells some walk visited with
    positive two-fate mass (the others get no estimate).

Usage (from the repository root, through the wrapper):
  bash benchmark/gate1b/run_capped.sh fatecompass 0 -- env/bench-fatecompass/bin/python -I benchmark/gate1b/fatecompass/run.py
"""
import csv
import json
import os
import sys
import time

import numpy as np
import pandas as pd
import scipy.sparse as sp

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..', '..'))
INP = os.path.join(ROOT, 'results', 'benchmark', 'gate1b', 'inputs', 'celltag')
OUT = os.path.join(ROOT, 'results', 'benchmark', 'gate1b', 'fatecompass')
SRC = os.path.join(ROOT, 'env', 'bench-src', 'fatecompass')
FATES = ('Reprogrammed', 'Failed')
KEEP = ('cell', 'state', 'end', 'is_root')   # never 'clone'
T0 = time.time()


def log(*a):
    print('## [%7.1f s]' % (time.time() - T0), *a, flush=True)


def read_obs():
    with open(os.path.join(INP, 'obs.csv'), newline='') as fh:
        rd = csv.reader(fh)
        head = next(rd)
        idx = [head.index(k) for k in KEEP]
        rows = [[row[i] for i in idx] for row in rd]
    cell = np.asarray([r[0] for r in rows], int)
    assert np.array_equal(cell, np.arange(len(cell)))
    return (cell, np.asarray([r[1] for r in rows], dtype=object), np.asarray([r[2] for r in rows], dtype=object),
            np.asarray([r[3] for r in rows]) == 'True')


def build_adata(anndata):
    cell, state, end, is_root = read_obs()
    X = sp.load_npz(os.path.join(INP, 'X_hvg_log1p.npz')).tocsr()
    with open(os.path.join(INP, 'genes_hvg.txt')) as fh:
        genes = fh.read().split()
    names = ['c%d' % i for i in cell]
    obs = pd.DataFrame({'state': pd.Categorical(state)}, index=names)
    adata = anndata.AnnData(X=X, obs=obs, var=pd.DataFrame(index=genes))
    adata.obsm['X_pca'] = np.load(os.path.join(INP, 'pca50.npy'))
    adata.obsp['connectivities'] = sp.load_npz(os.path.join(INP, 'knn15_connectivities.npz')).tocsr()
    adata.obsp['distances'] = sp.load_npz(os.path.join(INP, 'knn15_distances.npz')).tocsr()
    adata.uns['neighbors'] = {'connectivities_key': 'connectivities', 'distances_key': 'distances',
                              'params': {'n_neighbors': 15, 'method': 'umap', 'random_state': 0,
                                         'metric': 'euclidean', 'use_rep': 'X_pca'}}
    return adata, cell, state, end, is_root


def main():
    os.makedirs(OUT, exist_ok=True)
    sys.path.insert(0, SRC)
    import anndata
    from fatecompass import graph_fatecompass, diff_potential_driven_stochastic_simulations, fate_probabilities

    adata, cell, state, end, is_root = build_adata(anndata)
    n = adata.n_obs
    den = int(1 / 0.1) if n < 5e3 else (int(1 / 0.05) if n < 1e4 else int(1 / 0.02))
    root = int(cell[is_root][0])
    end_nodes = [np.flatnonzero(state == f)[0:den] for f in FATES]
    nodes = np.concatenate([[root]] + end_nodes).astype(int)
    adata.uns['nodes_fatecompass'] = nodes
    log('inputs', adata.shape, 'categories', list(adata.obs['state'].cat.categories), 'root', root, 'den', den,
        'end nodes', [len(e) for e in end_nodes])

    graph_fatecompass(adata, 'potential', 'umap', 10, 50)
    log('graph done', adata.obsm['indices_fatecompass'].shape)
    diff_potential_driven_stochastic_simulations(adata, cell_types_key='state', mode='prior_knowledge_indices',
                                                 initial_fate=[], end_fates=[], numiter=1000, numsimcells=1000)
    log('simulations done', dict(adata.uns['num_trajectories']))
    fate_probabilities(adata, cell_types_key='state')
    log('fate probabilities done')

    fp = adata.uns['fate_pbbs']
    cols = [str(k) for k in fp.keys()]
    raw = np.column_stack([np.asarray(fp[k], dtype=np.float64) for k in fp.keys()])
    rs = raw.sum(1)
    with np.errstate(invalid='ignore', divide='ignore'):
        rownorm_all = raw / rs[:, None]
    two = raw[:, [cols.index(f) for f in FATES]]
    tw = two.sum(1)
    ok = np.isfinite(tw) & (tw > 0)
    np.savez(os.path.join(OUT, 'shares.npz'), shares=two[ok] / tw[ok, None], cells=cell[ok], raw=raw,
             raw_columns=np.asarray(cols), raw_rownorm_all=rownorm_all, raw_cells=cell, fates=np.asarray(FATES),
             nodes=nodes, num_trajectories=np.asarray([adata.uns['num_trajectories'][k] for k in cols]))
    info = dict(cells=int(n), raw_shape=list(raw.shape), raw_columns=cols,
                num_trajectories={k: int(v) for k, v in adata.uns['num_trajectories'].items()},
                cells_visited=int((rs > 0).sum()), cells_with_estimate=int(ok.sum()),
                cells_without_estimate=int(n - ok.sum()), seconds=round(time.time() - T0, 1))
    with open(os.path.join(OUT, 'run_info.json'), 'w') as fh:
        json.dump(info, fh, indent=1)
    log('done', json.dumps(info))


if __name__ == '__main__':
    main()
