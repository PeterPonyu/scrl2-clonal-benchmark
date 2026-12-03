"""Gate 1b, try tool 4: MARGARET, one run on the shared CellTag inputs.

Feasibility only (notes/benchmark/GATE1B.md): no score, no truth read, and the clone column of obs.csv is never read
(only the columns named in KEEP are kept from each row).

Tool: github.com/Zafar-Lab/Margaret at d64b544 (last commit, 2023-04-28), the modules under margaret/ imported as the
README says (that folder as the working directory, here put on sys.path). No change to the code.

Why the steps are called one by one. The README's workflow is in three Colab notebooks (not fetched: outside the
permitted downloads). The package's own pipeline function, core.run_metti_v2, cannot run at this commit: it calls
compute_undirected_cluster_connectivity(..., threshold=...) although that parameter was renamed z_threshold in
21d509b, and compute_trajectory_graph_v2(pseudotime, adj_cluster, communities) without its required d_connectivity.
The runner therefore calls the same functions in run_metti_v2's order with run_metti_v2's defaults (n_episodes 10,
n_metric_epochs 10, code_size 10, use_rep X_pca, c_backend louvain, empty cluster/neighbour/trainer kwargs, viz umap,
n_neighbors_ti 30, threshold 0.5 passed under its current name z_threshold, random_state 0 via the same three seeds
as core.seed_everything), stops before the directed trajectory graph (not used by the fate step), and then runs the
fate step at its defaults:
  sample_waypoints(ad, adj_dist)                          # n_waypoints 10, kmpp
  ad.uns['metric_terminal_cells'] = supplied end states   # instead of get_terminal_states/get_terminal_cells
  compute_diff_potential(ad, adj_dist, adj_cluster)       # lrw similarity, knn 30, std_factor 1 -> obsm['metric_branch_probs']
core.py itself is not imported (it imports palantir, which only its run_palantir comparison uses).
Device: 'cpu' (the default 'cuda' is optional; CPU build of PyTorch).

Start: the root cell (is_root), as ad.uns['start_id']. End states supplied: MARGARET absorbs into one terminal cell
per terminal state, the cell of highest MARGARET pseudotime in the state (get_terminal_cells' rule); here, per fate,
the end cell (Reprogrammed or Failed) of highest metric_pseudotime_v2. The branch probabilities then have one column
per fate.
Input: X = log1p HVG matrix (sparse), obsm['X_pca'] = the shared 50 PCs.

Output: results/benchmark/gate1b/margaret/shares.npz (shares = metric_branch_probs in the order Reprogrammed, Failed,
for the cells with finite values; cells = their indices; raw = all cells, NaN where MARGARET gives none).

Usage (from the repository root, through the wrapper):
  bash benchmark/gate1b/run_capped.sh margaret 0 -- env/bench-margaret/bin/python -I benchmark/gate1b/margaret/run.py
"""
import csv
import json
import os
import random
import shutil
import sys
import time

import numpy as np
import pandas as pd
import scipy.sparse as sp

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..', '..'))
INP = os.path.join(ROOT, 'results', 'benchmark', 'gate1b', 'inputs', 'celltag')
OUT = os.path.join(ROOT, 'results', 'benchmark', 'gate1b', 'margaret')
SRC = os.path.join(ROOT, 'env', 'bench-src', 'margaret', 'margaret')
FATES = ('Reprogrammed', 'Failed')
KEEP = ('cell', 'end', 'is_root')   # never 'clone'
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
    return cell, np.asarray([r[1] for r in rows], dtype=object), np.asarray([r[2] for r in rows]) == 'True'


def pipeline(ad, names, end, root, work, n_episodes=10, n_metric_epochs=10):
    """run_metti_v2's steps at its defaults, then the fate step with the end states supplied. Returns the branch
    probabilities (DataFrame, cells x terminal cells) and the terminal cell per fate. n_episodes and n_metric_epochs
    are changed only by the smoke test on synthetic data."""
    import networkx as nx
    import torch
    from sklearn.neighbors import NearestNeighbors
    from train_metric import train_metric_learner
    from utils.plot import generate_plot_embeddings
    from models.ti.connectivity import compute_undirected_cluster_connectivity
    from models.ti.graph import compute_connectivity_graph
    from models.ti.pseudotime_v2 import compute_pseudotime
    from models.ti.downstream import sample_waypoints, compute_diff_potential

    log('torch', torch.__version__, 'threads', torch.get_num_threads())
    random.seed(0)
    np.random.seed(0)
    torch.manual_seed(0)
    ad.uns['start_id'] = root
    ad.obsm['X'] = ad.X
    train_metric_learner(ad, n_episodes=n_episodes, n_metric_epochs=n_metric_epochs, obsm_data_key='X_pca',
                         code_size=10, backend='louvain', save_path=os.path.join(work, 'checkpoint'),
                         cluster_kwargs={}, nn_kwargs={}, trainer_kwargs={}, device='cpu')
    log('metric learning done; clusters', int(ad.obs['metric_clusters'].nunique()))
    ad.obsm['metric_viz_embedding'] = generate_plot_embeddings(ad.obsm['metric_embedding'], method='umap',
                                                               random_state=0)
    log('viz embedding done')
    communities = ad.obs['metric_clusters'].to_numpy().astype(int)
    Xe = ad.obsm['metric_embedding']
    nbrs = NearestNeighbors(n_neighbors=30, metric='euclidean').fit(Xe)
    adj_dist = nbrs.kneighbors_graph(Xe, mode='distance')
    adj_conn = nbrs.kneighbors_graph(Xe)
    un_connectivity, un_scores = compute_undirected_cluster_connectivity(communities, adj_conn, z_threshold=0.5)
    ad.uns['metric_undirected_connectivities'] = un_connectivity
    ad.uns['metric_undirected_scores'] = un_scores
    g_undirected, node_positions = compute_connectivity_graph(ad.obsm['metric_viz_embedding'], communities,
                                                              un_connectivity, mode='undirected')
    ad.uns['metric_undirected_graph'] = g_undirected
    adj_cluster = nx.to_pandas_adjacency(g_undirected)
    log('undirected cluster graph: nodes', g_undirected.number_of_nodes(), 'edges', g_undirected.number_of_edges())
    pseudotime = compute_pseudotime(ad, [root], adj_dist, adj_cluster)
    log('pseudotime done; zero (unreachable) cells', int((pseudotime == 0).sum()))

    # fate step at its defaults, end states supplied
    adj_dense = np.asarray(adj_dist.todense())
    sample_waypoints(ad, adj_dense)
    log('waypoints', len(ad.uns['metric_waypoints']))
    t_cells = []
    for f in FATES:
        pt_f = pseudotime.loc[names[end == f]]
        t_cells.append(pt_f.idxmax())
    ad.uns['metric_terminal_cells'] = list(t_cells)
    log('terminal cells', dict(zip(FATES, t_cells)))
    ent, bps = compute_diff_potential(ad, adj_dense, adj_cluster)
    log('diff potential done')
    return bps, t_cells


def main():
    os.makedirs(OUT, exist_ok=True)
    work = os.path.join(OUT, 'work')
    os.makedirs(work, exist_ok=True)
    sys.path.insert(0, SRC)
    import scanpy as sc

    cell, end, is_root = read_obs()
    X = sp.load_npz(os.path.join(INP, 'X_hvg_log1p.npz')).tocsr()
    with open(os.path.join(INP, 'genes_hvg.txt')) as fh:
        genes = fh.read().split()
    names = np.asarray(['c%d' % i for i in cell])
    ad = sc.AnnData(X=X, obs=pd.DataFrame(index=names), var=pd.DataFrame(index=genes))
    ad.obsm['X_pca'] = np.load(os.path.join(INP, 'pca50.npy'))
    root = names[is_root][0]
    log('inputs', ad.shape, 'root', root, {f: int((end == f).sum()) for f in FATES})
    bps, t_cells = pipeline(ad, names, end, root, work)

    raw = bps.loc[names, t_cells].to_numpy(dtype=np.float64)
    ok = np.isfinite(raw).all(1) & (raw.sum(1) > 0)
    np.savez(os.path.join(OUT, 'shares.npz'), shares=raw[ok], cells=cell[ok], raw=raw, raw_cells=cell,
             fates=np.asarray(FATES), terminal_cells=np.asarray([int(t[1:]) for t in t_cells]))
    shutil.rmtree(work, ignore_errors=True)
    info = dict(cells=int(len(cell)), output_shape=list(raw.shape), cells_with_estimate=int(ok.sum()),
                cells_without_estimate=int((~ok).sum()), terminal_cells=[int(t[1:]) for t in t_cells],
                clusters=int(ad.obs['metric_clusters'].nunique()), waypoints=len(set(ad.uns['metric_waypoints'])),
                rowsum_range=[float(np.nanmin(raw.sum(1))), float(np.nanmax(raw.sum(1)))],
                seconds=round(time.time() - T0, 1))
    with open(os.path.join(OUT, 'run_info.json'), 'w') as fh:
        json.dump(info, fh, indent=1)
    log('done', json.dumps(info))


if __name__ == '__main__':
    main()
