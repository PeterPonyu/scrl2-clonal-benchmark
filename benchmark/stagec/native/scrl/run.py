"""The native arm: scRL 2.0.0 (PyPI scrl-fatedecision) in its own pipeline (plan, section 22): the steps of its documented
workflow, every argument at the released function's default; a tutorial's own value does not replace a default. A first
native run used the tutorials' values (target_sum 1e4, max_value 10, the fate example's 3-D UMAP) and is kept as
scrl_native_run<k>_tutorial_values.

Sources: the README of 2.0.0 (https://pypi.org/project/scrl-fatedecision/2.0.0/), whose Quick Start gives the
preprocessing, and its "Exact solution" section and documentation page (https://scrl.readthedocs.io/en/latest/exact.html,
whose source equals tag v2.0.0's), the documentation's one route from expression to fate probabilities:
  sc.pp.normalize_total(ad); sc.pp.log1p(ad); sc.pp.scale(ad)  # defaults: the median total; no clipping
  sc.pp.pca(ad, n_comps=50)                    # 50 = the default; every gene: the workflow selects no variable genes,
                                               # and scale() on every gene gives the dense matrix this run holds
  sc.pp.neighbors(ad); sc.tl.umap(ad)          # defaults: 15 neighbours; a 2-D UMAP (the fate example's 3 is its own)
  sc.tl.leiden(ad)                             # cluster labels
  gres = scRL.grids_from_embedding(X_umap)     # 2-D defaults: n 50, 'scan'
  scRL.project_cluster(gres, clusters)
  scRL.align_pseudotime(gres, early_cluster, seed=0)
  scRL.fate_probabilities(gres, {lineage: cluster})           # forward 0.25, steps 5000, min_reached 0.5
The start and the ends enter as clusters, the documented route: the start cells form the cluster 'start' and each end
population a cluster of its name; every other cell takes its Leiden cluster. The installation lacks leidenalg, which
scanpy's default Leiden needs; scanpy's documented alternative, flavor='igraph' (n_iterations 2, undirected), is used.
The shares are the cell values divided by their sum, as in the matched runner (project_cells documents the division
for cells); a cell reaching no end has no estimate.
Input: the expression as stored (every gene expressed in at least one cell; shared.full_expression), the start cells
and the end populations of obs.csv. Output: $BENCH_OUT/scrl_native.
"""
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', '..', 'stageb', 'include'))
import shared as S  # noqa: E402

import anndata as ad  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import scanpy as sc  # noqa: E402
import scRL  # noqa: E402


def main():
    o = S.obs()
    X, genes = S.full_expression()
    a = ad.AnnData(X=X, obs=pd.DataFrame(index=['c%d' % i for i in o['cell']]), var=pd.DataFrame(index=genes))
    a.var_names_make_unique()
    S.stamp('cells', a.n_obs, 'genes', a.n_vars, '; scRL', scRL.__version__, '; scanpy', sc.__version__)
    sc.pp.normalize_total(a)
    sc.pp.log1p(a)
    sc.pp.scale(a)
    sc.pp.pca(a, n_comps=50)
    sc.pp.neighbors(a)
    sc.tl.umap(a)
    sc.tl.leiden(a, flavor='igraph', n_iterations=2, directed=False)
    S.stamp('preprocessing, 2-D UMAP and Leiden done')
    leiden = a.obs['leiden'].astype(str).to_numpy()
    group = np.where(o['is_start'], 'start', np.where(o['end'] != '', o['end'], np.char.add('c', leiden)))
    gres = scRL.grids_from_embedding(np.asarray(a.obsm['X_umap'], dtype=float))
    scRL.project_cluster(gres, clusters=pd.Series(pd.Categorical(group)))
    scRL.align_pseudotime(gres, 'start', seed=0)
    scRL.fate_probabilities(gres, {f: f for f in S.FATES})
    emb = gres.embedding
    V = np.column_stack([np.asarray(emb['fate_' + f], dtype=float) for f in S.FATES])
    assert V.shape[0] == a.n_obs, (V.shape, a.n_obs)
    reached = np.asarray(emb['fate_reached'], dtype=float)
    top = np.asarray(emb['fate_top']).astype(str)
    S.stamp('grid points kept', len(gres.grids['mapped_grids']), '; cells reaching neither end',
            int((V.sum(1) == 0).sum()), "; cells marked 'none'", int((top == 'none').sum()))
    S.save_shares('scrl_native', S.renorm(V),
                  note="scRL in its own pipeline at the functions' defaults (a 2-D UMAP grid); cell values divided by "
                       'their sum',
                  versions=dict(scRL=scRL.__version__, scanpy=sc.__version__, numpy=np.__version__),
                  settings=dict(pipeline='normalize_total, log1p, scale, PCA 50 on every gene, neighbours, 2-D UMAP, '
                                         'Leiden (igraph), all at defaults; grid defaults in 2-D',
                                start="'start' cluster, seed 0", ends='one cluster per end population',
                                cells_marked_none=int((top == 'none').sum()),
                                cells_reaching_neither_end=int((V.sum(1) == 0).sum()),
                                reached_median=float(np.median(reached)), genes=int(a.n_vars)),
                  raw=dict(values=V, reached=reached))


if __name__ == '__main__':
    main()
