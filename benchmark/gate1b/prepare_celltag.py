"""Gate 1b, shared inputs: the smallest discovery dataset (CellTag reprogramming, CoSpar's preprocessed file) put into
plain files that every "try" tool reads alike (notes/benchmark/GATE1B.md).

The pipeline mirrors the registered matrix's for CellTag (notes/PREREGISTRATION.md, section 1.3), written anew here so
that nothing under benchmark/ imports from analysis/:
  log1p of X as stored; 2,000 variable genes (Seurat flavour); 50 PCs (ARPACK, seed 0); 15-NN graph on the PCs (seed 0);
  start cells = the registered Leiden start cluster (results/matrix/celltag_start.json); root = the start cell nearest
  the start cells' PC centroid; diffusion map (15) and DPT; a 2-D UMAP (seed 0) for tools that need an embedding.
  End states: Reprogrammed and Failed (state_info). No fate share is computed and no truth is read.

Writes results/benchmark/gate1b/inputs/celltag/: obs.csv, X_hvg_log1p.npz, X_hvg_stored.npz, genes_hvg.txt,
pca50.npy, knn15_connectivities.npz, knn15_distances.npz, dpt.npy, umap2d.npy, celltag_gate1b.h5ad, manifest.json.

Usage  env/matrix/bin/python -I benchmark/gate1b/prepare_celltag.py
"""
import json
import os

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
SRC = '/home/zeyufu/Desktop/data/datasets/LineageTraced/celltag_reprogramming_cospar/CellTagging_adata_preprocessed.h5ad'
START = os.path.join(ROOT, 'results', 'matrix', 'celltag_start.json')
OUT = os.path.join(ROOT, 'results', 'benchmark', 'gate1b', 'inputs', 'celltag')
ENDS = ('Reprogrammed', 'Failed')


def main():
    os.makedirs(OUT, exist_ok=True)
    a0 = ad.read_h5ad(SRC)
    stored = sp.csr_matrix(a0.X, dtype=np.float32)
    C = sp.csr_matrix(a0.obsm['X_clone'])
    per = np.diff(C.indptr)
    clone = np.full(a0.n_obs, -1)
    clone[per > 0] = np.asarray(C.argmax(1)).ravel()[per > 0]
    day = a0.obs['time_info'].astype(str).str.extract(r'(\d+)')[0].astype(int).to_numpy()
    state = a0.obs['state_info'].astype(str).to_numpy()

    a = ad.AnnData(stored.copy())
    a.var_names = list(a0.var_names)
    sc.pp.log1p(a)
    sc.pp.highly_variable_genes(a, n_top_genes=2000, flavor='seurat')
    hv = a.var['highly_variable'].to_numpy()
    a = a[:, hv].copy()
    sc.pp.pca(a, n_comps=50, svd_solver='arpack', random_state=0)
    a.obs_names = [f'c{i}' for i in range(a.n_obs)]
    sc.pp.neighbors(a, n_neighbors=15, n_pcs=50, use_rep='X_pca', random_state=0)
    with open(START) as fh:
        st = np.asarray(json.load(fh)['cells'], int)
    smask = np.zeros(a.n_obs, bool)
    smask[st] = True
    pcs = np.asarray(a.obsm['X_pca'], np.float64)
    root = int(st[np.argmin(((pcs[st] - pcs[st].mean(0)) ** 2).sum(1))])
    sc.tl.diffmap(a, n_comps=15)
    a.uns['iroot'] = root
    sc.tl.dpt(a)
    dpt = a.obs['dpt_pseudotime'].to_numpy(float).copy()
    fin = np.isfinite(dpt)
    dpt[~fin] = dpt[fin].max()
    sc.tl.umap(a, n_components=2, random_state=0)

    end = np.where(np.isin(state, ENDS), state, '')
    obs = pd.DataFrame(dict(cell=np.arange(a.n_obs), state=state, day=day, clone=clone, is_start=smask,
                            end=end, is_root=np.arange(a.n_obs) == root))
    obs.to_csv(os.path.join(OUT, 'obs.csv'), index=False)
    sp.save_npz(os.path.join(OUT, 'X_hvg_log1p.npz'), sp.csr_matrix(a.X, dtype=np.float32))
    sp.save_npz(os.path.join(OUT, 'X_hvg_stored.npz'), stored[:, hv])
    np.savetxt(os.path.join(OUT, 'genes_hvg.txt'), np.asarray(a.var_names), fmt='%s')
    np.save(os.path.join(OUT, 'pca50.npy'), pcs.astype(np.float32))
    sp.save_npz(os.path.join(OUT, 'knn15_connectivities.npz'), sp.csr_matrix(a.obsp['connectivities']))
    sp.save_npz(os.path.join(OUT, 'knn15_distances.npz'), sp.csr_matrix(a.obsp['distances']))
    np.save(os.path.join(OUT, 'dpt.npy'), dpt)
    np.save(os.path.join(OUT, 'umap2d.npy'), np.asarray(a.obsm['X_umap'], np.float32))

    b = ad.AnnData(sp.csr_matrix(a.X, dtype=np.float32), obs=obs.set_index(pd.Index([f'c{i}' for i in range(a.n_obs)])))
    b.var_names = list(a.var_names)
    b.layers['stored'] = stored[:, hv]
    b.obsm['X_pca'] = pcs.astype(np.float32)
    b.obsm['X_umap'] = np.asarray(a.obsm['X_umap'], np.float32)
    b.obsp['connectivities'] = a.obsp['connectivities']
    b.obsp['distances'] = a.obsp['distances']
    b.obs['dpt'] = dpt
    for c in ('state', 'end'):
        b.obs[c] = b.obs[c].astype(str)
    b.write_h5ad(os.path.join(OUT, 'celltag_gate1b.h5ad'))

    man = dict(source=SRC, cells=int(a.n_obs), genes_hvg=int(hv.sum()), ends=list(ENDS),
               start='registered Leiden start cluster, results/matrix/celltag_start.json', start_cells=int(smask.sum()),
               root=root, days=sorted(int(x) for x in np.unique(day)),
               end_cells={e: int((state == e).sum()) for e in ENDS}, cells_by_day={int(k): int(v) for k, v in
                                                                                  zip(*np.unique(day, return_counts=True))},
               dpt_finite=float(fin.mean()), versions=dict(scanpy=sc.__version__, anndata=ad.__version__,
                                                           numpy=np.__version__))
    with open(os.path.join(OUT, 'manifest.json'), 'w') as fh:
        json.dump(man, fh, indent=1)
    print(json.dumps(man, indent=1))


if __name__ == '__main__':
    main()
