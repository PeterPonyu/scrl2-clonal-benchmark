"""Stage B: the shared inputs for LARRY, the barcoded haematopoietic culture (discovery data), in the layout of gate 1b's
CellTag inputs (benchmark/gate1b/prepare_celltag.py), by the registered pipeline (notes/PREREGISTRATION.md, section 1.3),
written anew so that nothing under benchmark/ imports from analysis/:
  log1p of X as stored; 2,000 variable genes (Seurat flavour); 50 PCs (ARPACK, seed 0); 15-NN graph on the PCs (seed
  0); start cells = state 'undiff'; root = the start cell nearest the start cells' PC centroid; diffusion map (15)
  and DPT; UMAP in 2-D (seed 0) and in 3-D (min_dist 0.5, seed 0, the registered embedding of the lattice).
  Ends: the seven terminal states with at least 200 cells (Baso, Erythroid, Lymphoid, Mast, Meg, Monocyte,
  Neutrophil).
Truth fields, read only by the truth code: the clone (CoSpar's X_clone), and from the GEO metadata (GSM4185642) the
well, the library and the cohort (the experiment: LSK, LK or LK2, from the library name; two LK experiments share well
numbers). Each cell is matched to GEO by its SPRING coordinates and day among GEO's barcoded cells; cells without a
unique match get no well.
The shared partition (for the tools that take clusters) follows the rule of
benchmark/stageb/include/prepare_partition.py: the start cells and the ends as labelled, the other cells by Leiden at
resolution 1 (seed 0) on the shared graph; then groups of fewer than 50 other cells are marked unclustered ('-1'),
by merge_small_groups.py, which this script calls at its end (first applied on its own at 02:22 on 2026-11-25; the
independent review, finding 12, asked that a rebuild apply it too).
Writes results/benchmark/stageb/inputs/larry/: obs.csv, X_hvg_log1p.npz, X_hvg_stored.npz, genes_hvg.txt, pca50.npy,
knn15_connectivities.npz, knn15_distances.npz, dpt.npy, umap2d.npy, umap3d.npy, partition.csv, inputs.h5ad,
manifest.json. No fate share is computed and no truth is scored.
Usage  env/matrix/bin/python -I benchmark/stageb/data/prepare_larry.py
"""
import gzip
import json
import os
import sys

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.io
import scipy.sparse as sp

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..', '..'))
SRC = '/home/zeyufu/Desktop/data/datasets/LineageTraced/larry_invitro_cospar/LARRY_adata_preprocessed.h5ad'
GEO = '/home/zeyufu/Desktop/data/datasets/LineageTraced/weinreb2020_invitro_metadata_geo/GSM4185642_stateFate_inVitro'
OUT = os.path.join(ROOT, 'results', 'benchmark', 'stageb', 'inputs', 'larry')
ENDS = ('Baso', 'Erythroid', 'Lymphoid', 'Mast', 'Meg', 'Monocyte', 'Neutrophil')
START = 'undiff'


def geo_match(emb, day):
    """Row of the GEO metadata for each cell, by SPRING coordinates and day among GEO's barcoded cells (-1: none)."""
    m = pd.read_csv(GEO + '_metadata.txt.gz', sep='\t')
    with gzip.open(GEO + '_clone_matrix.mtx.gz', 'rb') as fh:
        C = sp.csr_matrix(scipy.io.mmread(fh))
    if C.shape[0] != len(m):
        C = C.T.tocsr()
    bar = np.diff(C.indptr) > 0
    key = lambda x, y, d: pd.Series([f'{a:.3f}|{b:.3f}|{int(c)}' for a, b, c in zip(x, y, d)])
    kg = key(m['SPRING-x'], m['SPRING-y'], m['Time point'])[bar]
    pos = pd.Series(np.flatnonzero(bar), index=kg.to_numpy())
    pos = pos[~pos.index.duplicated(keep=False)]
    kc = key(emb[:, 0], emb[:, 1], day)
    hit = kc.map(pos)
    hit[kc.duplicated(keep=False).to_numpy()] = np.nan              # identical cells: no unique match
    return m, hit.fillna(-1).astype(int).to_numpy()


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
    emb = np.asarray(a0.obsm['X_emb'], float)

    m, row = geo_match(emb, day)
    ok = row >= 0
    lib = np.where(ok, m['Library'].astype(str).to_numpy()[np.clip(row, 0, None)], '')
    well = np.where(ok, m['Well'].to_numpy()[np.clip(row, 0, None)].astype(int), -1)
    cohort = np.where(~ok, '', np.where(pd.Series(lib).str.startswith('LSK_'), 'LSK',
                                        np.where(pd.Series(lib).str.startswith('LK_'), 'LK', 'LK2')))

    a = ad.AnnData(stored.copy())
    a.var_names = list(a0.var_names)
    sc.pp.log1p(a)
    sc.pp.highly_variable_genes(a, n_top_genes=2000, flavor='seurat')
    hv = a.var['highly_variable'].to_numpy()
    a = a[:, hv].copy()
    sc.pp.pca(a, n_comps=50, svd_solver='arpack', random_state=0)
    a.obs_names = [f'c{i}' for i in range(a.n_obs)]
    sc.pp.neighbors(a, n_neighbors=15, n_pcs=50, use_rep='X_pca', random_state=0)
    smask = state == START
    pcs = np.ascontiguousarray(np.asarray(a.obsm['X_pca'], np.float64))
    st = np.flatnonzero(smask)
    root = int(st[np.argmin(((pcs[st] - pcs[st].mean(0)) ** 2).sum(1))])
    sc.tl.diffmap(a, n_comps=15)
    a.uns['iroot'] = root
    sc.tl.dpt(a)
    dpt = a.obs['dpt_pseudotime'].to_numpy(float).copy()
    fin = np.isfinite(dpt)
    dpt[~fin] = dpt[fin].max()
    sc.tl.umap(a, n_components=2, random_state=0)
    u2 = np.ascontiguousarray(np.asarray(a.obsm['X_umap'], np.float32))
    sc.tl.umap(a, n_components=3, min_dist=0.5, random_state=0)
    u3 = np.ascontiguousarray(np.asarray(a.obsm['X_umap'], np.float32))
    sc.tl.leiden(a, resolution=1.0, random_state=0, key_added='leiden')
    leiden = a.obs['leiden'].astype(str).to_numpy()

    end = np.where(np.isin(state, ENDS), state, '')
    group = np.where(smask, 'start', np.where(end != '', end, np.char.add('c', leiden.astype(str))))
    obs = pd.DataFrame(dict(cell=np.arange(a.n_obs), state=state, day=day, clone=clone, is_start=smask, end=end,
                            is_root=np.arange(a.n_obs) == root, well=well, library=lib, cohort=cohort))
    obs.to_csv(os.path.join(OUT, 'obs.csv'), index=False)
    pd.DataFrame(dict(cell=np.arange(a.n_obs), leiden=leiden, group=group)).to_csv(
        os.path.join(OUT, 'partition.csv'), index=False)
    sp.save_npz(os.path.join(OUT, 'X_hvg_log1p.npz'), sp.csr_matrix(a.X, dtype=np.float32))
    sp.save_npz(os.path.join(OUT, 'X_hvg_stored.npz'), stored[:, hv])
    np.savetxt(os.path.join(OUT, 'genes_hvg.txt'), np.asarray(a.var_names), fmt='%s')
    np.save(os.path.join(OUT, 'pca50.npy'), pcs.astype(np.float32))
    sp.save_npz(os.path.join(OUT, 'knn15_connectivities.npz'), sp.csr_matrix(a.obsp['connectivities']))
    sp.save_npz(os.path.join(OUT, 'knn15_distances.npz'), sp.csr_matrix(a.obsp['distances']))
    np.save(os.path.join(OUT, 'dpt.npy'), dpt)
    np.save(os.path.join(OUT, 'umap2d.npy'), u2)
    np.save(os.path.join(OUT, 'umap3d.npy'), u3)

    b = ad.AnnData(sp.csr_matrix(a.X, dtype=np.float32),
                   obs=obs.drop(columns=['clone', 'well', 'library', 'cohort']).set_index(pd.Index(a.obs_names)))
    b.var_names = list(a.var_names)
    b.layers['stored'] = stored[:, hv]
    b.obsm['X_pca'] = pcs.astype(np.float32)
    b.obsm['X_umap'] = u2
    b.obsm['X_umap3d'] = u3
    b.obsp['connectivities'] = a.obsp['connectivities']
    b.obsp['distances'] = a.obsp['distances']
    b.obs['dpt'] = dpt
    for c in ('state', 'end'):
        b.obs[c] = b.obs[c].astype(str)
    b.write_h5ad(os.path.join(OUT, 'inputs.h5ad'))

    man = dict(dataset='larry', source=SRC, cells=int(a.n_obs), genes_hvg=int(hv.sum()), ends=list(ENDS),
               start=f"state '{START}'", start_cells=int(smask.sum()), root=root,
               days=sorted(int(x) for x in np.unique(day)),
               end_cells={e: int((state == e).sum()) for e in ENDS},
               cells_by_day={int(k): int(v) for k, v in zip(*np.unique(day, return_counts=True))},
               cells_with_clone=int((clone >= 0).sum()), cells_in_two_or_more_clones=int((per > 1).sum()),
               geo_matched=int(ok.sum()), cohorts={k: int(v) for k, v in pd.Series(cohort).value_counts().items()},
               leiden_clusters=int(len(np.unique(leiden))), dpt_finite=float(fin.mean()),
               versions=dict(scanpy=sc.__version__, anndata=ad.__version__, numpy=np.__version__,
                             python=sys.version.split()[0]))
    with open(os.path.join(OUT, 'manifest.json'), 'w') as fh:
        json.dump(man, fh, indent=1)
    print(json.dumps(man, indent=1))
    sys.path.insert(0, HERE)
    import merge_small_groups
    merge_small_groups.main(OUT)


if __name__ == '__main__':
    main()
