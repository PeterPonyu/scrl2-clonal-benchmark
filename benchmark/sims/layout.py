"""The shared inputs of a simulated dataset, in the layout every entrant reads (results/benchmark/stageb/inputs/larry/,
read by benchmark/stageb/include/shared.py and read_inputs.R), built the way benchmark/stageb/data/prepare.py builds
them for real data, with the simulation's step of the registered pipeline (notes/PREREGISTRATION.md, section 1.3):
- kind 'sim' (wf_clones, branching_diffusion): the observed dimensions stand in for expression: X_hvg_log1p.npz and
  X_hvg_stored.npz both hold them (no log1p, no selection of variable genes; the dimensions can be negative),
  genes_hvg.txt names them, and source.h5ad holds them as the "expression as stored" that shared.full_expression reads
  through manifest.json's `source`; pca50.npy: the principal components of the centred observed dimensions (SVD, at
  most 50);
- kind 'counts' (lineagesim_clones): counts, as for the T-cell atlas in the registered pipeline: totals normalised to
  10^4, log1p, 2,000 variable genes (Seurat flavour; all genes if there are fewer), 50 PCs (ARPACK, seed 0);
  X_hvg_stored.npz holds the counts of the variable genes, X_hvg_log1p.npz their log1p, source.h5ad every gene's
  counts;
- the 15-NN graph on them (scanpy, seed 0); the root = the start cell nearest the start cells' centroid in the PCs;
  diffusion map (15) and DPT; UMAP 2-D (seed 0) and 3-D (min_dist 0.5, seed 0);
- partition.csv: start and end cells as labelled, the other cells by Leiden (resolution 1, seed 0) on the graph, groups
  of fewer than 50 other cells marked unclustered (benchmark/stageb/data/merge_small_groups.py, imported).
Besides the shared files: truth.npz (read only by truth code, never by an entrant) and manifest.json.
"""
import json
import os
import sys
import time

import numpy as np
import pandas as pd
import scipy.sparse as sp

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
OUT_ROOT = os.path.join(ROOT, 'results', 'benchmark', 'sims')
OBS_COLUMNS = ['cell', 'state', 'day', 'clone', 'is_start', 'end', 'is_root']
SHARED_FILES = ('obs.csv', 'X_hvg_log1p.npz', 'X_hvg_stored.npz', 'genes_hvg.txt', 'pca50.npy',
                'knn15_connectivities.npz', 'knn15_distances.npz', 'dpt.npy', 'umap2d.npy', 'umap3d.npy',
                'partition.csv', 'manifest.json', 'source.h5ad')


def _features(X, kind):
    """(PCs, log1p of the variable genes, their stored values, their names, every gene's stored values and names)."""
    import anndata as ad
    import scanpy as sc
    if kind == 'sim':
        X = np.asarray(X, np.float64)
        n, dims = X.shape
        genes = [f'g{j:02d}' for j in range(dims)]
        mean = X.mean(0)
        _, _, Vt = np.linalg.svd(X - mean, full_matrices=False)
        pcs = (X - mean) @ Vt[:min(50, dims, n - 1)].T
        Xs = sp.csr_matrix(X.astype(np.float32))
        return pcs, Xs, Xs, genes, Xs, genes
    assert kind == 'counts', kind
    counts = sp.csr_matrix(X, dtype=np.float32)
    n, dims = counts.shape
    genes = [f'gene{j:04d}' for j in range(dims)]
    a = ad.AnnData(counts.copy())
    a.var_names = genes
    sc.pp.normalize_total(a, target_sum=1e4)
    sc.pp.log1p(a)
    if dims > 2000:
        sc.pp.highly_variable_genes(a, n_top_genes=2000, flavor='seurat')
        hv = a.var['highly_variable'].to_numpy()
    else:
        hv = np.ones(dims, bool)
    a = a[:, hv].copy()
    sc.pp.pca(a, n_comps=min(50, int(hv.sum()) - 1, n - 1), svd_solver='arpack', random_state=0)
    return (np.asarray(a.obsm['X_pca'], np.float64), sp.csr_matrix(a.X, dtype=np.float32), counts[:, hv],
            list(np.asarray(genes)[hv]), counts, genes)


def write_inputs(out, X, obs, ends, truth, manifest_extra, umap=True, kind='sim', space='pca'):
    """obs: DataFrame with cell, state, day, clone, is_start, end (is_root is added here). truth: arrays for
    truth.npz. kind: 'sim' (observed dimensions) or 'counts'. space: 'pca', 'umap2' or 'umap3' (claim 1, as
    benchmark/stageb/data/prepare.py's @umap2 and @umap3: the 2-D or the 3-D UMAP, each computed by the same call and
    seed as prepare.py's, becomes the coordinates every tool reads, pca50.npy, and the 15-neighbour graph, the diffusion
    pseudotime and the Leiden partition are recomputed on it; the root stays the start cell chosen on the principal
    components). Returns the manifest."""
    import anndata as ad
    import scanpy as sc
    sys.path.insert(0, os.path.join(ROOT, 'benchmark', 'stageb', 'data'))
    import merge_small_groups as MSG
    t0 = time.time()
    os.makedirs(out, exist_ok=True)
    n = X.shape[0]
    assert list(obs.columns[:6]) == OBS_COLUMNS[:6] and np.array_equal(obs['cell'].to_numpy(), np.arange(n))
    pcs, X_log, X_stored, genes, X_source, genes_source = _features(X, kind)
    n_pcs = pcs.shape[1]
    a = ad.AnnData(np.zeros((n, 1), np.float32))
    a.obs_names = [f'c{i}' for i in range(n)]
    a.obsm['X_pca'] = pcs.astype(np.float32)
    sc.pp.neighbors(a, n_neighbors=15, n_pcs=n_pcs, use_rep='X_pca', random_state=0)
    smask = obs['is_start'].to_numpy().astype(bool)
    st = np.flatnonzero(smask)
    assert len(st), 'no start cells'
    root = int(st[np.argmin(((pcs[st] - pcs[st].mean(0)) ** 2).sum(1))])
    sc.tl.diffmap(a, n_comps=15)
    a.uns['iroot'] = root
    sc.tl.dpt(a)
    dpt = a.obs['dpt_pseudotime'].to_numpy(float).copy()
    fin = np.isfinite(dpt)
    dpt[~fin] = dpt[fin].max()
    if umap:
        sc.tl.umap(a, n_components=2, random_state=0)
        u2 = np.ascontiguousarray(np.asarray(a.obsm['X_umap'], np.float32))
        sc.tl.umap(a, n_components=3, min_dist=0.5, random_state=0)
        u3 = np.ascontiguousarray(np.asarray(a.obsm['X_umap'], np.float32))
    else:                                   # for quick checks only; every written dataset of the benchmark has UMAPs
        u2, u3 = pcs[:, :2].astype(np.float32), pcs[:, :3].astype(np.float32)
    if space in ('umap2', 'umap3'):         # claim 1: the embedding becomes the coordinates, and what rests on them
        rep = u2 if space == 'umap2' else u3
        a.obsm['X_space'] = rep.astype(np.float64)
        sc.pp.neighbors(a, n_neighbors=15, use_rep='X_space', random_state=0)
        sc.tl.diffmap(a, n_comps=15)
        a.uns['iroot'] = root
        sc.tl.dpt(a)
        dpt = a.obs['dpt_pseudotime'].to_numpy(float).copy()
        fin = np.isfinite(dpt)
        dpt[~fin] = dpt[fin].max()
        pcs = np.ascontiguousarray(rep.astype(np.float64))
    else:
        assert space == 'pca', space
    sc.tl.leiden(a, resolution=1.0, random_state=0, key_added='leiden')
    leiden = a.obs['leiden'].astype(str).to_numpy()
    end = obs['end'].astype(str).to_numpy()
    base = np.where(smask, 'start', np.where(end != '', end, np.char.add('c', leiden)))
    group, small = MSG.mark_small(base)
    obs = obs.copy()
    obs['is_root'] = np.arange(n) == root
    obs = obs[OBS_COLUMNS]
    obs.to_csv(os.path.join(out, 'obs.csv'), index=False)
    pd.DataFrame(dict(cell=np.arange(n), leiden=leiden, group=group)).to_csv(os.path.join(out, 'partition.csv'),
                                                                           index=False)
    with open(os.path.join(out, 'partition_merge.json'), 'w') as fh:
        json.dump(dict(rule=f'groups of the other cells with fewer than {MSG.MIN_CELLS} cells labelled "-1"; start and '
                            'end groups unchanged (merge_small_groups.mark_small)', marked=small,
                       cells_marked=int((group == '-1').sum()),
                       groups={str(k): int(v) for k, v in pd.Series(group).value_counts().items()}), fh, indent=1)
    sp.save_npz(os.path.join(out, 'X_hvg_log1p.npz'), X_log)
    sp.save_npz(os.path.join(out, 'X_hvg_stored.npz'), X_stored)
    np.savetxt(os.path.join(out, 'genes_hvg.txt'), np.asarray(genes), fmt='%s')
    np.save(os.path.join(out, 'pca50.npy'), pcs.astype(np.float32))
    sp.save_npz(os.path.join(out, 'knn15_connectivities.npz'), sp.csr_matrix(a.obsp['connectivities']))
    sp.save_npz(os.path.join(out, 'knn15_distances.npz'), sp.csr_matrix(a.obsp['distances']))
    np.save(os.path.join(out, 'dpt.npy'), dpt)
    np.save(os.path.join(out, 'umap2d.npy'), u2)
    np.save(os.path.join(out, 'umap3d.npy'), u3)
    src = ad.AnnData(X_source)
    src.var_names = genes_source
    src.obs_names = [str(i) for i in range(n)]
    src.write_h5ad(os.path.join(out, 'source.h5ad'))
    np.savez_compressed(os.path.join(out, 'truth.npz'), **truth)
    day = obs['day'].to_numpy()
    man = dict(manifest_extra)
    man.update(source=os.path.abspath(os.path.join(out, 'source.h5ad')), cells=int(n), genes_hvg=int(len(genes)),
               expression_kind=kind,
               ends=list(ends), start="state 'start'", start_cells=int(smask.sum()), root=root,
               days=sorted(int(d) for d in np.unique(day)),
               end_cells={e: int((end == e).sum()) for e in ends},
               cells_by_day={int(k): int(v) for k, v in zip(*np.unique(day, return_counts=True))},
               cells_with_clone=int((obs['clone'].to_numpy() >= 0).sum()),
               leiden_clusters=int(len(np.unique(leiden))), unclustered_groups=small, dpt_finite=float(fin.mean()),
               umap=bool(umap), seconds_layout=round(time.time() - t0, 1),
               versions=dict(scanpy=sc.__version__, anndata=ad.__version__, numpy=np.__version__,
                             python=sys.version.split()[0]))
    with open(os.path.join(out, 'manifest.json'), 'w') as fh:
        json.dump(man, fh, indent=1, default=_json_default)
    return man


def _json_default(o):
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, (np.floating,)):
        return float(o)
    if isinstance(o, np.ndarray):
        return o.tolist()
    raise TypeError(type(o))


def dataset_frame(sim, obs_idx, model):
    """obs.csv's first columns (cell, state, day, clone, is_start, end) for a member's observed cells, in the order
    early sample first, then each later sample (population order within a sample)."""
    rows = []
    for s, o in zip(sim['snaps'], obs_idx):
        lab = s['labels'][o]
        rows.append(pd.DataFrame(dict(state=lab, day=np.full(len(o), s['step'] // model.steps_per_day, int),
                                      clone=s['clone'][o], is_start=lab == 'start',
                                      end=np.where(np.char.startswith(lab.astype(str), 'F'), lab, ''))))
    obs = pd.concat(rows, ignore_index=True)
    obs.insert(0, 'cell', np.arange(len(obs)))
    return obs


def stack(sim, obs_idx, key):
    return np.concatenate([s[key][o] for s, o in zip(sim['snaps'], obs_idx)])


def stack_state(sim, obs_idx):
    keys = sim['snaps'][0]['state'].keys()
    return {k: np.concatenate([s['state'][k][o] for s, o in zip(sim['snaps'], obs_idx)]) for k in keys}


def noise_rows(seed, sim, obs_idx, dims, sd):
    """Expression noise of each observed cell, drawn per (sampling step, population index) from a stream that depends
    on the seed only, so that a cell carries the same noise in the base and thinned members (one population), and in
    the changed member wherever the two populations have the same structure (Wright-Fisher: throughout; diffusion: up
    to the first later sample, after which each member's sampling design removed its own cells)."""
    out = []
    for i, (s, o) in enumerate(zip(sim['snaps'], obs_idx)):
        z = np.random.default_rng([int(seed), 202, i]).standard_normal((len(s['U']), dims))
        out.append(z[o] * sd)
    return np.concatenate(out)


def truth_arrays(sim, obs_idx, rates, model, min_later=2):
    """truth.npz: the exact fate probability of every observed cell (p_true), the slot of every cell (day, clone, path:
    its place in the genealogy, shared by the base and thinned members and, as far as the structures agree, by the
    changed member; see noise_rows), and for the scored cells the clone readout."""
    import population as P
    r = P.readout(sim, rates, obs_idx, min_later=min_later)
    p = stack(sim, obs_idx, 'p')
    day = np.concatenate([np.full(len(o), s['step'] // model.steps_per_day, int)
                          for s, o in zip(sim['snaps'], obs_idx)])
    out = dict(p_true=p, fates=np.array([f'F{k}' for k in range(sim['K'])]), post_decision=stack(sim, obs_idx, 'post'),
               slot_day=day, slot_clone=stack(sim, obs_idx, 'clone'), slot_path=stack(sim, obs_idx, 'path'),
               observation_rate=np.concatenate([rr[o] for rr, o in zip(rates, obs_idx)]),
               scored=r['rows'].astype(np.int64), counts=r['counts'], expected_counts=r['expected_counts'],
               p_split=r['p_split'], clone_of_scored=r['clone'], min_later=np.int64(min_later))
    out.update(model.truth_extra(stack_state(sim, obs_idx)))
    return out


def summarise_truth(t):
    """Numbers that describe how the readout relates to the truth, for the manifest."""
    c = t['counts']
    n = c.sum(1)
    y = c / n[:, None]
    x = t['p_true'][t['scored']]
    out = dict(scored_cells=int(len(t['scored'])), scored_clones=int(len(np.unique(t['clone_of_scored']))),
               later_cells_per_scored_median=float(np.median(n)) if len(n) else None)
    if len(n) > 2:
        xc, yc = x - x.mean(0), y - y.mean(0)                       # centred within each fate, then pooled
        out['readout_on_truth_slope'] = float((xc * yc).sum() / (xc ** 2).sum())
        e = t['expected_counts']
        ye = e / e.sum(1, keepdims=True)
        yec = ye - ye.mean(0)
        out['expected_readout_on_truth_slope'] = float((xc * yec).sum() / (xc ** 2).sum())
        out['p_split_equals_p_true_max_abs'] = float(np.nanmax(np.abs(t['p_split'] - x)))
    return out
