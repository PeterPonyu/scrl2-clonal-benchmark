"""Stage B: shared inputs on a subset of a discovery dataset's cells, for the perturbed runs of the matrix (stability:
cells kept; abundance: a lineage depleted). The registered pipeline (notes/PREREGISTRATION.md, section 1.3) is
recomputed on the cells a run uses: log1p of X as stored; 2,000 variable genes (Seurat flavour) on those cells; 50 PCs
(ARPACK, seed 0); 15-NN graph (seed 0); the start cells are the dataset's start cells among those kept; root = the
start cell nearest the start cells' PC centroid; diffusion map (15) and DPT; UMAP 2-D (seed 0) and 3-D (min_dist 0.5,
seed 0). The partition follows prepare_partition.py and merge_small_groups.py (Leiden r = 1 for the other cells; groups
of fewer than 50 other cells unclustered). Cell ids (column `cell`) keep the full data's numbering in `full_cell`, so
a perturbed run's shares map back to the full data's cells.

Perturbations (a seed fixes each draw). "Scored cells" are the cells scored at the primary minimum of later end-state
cells (benchmark/truth.py, PRIMARY_MIN_LATER); the truth always comes from the full data.
  full                                   every cell
  keep:<fraction>:<seed>                 a random fraction of all cells
  deplete:<end>:<fraction>:<seed>        a random fraction of one end population kept, every other cell kept (C3, the
                                         end cluster only)
  branch:<end>:<fraction>:<seed>         C3, the whole committed branch: a random fraction of the branch's cells kept,
                                         every scored cell and every other cell kept. The branch of an end is its
                                         cells and the cells without an end annotation in the clusters of the full
                                         data's shared partition (Leiden column) in which that end's cells are the
                                         majority. An end with no such cluster has no branch beyond its own cells.
  limit:<cells>:<seed>                   the snapshot limited to <cells> cells: every scored cell kept, the others drawn
                                         at random. The manifest records, per time point of the scored cells, their
                                         share of that time point's cells before and after.
  day:<day>                              the cells of one time point: a single-time snapshot, for tier 1b's scoring
                                         with clone-mates in the same sample (benchmark/truth.py, load_same_sample)
  mix:<fraction>:<seed>                  C3, the mixing ratio of sorted starting populations: the cells of the
                                         population with fewer scored clones are kept at that fraction, every scored
                                         cell and every other cell kept (STARTING_POPULATION names each dataset's
                                         per-cell label; the manifest records the populations and the cells kept)
  root:<seed>                            every cell kept; the root is a start cell drawn at random with that seed
                                         instead of the one nearest the start cells' centroid, and the diffusion
                                         pseudotime is computed from it (a stability source: the root cell)
  <a>+<b>                                 two perturbations in turn, the second drawn from the cells the first keeps:
                                         limit:<cells>:<seed>+keep:<fraction>:<seed> is a draw of a fraction of the
                                         snapshot limited to L cells (the draws of the matrix at L)
State space (C1; optional suffix @<space>[:<UMAP seed>]):
  @pca (the default)                     the 50 principal components, as above
  @umap3[:seed], @umap2[:seed]           the 3-D or 2-D UMAP of the same cells (UMAP seed 0 unless given) replaces the
                                         principal components as the coordinates every tool reads (pca50.npy), and the
                                         15-neighbour graph, the diffusion pseudotime and the Leiden partition are
                                         recomputed on it. The root stays the start cell chosen on the principal
                                         components: a representation does not choose the cell a run starts from.

Writes <out>/ in the layout of the full inputs (obs.csv also has full_cell), with manifest.json recording the
perturbation. Usage
  env/matrix/bin/python -I benchmark/stageb/data/prepare.py <celltag|larry> <perturbation> <out folder>
"""
import json
import os
import sys

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..', '..'))
sys.path.insert(0, HERE)
import merge_small_groups as MSG  # noqa: E402

SRC = {'celltag': '/home/zeyufu/Desktop/data/datasets/LineageTraced/celltag_reprogramming_cospar/'
                  'CellTagging_adata_preprocessed.h5ad',
       'larry': '/home/zeyufu/Desktop/data/datasets/LineageTraced/larry_invitro_cospar/LARRY_adata_preprocessed.h5ad'}
FULL = {'celltag': os.path.join(ROOT, 'results', 'benchmark', 'gate1b', 'inputs', 'celltag'),
        'larry': os.path.join(ROOT, 'results', 'benchmark', 'stageb', 'inputs', 'larry')}
PARTITION = {'celltag': os.path.join(ROOT, 'results', 'benchmark', 'stageb', 'include', 'inputs', 'partition.csv'),
             'larry': os.path.join(ROOT, 'results', 'benchmark', 'stageb', 'inputs', 'larry', 'partition.csv')}


# Per-cell starting population, where a dataset carries one: LARRY's libraries name the sorted population of each of
# its three experiments (cohort LSK: Lin-Kit+Sca1+; cohorts LK and LK2: Lin-Kit+).
STARTING_POPULATION = {'larry': lambda o: np.where(o['cohort'].astype(str) == 'LSK', 'LSK',
                                                   np.where(o['cohort'].astype(str).isin(['LK', 'LK2']), 'LK', ''))}


def mixing_populations(ds, full_obs):
    """The per-cell population, the scored population (the one with more scored clones at the primary minimum) and
    the other one."""
    sys.path.insert(0, os.path.join(ROOT, 'benchmark'))
    import truth as T
    pop = STARTING_POPULATION[ds](full_obs)
    t = T.load(ds, T.PRIMARY_MIN_LATER)
    names = sorted(set(pop) - {''})
    clones = {q: len(np.unique(t['clone_of_row'][pop[t['rows']] == q])) for q in names}
    scored_pop = max(names, key=lambda q: (clones[q], q))
    return pop, scored_pop, [q for q in names if q != scored_pop][0], clones


def scored_cells(ds):
    sys.path.insert(0, os.path.join(ROOT, 'benchmark'))
    import truth as T
    return T.load(ds, T.PRIMARY_MIN_LATER)['rows']


def branch_cells(ds, full_obs, end):
    """The whole committed branch of an end: its cells and the cells without an end annotation in the clusters of
    the full data's shared partition in which that end's cells are the majority. Returns the mask and the clusters."""
    part = pd.read_csv(PARTITION[ds], keep_default_na=False)
    assert np.array_equal(part['cell'].to_numpy(), full_obs['cell'].to_numpy())
    leiden = part['leiden'].astype(str).to_numpy()
    e = full_obs['end'].astype(str).to_numpy()
    clusters = sorted((c for c in np.unique(leiden) if (e[leiden == c] == end).mean() > 0.5), key=int)
    return (e == end) | (np.isin(leiden, clusters) & (e == '')), clusters


def mask_for(full_obs, spec, ds=None, info=None):
    """The cells a perturbation keeps; info (a dict) receives what the manifest records about it."""
    parts = spec.split(':')
    n = len(full_obs)
    info = {} if info is None else info
    if parts[0] == 'full':
        return np.ones(n, bool)
    if parts[0] == 'branch':
        end, frac, seed = parts[1], float(parts[2]), int(parts[3])
        branch, clusters = branch_cells(ds, full_obs, end)
        scored = np.zeros(n, bool)
        scored[scored_cells(ds)] = True
        idx = np.flatnonzero(branch & ~scored)
        is_end = full_obs['end'].astype(str).to_numpy() == end
        rng = np.random.default_rng(seed)
        keep = np.ones(n, bool)
        keep[rng.choice(idx, len(idx) - int(round(frac * len(idx))), replace=False)] = False
        info.update(branch_clusters=clusters, branch_cells=int(branch.sum()), branch_end_cells=int(is_end.sum()),
                    branch_other_cells=int((branch & ~is_end).sum()),
                    branch_scored_cells_kept=int((branch & scored).sum()),
                    branch_cells_kept=int((branch & keep).sum()))
        return keep
    if parts[0] == 'root':
        return np.ones(n, bool)
    if parts[0] == 'mix':
        frac, seed = float(parts[1]), int(parts[2])
        pop, scored_pop, other, clones = mixing_populations(ds, full_obs)
        scored = np.zeros(n, bool)
        scored[scored_cells(ds)] = True
        idx = np.flatnonzero((pop == other) & ~scored)
        keep = np.ones(n, bool)
        keep[np.random.default_rng(seed).choice(idx, len(idx) - int(round(frac * len(idx))), replace=False)] = False
        info.update(mixing=dict(scored_population=scored_pop, subsampled_population=other, scored_clones=clones,
                                cells_by_population={q: int((pop == q).sum()) for q in (scored_pop, other)},
                                cells_kept_by_population={q: int(((pop == q) & keep).sum()) for q in (scored_pop, other)}))
        return keep
    if parts[0] == 'day':
        return full_obs['day'].astype(float).astype(int).to_numpy() == int(parts[1])
    if parts[0] == 'limit':
        cells, seed = int(parts[1]), int(parts[2])
        scored = np.zeros(n, bool)
        scored[scored_cells(ds)] = True
        assert scored.sum() <= cells, (int(scored.sum()), cells)
        keep = scored.copy()
        rest = np.flatnonzero(~scored)
        if cells < n:
            keep[np.random.default_rng(seed).choice(rest, cells - int(scored.sum()), replace=False)] = True
        else:
            keep[:] = True
        day = full_obs['day'].astype(float).astype(int).to_numpy()
        info['scored_share_by_time_point'] = {
            str(d): dict(scored=int((scored & (day == d)).sum()), cells_before=int((day == d).sum()),
                         cells_after=int((keep & (day == d)).sum()),
                         share_before=float((scored & (day == d)).sum() / (day == d).sum()),
                         share_after=float((scored & (day == d)).sum() / (keep & (day == d)).sum()))
            for d in np.unique(day[scored])}
        return keep
    if parts[0] == 'keep':
        frac, seed = float(parts[1]), int(parts[2])
        rng = np.random.default_rng(seed)
        keep = np.zeros(n, bool)
        keep[rng.choice(n, int(round(frac * n)), replace=False)] = True
        return keep
    if parts[0] == 'deplete':
        end, frac, seed = parts[1], float(parts[2]), int(parts[3])
        rng = np.random.default_rng(seed)
        idx = np.flatnonzero(full_obs['end'].to_numpy() == end)
        keep = np.ones(n, bool)
        drop = rng.choice(idx, len(idx) - int(round(frac * len(idx))), replace=False)
        keep[drop] = False
        return keep
    raise ValueError(spec)


def main(ds, spec, out):
    os.makedirs(out, exist_ok=True)
    spec, _, space_spec = spec.partition('@')
    space, _, useed = (space_spec or 'pca').partition(':')
    assert space in ('pca', 'umap3', 'umap2'), space
    umap_seed = int(useed) if useed else 0
    full_obs = pd.read_csv(os.path.join(FULL[ds], 'obs.csv'), keep_default_na=False)
    with open(os.path.join(FULL[ds], 'manifest.json')) as fh:
        man0 = json.load(fh)
    ends = list(man0['ends'])
    info = {}
    steps = spec.split('+')
    keep = mask_for(full_obs, steps[0], ds, info)
    for step in steps[1:]:                         # each further perturbation acts on the cells kept so far
        assert step.split(':')[0] == 'keep', step
        rows = np.flatnonzero(keep)
        sub = mask_for(full_obs.iloc[rows].reset_index(drop=True), step, ds, info)
        keep[rows[~sub]] = False
        info.setdefault('composed', []).append(dict(step=step, cells_before=int(len(rows)), cells_after=int(sub.sum())))
    a0 = ad.read_h5ad(SRC[ds])
    assert a0.n_obs == len(full_obs)
    stored = sp.csr_matrix(a0.X, dtype=np.float32)[keep]
    obs = full_obs.loc[keep].reset_index(drop=True)
    obs.insert(1, 'full_cell', obs['cell'].to_numpy())
    obs['cell'] = np.arange(len(obs))
    a = ad.AnnData(stored.copy())
    a.var_names = list(a0.var_names)
    sc.pp.log1p(a)
    sc.pp.highly_variable_genes(a, n_top_genes=2000, flavor='seurat')
    hv = a.var['highly_variable'].to_numpy()
    a = a[:, hv].copy()
    sc.pp.pca(a, n_comps=50, svd_solver='arpack', random_state=0)
    a.obs_names = [f'c{i}' for i in range(a.n_obs)]
    sc.pp.neighbors(a, n_neighbors=15, n_pcs=50, use_rep='X_pca', random_state=0)
    pcs = np.ascontiguousarray(np.asarray(a.obsm['X_pca'], np.float64))
    smask = obs['is_start'].astype(str).isin(['True', 'true']).to_numpy()
    st = np.flatnonzero(smask)
    root = int(st[np.argmin(((pcs[st] - pcs[st].mean(0)) ** 2).sum(1))])
    if spec.split(':')[0] == 'root':            # a stability source: another start cell as the root
        root = int(np.random.default_rng(int(spec.split(':')[1])).choice(st))
    sc.tl.diffmap(a, n_comps=15)
    a.uns['iroot'] = root
    sc.tl.dpt(a)
    dpt = a.obs['dpt_pseudotime'].to_numpy(float).copy()
    fin = np.isfinite(dpt)
    dpt[~fin] = dpt[fin].max()
    sc.tl.umap(a, n_components=2, random_state=umap_seed)
    u2 = np.ascontiguousarray(np.asarray(a.obsm['X_umap'], np.float32))
    sc.tl.umap(a, n_components=3, min_dist=0.5, random_state=umap_seed)
    u3 = np.ascontiguousarray(np.asarray(a.obsm['X_umap'], np.float32))
    if space != 'pca':                          # C1: the embedding becomes the coordinates, and what rests on them
        rep = u2 if space == 'umap2' else u3
        a.obsm['X_space'] = rep.astype(np.float64)
        sc.pp.neighbors(a, n_neighbors=15, use_rep='X_space', random_state=0)
        sc.tl.diffmap(a, n_comps=15)
        a.uns['iroot'] = root
        sc.tl.dpt(a)
        dpt = a.obs['dpt_pseudotime'].to_numpy(float).copy()
        fin = np.isfinite(dpt)
        dpt[~fin] = dpt[fin].max()
        pcs = np.ascontiguousarray(rep.astype(np.float32))
    sc.tl.leiden(a, resolution=1.0, random_state=0, key_added='leiden')
    leiden = a.obs['leiden'].astype(str).to_numpy()
    end = obs['end'].astype(str).to_numpy()
    base = np.where(smask, 'start', np.where(end != '', end, np.char.add('c', leiden)))
    group, small = MSG.mark_small(base)
    obs['is_root'] = np.arange(len(obs)) == root
    obs.to_csv(os.path.join(out, 'obs.csv'), index=False)
    pd.DataFrame(dict(cell=np.arange(len(obs)), leiden=leiden, group=group)).to_csv(
        os.path.join(out, 'partition.csv'), index=False)
    sp.save_npz(os.path.join(out, 'X_hvg_log1p.npz'), sp.csr_matrix(a.X, dtype=np.float32))
    sp.save_npz(os.path.join(out, 'X_hvg_stored.npz'), stored[:, hv])
    np.savetxt(os.path.join(out, 'genes_hvg.txt'), np.asarray(a.var_names), fmt='%s')
    np.save(os.path.join(out, 'pca50.npy'), pcs.astype(np.float32))
    sp.save_npz(os.path.join(out, 'knn15_connectivities.npz'), sp.csr_matrix(a.obsp['connectivities']))
    sp.save_npz(os.path.join(out, 'knn15_distances.npz'), sp.csr_matrix(a.obsp['distances']))
    np.save(os.path.join(out, 'dpt.npy'), dpt)
    np.save(os.path.join(out, 'umap2d.npy'), u2)
    np.save(os.path.join(out, 'umap3d.npy'), u3)
    man = dict(man0, dataset=ds, perturbation=spec, state_space=space, umap_seed=umap_seed,
               cells=int(len(obs)), cells_full=int(len(full_obs)),
               genes_hvg=int(hv.sum()), start_cells=int(smask.sum()), root=root,
               end_cells={e: int((end == e).sum()) for e in ends}, unclustered_groups=small,
               dpt_finite=float(fin.mean()), versions=dict(scanpy=sc.__version__, anndata=ad.__version__,
                                                           numpy=np.__version__), **info)
    with open(os.path.join(out, 'manifest.json'), 'w') as fh:
        json.dump(man, fh, indent=1)
    print(json.dumps({k: man[k] for k in ('dataset', 'perturbation', 'cells', 'start_cells', 'end_cells')}))


if __name__ == '__main__':
    main(*sys.argv[1:4])
