"""The perturbed snapshots of a confirmation dataset (notes/benchmark/PROTOCOL.md, sections 6.2 and 6.3; plan, section
36, stage D). Each perturbation rebuilds the shared inputs of section 3.6 on the cells it keeps of the snapshot at the
limit (section 2.7), as benchmark/stageb/data/prepare.py does for the discovery datasets' draws at L
(limit:<L>:0+<perturbation>), whose steps and draws it follows:

  full                              every cell of the snapshot (with a space: the run on all cells in that space)
  keep:<fraction>:<seed>            a random fraction of the snapshot's cells (prepare.py's own draw)
  deplete:<end>:<fraction>:<seed>   the end cluster only: a random fraction of one end population kept, every other
                                    cell kept (prepare.py's own draw)
  branch:<end>:<fraction>:<seed>    the whole committed branch: a random fraction of the branch's cells kept, every
                                    scored cell and every other cell kept. The branch of an end is its cells and the
                                    cells without an end annotation in the clusters of the snapshot's shared partition
                                    (its partition.csv's Leiden column, section 3.6) in which that end's cells are the
                                    majority; an end with no such cluster has no branch beyond its own cells, and the
                                    two forms then coincide (recorded in the manifest)
  root:<seed>                       every cell kept; the root a start cell drawn at random with that seed, the
                                    diffusion pseudotime computed from it
  mix:<fraction>:<seed>             the mixing ratio (section 6.3, the in vivo experiment): of the two starting
                                    populations (section 14: cohorts A and B, Lin-Kit+Sca1hi; cohort LK, Lin-Kit), the
                                    one with more scored clones is kept whole and the other's cells are kept at the
                                    fraction (a random draw with the seed), every scored cell kept
  @pca (the default), @umap2[:<seed>], @umap3[:<seed>]
                                    the state space (section 6.2), as prepare.py: the UMAP of the same cells (UMAP
                                    seed 0 unless given) becomes the coordinates every tool reads (pca50.npy), and the
                                    neighbour graph, the diffusion pseudotime and the partition are recomputed on it;
                                    the root stays the start cell chosen on the principal components.
  @pca2                             beside the verdicts only (notes/benchmark/BESIDE_2026-12-01.md, item 4): the first
                                    two principal components of the same cells become the coordinates, as an embedding
                                    does (the graph, the pseudotime and the partition recomputed on them), so that the
                                    number of dimensions is varied without the UMAP. No spec of the matrix uses it.

The fates are the snapshot's (section 2.5: the rule is not applied again on perturbed snapshots); the scored cells are
the snapshot's scored cells that a draw keeps. The expression is the loader's (benchmark/confirm/inputs.py: section 2.5
with deviation 2), read once for the snapshot's cells and taken for the cells kept. Where the rule brings every cell to
one total (normalize_total at its default, the median total over the cells), the cells kept are brought to it among
themselves, exactly as the loader hands on any set of cells (inputs.expression with rescale=False, then
inputs.to_one_total). The cytokine experiment's media are not built here.

Before any perturbation of a dataset, its snapshot is rebuilt from the same reading and compared with its input as built
(every array, the root and the partition): on any difference nothing is built and the exit status is 3.

Usage  env/matrix/bin/python -I -W ignore benchmark/confirm/perturb.py <snapshot folder> <out root> <spec> [<spec> ...]
Writes <out root>/<tag>/ for each spec (tag: the spec with ':' written '_', each end's name quoted for a file name, the
space always given), in the layout of the snapshot's input; each is built in <tag>.part and renamed when complete. A tag
already built is skipped. The stop file (results/benchmark/staged/STOP, or BENCH_STOP_FILE) is looked for before each
spec: once it is there nothing more is built (exit 0). One line per spec on standard output.
"""
import contextlib
import io
import json
import os
import shutil
import sys
import time
from urllib.parse import quote

import numpy as np
import pandas as pd
import scipy.sparse as sp

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(ROOT, 'benchmark', 'stageb', 'data'))
import inputs as I  # noqa: E402
import prepare as PREP  # noqa: E402

STOP = os.environ.get('BENCH_STOP_FILE', os.path.join(ROOT, 'results', 'benchmark', 'staged', 'STOP'))
BOOLS = ('is_start', 'is_root', 'scored', 'set_aside')
# The snapshot's own counts, kept in the manifest under 'snapshot' (the perturbed input's own are written beside)
SNAPSHOT_KEYS = ('cells', 'scored_cells', 'scored_cells_before_cap', 'cap_per_clone', 'scored_share_of_time_point',
                 'end_cells', 'start_cells', 'days', 'cells_by_day', 'genes_expressed', 'leiden_clusters', 'dpt_finite',
                 'root', 'genes_hvg', 'versions')


def parse(spec):
    """(the perturbation's parts, its space, its UMAP seed)."""
    body, _, where = spec.partition('@')
    space, _, useed = (where or 'pca').partition(':')
    if space not in ('pca', 'umap2', 'umap3', 'pca2'):
        raise ValueError(f'unknown space in {spec}')
    if space == 'pca2' and useed:
        raise ValueError(f'{spec}: the 2-D PCA has no UMAP seed')
    parts = body.split(':')
    shape = {'full': 1, 'root': 2, 'keep': 3, 'deplete': 4, 'branch': 4, 'mix': 3}
    if parts[0] not in shape or len(parts) != shape[parts[0]]:
        raise ValueError(f'not a perturbation built here: {spec}')
    return parts, space, int(useed) if useed else 0


def tag(spec):
    parts, space, useed = parse(spec)
    if parts[0] in ('deplete', 'branch'):
        parts = [parts[0], quote(parts[1], safe='')] + parts[2:]
    where = space + (f'_{useed}' if '@' in spec and ':' in spec.partition('@')[2] else '')
    return '_'.join(parts) + '@' + where


def read_obs(folder):
    obs = pd.read_csv(os.path.join(folder, 'obs.csv'), keep_default_na=False)
    for c in BOOLS:
        obs[c] = obs[c].astype(str).isin(['True', 'true'])
    obs['end'] = obs['end'].astype(str)
    return obs


def mask_for(obs, leiden, parts, info):
    """The snapshot's cells a perturbation keeps; info receives what the manifest records about it."""
    n = len(obs)
    if parts[0] in ('full', 'root'):
        return np.ones(n, bool)
    if parts[0] in ('keep', 'deplete'):                 # prepare.py's own draws
        return PREP.mask_for(obs, ':'.join(parts), None, info)
    if parts[0] == 'mix':
        return mix_mask(obs, float(parts[1]), int(parts[2]), info)
    end, frac, seed = parts[1], float(parts[2]), int(parts[3])
    e = obs['end'].to_numpy()
    leiden = np.asarray(leiden).astype(str)
    clusters = sorted((c for c in np.unique(leiden) if (e[leiden == c] == end).mean() > 0.5), key=int)
    branch = (e == end) | (np.isin(leiden, clusters) & (e == ''))
    scored = obs['scored'].to_numpy()
    is_end = e == end
    idx = np.flatnonzero(branch & ~scored)
    keep = np.ones(n, bool)
    keep[np.random.default_rng(seed).choice(idx, len(idx) - int(round(frac * len(idx))), replace=False)] = False
    info.update(branch_clusters=clusters, branch_cells=int(branch.sum()), branch_end_cells=int(is_end.sum()),
                branch_other_cells=int((branch & ~is_end).sum()), branch_scored_cells_kept=int((branch & scored).sum()),
                branch_cells_kept=int((branch & keep).sum()))
    if not clusters:                                   # section 6.3: the two forms coincide
        same = PREP.mask_for(obs, ':'.join(['deplete'] + parts[1:]), None, {})
        info['coincides_with'] = ':'.join(['deplete'] + parts[1:]) if np.array_equal(same, keep) else None
    return keep


MIX_POPULATIONS = {'A': 'Lin-Kit+Sca1hi', 'B': 'Lin-Kit+Sca1hi', 'LK': 'Lin-Kit'}   # section 14, as mixing.py reads it
MIX_FRACTIONS = (0.75, 0.5, 0.25, 0.1)                                             # section 6.3, seeds 0-2 (section 8.1)


def mixing_specs():
    """The mixing ratio's inputs of the in vivo experiment (sections 6.3 and 8.1): four fractions, three draws each."""
    return [f'mix:{f}:{s}@pca' for f in MIX_FRACTIONS for s in range(3)]


def mix_mask(obs, frac, seed, info):
    """The mixing ratio (section 6.3): the starting population with more scored clones kept whole, the other's cells
    kept at frac by a random draw with the seed, every scored cell kept. The populations are the cohorts' (section 14);
    a cell of another cohort, or two populations with as many scored clones, stops the build."""
    cohort = obs['cohort'].astype(str).to_numpy()
    unknown = sorted(set(cohort) - set(MIX_POPULATIONS))
    if unknown:
        raise ValueError(f'cohorts without a starting population of section 14: {unknown}')
    pop = np.array([MIX_POPULATIONS[c] for c in cohort])
    scored = obs['scored'].to_numpy().astype(bool)
    clone = obs['clone'].astype(str).to_numpy()
    sc_clones = {p: len(set(clone[scored & (pop == p)])) for p in sorted(set(MIX_POPULATIONS.values()))}
    if len(set(sc_clones.values())) < 2:
        raise ValueError(f'the two populations have as many scored clones: {sc_clones}')
    thinned = min(sc_clones, key=sc_clones.get)
    idx = np.flatnonzero((pop == thinned) & ~scored)
    keep = np.ones(len(obs), bool)
    keep[np.random.default_rng(seed).choice(idx, len(idx) - int(round(frac * len(idx))), replace=False)] = False
    info.update(mix_populations={p: dict(cells=int((pop == p).sum()), scored_cells=int((scored & (pop == p)).sum()),
                                         scored_clones=sc_clones[p]) for p in sc_clones},
                mix_thinned_population=thinned, mix_fraction=frac, mix_thinned_cells=int((pop == thinned).sum()),
                mix_thinned_cells_kept=int((keep & (pop == thinned)).sum()),
                mix_scored_cells_kept=int((keep & scored).sum()))
    return keep


def draw_root(start, default, seed):
    """Section 6.2's root cell: another start cell, drawn at random with the seed. prepare.py's draw (the generator's
    choice among the start cells), drawn again from the same generator while it is the default root (correction C4:
    prepare.py's draw could return the default root itself); a draw that is not the default root is prepare.py's."""
    st = np.asarray(start)
    if len(st) < 2:
        raise ValueError('a single start cell: no other start cell to draw as the root')
    rng = np.random.default_rng(seed)
    r = int(rng.choice(st))
    while r == default:
        r = int(rng.choice(st))
    return r


def specs(man):
    """The specs of one snapshot, at the counts the matrix makes (section 8.1): 90% (seeds 0-9) and 50% (0-4) on the
    principal components; the 2-D UMAP on all cells with UMAP seeds 0-4 and its 90% draws 0-9 (paired by seed with
    those on the principal components); the 3-D UMAP on all cells and its 90% draws 0-2; roots 1-4 (the snapshot's own
    root is the start cell nearest the start cells' centroid); and both forms of depletion at 50%, draws 0-2, of the
    three ends with the most cells in the snapshot, ties by name (all of them where it has fewer; section 6.3). In tier 2
    (section 6) only claim 1's draws, 90% (seeds 0-9) on the principal components and on the 2-D UMAP with the run on
    all cells there, and the depletion of the end cluster at 50%, draws 0-2, of the same three ends: 30 specs."""
    bad = [e for e in man['ends'] if ':' in e or '@' in e]
    if bad:
        raise ValueError(f'fates whose names would break a spec: {bad}')
    ec = man['end_cells']
    top = sorted(man['ends'], key=lambda e: (-ec[e], e))[:3]
    if man.get('tier') == '2':      # section 6: in tier 2 only claim 1's draws and the depletion of the end cluster
        out = [f'keep:0.9:{s}@pca' for s in range(10)] + ['full@umap2'] + [f'keep:0.9:{s}@umap2' for s in range(10)]
        for e in top:
            out += [f'deplete:{e}:0.5:{s}@pca' for s in range(3)]
        return out
    out = [f'keep:0.9:{s}@pca' for s in range(10)] + [f'keep:0.5:{s}@pca' for s in range(5)]
    out += ['full@umap2'] + [f'full@umap2:{s}' for s in range(1, 5)] + [f'keep:0.9:{s}@umap2' for s in range(10)]
    out += ['full@umap3'] + [f'keep:0.9:{s}@umap3' for s in range(3)]
    out += [f'root:{s}@pca' for s in range(1, 5)]
    for e in top:
        out += [f'deplete:{e}:0.5:{s}@pca' for s in range(3)] + [f'branch:{e}:0.5:{s}@pca' for s in range(3)]
    return out


def pipeline(stored, genes, start, counts, root_seed=None, umap_seed=0, space='pca'):
    """Section 3.6 on the cells given: inputs.shared_pipeline's steps, with prepare.py's three options (the root drawn
    from the start cells, the UMAP seed, the state space). At the defaults it is inputs.shared_pipeline."""
    import anndata as ad
    import scanpy as sc
    a = ad.AnnData(stored.copy())
    a.var_names = list(genes)
    if counts:
        sc.pp.normalize_total(a)
    sc.pp.log1p(a)
    sc.pp.highly_variable_genes(a, n_top_genes=2000, flavor='seurat')
    hv = a.var['highly_variable'].to_numpy()
    a = a[:, hv].copy()
    sc.pp.pca(a, n_comps=50, svd_solver='arpack', random_state=0)
    a.obs_names = [f'c{i}' for i in range(a.n_obs)]
    sc.pp.neighbors(a, n_neighbors=15, n_pcs=50, use_rep='X_pca', random_state=0)
    pcs = np.ascontiguousarray(np.asarray(a.obsm['X_pca'], np.float64))
    st = np.flatnonzero(start)
    root = int(st[np.argmin(((pcs[st] - pcs[st].mean(0)) ** 2).sum(1))])
    if root_seed is not None:                          # a stability source: another start cell as the root
        root = draw_root(st, root, root_seed)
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
    if space != 'pca':                                 # the embedding becomes the coordinates, and what rests on them
        rep = {'umap2': u2, 'umap3': u3}.get(space)
        if space == 'pca2':                            # beside the verdicts: the first two principal components,
            rep = np.ascontiguousarray(pcs[:, :2].astype(np.float32))   # as stored, so the graph reads what is stored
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
    return dict(X=sp.csr_matrix(a.X, dtype=np.float32), hv=hv, genes=list(a.var_names), pcs=pcs, root=root, dpt=dpt,
                dpt_finite=float(fin.mean()), u2=u2, u3=u3, leiden=a.obs['leiden'].astype(str).to_numpy(),
                conn=sp.csr_matrix(a.obsp['connectivities']), dist=sp.csr_matrix(a.obsp['distances']))


def handed_on(pre, rows, pending):
    """The loader's expression for the snapshot's cells at positions rows (sorted): every step but the one total acts on
    each cell alone, and that step is taken over these cells."""
    X = pre[rows]
    return I.to_one_total(X) if pending else (X, None)


def differences(folder, P, stored):
    """Where the snapshot rebuilt here differs from its input as built: {file: largest difference}."""
    out = {}
    for name, arr in (('pca50.npy', P['pcs'].astype(np.float32)), ('dpt.npy', P['dpt']), ('umap2d.npy', P['u2']),
                      ('umap3d.npy', P['u3'])):
        r = np.load(os.path.join(folder, name))
        if r.shape != arr.shape or not np.array_equal(r, arr):
            out[name] = float(np.abs(r.astype(float) - arr.astype(float)).max()) if r.shape == arr.shape else 'shape'
    for name, M in (('knn15_connectivities.npz', P['conn']), ('knn15_distances.npz', P['dist']),
                    ('X_hvg_log1p.npz', P['X']), ('X_hvg_stored.npz', sp.csr_matrix(stored[:, P['hv']], dtype=np.float32))):
        R = sp.load_npz(os.path.join(folder, name))
        if R.shape != M.shape or (R != M).nnz:
            out[name] = float(abs(R - M).max()) if R.shape == M.shape else 'shape'
    genes = [g.rstrip('\n') for g in open(os.path.join(folder, 'genes_hvg.txt'))]
    if genes != list(P['genes']):
        out['genes_hvg.txt'] = 'differ'
    part = pd.read_csv(os.path.join(folder, 'partition.csv'), keep_default_na=False)
    if not np.array_equal(part['leiden'].astype(str).to_numpy(), P['leiden']):
        out['partition.csv (Leiden)'] = 'differ'
    with open(os.path.join(folder, 'manifest.json')) as fh:
        if json.load(fh)['root'] != P['root']:
            out['root'] = 'differ'
    return out


def build_one(spec, base, man0, obs0, pre, genes, counts, pending, out):
    parts, space, useed = parse(spec)
    part0 = pd.read_csv(os.path.join(base, 'partition.csv'), keep_default_na=False)
    info = {}
    keep = mask_for(obs0, part0['leiden'].to_numpy(), parts, info)
    rows = np.flatnonzero(keep)
    stored, target = handed_on(pre, rows, pending)
    obs = obs0.iloc[rows].reset_index(drop=True).copy()
    obs['cell'] = np.arange(len(obs))
    start = obs['is_start'].to_numpy()
    P = pipeline(stored, genes, start, counts, root_seed=int(parts[1]) if parts[0] == 'root' else None,
                 umap_seed=useed, space=space)
    obs['is_root'] = np.arange(len(obs)) == P['root']
    ends = list(man0['ends'])
    man = {k: v for k, v in man0.items() if k not in SNAPSHOT_KEYS}
    man['snapshot'] = dict(folder=os.path.relpath(base, ROOT), **{k: man0[k] for k in SNAPSHOT_KEYS if k in man0})
    man.update(perturbation=':'.join(parts), spec=spec, state_space=space, umap_seed=useed, cells=int(len(obs)),
               start_cells=int(start.sum()), end_cells={e: int((obs['end'] == e).sum()) for e in ends},
               scored_cells=int(obs['scored'].sum()), set_aside_cells=int(obs['set_aside'].sum()),
               days=sorted(float(x) for x in np.unique(obs['day'])),
               cells_by_day={str(k): int(v) for k, v in zip(*np.unique(obs['day'], return_counts=True))},
               expression_target_total=target, built_by='benchmark/confirm/perturb.py', **info)
    tmp = out + '.part'
    shutil.rmtree(tmp, ignore_errors=True)
    with contextlib.redirect_stdout(io.StringIO()):     # merge_small_groups prints its record; it is in the folder
        I.write_layout(tmp, P, stored, obs, man)
    os.rename(tmp, out)
    return man


def main(argv):
    if len(argv) == 2 and argv[0] == '--specs':        # the specs of one snapshot, one per line
        with open(os.path.join(argv[1], 'manifest.json')) as fh:
            print('\n'.join(specs(json.load(fh))))
        return 0
    if len(argv) < 3:
        sys.exit(__doc__)
    base, out_root, todo_specs = os.path.abspath(argv[0]), os.path.abspath(argv[1]), argv[2:]
    for s in todo_specs:
        parse(s)                                       # every spec checked before anything is read
    with open(os.path.join(base, 'manifest.json')) as fh:
        man0 = json.load(fh)
    bad = [e for e in man0['ends'] if ':' in e or '@' in e]
    if bad:
        sys.exit(f'{man0["dataset"]}: fates whose names would break a spec: {bad}')
    obs0 = read_obs(base)
    todo = [s for s in todo_specs if not os.path.exists(os.path.join(out_root, tag(s), 'manifest.json'))]
    for s in todo_specs:
        if s not in todo:
            print(f'{man0["dataset"]} {tag(s)}: built already', flush=True)
    if not todo:
        return 0
    if os.path.exists(STOP):
        print(f'the stop file: {man0["dataset"]}, nothing built', flush=True)
        return 0
    t0 = time.time()
    pre, genes, counts, rec = I.expression(man0['dataset'], obs0['full_cell'].to_numpy(), int(man0['cells_full']),
                                           rescale=False)
    pending = rec.pop('_rescale_pending')
    X0, _ = handed_on(pre, np.arange(pre.shape[0]), pending)
    P0 = pipeline(X0, genes, obs0['is_start'].to_numpy(), counts)
    diff = differences(base, P0, X0)
    if diff:
        print(f'{man0["dataset"]}: the snapshot rebuilt here differs from its input as built, nothing built: {diff}',
              flush=True)
        return 3
    print(f'{man0["dataset"]}: the snapshot rebuilt from the same reading equals its input as built '
          f'({time.time() - t0:.0f} s)', flush=True)
    del X0, P0
    os.makedirs(out_root, exist_ok=True)
    for s in todo:
        if os.path.exists(STOP):
            print(f'the stop file: {man0["dataset"]} {tag(s)} and the rest not built', flush=True)
            return 0
        t = time.time()
        man = build_one(s, base, man0, obs0, pre, genes, counts, pending, os.path.join(out_root, tag(s)))
        print(f'{man0["dataset"]} {tag(s)}: built ({man["cells"]} cells, {man["scored_cells"]} scored; '
              f'{time.time() - t:.0f} s)', flush=True)
    return 0


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))
