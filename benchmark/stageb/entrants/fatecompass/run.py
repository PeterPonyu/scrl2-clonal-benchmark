"""Stage B entrant: FateCompass, gate 1b's runner (benchmark/gate1b/fatecompass/run.py) ported to any dataset's shared
inputs (benchmark/stageb/include/shared.py; the dataset is named by BENCH_DATASET).

No truth is read and no score is computed. The clone column of obs.csv is never read (shared.obs keeps only the
columns named in its KEEP; the labels are built from its end column, end_labels below).

Tool: github.com/sarajimenez/fatecompass at dd0af70 (last commit, 2023-12-04), fatecompass.py imported from the
repository root (the README: "The FateCompass module is provided in the fatecompass.py file"). No change to the code.

The differentiation-potential path (tutorials/fatecompass_basics_differentiation_potential.ipynb), as the tutorial
calls it:
  graph_fatecompass(adata, mode='potential', basis='pca', components=50, n_neighbors=15)   # no defaults: the shared
      # values (plan, section 22, line 4); stage B's runner used the potential tutorial's ('umap', 10, 50)
      # no defaults; the tutorial's values. basis 'umap' runs sc.tl.umap(n_components=10) on adata.uns['neighbors'],
      # here the shared 15-NN graph on the 50 PCs.
  diff_potential_driven_stochastic_simulations(adata, cell_types_key='state', mode='prior_knowledge_indices',
                                               initial_fate=[], end_fates=[], numiter=1000, numsimcells=1000)
      # (the native arm, BENCH_FATECOMPASS_NATIVE=1: its own preprocessing; numiter stays the function's default, 1e3,
      # in both arms: the tutorial's 2000 is a value of its own, plan section 22)
      # numiter and numsimcells default to 1e3, a float that np.zeros and range() reject, so the same value is passed
      # as an int (the tutorial passes 2000 and 1000).
  fate_probabilities(adata, cell_types_key='state')          -> adata.uns['fate_pbbs']
Prior knowledge ('prior_knowledge_indices', adata.uns['nodes_fatecompass']): the root cell (is_root) first, then, for
every end in the manifest (in its order), den cells of that end population drawn at random with seed 0, den being
FateCompass's own number for this size (1/0.1 = 10 below 5,000 cells, 1/0.05 = 20 below 10,000 cells and 1/0.02 = 50
above; each end node carries 1/den of the sink charge, so each end's charge totals 1, as in the tool's design). The
tool's own 'cell_types' rule takes the first den cells by index of each end type, which depends on the order of the
cells in the file; the ends are given as whole end populations, like every entrant's (plan, sections 16 and 22), and
the draw makes the choice of their den nodes independent of that order. (Every end cell as a node would give each end
a charge proportional to its size, and its breadth-first searches, one per node, would exceed the time cap on the
culture.)
cell_types_key 'state' = the end populations every entrant receives, every other cell 'Others' (end_labels; on CellTag
the dataset's state column exactly).
The walks are drawn with numpy's global random generator, which the tool and its tutorial leave unseeded; this runner
seeds it with BENCH_SEED (0 unless set), as every seed in the benchmark is fixed. Unseeded, two runs differ by Monte
Carlo noise (port check on CellTag, results/benchmark/stageb/port_check/: two runs of one code differ
by 0.02 in a cell's share on average and by up to 1; with the generator seeded alike, this runner and gate 1b's agree
bit for bit).

Output (S.out_dir('fatecompass'), i.e. $BENCH_OUT/fatecompass):
  shares.npz:
    shares (cells x ends, row i = cell i): the ends' fate_pbbs normalised by row over the ends, for the cells some walk
      visited with positive mass over the ends; NaN otherwise (no estimate);
    raw, raw_columns: fate_pbbs as returned (count/(count+1) per state category, all cells in order);
    raw_rownorm_all: raw normalised by row over all categories;
    nodes: the prior-knowledge nodes (root, then the end nodes); num_trajectories: walks ending in each category of
      raw_columns;
  summary.json; run_info.json.

Changed from gate 1b's runner, and why:
  - The dataset, its inputs folder, its ends and the output folder come from shared.py, so one runner serves every
    dataset; the expression, genes, PCs and graph are read by shared.py (the same files and values), and the labels are
    built from the end column (end_labels: on CellTag the 'state' column exactly; gate 1b read 'state').
  - The walks' generator is seeded (BENCH_SEED, 0 unless set); gate 1b and the tool leave it unseeded.
  - End nodes and shares cover every end of the manifest (gate 1b: Reprogrammed and Failed, CellTag's manifest order,
    so CellTag's nodes are unchanged). The rule for den is FateCompass's own (on cell count), unchanged.
  - shares are written by S.save_shares as a cells x ends array with NaN rows (gate 1b wrote the rows with an estimate
    and their cell indices, `cells`; its raw_cells, all indices in order, is dropped: row i is cell i).
  - Stage C: the end nodes are drawn from the whole end populations (seed 0) instead of the first den cells by index
    (STAGE_B_TODO.md; plan, section 16); runs before this change are kept as fatecompass_run<k>_* folders.

Usage (from the repository root, through the wrapper):
  BENCH_DATASET=<celltag|larry> BENCH_OUT=<folder> BENCH_RUN_DIR=<folder> \
    bash benchmark/stageb/run_capped.sh fatecompass -- env/bench-fatecompass/bin/python -I \
      benchmark/stageb/entrants/fatecompass/run.py
"""
import json
import os
import sys
import time

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'include'))
import shared as S  # noqa: E402

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

SRC = os.path.join(S.ROOT, 'env', 'bench-src', 'fatecompass')


def end_labels(o):
    """The cell-type labels this tool takes, from what every entrant receives: each end population by its name, every
    other cell 'Others' (CellTag's own label for its other cells). The source's other annotations (on LARRY: undiff,
    Eos, Neu_Mon, Ccr7_DC, pDC) are not given, as they are given to no other entrant; on CellTag this is the 'state'
    column exactly. (Gate 1b and the first port read obs.csv's 'state'.)"""
    return np.where(o['end'] != '', o['end'], 'Others').astype(object)


NATIVE = os.environ.get('BENCH_FATECOMPASS_NATIVE', '') == '1'
NAME = 'fatecompass_native' if NATIVE else 'fatecompass'
NUMITER = 1000          # the function's default, 1e3, passed as an integer: its own code rejects the float
# The settings grid (notes/benchmark/SETTINGS_GRID.md, FateCompass dd0af70), copied from that file: setting 1, the
# defaults, then numiter as the tutorials set it. BENCH_SETTING=<id> writes to fatecompass_<id>.
SETTINGS = {
    'FC-1': {},
    'FC-2': {'diff_potential_driven_stochastic_simulations': {'numiter': 2000}},
}
# graph_fatecompass has no default for any argument. The potential tutorial uses ('umap', 10 components, 50
# neighbours) and the dyngen notebook ('pca', 2, 30): values for their own examples. Under the plan's order for
# arguments without a default (section 22, line 4) the shared values apply in both arms: the 50 principal components
# with 15 neighbours, which on the shared genes reproduce the shared graph. Stage B's runner used the tutorial's values.
GRAPH = ('potential', 'pca', 50, 15)


def build_adata_native(anndata):
    """The native arm (BENCH_FATECOMPASS_NATIVE=1; plan, section 22): the potential tutorial's preprocessing steps
    (tutorials/fatecompass_basics_differentiation_potential.ipynb at dd0af70) on the expression as stored, every gene
    expressed in at least one cell, each at its function's default: sc.pp.normalize_total, sc.pp.log1p,
    scv.pp.filter_genes_dispersion, in the tutorial's order; scanpy's default PCA and neighbour graph."""
    import scanpy as sc
    import scvelo as scv
    o = S.obs()
    state = end_labels(o)
    X, genes = S.full_expression()
    names = ['c%d' % i for i in o['cell']]
    obs = pd.DataFrame({'state': pd.Categorical(state)}, index=names)
    adata = anndata.AnnData(X=X, obs=obs, var=pd.DataFrame(index=genes))
    adata.var_names_make_unique()
    sc.pp.normalize_total(adata)                       # default: each cell to the median total
    sc.pp.log1p(adata)
    scv.pp.filter_genes_dispersion(adata)              # defaults (the tutorial's 10,000 genes are its own value)
    sc.pp.pca(adata, random_state=0)
    sc.pp.neighbors(adata, random_state=0)
    return adata, o, state


def build_adata(anndata):
    if NATIVE:
        return build_adata_native(anndata)
    o = S.obs()
    state = end_labels(o)
    X = S.x_log1p()
    genes = S.genes()
    names = ['c%d' % i for i in o['cell']]
    obs = pd.DataFrame({'state': pd.Categorical(state)}, index=names)
    adata = anndata.AnnData(X=X, obs=obs, var=pd.DataFrame(index=genes))
    adata.obsm['X_pca'] = S.pca()
    conn, dist = S.graph()
    adata.obsp['connectivities'] = conn
    adata.obsp['distances'] = dist
    adata.uns['neighbors'] = {'connectivities_key': 'connectivities', 'distances_key': 'distances',
                              'params': {'n_neighbors': 15, 'method': 'umap', 'random_state': 0,
                                         'metric': 'euclidean', 'use_rep': 'X_pca'}}
    return adata, o, state


def prior_nodes(o, state, n):
    """The root cell, then den cells drawn at random (seed 0) from each end population (den: FateCompass's own number
    for n cells)."""
    for f in S.FATES:
        assert np.array_equal(state == f, o['end'] == f), f   # an end type of 'state' is exactly that end's cells
    den = int(1 / 0.1) if n < 5e3 else (int(1 / 0.05) if n < 1e4 else int(1 / 0.02))
    root = int(o['cell'][o['is_root']][0])
    rng = np.random.default_rng(0)
    end_nodes = []
    for f in S.FATES:
        cells = np.flatnonzero(state == f)
        end_nodes.append(np.sort(rng.choice(cells, min(den, len(cells)), replace=False)))
    nodes = np.concatenate([[root]] + end_nodes).astype(int)
    return nodes, root, den, end_nodes


def main():
    S.setting(SETTINGS)
    calls = dict(diff_potential_driven_stochastic_simulations=S.call(
        'diff_potential_driven_stochastic_simulations', dict(numiter=NUMITER, numsimcells=1000)))
    S.plan()
    sys.path.insert(0, SRC)
    import anndata
    import scanpy
    from fatecompass import graph_fatecompass, diff_potential_driven_stochastic_simulations, fate_probabilities

    adata, o, state = build_adata(anndata)
    n = adata.n_obs
    nodes, root, den, end_nodes = prior_nodes(o, state, n)
    adata.uns['nodes_fatecompass'] = nodes
    S.stamp('dataset', S.DATASET, 'inputs', adata.shape, 'categories', list(adata.obs['state'].cat.categories),
            'ends', list(S.FATES), 'root', root, 'den', den, 'end nodes', [len(e) for e in end_nodes])

    graph_fatecompass(adata, *GRAPH)
    S.stamp('graph done', adata.obsm['indices_fatecompass'].shape)
    seed = int(os.environ.get('BENCH_SEED', '0'))
    np.random.seed(seed)                       # the walks draw from numpy's global generator (unseeded in the tool)
    diff_potential_driven_stochastic_simulations(adata, cell_types_key='state', mode='prior_knowledge_indices',
                                                 initial_fate=[], end_fates=[],
                                                 **calls['diff_potential_driven_stochastic_simulations'])
    S.stamp('simulations done', dict(adata.uns['num_trajectories']))
    fate_probabilities(adata, cell_types_key='state')
    S.stamp('fate probabilities done')

    fp = adata.uns['fate_pbbs']
    cols = [str(k) for k in fp.keys()]
    raw = np.column_stack([np.asarray(fp[k], dtype=np.float64) for k in fp.keys()])
    rs = raw.sum(1)
    with np.errstate(invalid='ignore', divide='ignore'):
        rownorm_all = raw / rs[:, None]
    sub = raw[:, [cols.index(f) for f in S.FATES]]
    tw = sub.sum(1)
    ok = np.isfinite(tw) & (tw > 0)
    shares = np.full((n, len(S.FATES)), np.nan)
    shares[ok] = sub[ok] / tw[ok, None]
    num_traj = {k: int(v) for k, v in adata.uns['num_trajectories'].items()}
    S.save_shares(NAME, shares,
                  note='FateCompass fate_pbbs (count/(count+1)) of the ends, normalised by row over the ends; cells '
                       'no walk visited, or visited only by walks ending outside the ends, are NaN',
                  versions=dict(fatecompass='github.com/sarajimenez/fatecompass dd0af70', anndata=anndata.__version__,
                                scanpy=scanpy.__version__, numpy=np.__version__, pandas=pd.__version__),
                  settings=dict(graph=f"graph_fatecompass(adata, {', '.join(map(repr, GRAPH))})",
                                simulations=f"mode 'prior_knowledge_indices', numiter "
                                            f"{calls['diff_potential_driven_stochastic_simulations']['numiter']}, "
                                            "numsimcells 1000 (int), "
                                            f'numpy global generator seeded with {seed}', cell_types_key='state',
                                nodes='root (is_root), then den cells of each end population drawn with seed 0', den=den,
                                root=root, end_nodes={f: len(e) for f, e in zip(S.FATES, end_nodes)},
                                num_trajectories=num_traj),
                  raw=dict(raw=raw, raw_columns=np.asarray(cols), raw_rownorm_all=rownorm_all, nodes=nodes,
                           num_trajectories=np.asarray([adata.uns['num_trajectories'][k] for k in cols])))
    info = dict(dataset=S.DATASET, cells=int(n), fates=list(S.FATES), raw_shape=list(raw.shape), raw_columns=cols,
                num_trajectories=num_traj, cells_visited=int((rs > 0).sum()), cells_with_estimate=int(ok.sum()),
                cells_without_estimate=int(n - ok.sum()), seconds=round(time.time() - S.T0, 1))
    with open(os.path.join(S.out_dir(NAME), 'run_info.json'), 'w') as fh:
        json.dump(info, fh, indent=1)
    S.stamp('done', json.dumps(info))


if __name__ == '__main__':
    main()
