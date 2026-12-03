"""Stage B, include-tool check: CellRank 2.4.0, the pseudotime kernel on the shared graph and pseudotime
(notes/benchmark/B0_SOFTWARE.md). Feasibility only: no truth is read and no score is computed.

The documented path (CellRank's pseudotime-kernel tutorial), every parameter at its default:
  pk = cr.kernels.PseudotimeKernel(adata, time_key='dpt_pseudotime').compute_transition_matrix()
       # threshold_scheme 'hard', frac_to_keep 0.3, b 10, nu 0.5; graph from obsp['connectivities']
  g = cr.estimators.GPCCA(pk)
  g.set_terminal_states({'Reprogrammed': end cells, 'Failed': end cells})     # the end cells, given alike
  g.compute_fate_probabilities()                                              # gmres, tol 1e-6
Inputs: the shared 15-NN connectivities and DPT; the end cells of obs.csv. Output: the fate probabilities over the two
ends, rows as returned (results/benchmark/stageb/include/cellrank/).
Usage  bash benchmark/stageb/run_capped.sh cellrank -- env/bench-main/bin/python -I \
           benchmark/stageb/include/cellrank/run.py
BENCH_SETTING=<id>: one setting of the grid (notes/benchmark/SETTINGS_GRID.md, CellRank; SETTINGS below), written to
cellrank_<id> (shared.setting, shared.call); it combines with BENCH_REMEDY=direct.
"""
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
import shared as S  # noqa: E402

import anndata as ad  # noqa: E402
import cellrank as cr  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

# The settings grid (notes/benchmark/SETTINGS_GRID.md, CellRank 2.4.0), copied from that file: setting 1, the defaults,
# then one argument changed at a time. 'kernel' is CR-5's combination 0.8 * pk + 0.2 * ck with ck the
# ConnectivityKernel on the shared graph (Getting Started); its weight of ck is 0 at the defaults (pk alone).
SETTINGS = {
    'CR-1': {},
    'CR-2': {'compute_transition_matrix': {'threshold_scheme': 'soft'}},
    'CR-3': {'compute_transition_matrix': {'frac_to_keep': 0.15}},
    'CR-4': {'compute_transition_matrix': {'frac_to_keep': 0.65}},
    'CR-5': {'kernel': {'connectivity_weight': 0.2}},
}


def fate_columns(fp, fates):
    """The fate probabilities' columns for the ends, in the manifest's order, each found by its exact name in fp.names
    (correction C10). CellRank's Lineage indexing by name reads a name that holds a comma as a mixture of lineages:
    fp[['Granule cells, Glut+']] is not that end's own column, and fp[list(ends)] stops with 'Found overlapping keys'
    where another end is one of its parts (B6). The names are compared as sets first, so that an end without a column,
    or a column that is no end, stops the run instead of giving a column silently."""
    names = [str(x) for x in fp.names]
    if set(names) != set(fates) or len(names) != len(fates):
        raise SystemExit(f"the fate probabilities' columns {names} are not the ends {list(fates)}")
    return np.asarray(fp.X)[:, [names.index(f) for f in fates]]


def main():
    S.setting(SETTINGS)
    remedy = os.environ.get('BENCH_REMEDY', '')
    calls = dict(compute_transition_matrix=S.call('compute_transition_matrix',
                                                  {'show_progress_bar': False} if remedy == 'direct' else {}),
                 kernel=S.call('kernel', {'connectivity_weight': 0.0}),
                 compute_fate_probabilities=S.call('compute_fate_probabilities',
                                                   dict(solver='direct', use_petsc=False, show_progress_bar=False)
                                                   if remedy == 'direct' else {}))
    S.plan()
    o = S.obs()
    conn, dist = S.graph()
    n = len(o['cell'])
    names = np.array([str(i) for i in range(n)])
    a = ad.AnnData(obs=pd.DataFrame({'dpt_pseudotime': S.dpt()}, index=names),
                   obsp={'connectivities': conn, 'distances': dist})
    S.stamp('cells', n, '; cellrank', cr.__version__)
    # For the direct solve, show_progress_bar=False, as the registered matrix called CellRank: with the bar on,
    # CellRank's parallelize starts a multiprocessing Manager (cellrank/_utils/_parallelize.py, line 81), which forks;
    # OpenBLAS shuts its thread pool at the fork and its lazy restart deadlocks at the next large BLAS call (the
    # dense LU), so run 2 hung with no CPU (kept as cellrank_remedy_direct_run2_openblas_deadlock_after_fork;
    # reproduced with numpy and scipy alone: os.fork(), then scipy.linalg.solve). The bar changes no number.
    pk = cr.kernels.PseudotimeKernel(a, time_key='dpt_pseudotime').compute_transition_matrix(
        **calls['compute_transition_matrix'])
    S.stamp('transition matrix done')
    w = calls['kernel']['connectivity_weight']
    if w:                                         # CR-5: Getting Started's weighted mean with the connectivity kernel
        ck = cr.kernels.ConnectivityKernel(a).compute_transition_matrix()
        pk = (1 - w) * pk + w * ck
        S.stamp('combined kernel', 1 - w, 'pseudotime +', w, 'connectivity')
    g = cr.estimators.GPCCA(pk)
    g.set_terminal_states({f: list(names[o['end'] == f]) for f in S.FATES})
    # BENCH_REMEDY=direct: the remedy CellRank's own message names that needs no value chosen by us ("use a direct
    # solver as solver='direct'"), for a run stopped by its check at the default solver (gate-2 proposal, rule 1).
    # use_petsc=False is the state CellRank itself falls into when petsc4py is absent (cellrank/_utils/
    # _linear_solver.py, lines 392-398), as it is in this environment; passed explicitly because that fallback also
    # replaces the solver with gmres, so solver='direct' alone runs gmres again (run 1, kept as
    # cellrank_remedy_direct_run1_gmres_substituted). The registered matrix called it the same way.
    g.compute_fate_probabilities(**calls['compute_fate_probabilities'])
    fp = g.fate_probabilities
    S.stamp('fate probabilities', fp.shape, list(fp.names))
    P = fate_columns(fp, S.FATES)                 # by exact name in fp.names: a comma is no mixture (C10)
    S.save_shares('cellrank_remedy_direct' if remedy == 'direct' else 'cellrank', P,
                  note='CellRank fate probabilities over the given end populations, rows as returned',
                  versions=dict(cellrank=cr.__version__, anndata=ad.__version__, numpy=np.__version__),
                  settings=dict(kernel='PseudotimeKernel, defaults', terminal_states='all end cells',
                                fate_probabilities="solver='direct', use_petsc=False (the remedy its message names; "
                                                   "scipy's dense solve, petsc4py absent)" if remedy
                                else 'defaults (gmres, tol 1e-6)'))


if __name__ == '__main__':
    main()
