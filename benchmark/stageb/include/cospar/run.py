"""Stage B, include-tool check, reference: CoSpar 0.6.0 on CellTag, fitted with the development clones only
(notes/benchmark/B0_SOFTWARE.md: the references read clone labels by design and use the development clones only).
Feasibility only: no truth is read and no score is computed.

The documented path (CoSpar's tutorial for clones observed at several time points), every parameter at its default:
  adata = cs.pp.initialize_adata_object(X_state=log1p expression of the 2,000 variable genes, time_info=day,
            X_clone=the development clones (the other clones' labels removed, their cells kept), X_pca=the shared PCs,
            X_emb=the shared UMAP, state_info=the shared partition)
  adata = cs.tmap.infer_Tmap_from_multitime_clones(adata, clonal_time_points=every day, later_time_point='28')
  cs.tl.fate_map(adata, selected_fates=['Reprogrammed', 'Failed'])                  # method 'norm-sum' (the default)
  cs.tl.fate_map(adata, selected_fates=[...], method='sum', force_run=True)         # CoSpar's fate probability
The default 'norm-sum' is, by CoSpar's docstring, the probability that a fate cluster originates from a cell, not a
fate probability (STAGE_B_TODO.md, the design study's note). The shares are 'sum' renormalised over the two ends;
'norm-sum' is kept beside. The day-28 cells are the map's targets and get no estimate.
Usage  bash benchmark/stageb/run_capped.sh cospar -- env/bench-cospar/bin/python -I benchmark/stageb/include/cospar/run.py
"""
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
import shared as S  # noqa: E402

import cospar as cs  # noqa: E402
import numpy as np  # noqa: E402
import scipy.sparse as sp  # noqa: E402

import dev_clones as DC  # noqa: E402


def dev_clone_matrix(n):
    """Cells x development clones (benchmark/stageb/include/dev_clones.py's table: CellTag's seed-0 half, or a
    confirmation dataset's half of section 2.6 by its clones' keys); the clone column is read here only, for this
    reference."""
    cells, cols, m = DC.columns(S.ROOT, S.DATASET, S.INP, n)
    return sp.csr_matrix((np.ones(len(cells)), (cells, cols)), shape=(n, m))


def main():
    os.chdir(S.out_dir('cospar'))                         # CoSpar's own files stay with the run's outputs
    cs.settings.data_path = os.path.join(S.out_dir('cospar'), 'data')
    cs.settings.figure_path = os.path.join(S.out_dir('cospar'), 'figure')
    o = S.obs()
    n = len(o['cell'])
    X = S.x_log1p()
    C = dev_clone_matrix(n)
    days = [str(int(d)) for d in sorted(set(o['day']))]
    S.stamp('cells', n, '; development clones', C.shape[1], '; cells in them', int((C.sum(1) > 0).sum()), '; days',
            days, '; cospar', cs.__version__)
    a = cs.pp.initialize_adata_object(X_state=X, cell_names=np.array([str(i) for i in range(n)]),
                                      gene_names=np.array(S.genes()), time_info=np.array([str(int(d)) for d in o['day']]),
                                      X_clone=C, X_pca=S.pca(), X_emb=S.umap(), state_info=np.array(S.partition()),
                                      data_des='celltag_stageb')
    a = cs.tmap.infer_Tmap_from_multitime_clones(a, clonal_time_points=days, later_time_point=days[-1])
    S.stamp('transition map', a.uns['transition_map'].shape)
    cs.tl.fate_map(a, selected_fates=list(S.FATES))
    default = {f: np.asarray(a.obs['fate_map_transition_map_' + f], dtype=float) for f in S.FATES}
    cs.tl.fate_map(a, selected_fates=list(S.FATES), method='sum', force_run=True)
    summed = {f: np.asarray(a.obs['fate_map_transition_map_' + f], dtype=float) for f in S.FATES}
    names = np.asarray(a.obs_names).astype(int)
    M = np.full((n, 2), np.nan)
    N = np.full((n, 2), np.nan)
    for j, f in enumerate(S.FATES):
        M[names, j] = summed[f]
        N[names, j] = default[f]
    M[o['day'] == float(days[-1])] = np.nan
    S.save_shares('cospar', S.renorm(M), note="CoSpar fate_map method 'sum' renormalised over the two ends; the "
                                               "default 'norm-sum' kept beside; day-28 cells have no estimate",
                  versions=dict(cospar=cs.__version__, numpy=np.__version__),
                  settings=dict(clones='development half of CellTag (seed 0), the others removed, cells kept',
                                infer='infer_Tmap_from_multitime_clones, defaults, later_time_point 28',
                                fate_map="default 'norm-sum' and 'sum'"), raw=dict(sum=M, norm_sum=N))


if __name__ == '__main__':
    main()
