"""Round 8, beside the panels (post hoc, outside the protocol): CoSpar 0.6.0 without clonal labels, its state-only
mode, on one cohort's frozen 12,000-cell inputs (results/benchmark/beside/round8/cospar_state/PLAN.md).

CoSpar was screened as a reference trained on clones and did not enter (notes/benchmark/B2_INCLUDE_CHECK.md). Its
documented state-only mode reads no clone label: infer_Tmap_from_state_info_alone gives every cell its own barcode,
initialises the map by optimal transport between each earlier day and the last day, and refines it jointly. This runner
reads the matched inputs through shared.py, as every entrant does; the clone column of obs.csv is never read.

  adata = cs.pp.initialize_adata_object(X_state=log1p expression of the 2,000 variable genes (stage B's CoSpar input),
            time_info=the sampling day, X_pca=the shared 50 PCs, X_emb=the shared 2-D UMAP,
            state_info=the shared partition)                                  # no X_clone
  cs.hf.update_time_ordering(adata, updated_ordering=the days in numeric order)
  adata = cs.tmap.infer_Tmap_from_state_info_alone(adata, initial_time_points=every day but the last,
            later_time_point=the last day)                                    # every other argument at its default
  cs.tl.fate_map(adata, selected_fates=the cohort's ends, source='transition_map', map_backward=True)   # 'norm-sum'
  cs.tl.fate_map(..., method='sum', force_run=True)                           # the fate probability (docstring)
The shares are the 'sum' values renormalised over the ends, as stage B's CoSpar runner wrote them; 'norm-sum' is kept
beside. Cells of the last day are the map's targets and get no estimate. No truth is read and no score is computed.

  BENCH_INPUTS_DIR=<inputs> BENCH_OUT=<folder> env/bench-cospar/bin/python -I \\
      benchmark/beside/round8/run_cospar_state.py --cohort C4
"""
import argparse
import os
import shutil
import sys

ROOT = '.'
sys.path.insert(0, os.path.join(ROOT, 'benchmark', 'stageb', 'include'))
import shared as S  # noqa: E402

import matplotlib  # noqa: E402
matplotlib.use('Agg')                              # CoSpar's plt.show() never waits on a window
import numpy as np  # noqa: E402
import scipy  # noqa: E402
import cospar as cs  # noqa: E402

TOOL = 'cospar_state'


def label(d):
    return '%g' % d


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--cohort', required=True)
    ap.add_argument('--keep-cache', action='store_true', help='keep the similarity matrices CoSpar writes')
    args = ap.parse_args()

    out = S.out_dir(TOOL)
    os.chdir(out)                                  # CoSpar's own files stay with the run's outputs
    data = os.path.join(out, 'data')
    cs.settings.data_path = data
    cs.settings.figure_path = os.path.join(out, 'figure')

    o = S.obs()
    n = len(o['cell'])
    days = sorted(set(float(d) for d in o['day']))
    order = [label(d) for d in days]
    time_info = np.array([label(d) for d in o['day']])
    fates = list(S.FATES)
    state = np.array(S.partition()).astype(str)
    missing = [f for f in fates if not np.any((state == f) & (o['day'] == days[-1]))]
    S.stamp(args.cohort, 'cells', n, '; days', order, '; ends', fates, '; cospar', cs.__version__, '; scipy',
            scipy.__version__, '; ends without a cell on the last day', missing)

    a = cs.pp.initialize_adata_object(X_state=S.x_log1p(), cell_names=np.array([str(i) for i in range(n)]),
                                      gene_names=np.array(S.genes()), time_info=time_info, X_pca=S.pca(),
                                      X_emb=S.umap(), state_info=state, data_des=f'{args.cohort}_state_only')
    cs.hf.update_time_ordering(a, updated_ordering=order)
    S.stamp('time ordering', list(a.uns['time_ordering']))
    a2 = cs.tmap.infer_Tmap_from_state_info_alone(a, initial_time_points=order[:-1], later_time_point=order[-1])
    T = a2.uns['transition_map']
    S.stamp('transition map', T.shape, '; nonzero', int(T.nnz))

    cs.tl.fate_map(a2, selected_fates=fates, source='transition_map', map_backward=True)
    default = {f: np.asarray(a2.obs['fate_map_transition_map_' + f], dtype=float) for f in fates}
    cs.tl.fate_map(a2, selected_fates=fates, source='transition_map', map_backward=True, method='sum',
                   force_run=True)
    summed = {f: np.asarray(a2.obs['fate_map_transition_map_' + f], dtype=float) for f in fates}
    names = np.asarray(a2.obs_names).astype(int)
    M = np.full((n, len(fates)), np.nan)
    N = np.full((n, len(fates)), np.nan)
    for j, f in enumerate(fates):
        M[names, j] = summed[f]
        N[names, j] = default[f]
    last = o['day'] == days[-1]
    M[last] = np.nan
    N[last] = np.nan
    early = ~last
    zero = early & (np.nansum(M, 1) <= 0)
    S.stamp('cells before the last day', int(early.sum()), '; with no mass on any end', int(zero.sum()))

    cache = {}
    if os.path.isdir(data):
        for f in sorted(os.listdir(data)):
            cache[f] = os.path.getsize(os.path.join(data, f))
    S.save_shares(TOOL, S.renorm(M),
                  note="CoSpar 0.6.0 state-only map (infer_Tmap_from_state_info_alone); fate_map method 'sum' "
                       "renormalised over the ends; 'norm-sum' kept beside; cells of the last day are the map's "
                       'targets and get no estimate (post hoc, beside the panels)',
                  versions=dict(cospar=cs.__version__, numpy=np.__version__, scipy=scipy.__version__),
                  settings=dict(post_hoc_outside_protocol=True, cohort=args.cohort,
                                call='infer_Tmap_from_state_info_alone(initial_time_points=every day but the last, '
                                     'later_time_point=the last day), every other argument at its default',
                                time_ordering=order, initial_time_points=order[:-1], later_time_point=order[-1],
                                fate_map="method 'sum' (shares) and the default 'norm-sum' (beside), "
                                         'map_backward=True, source transition_map',
                                X_state='X_hvg_log1p (as stage B)', clones='none read',
                                cells_before_last_day=int(early.sum()), cells_with_no_mass_on_any_end=int(zero.sum()),
                                cache_files_bytes=cache, cache_kept=bool(args.keep_cache)),
                  raw=dict(sum=M, norm_sum=N))
    if os.path.isdir(data) and not args.keep_cache:
        shutil.rmtree(data)                        # the similarity matrices (GBs); their sizes are in summary.json
    S.stamp('done')


if __name__ == '__main__':
    main()
