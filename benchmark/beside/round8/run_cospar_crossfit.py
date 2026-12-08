"""Round 8 (post hoc; results/benchmark/beside/round8/cospar_crossfit/PLAN.md): CoSpar 0.6.0 as a second reference
trained on clones, one fold of the cross-fit on one cohort's frozen 12,000-cell inputs.

The fold's training clones (results/benchmark/beside/round8/cospar_crossfit/folds/<id>.json: the scored clones of the
other four folds, open clones at the primary minimum) label their cells in the snapshot; every other cell, the held-out
fold's included, has no clone. As benchmark/stageb/include/dev_clones.py does, the clone column of obs.csv is compared
with the training keys only: a set-aside cell carrying a training key stops the run, and no other label is used.

  adata = cs.pp.initialize_adata_object(X_state=X_hvg_log1p, time_info=the day, X_clone=the training clones,
            X_pca=the shared 50 PCs, X_emb=the shared 2-D UMAP, state_info=the shared partition)
  cs.hf.update_time_ordering(adata, updated_ordering=the days in numeric order)
  adata = cs.tmap.infer_Tmap_from_multitime_clones(adata, clonal_time_points=the days with training cells,
            later_time_point=the last day)
            # every other argument at its default; with a later time point the map spans every cell (CoSpar's note)
  cs.tl.fate_map(..., method='sum') renormalised over the ends; 'norm-sum' beside
Only the held-out fold's scored cells are kept from the fit (shares NaN elsewhere). No truth is read and no score is
computed here.

  BENCH_INPUTS_DIR=<inputs> BENCH_OUT=<folder> env/bench-cospar/bin/python -I \\
      benchmark/beside/round8/run_cospar_crossfit.py --cohort C4 --fold 0
"""
import argparse
import csv
import json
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
import scipy.sparse as sp  # noqa: E402
import cospar as cs  # noqa: E402

FOLDS = os.path.join(ROOT, 'results', 'benchmark', 'beside', 'round8', 'cospar_crossfit', 'folds')


def label(d):
    return '%g' % d


def training_matrix(n, train):
    """Cells x training clones from obs.csv's clone column, compared with the training keys only."""
    col = {k: j for j, k in enumerate(train)}
    cells, cols = [], []
    with open(os.path.join(S.INP, 'obs.csv'), newline='') as fh:
        for r in csv.DictReader(fh):
            k = r['clone']
            if k in col:
                if str(r.get('set_aside', 'False')) in ('True', 'true'):
                    raise SystemExit(f'cell {r["cell"]} is set aside but carries the training clone {k}')
                cells.append(int(r['cell']))
                cols.append(col[k])
    return sp.csr_matrix((np.ones(len(cells)), (cells, cols)), shape=(n, len(train))), np.array(cells, int)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--cohort', required=True)
    ap.add_argument('--fold', type=int, required=True)
    ap.add_argument('--check-only', action='store_true', help='stop once the inputs and clones are read')
    args = ap.parse_args()
    tab = json.load(open(os.path.join(FOLDS, f'{args.cohort}.json')))
    assert tab['cohort'] == args.cohort and tab['reserved_clones_read'] is False
    fd = tab['folds'][args.fold]
    assert fd['fold'] == args.fold
    tool = f'cospar_crossfit_f{args.fold}'
    out = S.out_dir(tool)
    os.chdir(out)
    data = os.path.join(out, 'data')
    cs.settings.data_path = data
    cs.settings.figure_path = os.path.join(out, 'figure')

    o = S.obs()
    n = len(o['cell'])
    days = sorted(set(float(d) for d in o['day']))
    order = [label(d) for d in days]
    fates = list(S.FATES)
    assert fates == list(tab['ends']), (fates, tab['ends'])
    X_clone, labelled = training_matrix(n, fd['train_clones'])
    test = np.array(fd['test_cells'], int)
    assert not np.isin(test, labelled).any(), 'a held-out cell carries a training clone'
    per_day = {label(d): int(np.isin(labelled, np.flatnonzero(o['day'] == d)).sum()) for d in days}
    S.stamp(args.cohort, 'fold', args.fold, '; cells', n, '; training clones', X_clone.shape[1], '; cells in them',
            len(labelled), per_day, '; held-out scored cells', len(test), '; cospar', cs.__version__)

    a = cs.pp.initialize_adata_object(X_state=S.x_log1p(), cell_names=np.array([str(i) for i in range(n)]),
                                      gene_names=np.array(S.genes()),
                                      time_info=np.array([label(d) for d in o['day']]), X_clone=X_clone,
                                      X_pca=S.pca(), X_emb=S.umap(), state_info=np.array(S.partition()).astype(str),
                                      data_des=f'{args.cohort}_crossfit_f{args.fold}')
    cs.hf.update_time_ordering(a, updated_ordering=order)
    clonal = [d for d in order if per_day[d] > 0]          # the days on which the training clones have cells
    assert order[-1] in clonal and len(clonal) >= 2, per_day
    if args.check_only:
        cs.hf.check_available_clonal_info(a)
        S.stamp('check only: clonal time points', clonal, '; CoSpar\'s', list(a.uns['clonal_time_points']))
        return
    a2 = cs.tmap.infer_Tmap_from_multitime_clones(a, clonal_time_points=clonal, later_time_point=order[-1])
    S.stamp('transition map', a2.uns['transition_map'].shape)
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
    keep = np.zeros(n, bool)
    keep[test] = True
    M[~keep] = np.nan
    N[~keep] = np.nan
    in_map = np.isin(test, names)
    S.stamp('held-out scored cells in the map', int(in_map.sum()), 'of', len(test))
    cache = {f: os.path.getsize(os.path.join(data, f)) for f in sorted(os.listdir(data))} if os.path.isdir(data) else {}
    S.save_shares(tool, S.renorm(M),
                  note="CoSpar 0.6.0 trained on the other four folds' clones (infer_Tmap_from_multitime_clones, later "
                       "time point the last day); fate_map 'sum' renormalised over the ends; the held-out fold's "
                       'scored cells only (post hoc reference, beside the panels)',
                  versions=dict(cospar=cs.__version__, numpy=np.__version__, scipy=scipy.__version__),
                  settings=dict(post_hoc_outside_protocol=True, cohort=args.cohort, fold=args.fold,
                                training_clones=int(X_clone.shape[1]), cells_in_training_clones=int(len(labelled)),
                                labelled_cells_per_day=per_day, held_out_scored_cells=int(len(test)),
                                held_out_in_map=int(in_map.sum()), time_ordering=order, clonal_time_points=clonal,
                                call='infer_Tmap_from_multitime_clones(clonal_time_points=the days with training cells, '
                                     'later_time_point=the last day), every other argument at its default',
                                reserved_clones_read=False, cache_files_bytes=cache),
                  raw=dict(sum=M, norm_sum=N))
    if os.path.isdir(data):
        shutil.rmtree(data)
    S.stamp('done')


if __name__ == '__main__':
    main()
