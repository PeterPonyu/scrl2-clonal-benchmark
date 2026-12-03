"""Stage B entrant: Waddington-OT (WOT), gate 1b's runner (benchmark/gate1b/wot/run.py) ported to any dataset's shared
inputs (benchmark/stageb/include/shared.py; the dataset is named by BENCH_DATASET).

No truth is read and no score is computed. The clone column of obs.csv is never read (shared.obs keeps only the
columns named in its KEEP).

Tool: PyPI wot 1.0.8.post2 (the last release, 2020-08-24) with benchmark/gate1b/wot/anndata_read_h5ad.patch (issue
#111: anndata.read -> anndata.read_h5ad in wot.io.read_dataset). statsmodels, imported by wot but missing from
setup.py, is installed as the release's own docker/terra Dockerfile does.

The documented path (notebooks 2 and 5 of the release), every parameter at its default:
  ot_model = wot.ot.OTModel(adata)                 # epsilon 0.05, lambda1 1, lambda2 50, local_pca 30, growth_iters 1,
                                                   # solver 'duality_gap'; no 'cell_growth_rate' field, so uniform growth
  ot_model.compute_all_transport_maps(tmap_out=...)   # one map per consecutive pair of days
  tmap_model = wot.tmap.TransportMapModel.from_directory(...)
  populations = tmap_model.population_from_cell_sets(cell_sets, at_time=last day)   # end cells at the last day
  fate_ds = tmap_model.fates(populations)
cell_sets: for each end in the manifest (in its order), the end's cells at the last day. The last day is the last of
the manifest's days (CellTag 28, LARRY 6); WOT's own timepoints must be among the manifest's days and end on it.
Input: log1p of the stored values on the 2,000 variable genes (X_hvg_log1p.npz), dense float64; obs 'day'.

Output (S.out_dir('wot'), i.e. $BENCH_OUT/wot):
  shares.npz:
    shares (cells x ends, row i = cell i): the given ends renormalised to sum to 1, for the cells before the last day
      whose mass over the ends is positive; NaN otherwise (the last-day cells are the populations themselves, or WOT's
      'Other', so they get no estimate);
    raw, raw_cells, raw_columns: WOT's fate matrix as returned (rows: every cell up to the last day, in WOT's order,
      raw_cells giving each row's cell; columns: the ends and WOT's own 'Other' for the last-day cells in no end; rows
      sum to 1);
  summary.json; run_info.json.
The transport maps (h5ad; about 0.5 GB on CellTag) are deleted after the fates are computed.

Changed from gate 1b's runner, and why:
  - The dataset, its inputs folder, its ends and the output folder come from shared.py, so one runner serves every
    dataset; obs, the expression and the genes are read by shared.obs, shared.x_log1p and shared.genes (the same files
    and values).
  - The ends are the manifest's (any number), and the last day is the last of the manifest's days instead of 28 (gate 1b
    took max(ot_model.timepoints), which is 28 on CellTag; the two are now checked to agree, and WOT's timepoints to be
    among the manifest's days).
  - Renormalisation over the given ends: gate 1b renormalised Reprogrammed and Failed over the two; here every end of
    the manifest, over all of them. WOT's 'Other' stays out of shares and in raw, as in gate 1b.
  - shares are written by S.save_shares as a cells x ends array with NaN rows (gate 1b wrote the rows with an estimate
    and their cell indices, `cells`).
  - The run stops if the work folder already holds files: WOT's from_directory reads every tmaps_<day>_<day>.h5ad in
    the folder, so maps left by an earlier run (of another dataset) would be mixed in. Gate 1b's folder was its own.

Usage (from the repository root, through the wrapper):
  BENCH_DATASET=<celltag|larry> BENCH_OUT=<folder> BENCH_RUN_DIR=<folder> \
    bash benchmark/stageb/run_capped.sh wot -- env/bench-wot/bin/python -I benchmark/stageb/entrants/wot/run.py
"""
import json
import logging
import os
import shutil
import sys
import time

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'include'))
import shared as S  # noqa: E402

import anndata  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import wot  # noqa: E402


def day_key(d):
    return str(int(d)) if float(d).is_integer() else str(d)


def build_adata():
    o = S.obs()
    X = S.x_log1p().toarray().astype(np.float64)
    genes = S.genes()
    names = ['c%d' % i for i in o['cell']]
    adata = anndata.AnnData(X=X, obs=pd.DataFrame({'day': S.time_tier_days(o)}, index=names),  # correction C3
                            var=pd.DataFrame(index=genes))
    return adata, o['end']


def last_day(ot_model):
    """The last of the manifest's days. WOT's timepoints (the days present) must be among the manifest's days and end on
    that day, which is where the populations are taken."""
    days = sorted(float(d) for d in S.manifest()['days'])
    tps = [float(t) for t in ot_model.timepoints]
    assert set(tps) <= set(days) and tps[-1] == days[-1], (days, tps)
    return days[-1]


def cell_sets_at(adata, end, last):
    at_last = (adata.obs['day'].to_numpy() == last)
    return {f: list(adata.obs_names[at_last & (end == f)]) for f in S.FATES}


def run_wot(adata, end, work, ot_kwargs=None):
    """WOT's documented path at defaults (ot_kwargs: a setting's arguments of OTModel). Returns WOT's fate AnnData, the
    last day and the OT settings used."""
    prefix = os.path.join(work, 'tmaps')
    # The native arm equals this one (plan, section 22): OTModel's defaults (growth_iters 1; the tutorial's 3 is its own
    # value), the documentation's input (log-normalised expression of variable genes chosen by no stated rule: the
    # shared 2,000), and no growth prior (it needs gene sets specific to the tutorial's data).
    ot_model = wot.ot.OTModel(adata, **(ot_kwargs or {}))
    ot_config = {k: (v if np.isscalar(v) else str(v)) for k, v in ot_model.ot_config.items()}
    print('## ot_config', json.dumps(ot_config), 'timepoints', ot_model.timepoints, flush=True)
    t0 = time.time()
    ot_model.compute_all_transport_maps(tmap_out=prefix)
    print('## transport maps computed in %.1f s' % (time.time() - t0), flush=True)
    tmap_model = wot.tmap.TransportMapModel.from_directory(prefix)
    last = last_day(ot_model)
    cell_sets = cell_sets_at(adata, end, last)
    print('## populations at day', last, {f: len(v) for f, v in cell_sets.items()}, flush=True)
    populations = tmap_model.population_from_cell_sets(cell_sets, at_time=last)
    t1 = time.time()
    fate_ds = tmap_model.fates(populations)
    print('## fates computed in %.1f s' % (time.time() - t1), flush=True)
    return fate_ds, last, ot_config


def to_shares(fate_ds, adata, last):
    raw = np.asarray(fate_ds.X, dtype=np.float64)
    cols = [str(c) for c in fate_ds.var_names]
    raw_cells = np.asarray([int(s[1:]) for s in fate_ds.obs_names])
    sub = raw[:, [cols.index(f) for f in S.FATES]]
    den = sub.sum(1)
    day = adata.obs['day'].to_numpy()[raw_cells]
    ok = (day < last) & np.isfinite(den) & (den > 0)
    shares = np.full((adata.n_obs, len(S.FATES)), np.nan)
    shares[raw_cells[ok]] = sub[ok] / den[ok, None]
    return shares, dict(raw=raw, raw_cells=raw_cells, raw_columns=np.asarray(cols))


NAME = 'wot'
# The settings grid (notes/benchmark/SETTINGS_GRID.md, Waddington-OT 1.0.8.post2), copied from that file: setting 1,
# the defaults, then one argument of OTModel changed at a time. BENCH_SETTING=<id> writes to wot_<id>.
SETTINGS = {
    'WOT-1': {},
    'WOT-2': {'OTModel': {'lambda1': 3}},
    'WOT-3': {'OTModel': {'growth_iters': 2}},
    'WOT-4': {'OTModel': {'growth_iters': 3}},
    'WOT-5': {'OTModel': {'local_pca': 0}},
}


def main():
    S.setting(SETTINGS)
    calls = dict(OTModel=S.call('OTModel'))
    S.plan()
    logging.basicConfig(level=logging.INFO, format='%(asctime)s %(name)s %(message)s')
    t0 = time.time()
    out = S.out_dir(NAME)
    work = os.path.join(out, 'work')
    if os.path.isdir(work) and os.listdir(work):
        sys.exit('## %s already holds files from an earlier run; remove it first (WOT would read its maps)' % work)
    os.makedirs(work, exist_ok=True)
    adata, end = build_adata()
    print('## dataset', S.DATASET, 'inputs', S.INP, 'ends', list(S.FATES), 'adata', adata.shape, flush=True)
    fate_ds, last, ot_config = run_wot(adata, end, work, calls['OTModel'])
    shares, raw = to_shares(fate_ds, adata, last)
    n = adata.n_obs
    day = adata.obs['day'].to_numpy()
    est = np.isfinite(shares).all(1)
    tm_bytes = sum(os.path.getsize(os.path.join(work, f)) for f in os.listdir(work))
    S.save_shares(NAME, shares,
                  note="WOT fates of the ends at the last day, renormalised over the ends (WOT's 'Other' in raw); "
                       'cells of the last day have no estimate',
                  versions=dict(wot='1.0.8.post2 + benchmark/gate1b/wot/anndata_read_h5ad.patch',
                                anndata=anndata.__version__, pandas=pd.__version__, numpy=np.__version__),
                  settings=dict(path='OTModel(adata) defaults; compute_all_transport_maps; from_directory; '
                                     'population_from_cell_sets(end cells at the last day); fates',
                                ot_config=ot_config, last_day=last, growth='uniform (no cell_growth_rate field)',
                                input='X_hvg_log1p, dense float64'),
                  raw=raw)
    shutil.rmtree(work)
    info = dict(dataset=S.DATASET, cells=n, fates=list(S.FATES), last_day=last, raw_shape=list(raw['raw'].shape),
                raw_columns=list(raw['raw_columns']),
                raw_rows_sum_range=[float(raw['raw'].sum(1).min()), float(raw['raw'].sum(1).max())],
                cells_with_estimate=int(est.sum()), cells_without_estimate=int(n - est.sum()),
                cells_without_estimate_by_day={day_key(d): int(((day == d) & ~est).sum()) for d in np.unique(day)},
                raw_rows_not_in_output=int(n - len(raw['raw_cells'])), transport_map_bytes=int(tm_bytes),
                seconds=round(time.time() - t0, 1))
    with open(os.path.join(out, 'run_info.json'), 'w') as fh:
        json.dump(info, fh, indent=1)
    print('## done', json.dumps(info), flush=True)


if __name__ == '__main__':
    main()
