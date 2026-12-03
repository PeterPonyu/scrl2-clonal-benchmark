"""Gate 1b, try tool 2: Waddington-OT (WOT), one run on the shared CellTag inputs.

Feasibility only (notes/benchmark/GATE1B.md): no score, no truth read, and the clone column of obs.csv is never read
(only the columns named in KEEP are kept from each row).

Tool: PyPI wot 1.0.8.post2 (the last release, 2020-08-24) with benchmark/gate1b/wot/anndata_read_h5ad.patch (issue
#111: anndata.read -> anndata.read_h5ad in wot.io.read_dataset). statsmodels, imported by wot but missing from
setup.py, is installed as the release's own docker/terra Dockerfile does.

The documented path (notebooks 2 and 5 of the release), every parameter at its default:
  ot_model = wot.ot.OTModel(adata)                 # epsilon 0.05, lambda1 1, lambda2 50, local_pca 30, growth_iters 1,
                                                   # solver 'duality_gap'; no 'cell_growth_rate' field, so uniform growth
  ot_model.compute_all_transport_maps(tmap_out=...)   # one map per consecutive pair of days
  tmap_model = wot.tmap.TransportMapModel.from_directory(...)
  populations = tmap_model.population_from_cell_sets(cell_sets, at_time=28)   # end cells at the last day
  fate_ds = tmap_model.fates(populations)
Input: log1p of the stored values on the 2,000 variable genes (X_hvg_log1p.npz), dense float64; obs 'day'.

Output: results/benchmark/gate1b/wot/shares.npz
  raw, raw_cells, raw_columns: WOT's fate matrix as returned (rows: every cell up to day 28, in WOT's order; columns:
    Reprogrammed, Failed and WOT's own 'Other' for the day-28 cells in neither set; rows sum to 1);
  shares, cells: the two given fates renormalised to sum to 1, for the cells before day 28 whose two-fate mass is
    positive (the day-28 cells are the populations themselves, so they get no estimate).
The transport maps (h5ad, about 0.6 GB) are deleted after the fates are computed.

Usage (from the repository root, through the wrapper):
  bash benchmark/gate1b/run_capped.sh wot 0 -- env/bench-wot/bin/python -I benchmark/gate1b/wot/run.py
"""
import csv
import json
import logging
import os
import shutil
import time

import anndata
import numpy as np
import pandas as pd
import scipy.sparse as sp
import wot

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..', '..'))
INP = os.path.join(ROOT, 'results', 'benchmark', 'gate1b', 'inputs', 'celltag')
OUT = os.path.join(ROOT, 'results', 'benchmark', 'gate1b', 'wot')
FATES = ('Reprogrammed', 'Failed')
KEEP = ('cell', 'day', 'end')   # never 'clone'


def read_obs():
    with open(os.path.join(INP, 'obs.csv'), newline='') as fh:
        rd = csv.reader(fh)
        head = next(rd)
        idx = [head.index(k) for k in KEEP]
        rows = [[row[i] for i in idx] for row in rd]
    cell = np.asarray([r[0] for r in rows], int)
    assert np.array_equal(cell, np.arange(len(cell)))
    return cell, np.asarray([r[1] for r in rows], float), np.asarray([r[2] for r in rows], dtype=object)


def build_adata():
    cell, day, end = read_obs()
    X = sp.load_npz(os.path.join(INP, 'X_hvg_log1p.npz')).toarray().astype(np.float64)
    with open(os.path.join(INP, 'genes_hvg.txt')) as fh:
        genes = fh.read().split()
    names = ['c%d' % i for i in cell]
    adata = anndata.AnnData(X=X, obs=pd.DataFrame({'day': day}, index=names), var=pd.DataFrame(index=genes))
    return adata, end


def run_wot(adata, end, work):
    """WOT's documented path at defaults. Returns WOT's fate AnnData."""
    prefix = os.path.join(work, 'tmaps')
    ot_model = wot.ot.OTModel(adata)
    print('## ot_config', json.dumps({k: (v if np.isscalar(v) else str(v)) for k, v in ot_model.ot_config.items()}),
          'timepoints', ot_model.timepoints, flush=True)
    t0 = time.time()
    ot_model.compute_all_transport_maps(tmap_out=prefix)
    print('## transport maps computed in %.1f s' % (time.time() - t0), flush=True)
    tmap_model = wot.tmap.TransportMapModel.from_directory(prefix)
    last = max(ot_model.timepoints)
    at_last = (adata.obs['day'].to_numpy() == last)
    cell_sets = {f: list(adata.obs_names[at_last & (end == f)]) for f in FATES}
    print('## populations at day', last, {f: len(v) for f, v in cell_sets.items()}, flush=True)
    populations = tmap_model.population_from_cell_sets(cell_sets, at_time=last)
    t1 = time.time()
    fate_ds = tmap_model.fates(populations)
    print('## fates computed in %.1f s' % (time.time() - t1), flush=True)
    return fate_ds, last


def to_shares(fate_ds, adata, last):
    raw = np.asarray(fate_ds.X, dtype=np.float64)
    cols = [str(c) for c in fate_ds.var_names]
    raw_cells = np.asarray([int(s[1:]) for s in fate_ds.obs_names])
    j = [cols.index(f) for f in FATES]
    two = raw[:, j]
    den = two.sum(1)
    day = adata.obs['day'].to_numpy()[raw_cells]
    ok = (day < last) & np.isfinite(den) & (den > 0)
    shares = two[ok] / den[ok, None]
    return dict(raw=raw, raw_cells=raw_cells, raw_columns=np.asarray(cols), shares=shares, cells=raw_cells[ok],
                fates=np.asarray(FATES))


def main():
    logging.basicConfig(level=logging.INFO, format='%(asctime)s %(name)s %(message)s')
    t0 = time.time()
    os.makedirs(OUT, exist_ok=True)
    work = os.path.join(OUT, 'work')
    os.makedirs(work, exist_ok=True)
    adata, end = build_adata()
    print('## adata', adata.shape, flush=True)
    fate_ds, last = run_wot(adata, end, work)
    res = to_shares(fate_ds, adata, last)
    np.savez(os.path.join(OUT, 'shares.npz'), **res)
    n = adata.n_obs
    day = adata.obs['day'].to_numpy()
    tm_bytes = sum(os.path.getsize(os.path.join(work, f)) for f in os.listdir(work))
    shutil.rmtree(work)
    info = dict(cells=n, raw_shape=list(res['raw'].shape), raw_columns=list(res['raw_columns']),
                raw_rows_sum_range=[float(res['raw'].sum(1).min()), float(res['raw'].sum(1).max())],
                shares_shape=list(res['shares'].shape), cells_with_estimate=int(len(res['cells'])),
                cells_without_estimate=int(n - len(res['cells'])),
                cells_without_estimate_by_day={str(int(d)): int(((day == d).sum()) - np.isin(res['cells'], np.where(day == d)[0]).sum())
                                               for d in np.unique(day)},
                raw_rows_not_in_output=int(n - len(res['raw_cells'])), transport_map_bytes=int(tm_bytes),
                seconds=round(time.time() - t0, 1))
    with open(os.path.join(OUT, 'run_info.json'), 'w') as fh:
        json.dump(info, fh, indent=1)
    print('## done', json.dumps(info), flush=True)


if __name__ == '__main__':
    main()
