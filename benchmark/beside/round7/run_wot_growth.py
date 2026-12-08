"""A5 Part 1: Growth-informed Waddington-OT 1.0.8.post2 runner (post hoc, outside protocol).

Runs in env/bench-wot. Reads the matched-input 2,000-HVG log1p matrix and the shared
per-snapshot proliferation/apoptosis scores from growth_scores/<cid>.npz, computes
cell_growth_rate via wot.ot.compute_growth_scores(proliferation, apoptosis) (WOT's
documented birth-death logistic formula), and runs OTModel with the entrant's exact
other settings unchanged (growth_iters=1 primary; growth_iters=3 companion).
"""
import argparse
import json
import logging
import os
import shutil
import sys
import time

ROOT = '.'
sys.path.insert(0, os.path.join(ROOT, 'benchmark', 'stageb', 'include'))
import shared as S  # noqa: E402

import anndata  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import wot  # noqa: E402

VARIANTS = {
    'wot_growth': dict(growth_iters=1),
    'wot_growth_gi3': dict(growth_iters=3),
}


def day_key(d):
    return str(int(d)) if float(d).is_integer() else str(d)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--cohort', required=True)
    ap.add_argument('--variant', required=True, choices=list(VARIANTS))
    ap.add_argument('--growth-npz', required=True)
    args = ap.parse_args()

    logging.basicConfig(level=logging.INFO, format='%(asctime)s %(name)s %(message)s')
    t0 = time.time()
    out = S.out_dir(args.variant)
    work = os.path.join(out, 'work')
    if os.path.isdir(work):
        shutil.rmtree(work)
    os.makedirs(work, exist_ok=True)

    o = S.obs()
    X = S.x_log1p().toarray().astype(np.float64)
    genes = S.genes()
    names = ['c%d' % i for i in o['cell']]
    day = S.time_tier_days(o)

    g = np.load(args.growth_npz)
    prolif = np.asarray(g['proliferation'], dtype=np.float64)
    apop = np.asarray(g['apoptosis'], dtype=np.float64)
    gr = np.asarray(wot.ot.compute_growth_scores(prolif, apop), dtype=np.float64)
    assert np.max(np.abs(gr - np.asarray(g['cell_growth_rate'], dtype=np.float64))) < 1e-12
    assert np.all(np.isfinite(gr)) and np.all(gr > 0)

    adata = anndata.AnnData(
        X=X,
        obs=pd.DataFrame({'day': day, 'cell_growth_rate': gr}, index=names),
        var=pd.DataFrame(index=genes),
    )
    end = o['end']

    ot_kwargs = VARIANTS[args.variant]
    prefix = os.path.join(work, 'tmaps')
    ot_model = wot.ot.OTModel(adata, **ot_kwargs)
    ot_config = {k: (v if np.isscalar(v) else str(v)) for k, v in ot_model.ot_config.items()}
    print('##', args.cohort, args.variant, 'ot_config', json.dumps(ot_config), 'timepoints', ot_model.timepoints, flush=True)

    t1 = time.time()
    ot_model.compute_all_transport_maps(tmap_out=prefix)
    print('## transport maps computed in %.1f s' % (time.time() - t1), flush=True)

    tmap_model = wot.tmap.TransportMapModel.from_directory(prefix)
    days = sorted(float(d) for d in S.manifest()['days'])
    tps = [float(t) for t in ot_model.timepoints]
    assert set(tps) <= set(days) and tps[-1] == days[-1], (days, tps)
    last = days[-1]

    at_last = (adata.obs['day'].to_numpy() == last)
    cell_sets = {f: list(adata.obs_names[at_last & (end == f)]) for f in S.FATES}
    print('## populations at day', last, {f: len(v) for f, v in cell_sets.items()}, flush=True)
    populations = tmap_model.population_from_cell_sets(cell_sets, at_time=last)

    t2 = time.time()
    fate_ds = tmap_model.fates(populations)
    print('## fates computed in %.1f s' % (time.time() - t2), flush=True)

    raw_mat = np.asarray(fate_ds.X, dtype=np.float64)
    cols = [str(c) for c in fate_ds.var_names]
    raw_cells = np.asarray([int(s[1:]) for s in fate_ds.obs_names])
    sub = raw_mat[:, [cols.index(f) for f in S.FATES]]
    den = sub.sum(1)
    day_rc = adata.obs['day'].to_numpy()[raw_cells]
    ok = (day_rc < last) & np.isfinite(den) & (den > 0)
    shares = np.full((adata.n_obs, len(S.FATES)), np.nan)
    shares[raw_cells[ok]] = sub[ok] / den[ok, None]
    raw = dict(raw=raw_mat, raw_cells=raw_cells, raw_columns=np.asarray(cols))

    tm_bytes = sum(os.path.getsize(os.path.join(work, f)) for f in os.listdir(work))
    S.save_shares(
        args.variant,
        shares,
        note=(
            f'A5 Part 1 ({args.variant}, post hoc outside protocol): WOT fates with cell_growth_rate from '
            'wot.ot.compute_growth_scores(proliferation, apoptosis), renormalised over S.FATES'
        ),
        versions=dict(
            wot='1.0.8.post2 + benchmark/gate1b/wot/anndata_read_h5ad.patch',
            anndata=anndata.__version__, pandas=pd.__version__, numpy=np.__version__,
        ),
        settings=dict(
            post_hoc_outside_protocol=True,
            variant=args.variant,
            ot_config=ot_config,
            last_day=last,
            growth='wot.ot.compute_growth_scores(proliferation, apoptosis): exp(beta(p)-delta(a)), G = g**(t1-t0)',
            growth_range=[float(gr.min()), float(gr.max())],
            growth_source=args.growth_npz,
            input='X_hvg_log1p, dense float64',
        ),
        raw=raw,
    )
    shutil.rmtree(work)
    est = np.isfinite(shares).all(1)
    info = dict(
        cohort=args.cohort, variant=args.variant, dataset=S.DATASET, cells=int(adata.n_obs),
        fates=list(S.FATES), last_day=last, raw_shape=list(raw_mat.shape),
        cells_with_estimate=int(est.sum()), cells_without_estimate=int(adata.n_obs - est.sum()),
        cells_without_estimate_by_day={day_key(d): int(((day == d) & ~est).sum()) for d in np.unique(day)},
        transport_map_bytes=int(tm_bytes), seconds=round(time.time() - t0, 1),
    )
    with open(os.path.join(out, 'run_info.json'), 'w') as fh:
        json.dump(info, fh, indent=1)
        fh.write('\n')
    print('## done', json.dumps(info), flush=True)


if __name__ == '__main__':
    main()
