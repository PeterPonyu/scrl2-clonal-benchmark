"""Compute the shared per-snapshot proliferation & apoptosis scores for A5 Part 1.

Runs in env/bench-moscot (moscot 0.5.2, scanpy 1.12.6). Uses each frozen 12,000-cell
snapshot's full expressed matrix (X_expressed_stored.npz + genes_expressed.txt),
applying normalize_total (when storage.case == 'counts') and log1p identically to
benchmark/confirm/inputs.py:541-543, verifies exact agreement against X_hvg_log1p.npz,
and scores proliferation and apoptosis with TemporalProblem.score_genes_for_marginals.
"""
import json
import os
import time

import anndata as ad
import moscot
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp
from moscot.base.problems.birth_death import beta, delta
from moscot.problems.time import TemporalProblem
from moscot.utils.data import apoptosis_markers, proliferation_markers

ROOT = '.'
OUT = os.path.join(ROOT, 'results', 'benchmark', 'beside', 'round7', 'growth', 'growth_scores')
COHORTS = (
    ('C2', 'cytokine', 'mouse'),
    ('C3', 'ctm_lsk', 'mouse'),
    ('C4', 'ctm_iep', 'mouse'),
    ('C5', 'crest', 'mouse'),
    ('C8', 'cordblood', 'human'),
)


def main():
    os.makedirs(OUT, exist_ok=True)
    summary = {
        'generated': time.strftime('%Y-%m-%d %H:%M:%S'),
        'post_hoc_outside_protocol': True,
        'moscot_version': moscot.__version__,
        'scanpy_version': sc.__version__,
        'birth_death_params': {
            'beta_min': 0.3, 'beta_max': 1.7, 'beta_center': 0.25, 'beta_width': 0.5,
            'delta_min': 0.3, 'delta_max': 1.7, 'delta_center': 0.1, 'delta_width': 0.2,
        },
        'cohorts': {},
    }
    for cid, name, org in COHORTS:
        inp = os.path.join(ROOT, 'results', 'benchmark', 'confirm', 'inputs', f'{cid}_12000')
        man = json.load(open(os.path.join(inp, 'manifest.json')))
        Xe = sp.load_npz(os.path.join(inp, 'X_expressed_stored.npz')).tocsr().astype(np.float32)
        ge = [g.strip() for g in open(os.path.join(inp, 'genes_expressed.txt')) if g.strip()]
        Xh = sp.load_npz(os.path.join(inp, 'X_hvg_log1p.npz')).tocsr()
        gh = [g.strip() for g in open(os.path.join(inp, 'genes_hvg.txt')) if g.strip()]

        a = ad.AnnData(X=Xe.copy(), var=pd.DataFrame(index=ge))
        if man['storage']['case'] == 'counts':
            sc.pp.normalize_total(a)
        sc.pp.log1p(a)

        hvg_max_diff = float(np.abs(a[:, gh].X - Xh).max())
        assert hvg_max_diff < 1e-5, (cid, hvg_max_diff)

        pm = list(proliferation_markers(org))
        am = list(apoptosis_markers(org))
        pm_found = [g for g in pm if g in set(ge)]
        am_found = [g for g in am if g in set(ge)]
        pm_hvg = [g for g in pm if g in set(gh)]
        am_hvg = [g for g in am if g in set(gh)]

        tp = TemporalProblem(a)
        tp.score_genes_for_marginals(gene_set_proliferation=org, gene_set_apoptosis=org)
        prolif = a.obs['proliferation'].to_numpy(dtype=np.float64)
        apop = a.obs['apoptosis'].to_numpy(dtype=np.float64)
        b = np.asarray(beta(prolif), dtype=np.float64)
        d = np.asarray(delta(apop), dtype=np.float64)
        bd = b - d
        gr = np.exp(bd)

        assert np.all(np.isfinite(prolif)) and np.all(np.isfinite(apop)), cid
        npz_path = os.path.join(OUT, f'{cid}.npz')
        np.savez_compressed(
            npz_path,
            proliferation=prolif,
            apoptosis=apop,
            beta=b,
            delta=d,
            birth_minus_death=bd,
            cell_growth_rate=gr,
        )
        rec = dict(
            dataset=name,
            organism=org,
            storage_case=man['storage']['case'],
            cells=int(a.n_obs),
            genes_expressed=int(len(ge)),
            hvg_max_abs_diff=hvg_max_diff,
            prolif_markers_total=len(pm),
            prolif_markers_in_expressed=len(pm_found),
            prolif_markers_in_hvg=len(pm_hvg),
            apop_markers_total=len(am),
            apop_markers_in_expressed=len(am_found),
            apop_markers_in_hvg=len(am_hvg),
            proliferation=dict(min=float(prolif.min()), median=float(np.median(prolif)),
                               mean=float(prolif.mean()), max=float(prolif.max()), std=float(prolif.std())),
            apoptosis=dict(min=float(apop.min()), median=float(np.median(apop)),
                           mean=float(apop.mean()), max=float(apop.max()), std=float(apop.std())),
            birth_minus_death=dict(min=float(bd.min()), median=float(np.median(bd)),
                                   mean=float(bd.mean()), max=float(bd.max()), std=float(bd.std())),
            cell_growth_rate=dict(min=float(gr.min()), median=float(np.median(gr)),
                                  mean=float(gr.mean()), max=float(gr.max()), std=float(gr.std())),
        )
        summary['cohorts'][cid] = rec
        print(
            f'{cid} ({name}, {org}): hvg_diff={hvg_max_diff:.1e} '
            f'prolif={len(pm_found)}/{len(pm)} apop={len(am_found)}/{len(am)} '
            f'bd=[{bd.min():.3f}, {bd.max():.3f}] gr=[{gr.min():.3f}, {gr.max():.3f}]',
            flush=True,
        )

    with open(os.path.join(OUT, 'summary.json'), 'w') as fh:
        json.dump(summary, fh, indent=1)
        fh.write('\n')


if __name__ == '__main__':
    main()
