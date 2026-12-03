"""Gate 1b, scDiffEq 1.1.5 (generative "try" entrant): one run at the documented defaults on the shared CellTag inputs
(notes/benchmark/GATE1B.md). Feasibility only: no score against any truth; the clone column is never read.

Steps, all inside one capped run (benchmark/gate1b/run_capped.sh scdiffeq 1 -- ...):
  1. An AnnData from the plain shared files: X = the 2,000-gene log1p matrix, obsm['X_pca'] = the shared 50 PCs (the
     model's default use_key), obs = cell, state, day, end (no clone column).
  2. `sdq.scDiffEq(adata, time_key='day', working_dir=<work>)` with every other argument at its default (an SDE with a
     fixed potential, drift [512, 512], diffusion [32, 32], dt = 0.1 in days, batch 2,048), then `model.fit()` at its
     default 2,500 epochs. working_dir only moves the logs and checkpoints out of the repository root.
  3. Fate, by the documented path (quickstart): `sdq.tl.simulate(adata, idx, N, diffeq, time_key, t)` from each cell
     of days 6-21, from its own day to day 28 on the model's 0.1-day grid; then `sdq.tl.annotate_cell_state` with a
     kNN (`sdq.tl.kNN`, the package's own class) and `sdq.tl.annotate_cell_fate`, whose fate counts are taken per
     starting cell (`z0_idx`). The kNN reference is the observed day-28 cells (labels Reprogrammed, Failed, Others);
     shares over the two fates are n_R / (n_R + n_F), and a cell with no trajectory ending in either fate has no
     estimate. The same counts against the day-28 end cells only are saved alongside. Only the final time point of
     each simulation is annotated (annotate_cell_fate reads only that one).

Writes results/benchmark/gate1b/scdiffeq/: shares.npz, fate_meta.json, stages.json, work/ (Lightning logs).

Usage  bash benchmark/gate1b/run_capped.sh scdiffeq 1 -- env/bench-scdiffeq/bin/python -I benchmark/gate1b/scdiffeq/run.py
"""
import json
import os
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
INP = ROOT / 'results' / 'benchmark' / 'gate1b' / 'inputs' / 'celltag'
OUT = ROOT / 'results' / 'benchmark' / 'gate1b' / 'scdiffeq'
os.environ.setdefault('MPLBACKEND', 'Agg')
os.environ.setdefault('KEOPS_CACHE_FOLDER', str(ROOT / 'env' / 'bench-scdiffeq' / 'keops-cache'))

import anndata  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import scipy.sparse as sp  # noqa: E402
import torch  # noqa: E402

ENDS = ('Reprogrammed', 'Failed')
OBS_COLS = ['cell', 'state', 'day', 'end']  # the clone column is not read
N_SIM = 2000  # sdq.tl.simulate's documented N ("Default is 2000"; the signature's N=1 gives no shares)
PARTICLE_STEPS = 400_000  # trajectories x time points per simulate call (memory: the graph is kept along the path)
STAGES = {}


def log(msg):
    print(f'[{time.strftime("%H:%M:%S")}] {msg}', flush=True)


def stage(name, t0):
    STAGES[name] = round(time.time() - t0, 1)
    log(f'{name}: {STAGES[name]} s')


def build_adata(inp):
    obs = pd.read_csv(inp / 'obs.csv', usecols=OBS_COLS, keep_default_na=False)
    obs.index = obs['cell'].astype(str)
    obs.index.name = None
    X = sp.load_npz(inp / 'X_hvg_log1p.npz').tocsr()
    adata = anndata.AnnData(X=X, obs=obs)
    adata.var_names = np.loadtxt(inp / 'genes_hvg.txt', dtype=str)
    adata.obsm['X_pca'] = np.load(inp / 'pca50.npy').astype(np.float32)
    return adata


def train(adata, work, fit_kwargs=None):
    import scdiffeq as sdq
    model = sdq.scDiffEq(adata=adata, time_key='day', working_dir=str(work))
    log(repr(model))
    model.fit(**(fit_kwargs or {}))
    return model


def fate_counts(fin, labels):
    """Per starting cell: counts of the fate labels of its trajectories (annotate_cell_fate's `fate`)."""
    tab = fin.obs.groupby('z0_idx', observed=True)['fate'].value_counts().unstack(fill_value=0)
    for lab in labels:
        if lab not in tab.columns:
            tab[lab] = 0
    other = tab.drop(columns=[c for c in labels if c in tab.columns]).sum(1)
    return tab.index.astype(int).to_numpy(), np.c_[tab[list(labels)].to_numpy(), other.to_numpy()]


def predict(model, adata, n_sim=N_SIM, days=None):
    import scdiffeq as sdq
    day = adata.obs['day'].to_numpy()
    all_days = sorted(int(d) for d in np.unique(day))
    last = all_days[-1]
    dt = float(model.DiffEq.hparams['dt'])
    device = torch.device('cuda:0')
    ref = adata[day == last].copy()
    knn_all = sdq.tl.kNN(adata=ref, use_key='X_pca')
    ref_end = ref[ref.obs['end'].isin(ENDS).to_numpy()].copy()
    knn_end = sdq.tl.kNN(adata=ref_end, use_key='X_pca')
    torch.manual_seed(0)
    cells, counts, counts_end, steps_of = [], [], [], {}
    for d in (days or all_days[:-1]):
        idx = adata.obs.index[day == d]
        n_t = int(round((last - d) / dt)) + 1
        steps_of[d] = n_t - 1
        t = torch.linspace(d, last, n_t).to(device)
        per = max(1, PARTICLE_STEPS // (n_sim * n_t))
        for s in range(0, len(idx), per):
            sim = sdq.tl.simulate(adata, diffeq=model.DiffEq, idx=idx[s:s + per], N=n_sim, time_key='day', t=t,
                                  device=device)
            fin = sim[sim.obs['t'] == sim.obs['t'].max()].copy()
            del sim
            sdq.tl.annotate_cell_state(fin, kNN=knn_all, obs_key='state', silent=True)
            sdq.tl.annotate_cell_fate(fin, state_key='state', silent=True)
            c_idx, c = fate_counts(fin, ENDS)
            sdq.tl.annotate_cell_state(fin, kNN=knn_end, obs_key='end', silent=True)
            sdq.tl.annotate_cell_fate(fin, state_key='end', silent=True)
            c_idx_e, c_e = fate_counts(fin, ENDS)
            assert (c_idx == c_idx_e).all()
            cells.append(c_idx)
            counts.append(c)
            counts_end.append(c_e)
        log(f'day {d}: {len(idx)} cells, {n_t - 1} steps of {dt}')
    cells = np.concatenate(cells)
    counts = np.concatenate(counts).astype(np.int32)
    counts_end = np.concatenate(counts_end).astype(np.int32)

    def shares_of(cn):
        tot = cn[:, :2].sum(1, keepdims=True).astype(float)
        with np.errstate(invalid='ignore', divide='ignore'):
            return np.where(tot > 0, cn[:, :2] / tot, np.nan)

    shares, shares_end = shares_of(counts), shares_of(counts_end)
    meta = dict(trajectories_per_cell=n_sim, dt=dt, steps_by_day=steps_of, knn_neighbors=int(knn_all.n_neighbors),
                reference_day28_cells=int(ref.n_obs), reference_end_cells={e: int((ref.obs['end'] == e).sum())
                                                                            for e in ENDS},
                covered_cells=int(len(cells)), cells_without_estimate=int(np.isnan(shares[:, 0]).sum()),
                cells_without_estimate_endonly=int(np.isnan(shares_end[:, 0]).sum()),
                label_order=list(ENDS) + ['other'])
    return cells, shares, counts, shares_end, counts_end, meta


def main():
    t_all = time.time()
    OUT.mkdir(parents=True, exist_ok=True)
    work = OUT / 'work'
    work.mkdir(exist_ok=True)
    log(f'torch {torch.__version__}, CUDA {torch.version.cuda}, device {torch.cuda.get_device_name(0)}')
    t0 = time.time()
    adata = build_adata(INP)
    stage('inputs', t0)
    t0 = time.time()
    model = train(adata, work)
    stage('fit', t0)
    t0 = time.time()
    cells, shares, counts, shares_end, counts_end, meta = predict(model, adata)
    stage('simulate_and_annotate', t0)
    np.savez_compressed(OUT / 'shares.npz', shares=shares, cells=cells, counts=counts, shares_endonly=shares_end,
                        counts_endonly=counts_end, fates=np.array(ENDS), count_labels=np.array(meta['label_order']))
    meta.update(n_cells=int(adata.n_obs), output_shape=list(shares.shape))
    with open(OUT / 'fate_meta.json', 'w') as fh:
        json.dump(meta, fh, indent=1)
    STAGES['total'] = round(time.time() - t_all, 1)
    with open(OUT / 'stages.json', 'w') as fh:
        json.dump(STAGES, fh, indent=1)
    log(json.dumps(meta))
    log(json.dumps(STAGES))


if __name__ == '__main__':
    sys.exit(main())
