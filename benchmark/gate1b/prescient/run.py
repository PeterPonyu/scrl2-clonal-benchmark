"""Gate 1b, PRESCIENT 0.1.0 (generative "try" entrant): one run at the documented defaults on the shared CellTag
inputs (notes/benchmark/GATE1B.md). Feasibility only: no score against any truth; the clone column is never read.

Steps, all inside one capped run (benchmark/gate1b/run_capped.sh prescient 1 -- ...):
  1. Inputs in PRESCIENT's documented format (docs/file_formats.md): a normalized-expression CSV (cells x genes; the
     shared X_hvg_log1p, 2,000 genes) and a metadata CSV (timepoint, cell type = the `state` column).
     - Timepoints are the day column's ranks 0..5. PRESCIENT 0.1.0 indexes its per-timepoint lists by the timepoint
       value (train_init: `y[config.start_t]`), so it needs labels 0, 1, ..., T-1; the authors' later commit enforces
       exactly this ("Timepoints must be labeled 0, 1, 2, ... T consecutively") with `--fix_non_consecutive`.
     - Growth weights: `process_data` needs a growth file. The documented estimate (notebooks/estimate-growth-rates)
       needs birth/death gene-set files that are data downloads, so every cell gets growth rate 0 (uniform weights).
  2. `prescient process_data` (defaults: 50 PCs of the standardised expression, UMAP with 10 neighbours).
  3. `prescient train_model` exactly as the quickstart's "default parameters" command, plus `--gpu 0` (the code's
     default device is cuda:7, which does not exist here).
  4. Fate: the released `simulate_trajectories` draws cells at random and does not record which ones it drew, so it
     cannot give per-cell output. The per-cell fate procedure is the repository's own (depr/weinreb.py,
     evaluate_fate, used for the paper's fate-bias task): each cell is copied config.ns = 2,000 times, simulated with
     the trained model's `_step` (dt = train_dt, noise sd = train_sd) from its own timepoint to the last one, and
     each endpoint is labelled by the majority of its 20 nearest observed last-timepoint cells in PRESCIENT's PC space
     (a tie gives "other"). Exact k-NN on the GPU replaces the Annoy index (an approximation of the same neighbours).
     Shares over the two fates: n_R / (n_R + n_F) and n_F / (n_R + n_F); a cell with no endpoint in either fate has
     no estimate. The same counts against the day-28 end cells only (Reprogrammed, Failed) are saved alongside.

Writes results/benchmark/gate1b/prescient/: shares.npz, fate_meta.json, stages.json, work/ (model checkpoints,
config, train.log; the large data.pt and expression CSV are removed at the end).

Usage  bash benchmark/gate1b/run_capped.sh prescient 1 -- env/bench-prescient/bin/python -I benchmark/gate1b/prescient/run.py
"""
import json
import os
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
INP = ROOT / 'results' / 'benchmark' / 'gate1b' / 'inputs' / 'celltag'
OUT = ROOT / 'results' / 'benchmark' / 'gate1b' / 'prescient'
os.environ.setdefault('MPLBACKEND', 'Agg')
os.environ.setdefault('KEOPS_CACHE_FOLDER', str(ROOT / 'env' / 'bench-prescient' / 'keops-cache'))

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import scipy.sparse as sp  # noqa: E402
import torch  # noqa: E402

ENDS = ('Reprogrammed', 'Failed')
OBS_COLS = ['cell', 'state', 'day', 'is_start', 'end', 'is_root']  # the clone column is not read
WEIGHT_NAME = 'zero-growth'
K_NN = 20  # depr/weinreb.py, evaluate_fate
STAGES = {}


def log(msg):
    print(f'[{time.strftime("%H:%M:%S")}] {msg}', flush=True)


def stage(name, t0):
    STAGES[name] = round(time.time() - t0, 1)
    log(f'{name}: {STAGES[name]} s')


def prepare_inputs(inp, work):
    """PRESCIENT's documented CSV inputs, the zero growth file, and the obs table (without the clone column)."""
    obs = pd.read_csv(inp / 'obs.csv', usecols=OBS_COLS)
    X = sp.load_npz(inp / 'X_hvg_log1p.npz').toarray()
    genes = np.loadtxt(inp / 'genes_hvg.txt', dtype=str)
    days = np.sort(obs['day'].unique())
    tp = np.searchsorted(days, obs['day'].to_numpy())
    ids = [f'c{i}' for i in obs['cell']]
    pd.DataFrame(X, index=pd.Index(ids, name='id'), columns=genes).to_csv(work / 'expr.csv', float_format='%.9g')
    pd.DataFrame({'id': ids, 'timepoint': tp, 'cell_type': obs['state'].to_numpy()}).to_csv(work / 'meta.csv',
                                                                                          index=False)
    torch.save({'w': [np.zeros(int((tp == k).sum())) for k in range(len(days))]}, work / 'growth_zero.pt')
    return obs, days, tp


def cli(module, argv):
    log('prescient ' + module.__name__.split('.')[-1] + ' ' + ' '.join(argv))
    module.main(module.create_parser().parse_args(argv))


def process(work):
    from prescient.commands import process_data
    cli(process_data, ['-d', str(work / 'expr.csv'), '-o', str(work) + '/', '-m', str(work / 'meta.csv'),
                       '--tp_col', 'timepoint', '--celltype_col', 'cell_type', '--growth_path',
                       str(work / 'growth_zero.pt')])


def train(work, extra=()):
    from prescient.commands import train_model
    cli(train_model, ['-i', str(work / 'data.pt'), '--out_dir', str(work / 'experiments') + '/', '--weight_name',
                      WEIGHT_NAME, '--gpu', '0', *extra])


def model_dir(work):
    d = sorted((work / 'experiments').glob(f'{WEIGHT_NAME}-*/seed_*'))
    assert len(d) == 1, d
    return d[0]


def knn_counts(endpoints, ref, ref_lab, n_lab, k, other):
    """Majority label of each endpoint's k nearest reference cells (ties -> `other`); returns label indices."""
    d = torch.cdist(endpoints, ref)
    nn = d.topk(k, dim=1, largest=False).indices
    votes = torch.nn.functional.one_hot(ref_lab[nn], n_lab).sum(1)
    top2 = votes.topk(2, dim=1)
    lab = top2.indices[:, 0]
    lab[top2.values[:, 0] == top2.values[:, 1]] = other
    return lab


def fate(work, epoch='002500', chunk_particles=200_000, knn_chunk=50_000):
    from types import SimpleNamespace
    from prescient.train.model import AutoGenerator
    device = torch.device('cuda:0')
    mdir = model_dir(work)
    config = SimpleNamespace(**torch.load(mdir / 'config.pt', weights_only=False))
    net = AutoGenerator(config)
    net.load_state_dict(torch.load(mdir / f'train.epoch_{epoch}.pt', map_location=device,
                                   weights_only=False)['model_state_dict'])
    net.to(device)
    data_pt = torch.load(work / 'data.pt', weights_only=False)
    tps = np.asarray(data_pt['tps'])
    celltype = np.asarray(data_pt['celltype']).astype(str)
    y = [int(v) for v in data_pt['y']]
    last = y[-1]
    ns = int(config.ns)
    torch.manual_seed(0)

    # reference: observed cells at the last timepoint, in PRESCIENT's own PC space (data_pt['xp'])
    ref = data_pt['xp'][y.index(last)].to(device)
    ref_type = celltype[tps == last]
    labs = list(ENDS) + ['other']
    ref_lab = torch.as_tensor([labs.index(c) if c in ENDS else 2 for c in ref_type], device=device)
    end_mask = np.isin(ref_type, ENDS)
    ref_end = ref[torch.as_tensor(end_mask, device=device)]
    ref_end_lab = ref_lab[torch.as_tensor(end_mask, device=device)]

    cells, counts, counts_end, steps_of = [], [], [], {}
    for t in y[:-1]:
        idx = np.where(tps == t)[0]
        xp_t = data_pt['xp'][y.index(t)]
        num_steps = int(np.round((last - t) / config.train_dt))
        steps_of[t] = num_steps
        per = max(1, chunk_particles // ns)
        for s in range(0, len(idx), per):
            c = np.arange(s, min(s + per, len(idx)))
            x = xp_t[c].to(device).repeat_interleave(ns, dim=0)
            for _ in range(num_steps):
                z = torch.randn(x.shape, device=device) * config.train_sd
                x = net._step(x.float(), dt=config.train_dt, z=z).detach()
            lab, lab_e = [], []
            for q in range(0, x.shape[0], knn_chunk):
                e = x[q:q + knn_chunk]
                lab.append(knn_counts(e, ref, ref_lab, 3, K_NN, 2))
                lab_e.append(knn_counts(e, ref_end, ref_end_lab, 3, K_NN, 2))
            lab = torch.cat(lab).view(len(c), ns)
            lab_e = torch.cat(lab_e).view(len(c), ns)
            counts.append(torch.stack([(lab == j).sum(1) for j in range(3)], 1).cpu().numpy())
            counts_end.append(torch.stack([(lab_e == j).sum(1) for j in range(3)], 1).cpu().numpy())
            cells.append(idx[c])
        log(f'timepoint {t}: {len(idx)} cells, {num_steps} steps')
    cells = np.concatenate(cells)
    counts = np.concatenate(counts).astype(np.int32)
    counts_end = np.concatenate(counts_end).astype(np.int32)

    def shares_of(cn):
        tot = cn[:, :2].sum(1, keepdims=True).astype(float)
        with np.errstate(invalid='ignore', divide='ignore'):
            return np.where(tot > 0, cn[:, :2] / tot, np.nan)

    shares = shares_of(counts)
    shares_end = shares_of(counts_end)
    meta = dict(model_dir=os.path.relpath(mdir, ROOT), epoch=epoch, copies_per_cell=ns, k_nn=K_NN,
                train_dt=config.train_dt, train_sd=config.train_sd, steps_by_timepoint=steps_of,
                reference_last_timepoint_cells=int(len(ref_type)),
                reference_end_cells={e: int((ref_type == e).sum()) for e in ENDS},
                covered_cells=int(len(cells)), cells_without_estimate=int(np.isnan(shares[:, 0]).sum()),
                cells_without_estimate_endonly=int(np.isnan(shares_end[:, 0]).sum()),
                label_order=labs)
    return cells, shares, counts, shares_end, counts_end, meta


def main():
    t_all = time.time()
    OUT.mkdir(parents=True, exist_ok=True)
    work = OUT / 'work'
    work.mkdir(exist_ok=True)
    log(f'torch {torch.__version__}, CUDA {torch.version.cuda}, device {torch.cuda.get_device_name(0)}')

    t0 = time.time()
    obs, days, tp = prepare_inputs(INP, work)
    stage('inputs', t0)
    t0 = time.time()
    process(work)
    stage('process_data', t0)
    t0 = time.time()
    train(work)
    stage('train_model', t0)
    t0 = time.time()
    cells, shares, counts, shares_end, counts_end, meta = fate(work)
    stage('fate_simulation', t0)

    np.savez_compressed(OUT / 'shares.npz', shares=shares, cells=cells, counts=counts, shares_endonly=shares_end,
                        counts_endonly=counts_end, fates=np.array(ENDS), count_labels=np.array(meta['label_order']))
    meta.update(days=[int(d) for d in days], timepoint_of_day={int(d): int(i) for i, d in enumerate(days)},
                n_cells=int(len(obs)), output_shape=list(shares.shape))
    with open(OUT / 'fate_meta.json', 'w') as fh:
        json.dump(meta, fh, indent=1)
    for f in ('expr.csv', 'data.pt'):
        (work / f).unlink(missing_ok=True)
    STAGES['total'] = round(time.time() - t_all, 1)
    with open(OUT / 'stages.json', 'w') as fh:
        json.dump(STAGES, fh, indent=1)
    log(json.dumps(meta))
    log(json.dumps(STAGES))


if __name__ == '__main__':
    sys.exit(main())
