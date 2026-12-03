"""Stage B entrant: PRESCIENT 0.1.0 (generative), gate 1b's runner (benchmark/gate1b/prescient/run.py) ported to any
dataset's shared inputs (benchmark/stageb/include/shared.py; the dataset is named by BENCH_DATASET). One run at the
documented defaults. No truth is read and no score is computed; the clone column is never read (shared.obs keeps only
the columns named in its KEEP; the cell types are built from its end column, end_labels below).

Steps, all inside one capped run (benchmark/stageb/run_capped.sh prescient -- ...):
  1. Inputs in PRESCIENT's documented format (docs/file_formats.md): a normalized-expression CSV (cells x genes; the
     shared X_hvg_log1p, 2,000 genes) and a metadata CSV (timepoint, cell type = the `state` column).
     - Timepoints are the ranks 0..T-1 of the dataset's days (the days present, checked to be among the manifest's days
       and to include its last; CellTag: days 6, 9, 12, 15, 21, 28 -> 0..5; LARRY: days 2, 4, 6 -> 0..2). PRESCIENT
       0.1.0 indexes its per-timepoint lists by the timepoint value (train_init: `y[config.start_t]`), so it needs
       labels 0, 1, ..., T-1; the authors' later commit enforces exactly this ("Timepoints must be labeled 0, 1, 2,
       ... T consecutively") with `--fix_non_consecutive`.
     - Growth weights: `process_data` needs a growth file. The documented estimate (notebooks/estimate-growth-rates)
       needs birth/death gene-set files that are data downloads, so every cell gets growth rate 0 (uniform weights).
  2. `prescient process_data` (defaults: 50 PCs of the standardised expression, UMAP with 10 neighbours).
  3. `prescient train_model` exactly as the quickstart's "default parameters" command, plus `--gpu 0` (the code's
     default device is cuda:7, which does not exist here).
  4. Fate: the released `simulate_trajectories` draws cells at random and does not record which ones it drew, so it
     cannot give per-cell output. The per-cell fate procedure is the repository's own (depr/weinreb.py,
     evaluate_fate, used for the paper's fate-bias task): each cell before the last day is copied config.ns = 2,000
     times, simulated with the trained model's `_step` (dt = train_dt, noise sd = train_sd) from its own timepoint to
     the last one, and each endpoint is labelled by the majority of its 20 nearest observed last-timepoint cells in
     PRESCIENT's PC space (a tie gives "other"). Exact k-NN on the GPU replaces the Annoy index (an approximation of
     the same neighbours). The same endpoints are labelled two ways:
     - the stated rule for simulated ends (primary; GATE1B.md, A1_ENTRANTS.md and STAGE_B_TODO.md: "the stated rule
       for simulated ends is primary; the three-way labelling is reported beside it"): the reference is the observed
       last-day end cells only, each labelled by its end;
     - the repository's labelling (depr/weinreb.py): the reference is every observed last-day cell, labelled by its
       end, or "other" for a cell in no end (CellTag: Reprogrammed, Failed, Others; hence "three-way" there).
     In both, a cell's share of an end is that end's endpoint count over the count in all ends; a cell with no
     endpoint in any end has no estimate. The last-day cells have no later day and are not simulated.
Seeds: train_model's own (seed 2, numpy and torch); torch.manual_seed(0) before the fate simulation. process_data's
PCA is sklearn's PCA(n_components=50) without a random_state, which on a 2,000-gene matrix takes the randomized solver
and numpy's global generator, which the tool leaves unseeded (as gate 1b did: two runs then train in different PC
spaces and give different shares). This runner seeds that generator with BENCH_SEED (0 unless set) just before
process_data, as every seed in the benchmark is fixed (second review, N6). Port check on CellTag (results/benchmark/stageb/port_check/ab/prescient/): across
seeds the first 3 PCs agree, PCs 4-10 within 0.5% of their SD, and from about PC 20 on cells' coordinates differ by
more than the PC's SD; with one trained model, this runner's fate step and gate 1b's agree bit for bit.

Output (S.out_dir('prescient'), i.e. $BENCH_OUT/prescient):
  shares.npz:
    shares (cells x ends, row i = cell i): the stated rule; NaN for cells with no estimate and for last-day cells;
    shares_with_other (cells x ends): the repository's labelling (gate 1b's `shares`), NaN likewise;
    counts_endonly, counts_with_other (cells x (ends + 1), int32): endpoint counts per label of count_labels (the ends,
      then 'other' for ties and, in the second, for last-day cells in no end); 0 on cells not simulated;
    simulated (cells, bool): the cells simulated (every cell before the last day); count_labels;
  summary.json, fate_meta.json, stages.json, work/ (model checkpoints, config, train.log, meta.csv, growth_zero.pt;
  the large data.pt and expression CSV are removed at the end).

Changed from gate 1b's runner, and why:
  - The dataset, its inputs folder, its ends and the output folder come from shared.py, so one runner serves every
    dataset; obs, the expression and the genes are read by shared.py (the same files and values), and the cell types
    are built from the end column (end_labels: on CellTag the 'state' column exactly; gate 1b read 'state').
  - The ends are the manifest's (any number): the k-NN labels are the ends then 'other' (gate 1b: Reprogrammed, Failed,
    other), the counts have one column per label, and shares are taken over all ends. The timepoints are the ranks of
    the dataset's days, as gate 1b ranked CellTag's, now checked to be among the manifest's days and to end on its last.
  - Which labelling is `shares`: gate 1b saved the repository's labelling as `shares` and the stated rule beside it as
    `shares_endonly`; gate 1b's close (GATE1B.md) and STAGE_B_TODO.md then made the stated rule primary, so here
    `shares` is the stated rule and `shares_with_other` the repository's labelling. Both are computed exactly as in
    gate 1b.
  - Arrays are written by S.save_shares with one row per cell (gate 1b wrote the simulated cells' rows and their
    indices, `cells`); the counts are expanded the same way, with `simulated` marking the rows that were simulated.
  - The run stops if work/experiments already exists: train_model skips training when it finds its done.log, so a model
    left by an earlier run (of another dataset) would be used silently. Gate 1b's folder was its own.
GPU memory: the k-NN step holds a 50,000 x (last-day cells) float32 distance block at a time (CellTag 6,567 cells,
1.3 GB; LARRY 29,569 cells, 5.9 GB), as in gate 1b.

Usage (from the repository root, through the wrapper; check with nvidia-smi that the GPU is free first):
  BENCH_DATASET=<celltag|larry> BENCH_OUT=<folder> BENCH_RUN_DIR=<folder> \
    bash benchmark/stageb/run_capped.sh prescient -- env/bench-prescient/bin/python -I \
      benchmark/stageb/entrants/prescient/run.py
"""
import json
import os
import sys
import time
from pathlib import Path

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'include'))
import shared as S  # noqa: E402

ROOT = Path(S.ROOT)
os.environ.setdefault('MPLBACKEND', 'Agg')
os.environ.setdefault('KEOPS_CACHE_FOLDER', str(ROOT / 'env' / 'bench-prescient' / 'keops-cache'))

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import torch  # noqa: E402

ENDS = tuple(S.FATES)
WEIGHT_NAME = 'zero-growth'
K_NN = 20  # depr/weinreb.py, evaluate_fate
STAGES = {}


def log(msg):
    print(f'[{time.strftime("%H:%M:%S")}] {msg}', flush=True)


def stage(name, t0):
    STAGES[name] = round(time.time() - t0, 1)
    log(f'{name}: {STAGES[name]} s')


def num(d):
    """A day as written in the metadata: an int when it is whole."""
    return int(d) if float(d).is_integer() else float(d)


def end_labels(o):
    """The cell-type labels this tool takes, from what every entrant receives: each end population by its name, every
    other cell 'Others' (CellTag's own label for its other cells). The source's other annotations (on LARRY: undiff,
    Eos, Neu_Mon, Ccr7_DC, pDC) are not given, as they are given to no other entrant; on CellTag this is the 'state'
    column exactly. (Gate 1b and the first port read obs.csv's 'state'.)"""
    return np.where(o['end'] != '', o['end'], 'Others').astype(object)


def timepoints(day):
    """The days present, ranked 0..T-1 as gate 1b ranked them, and each cell's rank. They must be among the manifest's
    days and include its last day (the fate step's reference day)."""
    days = np.sort(np.unique(day))
    man = sorted(float(d) for d in S.manifest()['days'])
    assert set(float(d) for d in days) <= set(man) and float(days[-1]) == man[-1], (days, man)
    return days, np.searchsorted(days, day)


def prepare_inputs(work):
    """PRESCIENT's documented CSV inputs, the zero growth file, and the obs table (without the clone column)."""
    o = S.obs()
    state = end_labels(o)
    X = S.x_log1p().toarray()
    genes = S.genes()
    days, tp = timepoints(S.time_tier_days(o))   # correction C3
    ids = [f'c{i}' for i in o['cell']]
    pd.DataFrame(X, index=pd.Index(ids, name='id'), columns=genes).to_csv(work / 'expr.csv', float_format='%.9g')
    pd.DataFrame({'id': ids, 'timepoint': tp, 'cell_type': state}).to_csv(work / 'meta.csv', index=False)
    torch.save({'w': [np.zeros(int((tp == k).sum())) for k in range(len(days))]}, work / 'growth_zero.pt')
    return o, days, tp


def cli(module, argv):
    log('prescient ' + module.__name__.split('.')[-1] + ' ' + ' '.join(argv))
    module.main(module.create_parser().parse_args(argv))


def process(work):
    from prescient.commands import process_data
    np.random.seed(int(os.environ.get('BENCH_SEED', '0')))    # process_data's PCA draws from numpy's global generator
    cli(process_data, ['-d', str(work / 'expr.csv'), '-o', str(work) + '/', '-m', str(work / 'meta.csv'),
                       '--tp_col', 'timepoint', '--celltype_col', 'cell_type', '--growth_path',
                       str(work / 'growth_zero.pt')])


def train(work, extra=()):
    from prescient.commands import train_model
    cli(train_model, ['-i', str(work / 'data.pt'), '--out_dir', str(work / 'experiments') + '/', '--weight_name',
                      WEIGHT_NAME, '--gpu', '0', *extra])


# The settings grid (notes/benchmark/SETTINGS_GRID.md, PRESCIENT 0.1.0), copied from that file: setting 1, the code's
# defaults, then one argument of train_model changed at a time (the documentation's example values). BENCH_SETTING=<id>
# writes to prescient_<id>, with its own work folder.
SETTINGS = {
    'PRE-1': {},
    'PRE-2': {'train_model': {'--layers': 2}},
    'PRE-3': {'train_model': {'--k_dim': 200}},
}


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
    n_end = len(ENDS)
    other = n_end                                   # label index of 'other'
    ref = data_pt['xp'][y.index(last)].to(device)
    ref_type = celltype[tps == last]
    labs = list(ENDS) + ['other']
    ref_lab = torch.as_tensor([labs.index(c) if c in ENDS else other for c in ref_type], device=device)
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
                lab.append(knn_counts(e, ref, ref_lab, n_end + 1, K_NN, other))
                lab_e.append(knn_counts(e, ref_end, ref_end_lab, n_end + 1, K_NN, other))
            lab = torch.cat(lab).view(len(c), ns)
            lab_e = torch.cat(lab_e).view(len(c), ns)
            counts.append(torch.stack([(lab == j).sum(1) for j in range(n_end + 1)], 1).cpu().numpy())
            counts_end.append(torch.stack([(lab_e == j).sum(1) for j in range(n_end + 1)], 1).cpu().numpy())
            cells.append(idx[c])
        log(f'timepoint {t}: {len(idx)} cells, {num_steps} steps')
    cells = np.concatenate(cells)
    counts = np.concatenate(counts).astype(np.int32)
    counts_end = np.concatenate(counts_end).astype(np.int32)

    def shares_of(cn):
        tot = cn[:, :n_end].sum(1, keepdims=True).astype(float)
        with np.errstate(invalid='ignore', divide='ignore'):
            return np.where(tot > 0, cn[:, :n_end] / tot, np.nan)

    shares = shares_of(counts)
    shares_end = shares_of(counts_end)
    meta = dict(model_dir=os.path.relpath(mdir, ROOT), epoch=epoch, copies_per_cell=ns, k_nn=K_NN,
                train_dt=config.train_dt, train_sd=config.train_sd, steps_by_timepoint=steps_of,
                reference_last_timepoint_cells=int(len(ref_type)),
                reference_end_cells={e: int((ref_type == e).sum()) for e in ENDS},
                covered_cells=int(len(cells)), cells_without_estimate=int(np.isnan(shares_end[:, 0]).sum()),
                cells_without_estimate_with_other=int(np.isnan(shares[:, 0]).sum()),
                label_order=labs)
    return cells, shares, counts, shares_end, counts_end, meta


def main():
    t_all = time.time()
    S.setting(SETTINGS)
    calls = dict(train_model=S.call('train_model'))
    S.plan()
    out = Path(S.out_dir('prescient'))
    work = out / 'work'
    if (work / 'experiments').exists():
        sys.exit(f'{work / "experiments"} exists from an earlier run; remove it first (train_model would skip '
                 'training and the fate step would use that model)')
    work.mkdir(exist_ok=True)
    log(f'torch {torch.__version__}, CUDA {torch.version.cuda}, device {torch.cuda.get_device_name(0)}; '
        f'dataset {S.DATASET}, inputs {S.INP}, ends {list(ENDS)}')

    t0 = time.time()
    o, days, tp = prepare_inputs(work)
    stage('inputs', t0)
    t0 = time.time()
    process(work)
    stage('process_data', t0)
    t0 = time.time()
    train(work, [x for k, v in calls['train_model'].items() for x in (k, str(v))])
    stage('train_model', t0)
    t0 = time.time()
    cells, shares, counts, shares_end, counts_end, meta = fate(work)
    stage('fate_simulation', t0)

    n = len(o['cell'])

    def full(a, fill, dtype):
        b = np.full((n, a.shape[1]), fill, dtype=dtype)
        b[cells] = a
        return b

    simulated = np.zeros(n, dtype=bool)
    simulated[cells] = True
    meta.update(days=[num(d) for d in days], timepoint_of_day={str(num(d)): int(i) for i, d in enumerate(days)},
                n_cells=int(n), output_shape=[int(n), len(ENDS)], simulated_cells=int(simulated.sum()))
    S.save_shares('prescient', full(shares_end, np.nan, float),
                  note='PRESCIENT: 2,000 simulated endpoints per cell before the last day, each labelled by the '
                       'majority of its 20 nearest observed last-day end cells (the stated rule for simulated ends); '
                       "shares = each end's count over all ends. shares_with_other: the repository's labelling "
                       "against every last-day cell (ends and 'other')",
                  versions=dict(prescient='0.1.0 (PyPI) + benchmark/gate1b/prescient/patches/'
                                          '01-torch-load-weights-only.patch', torch=torch.__version__,
                                numpy=np.__version__, pandas=pd.__version__),
                  settings=dict(timepoints='ranks of the days', days=meta['days'], growth='0 for every cell',
                                process_data='defaults (50 PCs, UMAP 10 neighbours)',
                                train_model='quickstart defaults + --gpu 0 (seed 2)' + ''.join(
                                    f' {k} {v}' for k, v in calls['train_model'].items()), epoch=meta['epoch'],
                                copies_per_cell=meta['copies_per_cell'], k_nn=K_NN,
                                steps_by_timepoint=meta['steps_by_timepoint'], fate_seed='torch.manual_seed(0)',
                                reference_end_cells=meta['reference_end_cells']),
                  raw=dict(shares_with_other=full(shares, np.nan, float),
                           counts_endonly=full(counts_end, 0, np.int32), counts_with_other=full(counts, 0, np.int32),
                           simulated=simulated, count_labels=np.array(meta['label_order'])))
    with open(out / 'fate_meta.json', 'w') as fh:
        json.dump(meta, fh, indent=1)
    for f in ('expr.csv', 'data.pt'):
        (work / f).unlink(missing_ok=True)
    STAGES['total'] = round(time.time() - t_all, 1)
    with open(out / 'stages.json', 'w') as fh:
        json.dump(STAGES, fh, indent=1)
    log(json.dumps(meta))
    log(json.dumps(STAGES))


if __name__ == '__main__':
    sys.exit(main())
