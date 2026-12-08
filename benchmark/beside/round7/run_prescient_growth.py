"""A5 Part 1: Growth-informed PRESCIENT 0.1.0 runner (post hoc, outside protocol).

Runs in env/bench-prescient on GPU 0 (matching the stored benchmark default hardware),
while pinning CPU threads to isolated cores. Feeds the shared per-snapshot birth-death
log-growth rate g = beta(proliferation) - delta(apoptosis) from growth_scores/<cid>.npz
through PRESCIENT's documented --growth_path input ({'w': [g[tp == k] for k in 0..T-1]}),
keeping all other preprocessing, training, and GPU fate-simulation settings identical to
benchmark/stageb/entrants/prescient/run.py.
"""
import argparse
import json
import os
import shutil
import sys
import time
from pathlib import Path

ROOT = Path('.')
sys.path.insert(0, str(ROOT / 'benchmark' / 'stageb' / 'include'))
import shared as S  # noqa: E402

os.environ.setdefault('MPLBACKEND', 'Agg')
os.environ.setdefault('KEOPS_CACHE_FOLDER', str(ROOT / 'env' / 'bench-prescient' / 'keops-cache'))

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import torch  # noqa: E402

ENDS = tuple(S.FATES)
WEIGHT_NAME = 'growth-bd'
K_NN = 20
STAGES = {}


def log(msg):
    print(f'[{time.strftime("%H:%M:%S")}] {msg}', flush=True)


def stage(name, t0):
    STAGES[name] = round(time.time() - t0, 1)
    log(f'{name}: {STAGES[name]} s')


def num(d):
    return int(d) if float(d).is_integer() else float(d)


def end_labels(o):
    return np.where(o['end'] != '', o['end'], 'Others').astype(object)


def timepoints(day):
    days = np.sort(np.unique(day))
    man = sorted(float(d) for d in S.manifest()['days'])
    assert set(float(d) for d in days) <= set(man) and float(days[-1]) == man[-1], (days, man)
    return days, np.searchsorted(days, day)


def prepare_inputs(work, growth_npz):
    o = S.obs()
    state = end_labels(o)
    X = S.x_log1p().toarray()
    genes = S.genes()
    days, tp = timepoints(S.time_tier_days(o))
    ids = [f'c{i}' for i in o['cell']]

    g = np.load(growth_npz)
    bd = np.asarray(g['birth_minus_death'], dtype=np.float64)
    assert len(bd) == len(o['cell']) and np.all(np.isfinite(bd))

    pd.DataFrame(X, index=pd.Index(ids, name='id'), columns=genes).to_csv(work / 'expr.csv', float_format='%.9g')
    pd.DataFrame({'id': ids, 'timepoint': tp, 'cell_type': state}).to_csv(work / 'meta.csv', index=False)
    w_list = [bd[tp == k].astype(np.float64) for k in range(len(days))]
    torch.save({'w': w_list}, work / 'growth_bd.pt')

    # Record effective sample size diagnostic at start timepoint
    w0 = w_list[0]
    ess = {}
    for k in range(1, len(days)):
        wk = np.exp(k * w0)
        ess[f'0->{k}'] = float((wk.sum() ** 2) / (wk ** 2).sum()) / len(w0)
    log(f'growth_bd.pt written; bd=[{bd.min():.3f}, {bd.max():.3f}], start-day ESS fraction={ess}')
    return o, days, tp, ess


def cli(module, argv):
    log('prescient ' + module.__name__.split('.')[-1] + ' ' + ' '.join(argv))
    module.main(module.create_parser().parse_args(argv))


def process(work):
    from prescient.commands import process_data
    np.random.seed(int(os.environ.get('BENCH_SEED', '0')))
    cli(process_data, [
        '-d', str(work / 'expr.csv'), '-o', str(work) + '/', '-m', str(work / 'meta.csv'),
        '--tp_col', 'timepoint', '--celltype_col', 'cell_type', '--growth_path',
        str(work / 'growth_bd.pt'),
    ])


def train(work):
    from prescient.commands import train_model
    cli(train_model, [
        '-i', str(work / 'data.pt'), '--out_dir', str(work / 'experiments') + '/',
        '--weight_name', WEIGHT_NAME, '--gpu', '0',
    ])


def model_dir(work):
    d = sorted((work / 'experiments').glob(f'{WEIGHT_NAME}-*/seed_*'))
    assert len(d) == 1, d
    return d[0]


def knn_counts(endpoints, ref, ref_lab, n_lab, k, other):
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

    n_end = len(ENDS)
    other = n_end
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
    meta = dict(
        model_dir=os.path.relpath(mdir, ROOT), epoch=epoch, copies_per_cell=ns, k_nn=K_NN,
        train_dt=config.train_dt, train_sd=config.train_sd, steps_by_timepoint=steps_of,
        reference_last_timepoint_cells=int(len(ref_type)),
        reference_end_cells={e: int((ref_type == e).sum()) for e in ENDS},
        covered_cells=int(len(cells)), cells_without_estimate=int(np.isnan(shares_end[:, 0]).sum()),
        cells_without_estimate_with_other=int(np.isnan(shares[:, 0]).sum()),
        label_order=labs,
    )
    return cells, shares, counts, shares_end, counts_end, meta


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--cohort', required=True)
    ap.add_argument('--growth-npz', required=True)
    args = ap.parse_args()

    torch.set_num_threads(int(os.environ.get('OMP_NUM_THREADS', '6')))
    t_all = time.time()
    out = Path(S.out_dir('prescient_growth'))
    work = out / 'work'
    if (work / 'experiments').exists():
        shutil.rmtree(work / 'experiments')
    work.mkdir(exist_ok=True)
    log(f'torch {torch.__version__}, CUDA {torch.version.cuda}, device {torch.cuda.get_device_name(0)}; '
        f'cohort {args.cohort}, dataset {S.DATASET}, ends {list(ENDS)}')

    t0 = time.time()
    o, days, tp, ess = prepare_inputs(work, args.growth_npz)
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

    n = len(o['cell'])

    def full(a, fill, dtype):
        b = np.full((n, a.shape[1]), fill, dtype=dtype)
        b[cells] = a
        return b

    simulated = np.zeros(n, dtype=bool)
    simulated[cells] = True
    meta.update(
        days=[num(d) for d in days],
        timepoint_of_day={str(num(d)): int(i) for i, d in enumerate(days)},
        n_cells=int(n), output_shape=[int(n), len(ENDS)], simulated_cells=int(simulated.sum()),
        start_day_ess_fraction=ess,
    )
    S.save_shares(
        'prescient_growth',
        full(shares_end, np.nan, float),
        note=(
            'A5 Part 1 (prescient_growth, post hoc outside protocol): PRESCIENT with birth-death log-growth '
            'rates w = beta(prolif) - delta(apop) from shared scores; stated rule primary'
        ),
        versions=dict(
            prescient='0.1.0 (PyPI) + benchmark/gate1b/prescient/patches/01-torch-load-weights-only.patch',
            torch=torch.__version__, numpy=np.__version__, pandas=pd.__version__,
        ),
        settings=dict(
            post_hoc_outside_protocol=True,
            variant='prescient_growth',
            timepoints='ranks of the days',
            days=meta['days'],
            growth='w = beta(proliferation) - delta(apoptosis) via --growth_path growth_bd.pt',
            growth_source=args.growth_npz,
            start_day_ess_fraction=ess,
            process_data='defaults (50 PCs, UMAP 10 neighbours, BENCH_SEED=0)',
            train_model='quickstart defaults + --gpu 0 (seed 2, --weight_name growth-bd)',
            epoch=meta['epoch'], copies_per_cell=meta['copies_per_cell'], k_nn=K_NN,
            steps_by_timepoint=meta['steps_by_timepoint'], fate_seed='torch.manual_seed(0)',
            reference_end_cells=meta['reference_end_cells'],
        ),
        raw=dict(
            shares_with_other=full(shares, np.nan, float),
            counts_endonly=full(counts_end, 0, np.int32),
            counts_with_other=full(counts, 0, np.int32),
            simulated=simulated,
            count_labels=np.array(meta['label_order']),
        ),
    )
    with open(out / 'fate_meta.json', 'w') as fh:
        json.dump(meta, fh, indent=1)
        fh.write('\n')
    for f in ('expr.csv', 'data.pt'):
        (work / f).unlink(missing_ok=True)
    STAGES['total'] = round(time.time() - t_all, 1)
    with open(out / 'stages.json', 'w') as fh:
        json.dump(STAGES, fh, indent=1)
        fh.write('\n')
    log(json.dumps(STAGES))


if __name__ == '__main__':
    main()
