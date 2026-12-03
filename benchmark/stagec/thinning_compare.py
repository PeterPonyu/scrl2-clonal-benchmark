"""Beside claim 3's check, with no method (notes/benchmark/PROTOCOL.md, section 9.3; plan, section 33): per triplet at
the hidden level, the changed and the thinned members compared on what any method could read. Per later sample and
label (each fate past the decision, and the cells before it): the numbers of cells in each progress bin of both
members; and the distributions of their cells' progress and of each of the 50 dimensions of expression, by
two-sample Kolmogorov-Smirnov tests, the dimensions' p-values corrected by Holm's procedure within the sample and
label. It decides nothing.

Wright-Fisher's members carry the progress bin's inputs in truth.npz (progress, started; the bins of
benchmark/sims/wf_clones.py: 0 for stem cells, then 1 + tenths of progress over P_t); the diffusion's carry the latent
position (z), from which its bins are the generator's (benchmark/sims/branching_diffusion.py: the start disc, bins of
y of width 0.5, the absorbed cells).
Usage  env/matrix/bin/python -I benchmark/stagec/thinning_compare.py <base folder> [<base folder> ...]
         (the changed and thinned members are found beside each base member)
Writes results/benchmark/stagec/thinning_compare.{json,md} (COMPARE_OUT and COMPARE_TAG name another folder and
name) and prints the table.
"""
import csv
import json
import os
import sys

import numpy as np
import scipy.sparse as sp
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'benchmark'))
import stats as BS  # noqa: E402  (Holm's procedure)

OUT = os.path.join(ROOT, 'results', 'benchmark', 'stagec')
Y_EDGES = tuple(np.arange(0.5, 4.01, 0.5))       # benchmark/sims/branching_diffusion.py's bins of y


def member(folder):
    with open(os.path.join(folder, 'manifest.json')) as fh:
        man = json.load(fh)
    with open(os.path.join(folder, 'obs.csv'), newline='') as fh:
        day = np.array([int(r['day']) for r in csv.DictReader(fh)])
    z = np.load(os.path.join(folder, 'truth.npz'), allow_pickle=False)
    X = sp.load_npz(os.path.join(folder, 'X_hvg_log1p.npz')).toarray()
    K = z['p_true'].shape[1]
    label = np.where(z['post_decision'].astype(bool), z['p_true'].argmax(1), K)
    if 'progress' in z.files:                                   # Wright-Fisher
        P_t = man['params'].get('P_t', 250)
        q = np.minimum((z['progress'] * 10) // P_t, 9)
        bins = np.where(z['started'].astype(bool), 1 + q, 0)
        progress = z['t']
    else:                                                       # the diffusion: the generator's bins (Y_EDGES)
        y = z['z'][:, 1]
        S = np.asarray(man['landscape'].get('S', [0.0, 0.0]), float)
        r_S = man['landscape'].get('r_S', 0.0)
        near = ((z['z'] - S) ** 2).sum(1) < r_S ** 2
        absorbed = z['absorbed_basin'] >= 0
        bins = np.where(absorbed, len(Y_EDGES) + 2, np.where(near, 0, 1 + np.digitize(y, Y_EDGES)))
        progress = y
    return dict(man=man, day=day, label=label, bins=bins.astype(int), progress=progress, X=X, K=K)


def compare(base):
    name = os.path.basename(os.path.normpath(base))
    C, H = member(base.replace('_base_', '_changed_')), member(base.replace('_base_', '_thinned_'))
    later = sorted(set(C['man']['later_days']))
    rows = []
    for d in later:
        for lab in range(C['K'] + 1):
            c = (C['day'] == d) & (C['label'] == lab)
            h = (H['day'] == d) & (H['label'] == lab)
            bins = sorted(set(C['bins'][c]) | set(H['bins'][h]))
            nc = {int(b): int((C['bins'][c] == b).sum()) for b in bins}
            nh = {int(b): int((H['bins'][h] == b).sum()) for b in bins}
            rec = dict(day=d, label=('F%d' % lab) if lab < C['K'] else 'before the decision', n_changed=int(c.sum()),
                       n_thinned=int(h.sum()), bins_changed=nc, bins_thinned=nh,
                       bins_equal=nc == nh)
            if c.sum() > 1 and h.sum() > 1:
                rec['p_progress'] = float(stats.ks_2samp(C['progress'][c], H['progress'][h]).pvalue)
                pd = [stats.ks_2samp(C['X'][c, j], H['X'][h, j]).pvalue for j in range(C['X'].shape[1])]
                adj = BS.holm(pd)
                rec['p_expression_min_adjusted'] = float(min(adj))
                rec['dimensions_below_0.05'] = int((adj < 0.05).sum())
            rows.append(rec)
    return dict(triplet=name, rows=rows)


def main(bases):
    res = [compare(b) for b in bases]
    md = ['# The changed and the thinned members compared, with no method (hidden level)', '',
          '| Triplet | Later sample | Label | Cells changed / thinned | Bins equal | KS p, progress | Smallest adjusted '
          'p over 50 dimensions |', '|---|---|---|---|---|---|---|']
    n_cmp = n_low = 0
    for r in res:
        for x in r['rows']:
            pp, pe = x.get('p_progress'), x.get('p_expression_min_adjusted')
            md.append(f"| {r['triplet']} | {x['day']} | {x['label']} | {x['n_changed']} / {x['n_thinned']} | "
                      f"{'yes' if x['bins_equal'] else 'no'} | {'-' if pp is None else f'{pp:.3f}'} | "
                      f"{'-' if pe is None else f'{pe:.3f}'} |")
            for p in (pp, pe):
                if p is not None:
                    n_cmp += 1
                    n_low += p < 0.05
    md += ['', f'{n_cmp} comparisons (progress, and expression corrected over its 50 dimensions), {n_low} below 0.05.']
    tag = os.environ.get('COMPARE_TAG', 'thinning_compare')
    out = os.environ.get('COMPARE_OUT', OUT)          # stage D writes beside its own check (benchmark/staged/sims.sh)
    os.makedirs(out, exist_ok=True)
    with open(os.path.join(out, f'{tag}.json'), 'w') as fh:
        json.dump(dict(triplets=res, comparisons=n_cmp, below_0_05=n_low), fh, indent=1)
    with open(os.path.join(out, f'{tag}.md'), 'w') as fh:
        fh.write('\n'.join(md) + '\n')
    print('\n'.join(md[-3:]))


if __name__ == '__main__':
    main(sys.argv[1:])
