"""The check of the sampling assumption behind the noise correction (challenge, point 5; notes/benchmark/GATE1B.md and
STAGE_B_TODO.md). Discovery data only: the culture's original GEO files (GSM4185642).

The noise correction treats a clone's later end-state cells as a random sample of its progeny. Libraries made from one
well's suspension on one day are random parts of the same cells, so under that assumption they differ only as random
splits do. The check compares them:

- an instance is (experiment, day, well, clone) with at least two libraries holding >= 2 of the clone's end-state cells;
  all of the clone's end-state cells in that well and day enter;
- B = sum over libraries l of n_l * sum_k (y_lk - ybar_k)^2, the between-library sum of squares of the composition;
- under a random split of the instance's cells into libraries of the observed sizes,
  E[B] = (L - 1) * n / (n - 1) * sum_k ybar_k (1 - ybar_k), exactly;
- R = sum B / sum E[B]: 1 if libraries differ as random splits, above 1 if they differ more.

A secondary run keeps the Undifferentiated cells as a class (the instances counted in GATE1B.md, 2,213 at >= 2 cells
in each of two libraries).

The same statistic between the two wells of a day (instance: experiment, day, clone, with both wells holding >= 2
end-state cells) measures how much more sister cells in separate wells differ: that difference is part of the truth
and must not be corrected away.

Interval: percentile bootstrap over clones (resampling clone ids within experiment, so a clone's instances move
together). p-value: permutation of library (or well) labels within each instance.

Usage  env/matrix/bin/python -I benchmark/checks/sampling_check.py
Output results/benchmark/checks/sampling_check.json
"""
import gzip
import json
import os

import numpy as np
import pandas as pd
import scipy.io
import scipy.sparse as sp

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
D = '/home/zeyufu/Desktop/data/datasets/LineageTraced/weinreb2020_invitro_metadata_geo'
STEM = 'GSM4185642_stateFate_inVitro'
OUT = os.path.join(ROOT, 'results', 'benchmark', 'checks', 'sampling_check.json')
REPS = 2000


def load():
    m = pd.read_csv(os.path.join(D, f'{STEM}_metadata.txt.gz'), sep='\t')
    with gzip.open(os.path.join(D, f'{STEM}_clone_matrix.mtx.gz'), 'rb') as fh:
        C = sp.csr_matrix(scipy.io.mmread(fh))
    if C.shape[0] != len(m):
        C = C.T.tocsr()
    per = np.diff(C.indptr)
    clone = np.full(len(m), -1)
    clone[per > 0] = np.asarray(C.argmax(1)).ravel()[per > 0]
    lib = m['Library'].astype(str)
    exp = np.where(lib.str.startswith('LSK_'), 'LSK', np.where(lib.str.startswith('LK_'), 'LK', 'LK2'))
    return pd.DataFrame(dict(exp=exp, day=m['Time point'].astype(float).astype(int), well=m['Well'].astype(int),
                             lib=lib, label=m['Cell type annotation'].astype(str), clone=clone,
                             multi=per > 1))


def instances(df, unit, within, min_cells=2):
    """Groups of one clone's end-state cells split by `unit` (library or well) within `within` (well-day or day)."""
    out = []
    for key, g in df.groupby(['exp', 'clone'] + within, sort=False):
        n_u = g[unit].value_counts()
        if (n_u >= min_cells).sum() < 2:
            continue
        out.append((key, g[unit].to_numpy(), g['label'].to_numpy()))
    return out


def stat(units, labels, rng):
    """For one instance: B, E[B] under a random split, and B under REPS random splits (library sizes kept).
    B = sum_lk T_lk^2 / n_l - n sum_k ybar_k^2, where T is the unit-by-class count table."""
    u, ui = np.unique(units, return_inverse=True)
    k, ki = np.unique(labels, return_inverse=True)
    L, K, n = len(u), len(k), len(ui)
    n_l = np.bincount(ui, minlength=L).astype(float)
    ybar = np.bincount(ki, minlength=K) / n
    const = n * (ybar ** 2).sum()

    def b_of(T):                                   # T: (..., L, K)
        return (T ** 2 / n_l[:, None]).sum((-2, -1)) - const

    T = np.bincount(ui * K + ki, minlength=L * K).reshape(L, K).astype(float)
    B = float(b_of(T))
    E = float((L - 1) * n / (n - 1) * (ybar * (1 - ybar)).sum())
    perm_ui = np.argsort(rng.random((REPS, n)), axis=1)          # a random permutation per replicate
    idx = (np.arange(REPS)[:, None] * L * K + ui[perm_ui] * K + ki[None, :]).ravel()
    Tp = np.bincount(idx, minlength=REPS * L * K).reshape(REPS, L, K).astype(float)
    return B, E, b_of(Tp)


def summarise(inst, stats, rng):
    """R with a bootstrap interval over clones and a permutation p-value, over the given instances."""
    if not inst:
        return dict(instances=0)
    BE = np.array([(s[0], s[1]) for s in stats])
    perm = np.sum([s[2] for s in stats], axis=0)
    clone_ids = np.array([f'{k[0]}|{k[1]}' for k, _, _ in inst])
    R = BE[:, 0].sum() / BE[:, 1].sum()
    uc, inv = np.unique(clone_ids, return_inverse=True)
    sB = np.bincount(inv, weights=BE[:, 0], minlength=len(uc))
    sE = np.bincount(inv, weights=BE[:, 1], minlength=len(uc))
    idx = rng.integers(0, len(uc), (REPS, len(uc)))
    boots = sB[idx].sum(1) / sE[idx].sum(1)
    lo, hi = np.quantile(boots, [0.025, 0.975])
    obs = BE[:, 0].sum()
    p = float((1 + (perm >= obs).sum()) / (1 + REPS))
    return dict(instances=int(len(inst)), clones=int(len(uc)), cells=int(sum(len(u) for _, u, _ in inst)),
                R=float(R), R_ci95=[float(lo), float(hi)], sum_B=float(obs), sum_E=float(BE[:, 1].sum()),
                permutation_mean_over_E=float(perm.mean() / BE[:, 1].sum()), p_permutation=p)


def main():
    rng = np.random.default_rng(0)
    df = load()
    later = df[(df['day'] > 2) & (df['clone'] >= 0) & (df['label'] != 'Undifferentiated')]
    res: dict = dict(source=f'{D} ({STEM}), metadata and clone matrix only',
               end_state_cells_with_clone=int(len(later)),
               cells_with_two_or_more_clones_among_them=int(later['multi'].sum()))
    every = df[(df['day'] > 2) & (df['clone'] >= 0)]           # with the Undifferentiated cells, as a secondary
    for name, unit, within, cells in (('libraries_within_well_and_day', 'lib', ['day', 'well'], later),
                                      ('wells_within_day', 'well', ['day'], later),
                                      ('libraries_within_well_and_day, every annotated cell', 'lib', ['day', 'well'],
                                       every)):
        inst = instances(cells, unit, within)
        stats = [stat(u, lab, rng) for _, u, lab in inst]
        sub = {'all': lambda k: True}
        sub.update({f'day {d}': (lambda k, d=d: k[2] == d) for d in (4, 6)})
        sub.update({e: (lambda k, e=e: k[0] == e) for e in ('LSK', 'LK', 'LK2')})
        res[name] = {}
        for lab_, keep in sub.items():
            sel = [i for i, x in enumerate(inst) if keep(x[0])]
            res[name][lab_] = summarise([inst[i] for i in sel], [stats[i] for i in sel], rng)
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, 'w') as fh:
        json.dump(res, fh, indent=1)
    print(json.dumps(res, indent=1))


if __name__ == '__main__':
    main()
