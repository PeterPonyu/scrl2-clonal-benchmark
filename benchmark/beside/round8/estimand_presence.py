"""Round 8, estimand: the stored default runs scored against clonal composition, dampened counts, fate presence and an
expansion-reweighted composition (post hoc, outside the protocol; plan in
results/benchmark/beside/round8/estimand_presence/PLAN.md, written before this code).

No method is run. The truth, the snapshot, the floor and each entrant's shares are the scorer's own
(benchmark/confirm/score.py through benchmark/beside/common.setup and score.shares_at); every rebuilt frozen skill is
checked against the frozen scores first (common.check_skill). Set-aside clones are never scored: the scored rows are
asserted to carry no set-aside cell.

  env/matrix/bin/python -I benchmark/beside/round8/estimand_presence.py
Writes results/benchmark/beside/round8/estimand_presence/{analysis.json,REPORT.md}.
"""
import json
import os
import sys
import time

import numpy as np
import pandas as pd
from scipy.stats import rankdata

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import common as C  # noqa: E402

SC, S, T = C.SC, C.S, C.T
OUT = os.path.join(C.OUT, 'round8', 'estimand_presence')
COHORTS = ('C2', 'C3', 'C4', 'C5', 'C8')
NAMES = {'C2': 'cytokine', 'C3': 'LSK', 'C4': 'iEP', 'C5': 'CREST', 'C8': 'cord blood'}
COMMON8 = ('cellrank', 'pba', 'statot', 'stemnet', 'scrl', 'moscot', 'wot', 'prescient')
TRUTHS = ('T0', 'T1', 'T2', 'T3')
LABEL = {'T0': 'composition (frozen target), uncorrected', 'T1': 'dampened, log(1 + n)', 'T2': 'presence, 1[n >= 1]',
         'T3': 'expansion-reweighted, n / w_k'}


def truths(counts, clone):
    n = np.asarray(counts, float)
    out = {'T0': n / n.sum(1, keepdims=True)}
    lg = np.log1p(n)
    out['T1'] = lg / lg.sum(1, keepdims=True)
    pr = (n >= 1).astype(float)
    out['T2'] = pr / pr.sum(1, keepdims=True)
    _, first = np.unique(clone, return_index=True)
    nc = n[first]                                   # one row per clone: a clone's scored cells share its counts
    w = np.array([nc[nc[:, k] >= 1, k].mean() if (nc[:, k] >= 1).any() else 1.0 for k in range(n.shape[1])])
    rw = n / w[None, :]
    out['T3'] = rw / rw.sum(1, keepdims=True)
    return out, w


def clone_means(values, clone):
    return S.by_clone(values, clone)[1]


def corrected_skill(acc, P):
    """The scorer's noise-corrected skill and its interval (score.Accuracy.score's skill and skill_ci95), without the
    rest of that block."""
    r = C.per_row_scores(acc, P)
    _, mm = S.by_clone(r['sm'], r['cl'])
    _, mf = S.by_clone(r['sf'], r['cl'])
    den = mf[acc.boot].mean(1)
    draws = np.where(den > 0, 1 - mm[acc.boot].mean(1) / np.where(den > 0, den, 1), np.nan)
    lo, hi = S.percentile_interval(draws, 0.95, 'void')
    return dict(skill=float(1 - mm.mean() / mf.mean()), skill_ci95=[float(lo), float(hi)])


def skill_block(Pm, Y, Pf_floor, acc, extra_draws=None):
    """Raw Brier skill of shares Pm against truth Y relative to the floor, per clone then over clones, with the scorer's
    bootstrap draws of clones (void rule)."""
    bm = clone_means(((Pm - Y) ** 2).sum(1), acc.clone)
    bf = clone_means(((Pf_floor - Y) ** 2).sum(1), acc.clone)
    point = float(1 - bm.mean() / bf.mean())
    den = bf[acc.boot].mean(1)
    draws = np.where(den > 0, 1 - bm[acc.boot].mean(1) / np.where(den > 0, den, 1), np.nan)
    lo, hi = S.percentile_interval(draws, 0.95, 'void')
    return dict(skill=point, ci95=[float(lo), float(hi)], above_zero=bool(np.isfinite(lo) and lo > 0),
                below_zero=bool(np.isfinite(hi) and hi < 0)), bm, bf


def paired(bm_a, bm_b, bf, acc):
    """skill(a) - skill(b) over the same clones and draws."""
    point = float((bm_b.mean() - bm_a.mean()) / bf.mean())
    den = bf[acc.boot].mean(1)
    draws = np.where(den > 0, (bm_b[acc.boot].mean(1) - bm_a[acc.boot].mean(1)) / np.where(den > 0, den, 1), np.nan)
    lo, hi = S.percentile_interval(draws, 0.95, 'void')
    return dict(difference=point, ci95=[float(lo), float(hi)], above_zero=bool(np.isfinite(lo) and lo > 0),
                below_zero=bool(np.isfinite(hi) and hi < 0))


def constant_cross_fit(Y, clone, folds):
    """The clone-mean constant of truth Y on the reference's folds: each held-out fold gets the mean composition of the
    other folds' clones, each clone once."""
    u, first, inv = np.unique(clone, return_index=True, return_inverse=True)
    Yc = Y[first]
    fc = folds[first]
    P = np.empty_like(Y)
    for q in np.unique(folds):
        P[folds == q] = Yc[fc != q].mean(0)
    return P


def auroc(score, label):
    """Rank AUROC with ties counted half; None where a class is absent."""
    pos = label.astype(bool)
    npos, nneg = int(pos.sum()), int((~pos).sum())
    if npos == 0 or nneg == 0:
        return None
    r = rankdata(score)
    return float((r[pos].sum() - npos * (npos + 1) / 2) / (npos * nneg))


def presence_auroc(Pf, counts, clone, boot):
    """Macro AUROC over fates with both classes among the scored clones: the clone's mean predicted share of a fate
    against whether the clone reached it; 95% interval over the clone draws (a draw's macro mean over its fates with
    both classes)."""
    u, first, inv = np.unique(clone, return_index=True, return_inverse=True)
    K = Pf.shape[1]
    Pc = np.stack([np.bincount(inv, weights=Pf[:, k]) / np.bincount(inv) for k in range(K)], 1)
    Lc = counts[first] >= 1
    fates = [k for k in range(K) if 0 < Lc[:, k].sum() < len(u)]
    if not fates:
        return None
    point = float(np.mean([auroc(Pc[:, k], Lc[:, k]) for k in fates]))
    draws = []
    for idx in boot:
        vals = [auroc(Pc[idx, k], Lc[idx, k]) for k in fates]
        vals = [v for v in vals if v is not None]
        draws.append(np.mean(vals) if vals else np.nan)
    draws = np.asarray(draws)
    lo, hi = np.nanquantile(draws, [0.025, 0.975])
    return dict(macro_auroc=point, ci95=[float(lo), float(hi)], fates=len(fates),
                above_half=bool(lo > 0.5), below_half=bool(hi < 0.5))


def median_block(bms, bf, names, acc):
    """Median skill over the given methods with paired clone-bootstrap intervals (every method and the floor resampled
    together)."""
    if not names:
        return None
    E = np.stack([bms[m] for m in names])
    point = float(np.median(1 - E.mean(1) / bf.mean()))
    den = bf[acc.boot].mean(1)
    ok = den > 0
    draws = np.full(len(den), np.nan)
    sk = 1 - E[:, acc.boot[ok]].mean(2) / den[ok]
    draws[ok] = np.median(sk, axis=0)
    lo, hi = S.percentile_interval(draws, 0.95, 'void')
    return dict(median=point, ci95=[float(lo), float(hi)], methods=len(names), above_zero=bool(np.isfinite(lo) and lo > 0),
                below_zero=bool(np.isfinite(hi) and hi < 0))


def cohort(ds):
    ctx = C.setup(ds)
    acc, t, snap = ctx['acc'], ctx['t'], ctx['snap']
    fz = C.frozen(ds)
    obs = pd.read_csv(os.path.join(ctx['inputs'], 'obs.csv'), usecols=['full_cell', 'scored', 'set_aside'])
    sa = obs.set_index('full_cell').loc[t['rows'], 'set_aside'].astype(str).isin(['True', 'true'])
    assert not bool(sa.any()), f'{ds}: a set-aside cell among the scored rows'
    Ys, w = truths(t['counts'], acc.clone)
    assert np.allclose(Ys['T0'], acc.y, atol=1e-12)
    folds = C.folds_of(t['clone_of_row'], 5, 0)
    X = snap.array('pca50.npy')[snap.pos(t['rows'])]
    floor = np.tile(acc.floor_row, (len(acc.y), 1))
    runs, checked = {}, 0
    for tl in SC.ENTRANTS:
        ch = SC.shares_at(ctx['inputs'], ctx['timed'], tl, t['rows'], t['ends'])
        frozen = ((fz['min2']['entrants'].get(tl) or {}).get('row') or {}).get('skill')
        if ch['P'] is None or not np.isfinite(ch['P']).all(1).any():
            C.check_skill(f'{ds} {tl}', None, frozen if (frozen is not None and np.isfinite(frozen)) else None)
            continue
        sc = corrected_skill(acc, ch['P'])
        C.check_skill(f'{ds} {tl}', sc['skill'], frozen)
        checked += 1
        Pf, cov = T.fill_missing(ch['P'], acc.floor_row)
        runs[tl] = dict(P=Pf, coverage=float(cov.mean()), run=ch['run'], frozen_corrected_skill=sc['skill'],
                        frozen_corrected_ci95=sc['skill_ci95'])
    ref_T0 = T.clone_reference(X, Ys['T0'], t['clone_of_row'])
    assert np.allclose(ref_T0, acc.mhat, atol=1e-12), 'the retrained reference differs from the scorer\'s'
    rec = dict(dataset=ds, name=NAMES[ds], scored_cells=int(len(acc.y)), scored_clones=int(len(acc.ucl)),
               ends=list(acc.ends), floor=dict(zip(acc.ends, acc.floor_row.tolist())),
               expansion_w=dict(zip(acc.ends, w.tolist())), frozen_skills_checked=checked,
               later_cells_per_clone_mean=float(clone_means(t['counts'].sum(1), acc.clone).mean()),
               clones_reaching_two_or_more_fates=float(np.mean((t['counts'][np.unique(acc.clone, return_index=True)[1]]
                                                                >= 1).sum(1) >= 2)),
               truths={})
    for tag in TRUTHS:
        Y = Ys[tag]
        blk = dict(label=LABEL[tag], mean_truth=dict(zip(acc.ends, clone_means_rows(Y, acc.clone).tolist())))
        _, _, bf = skill_block(floor, Y, floor, acc)
        blk['floor_raw_brier'] = float(bf.mean())
        Pc = constant_cross_fit(Y, acc.clone, folds)
        blk['constant'], bm_c, _ = skill_block(Pc, Y, floor, acc)
        Pr = ref_T0 if tag == 'T0' else T.clone_reference(X, Y, t['clone_of_row'])
        blk['reference'], bm_r, _ = skill_block(Pr, Y, floor, acc)
        blk['reference_minus_constant'] = paired(bm_r, bm_c, bf, acc)
        bms, meth = {}, {}
        for tl, r in runs.items():
            m, bm, _ = skill_block(r['P'], Y, floor, acc)
            m['minus_constant'] = paired(bm, bm_c, bf, acc)
            bms[tl] = bm
            meth[tl] = m
        blk['methods'] = meth
        avail = list(runs)
        common = [m for m in COMMON8 if m in runs]
        blk['median_all_available'] = median_block(bms, bf, avail, acc)
        blk['median_common_eight'] = median_block(bms, bf, common, acc) if len(common) == len(COMMON8) else None
        blk['pairs_above_zero'] = int(sum(m['above_zero'] for m in meth.values()))
        blk['pairs_above_constant'] = int(sum(m['minus_constant']['above_zero'] for m in meth.values()))
        blk['pairs_point_above_zero'] = int(sum(m['skill'] > 0 for m in meth.values()))
        rec['truths'][tag] = blk
    rec['frozen_corrected'] = {tl: dict(skill=r['frozen_corrected_skill'], ci95=r['frozen_corrected_ci95'],
                                        coverage=r['coverage'], run=r['run']) for tl, r in runs.items()}
    au = {tl: presence_auroc(r['P'], t['counts'], acc.clone, acc.boot) for tl, r in runs.items()}
    au['reference trained on clones'] = presence_auroc(ref_T0, t['counts'], acc.clone, acc.boot)
    rec['presence_auroc'] = au
    return rec


def clone_means_rows(Y, clone):
    return np.stack([clone_means(Y[:, k], clone) for k in range(Y.shape[1])], 1).mean(0)


def fmt(x, nd=3):
    return '—' if x is None or not np.isfinite(x) else f'{x:+.{nd}f}'


def fmt_ci(ci, nd=3):
    return 'undefined' if ci is None or not np.all(np.isfinite(ci)) else f'{ci[0]:+.{nd}f} to {ci[1]:+.{nd}f}'


def report(recs, started):
    md = ['# Round 8: clonal output against fate presence and dampened counts (post hoc, outside the protocol)', '',
          f'Generated {time.strftime("%Y-%m-%d %H:%M:%S")} (started {started}) from `analysis.json`; plan in `PLAN.md`. '
          'Stored default runs at 12,000 cells, five eligible cohorts, primary minimum, open clones only; every frozen '
          'skill was rebuilt and matched before anything else was computed. Raw (uncorrected) Brier skill against the '
          'abundance floor, each clone once; 95% intervals from the scorer\'s 2,000 clone draws.', '',
          '## Panel medians by truth', '',
          '| cohort | truth | common eight [95%] | all available [95%] | pairs > 0 (CI) | pairs > constant (CI) | '
          'constant [95%] | reference [95%] |', '|---|---|---|---|---|---|---|---|']
    for r in recs:
        for tag in TRUTHS:
            b = r['truths'][tag]
            c8, aa = b['median_common_eight'], b['median_all_available']
            md.append(f"| {r['dataset']} {r['name']} | {tag} | "
                      f"{fmt(c8['median']) if c8 else '—'} [{fmt_ci(c8['ci95']) if c8 else ''}] | "
                      f"{fmt(aa['median'])} [{fmt_ci(aa['ci95'])}] | {b['pairs_above_zero']}/{len(b['methods'])} | "
                      f"{b['pairs_above_constant']}/{len(b['methods'])} | {fmt(b['constant']['skill'])} "
                      f"[{fmt_ci(b['constant']['ci95'])}] | {fmt(b['reference']['skill'])} "
                      f"[{fmt_ci(b['reference']['ci95'])}] |")
    md += ['', 'T0 composition (the frozen target, here uncorrected); T1 log(1 + n) normalised; T2 presence normalised; '
           'T3 counts divided by each fate\'s mean burst size w_k (mean count among the clones that reached it).', '',
           '## Presence discrimination (macro AUROC over fates, clone level)', '',
           '| cohort | ' + ' | '.join(SC.ENTRANTS) + ' | reference |', '|---|' + '---|' * (len(SC.ENTRANTS) + 1)]
    for r in recs:
        cells = []
        for tl in list(SC.ENTRANTS) + ['reference trained on clones']:
            a = r['presence_auroc'].get(tl)
            cells.append('—' if not a else f"{a['macro_auroc']:.2f}{'*' if a['above_half'] else ''}")
        md.append(f"| {r['dataset']} {r['name']} | " + ' | '.join(cells) + ' |')
    md += ['', '* 95% interval above 0.5.', '',
           '## Expansion weights w_k (mean later end-state cells per clone that reached the fate)', '']
    for r in recs:
        md.append(f"- {r['dataset']} {r['name']}: " + ', '.join(f'{k} {v:.2f}' for k, v in r['expansion_w'].items())
                  + f"; clones reaching two or more fates {r['clones_reaching_two_or_more_fates']:.2f}; "
                    f"later cells per clone {r['later_cells_per_clone_mean']:.2f}")
    return '\n'.join(md) + '\n'


def main():
    started = time.strftime('%Y-%m-%d %H:%M:%S')
    recs = [cohort(ds) for ds in COHORTS]
    n_pairs = sum(len(r['frozen_corrected']) for r in recs)
    assert n_pairs == 52, n_pairs
    au_pairs = [(r['dataset'], tl, a) for r in recs for tl, a in r['presence_auroc'].items()
                if tl in SC.ENTRANTS and a]
    summary = dict(pairs=n_pairs,
                   presence_auroc_above_half=sum(a['above_half'] for _, _, a in au_pairs),
                   presence_auroc_evaluated=len(au_pairs),
                   by_truth={tag: dict(
                       common_eight_below_zero=sum(bool(r['truths'][tag]['median_common_eight'] and
                                                        r['truths'][tag]['median_common_eight']['below_zero'])
                                                   for r in recs),
                       common_eight_above_zero=sum(bool(r['truths'][tag]['median_common_eight'] and
                                                        r['truths'][tag]['median_common_eight']['above_zero'])
                                                   for r in recs),
                       common_eight_point_below_zero=sum(bool(r['truths'][tag]['median_common_eight'] and
                                                              r['truths'][tag]['median_common_eight']['median'] < 0)
                                                         for r in recs),
                       all_available_point_below_zero=sum(r['truths'][tag]['median_all_available']['median'] < 0
                                                          for r in recs),
                       pairs_above_zero=sum(r['truths'][tag]['pairs_above_zero'] for r in recs),
                       pairs_point_above_zero=sum(r['truths'][tag]['pairs_point_above_zero'] for r in recs),
                       pairs_above_constant=sum(r['truths'][tag]['pairs_above_constant'] for r in recs),
                       reference_above_zero=sum(r['truths'][tag]['reference']['above_zero'] for r in recs),
                       constant_above_zero=sum(r['truths'][tag]['constant']['above_zero'] for r in recs))
                       for tag in TRUTHS})
    out = dict(generated=time.strftime('%Y-%m-%d %H:%M:%S'), started=started, post_hoc_outside_protocol=True,
               reserved_clones_read=False, plan='PLAN.md', truths=LABEL, common_eight=list(COMMON8),
               summary=summary, cohorts=recs)
    C.write_json(os.path.join(OUT, 'analysis.json'), out)
    with open(os.path.join(OUT, 'REPORT.md'), 'w') as fh:
        fh.write(report(recs, started))
    print(json.dumps(C.jsonable(summary), indent=1))


if __name__ == '__main__':
    main()
