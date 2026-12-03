"""Stage B, the dry run's scores on one discovery dataset (plan sections 3, 6, 7, 12, 17 and 19). Reads the shares that
the entrants, the floors and the references wrote under results/benchmark/stageb/dryrun/<dataset>/ (CellTag's
LineageOT reading from the include check), and the truth (benchmark/truth.py). Writes scores.json and scores.md beside
them.

Per run folder, over the dataset's scored set (the registered definition; clones within a cohort):
- coverage: the share of scored cells with an estimate;
- skill (primary, section 19): cells without an estimate get the abundance reference; the Brier score with the noise
  removed within strata (day and well on the culture, day elsewhere), a stratum with one cell taking the clone's
  pooled composition (the plug-in rule); per-clone means; 1 - method / abundance floor. 95% bootstrap interval over
  clones (2,000 draws);
- beside it: skill over the covered cells only; skill without the noise correction (section 12); the size-weighted
  skill, each clone weighted by its number of later end-state cells (section 6); sensitivities with
  the pooled correction and with the correction scaled by the library residual measured on the culture (1.16;
  B1_SAMPLING_CHECK.md);
- over the covered cells: the calibration slope, c_ref against the reference trained on clones (cross-fitted by
  clone, k-nearest neighbours on the shared PCs), and S2 (Spearman per fate, averaged);
- the reliability curve per fate (ten bins of equal total weight; scores.json only);
- C2 (section 12): over the covered scored cells in the earliest third of the shared pseudotime (at or below the
  scored cells' first tertile of DPT; the protocol fixes the reading), Cov(p, y), c_ref, the spread ratio
  sd(p) / sd(reference) and Cov(reference, y), each centred within fate, with 95% bootstrap intervals over clones
  (section 5.7's rule for undefined draws, per quantity), and the reading of the four intervals (scores.c2_reading).
Every quantity pooled over cells (the slopes, c_ref, the reliability curve, C2's quantities, the neutrophil-or-monocyte
correlation and AUROC) weights each cell by 1 over its clone's number of cells among the cells it uses, so that each
clone counts once (gate 3, S7; scores.clone_weights).
The reference trained on clones is scored as a row of its own ("what cell state allows").
Folders named <tool>_run<k>_<reason> are earlier attempts and are not scored.
Also writes per_clone_scores.npz (for the power figure) and per_cell.npz (truth, reference, early-third mask and each
run's covered shares, for the precision of c_ref).
Usage  env/matrix/bin/python -I benchmark/stageb/score_dryrun.py <celltag|larry> [--min-later k] [--base folder]
       (with --min-later, the outputs carry the suffix _min<k>; --base scores another folder of runs, such as the
       native arm's results/benchmark/stagec/native/<dataset>, and writes there)
"""
import csv
import json
import os
import re
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'benchmark'))
import scores as S  # noqa: E402
import truth as T  # noqa: E402

RESIDUAL = 1.16
REPS = 2000
DEV_CLONES = {'celltag': os.path.join(ROOT, 'results', 'benchmark', 'stageb', 'include', 'inputs',
                                      'celltag_dev_clones.json'),
              'larry': os.path.join(ROOT, 'results', 'matrix', 'splits', 'larry_clones.json')}
# Below the registered minimum of 5 later cells, the culture's split extended to the added clones by the same rule and
# seed (benchmark/stagec/extend_split.py; plan, section 21). CellTag's split covers every clone already.
DEV_CLONES_EXTENDED = {'larry': os.path.join(ROOT, 'results', 'benchmark', 'stagec', 'splits', 'larry_clones_min2.json')}


def read_status(path):
    """run_status.json; files written before the wrapper escaped the journal tail may not parse, so the fields used
    here are then read by pattern."""
    with open(path) as fh:
        text = fh.read()
    try:
        return json.loads(text)
    except ValueError:
        rss = re.search(r'"max_rss_kb": (\d+)', text)
        return dict(verdict=re.search(r'"verdict": "([^"]*)"', text).group(1),
                    elapsed=re.search(r'"elapsed": "([^"]*)"', text).group(1),
                    max_rss_kb=int(rss.group(1)) if rss else None,
                    started=re.search(r'"started": "([^"]*)"', text).group(1))


def read_shares(d, ends, n):
    """A run's shares over the dataset's ends, rows by cell. Refuses (ValueError) a file with another number of rows,
    or with a fate that is not one of the ends; a runner that gives a share outside the ends (Waddington-OT's 'Other')
    writes its renormalised shares over the ends and keeps the raw ones apart."""
    if os.path.exists(os.path.join(d, 'shares.npz')):
        z = np.load(os.path.join(d, 'shares.npz'), allow_pickle=False)
        P = np.asarray(z['shares'], float)
        fates = [str(f) for f in z['fates']] if 'fates' in z.files else list(ends)
        if P.shape != (n, len(fates)):
            raise ValueError(f'{d}: shares of shape {P.shape}, expected ({n}, {len(fates)})')
        if sorted(fates) != sorted(ends):
            raise ValueError(f'{d}: fates {fates}, expected the ends {list(ends)}')
        return P[:, [fates.index(e) for e in ends]]
    if os.path.exists(os.path.join(d, 'shares.csv')):
        with open(os.path.join(d, 'shares.csv'), newline='') as fh:
            rows = list(csv.DictReader(fh))
        if rows and sorted(k for k in rows[0] if k != 'cell') != sorted(ends):
            raise ValueError(f'{d}: columns {list(rows[0])}, expected cell and the ends {list(ends)}')
        P = np.full((n, len(ends)), np.nan)
        for r in rows:
            P[int(r['cell'])] = [float(r[e]) if r[e] not in ('', 'NA', 'nan') else np.nan for e in ends]
        return P
    return None


def no_estimate_zero_rows(P, frozen=False):
    """Deviation 7 (notes/benchmark/DEVIATIONS.md; the coordinating session's ruling of 2026-11-28): for every tool, a
    stored row whose values are finite and zero for every end is a cell without an estimate (PROTOCOL.md, section
    5.4). Section 4 defines a cell's shares as the tool's output over the ends, and a zero vector is a share of nothing;
    the runners whose rule divides by the sum already read zero mass so (shared.renorm), and scRL's rule names the case.
    Returns a copy of P (cells x ends) with those rows NaN; every other row stays as returned, whatever its sum (a row
    with one positive value, a row summing to 6). The stored file is never changed. The one read-time function of stage
    D's readers of stored shares: the confirmation scorer (benchmark/confirm/score.py's read_shares), the simulated
    triplets' scorer (benchmark/stagec/score_triplet.py, through score_perturbed's read_run and entrant_run with
    zero_rows_none) and the drivers' rules; stage B's and C's own scorers read as before, and their records stand as
    made. frozen (off by default): the frozen code's reading, the rows as stored, returned unchanged: for the deviations
    table at stage E (every table entry the rule changes is tabled beside with the frozen code's value, in no verdict and
    no median) and for rules 1 and 3, whose question, whether a remedy follows, is asked of the rows as stored (the
    coordinating session, 2026-11-28)."""
    if P is None:
        return None
    P = np.array(P, dtype=float, copy=True)
    if frozen:
        return P
    if P.ndim == 2 and P.shape[0] and P.shape[1]:
        P[np.all(np.isfinite(P), 1) & np.all(P == 0, 1)] = np.nan
    return P


def current_shares(d, status_path, ends, n):
    """The shares of the run recorded in status_path, or None: only a run whose verdict is 'finished' is scored, and
    only from shares written after it started (independent review, finding 3: a failed rerun under the same name
    would otherwise be scored with its predecessor's shares)."""
    if not os.path.exists(status_path):
        return None, 'no run status'
    st = read_status(status_path)
    if st['verdict'] != 'finished':
        return None, st['verdict']
    import datetime
    started = datetime.datetime.strptime(st['started'], '%Y-%m-%d %H:%M:%S').timestamp() if st.get('started') else 0
    for f in ('shares.npz', 'shares.csv'):
        path = os.path.join(d, f)
        if os.path.exists(path) and os.path.getmtime(path) < started:
            raise ValueError(f'{path} is older than the run that should have written it ({st["started"]})')
    return read_shares(d, ends, n), st['verdict']


def clone_skill(score_m, score_f, clone, idx_clones=None):
    u, m = S.by_clone(score_m, clone)
    _, f = S.by_clone(score_f, clone)
    if idx_clones is not None:
        m, f = m[idx_clones], f[idx_clones]
    return 1.0 - m.mean() / f.mean()


def spearman_macro(p, y):
    from scipy.stats import spearmanr
    vals = []
    for k in range(p.shape[1]):
        if np.std(p[:, k]) > 0 and np.std(y[:, k]) > 0:
            vals.append(spearmanr(p[:, k], y[:, k]).statistic)
    return float(np.mean(vals)) if vals else float('nan')


def calibration_by_fate(p, y, ends, w=None):
    """Section 5.6: for each fate, the slope and intercept of the clonal fraction on the predicted share, each cell
    weighted by w (the clone weights over the cells given, scores.clone_weights; gate 3, S7; every cell weighs 1
    without w), with weighted centring."""
    w = np.ones(len(p)) if w is None else np.asarray(w, float)
    pc, yc = S._centre(p, w), S._centre(y, w)                 # a share the same in every cell: no slope
    out = {}
    for k, e in enumerate(ends):
        v = (w * pc[:, k] ** 2).sum()
        b = float((w * pc[:, k] * yc[:, k]).sum() / v) if v > 0 else float('nan')
        mp, my = (w * p[:, k]).sum() / w.sum(), (w * y[:, k]).sum() / w.sum()
        out[e] = dict(slope=b, intercept=float(my - b * mp) if np.isfinite(b) else float('nan'))
    return out


def neu_mono_block(P, counts, ends, early, min_cells=2, clone=None):
    """The neutrophil-or-monocyte task (PROTOCOL.md, section 5.5), for a dataset with both ends. After Weinreb et al.
    2020 (Science 367, eaaw3381; main text and Fig. 5): for each scored cell, the fraction of its clone's later
    neutrophils and monocytes that are neutrophils, predicted from the share p_Neu / (p_Neu + p_Mono); Pearson
    correlation over the scored cells whose clones have at least min_cells later neutrophils and monocytes (the
    benchmark's primary minimum; the paper's own threshold is in its Supplementary Methods 13.2-4, not read here).
    Beside it, AUROC for the clones with a majority either way (ties excluded), the use of this task in later work, and
    the same over the earliest third of the scored cells, the benchmark's stand-in for the paper's CD34+ early
    progenitors. Both weight each cell by 1 over its clone's number of cells among the cells they use (gate 3, S7), from
    `clone`, the clone labels of the rows; every cell weighs 1 without them."""
    from sklearn.metrics import roc_auc_score
    if 'Neutrophil' not in ends or 'Monocyte' not in ends:
        return None
    jn, jm = ends.index('Neutrophil'), ends.index('Monocyte')
    nm = counts[:, jn] + counts[:, jm]
    obs = np.divide(counts[:, jn], nm, out=np.full(len(nm), np.nan), where=nm > 0)
    den = P[:, jn] + P[:, jm]
    pred = np.divide(P[:, jn], den, out=np.full(len(den), np.nan), where=den > 0)
    weights = (lambda m: np.ones(m.sum())) if clone is None else (lambda m: S.clone_weights(np.asarray(clone)[m]))
    out = {}
    for label, mask in (('scored', np.ones(len(nm), bool)), ('earliest_third', early)):
        use = mask & (nm >= min_cells) & np.isfinite(pred)
        if use.sum() < 10:
            out[label] = None
            continue
        r = S.pearson(pred[use], obs[use], weights(use))
        lab = obs > 0.5
        auc_cells = use & (obs != 0.5)
        auc = roc_auc_score(lab[auc_cells], pred[auc_cells], sample_weight=weights(auc_cells)) \
            if 0 < lab[auc_cells].sum() < auc_cells.sum() else float('nan')
        clones = use.sum() if clone is None else len(np.unique(np.asarray(clone)[use]))
        out[label] = dict(cells=int(use.sum()), clones=int(clones), pearson=float(r), auroc=float(auc))
    return out


def c2_quantities(p, y, m, w=None):
    """Section 5.7's quantities: Cov(p, y), c_ref = Cov(p, y) / Cov(m, y), the spread ratio sd(p) / sd(m), Cov(m, y)
    and, beside them, the pooled slope b = Cov(y, p) / Var(p), each pooled over (cell, fate) pairs after centring
    within each fate, every cell weighted by w (the clone
    weights, scores.clone_weights, so that each clone counts once; gate 3, S7; every cell weighs 1 without w). c_ref is
    undefined (NaN) where Cov(m, y) <= 0 (gate 3, S3), the spread ratio where sd(m) = 0, b where Var(p) = 0."""
    w = np.ones(len(p)) if w is None else np.asarray(w, float)
    pc, yc, mc = S._centre(p, w), S._centre(y, w), S._centre(m, w)
    W, wc = w.sum(), w[:, None]
    cov_py, cov_my = (wc * pc * yc).sum() / W, (wc * mc * yc).sum() / W
    var_p, var_m = (wc * pc * pc).sum() / W, (wc * mc * mc).sum() / W
    sd_ratio = np.sqrt(var_p / var_m) if var_m > 0 else np.nan
    b = cov_py / var_p if var_p > 0 else np.nan
    return np.array([cov_py, cov_py / cov_my if cov_my > 0 else np.nan, sd_ratio, cov_my, b])


C2_NAMES = ('cov_py', 'c_ref', 'sd_ratio', 'cov_my', 'b')         # b is printed beside and enters no reading


def c2_block(P, y, mhat, clone, mask, seed=0):
    """Section 5.7's quantities over the cells in mask, each cell weighted by 1 over its clone's number of cells there
    (gate 3, S7), with 95% intervals over REPS bootstrap draws of those clones, and the reading (scores.c2_reading).
    In a draw, a clone drawn several times contributes each copy with its own weights, so each copy counts once. The
    rule for undefined draws is applied to each quantity on its own (gate 3, S13): a draw in which a quantity is
    undefined (c_ref where Cov(m, y) <= 0, gate 3, S3; the spread ratio where sd(m) = 0) counts at minus infinity for
    that quantity's lower end and plus infinity for its upper end (section 5.7; scores.percentile_interval,
    'unbounded'), and the reading reads each quantity's own interval. The share of undefined draws is recorded per
    quantity."""
    sub = np.flatnonzero(mask)
    if len(sub) < 10:
        return None
    Ps, ys, ms, cl = P[sub], y[sub], mhat[sub], clone[sub]
    uc, inv = np.unique(cl, return_inverse=True)
    members = [np.flatnonzero(inv == j) for j in range(len(uc))]
    w = S.clone_weights(cl)
    point = c2_quantities(Ps, ys, ms, w)
    rng = np.random.default_rng(seed)
    vals = []
    for d in rng.integers(0, len(uc), (REPS, len(uc))):
        idx = np.concatenate([members[j] for j in d])
        vals.append(c2_quantities(Ps[idx], ys[idx], ms[idx], w[idx]))     # each copy with its own weights
    vals = np.array(vals)
    lo, hi = S.percentile_interval(vals, 0.95, 'unbounded')
    out = dict(cells=int(len(sub)), clones=int(len(uc)),
               **{k: float(point[i]) for i, k in enumerate(C2_NAMES)},
               **{f'{k}_ci95': [float(lo[i]), float(hi[i])] for i, k in enumerate(C2_NAMES)})
    out['draws_undefined'] = {k: float((~np.isfinite(vals[:, i])).mean()) for i, k in enumerate(C2_NAMES)}
    out['reading'] = S.c2_reading(*((lo[i], hi[i]) for i in range(4)))      # the first four quantities
    return out


def plugin_block(strata_counts, clone, sf):
    """The plug-in rule's expected over-correction at this dataset's own numbers of cells per stratum, with the clone as
    the unit, as a share of the floor's corrected score (plan, section 21)."""
    over, B, used = S.plugin_overcorrection(strata_counts)
    o = float(S.by_clone(over, clone)[1].mean())
    f = float(S.by_clone(sf, clone)[1].mean())
    return dict(mean_over_clones=o, share_of_floor_score=o / f if f else None, between_stratum_variance=B,
                rows_estimating_it=used)


def main(ds, min_later=None, base=None):
    t = T.load(ds, min_later)
    suffix = '' if min_later is None else f'_min{int(min_later)}'
    ends, rows, counts, clone = t['ends'], t['rows'], t['counts'], t['clone_of_row']
    y = counts / counts.sum(1, keepdims=True)
    floor_row = t['end_cells'] / t['end_cells'].sum()
    F = np.tile(floor_row, (len(rows), 1))
    plug = S.correction_strata_plugin(t['strata_counts'])
    raw_f = ((F - y) ** 2).sum(1)
    pooled = S.correction_pooled(y, counts.sum(1))
    sf = raw_f - plug
    sf_pool = raw_f - pooled
    sf_res = raw_f - RESIDUAL * plug
    mhat = T.primary_reference(ds, rows)              # trained on the primary minimum's clones (section 21)
    dpt = np.load(os.path.join(T.inputs_dir(ds), 'dpt.npy')).astype(float)[rows]
    early = dpt <= np.quantile(dpt, 1 / 3)
    ucl, inv = np.unique(clone, return_inverse=True)
    rng = np.random.default_rng(0)
    boot_idx = rng.integers(0, len(ucl), (REPS, len(ucl)))
    per_cell = {}

    def score_row(name, P_all, sel=None):
        """Scores over the scored rows, or over the subset sel of them (indices into rows) with its own bootstrap
        over that subset's clones."""
        full = sel is None
        sel = np.arange(len(rows)) if full else np.asarray(sel)
        P = P_all[rows][sel]
        if full:
            per_cell[name] = P
        yy, cl, pl, sfs, mh, ea = y[sel], clone[sel], plug[sel], sf[sel], mhat[sel], early[sel]
        Pf, cov = T.fill_missing(P, floor_row)
        raw = ((Pf - yy) ** 2).sum(1)
        sm = raw - pl
        uc = np.unique(cl)
        bidx = boot_idx if full else np.random.default_rng(0).integers(0, len(uc), (REPS, len(uc)))
        out = dict(tool=name, coverage=float(cov.mean()), cells=int(len(sel)), clones=int(len(uc)))
        out['skill'] = float(clone_skill(sm, sfs, cl))
        _, mm = S.by_clone(sm, cl)
        _, mf = S.by_clone(sfs, cl)
        b = 1 - mm[bidx].mean(1) / mf[bidx].mean(1)
        out['skill_ci95'] = [float(np.quantile(b, 0.025)), float(np.quantile(b, 0.975))]
        out['skill_uncorrected'] = float(clone_skill(raw, raw_f[sel], cl))
        # Section 6: the size-weighted form beside the primary, each clone weighted by its number of later end-state
        # cells instead of counting once.
        nc = S.by_clone(t['n'][sel].astype(float), cl)[1]
        out['skill_size_weighted'] = float(1 - (nc * mm).sum() / (nc * mf).sum())
        out['skill_pooled_correction'] = float(clone_skill(raw - pooled[sel], sf_pool[sel], cl))
        out['skill_correction_x_residual'] = float(clone_skill(raw - RESIDUAL * pl, sf_res[sel], cl))
        if cov.any():
            keep = np.isin(cl, np.unique(cl[cov])) & cov
            out['skill_covered'] = float(clone_skill(sm[keep], sfs[keep], cl[keep]))
            # Gate 3, S7: each clone counts once in every quantity pooled over the covered cells.
            wc = S.clone_weights(cl[cov])
            out['calibration_slope'] = float(S.calibration_slope(P[cov], yy[cov], wc))
            out['calibration_by_fate'] = calibration_by_fate(P[cov], yy[cov], ends, wc)
            if full:                                  # section 5.6: ten bins of equal total weight per fate
                out['reliability'] = {e: c for e, c in zip(ends, S.reliability(P[cov], yy[cov], bins=10, w=wc))}
            out['c_ref'] = float(S.c_ref(P[cov], yy[cov], mh[cov], wc))
            out['S2'] = spearman_macro(P[cov], yy[cov])
            out['c2_early_third'] = c2_block(P, yy, mh, cl, cov & ea)
            out['coverage_early_third'] = float(cov[ea].mean()) if ea.any() else None
            out['neutrophil_or_monocyte'] = neu_mono_block(P, counts[sel], ends, ea, clone=cl)
            if lot_rows is not None:                  # LineageOT's reading beside the reference (section 19)
                both = cov & lot_ok[sel] & heldout[sel]
                if both.sum() >= 10:
                    wb = S.clone_weights(cl[both])
                    out['c_ref_lineageot_heldout'] = float(S.c_ref(P[both], yy[both], lot_rows[sel][both], wb))
                    out['c_ref_heldout'] = float(S.c_ref(P[both], yy[both], mh[both], wb))
                    eb = both & ea
                    if eb.sum() >= 10:
                        out['c2_c_ref_lineageot_heldout'] = float(S.c_ref(P[eb], yy[eb], lot_rows[sel][eb],
                                                                          S.clone_weights(cl[eb])))
        if full:
            out['_per_clone_score'] = mm.tolist()
        return out

    base = base or os.path.join(ROOT, 'results', 'benchmark', 'stageb', 'dryrun', ds)
    n = int(T.manifest(ds)['cells'])
    # LineageOT, the published reference left (section 19), was given the development clones only (the registered
    # half on LARRY, a seed-0 half on CellTag); its cells of those clones are in-sample, so it is scored over the
    # held-out clones' cells only, and the reference trained on clones beside it over the same cells.
    # The dry run's LineageOT folder decides; CellTag's include-check run is read only where no dry run was made
    # (second review, N3), and a LineageOT run that did not finish is tabled with its verdict.
    lot = os.path.join(base, 'lineageot')
    if not os.path.isdir(lot) and ds == 'celltag':
        lot = os.path.join(ROOT, 'results', 'benchmark', 'stageb', 'include', 'lineageot')
    lot_all, lot_verdict = current_shares(lot, os.path.join(lot, 'run_status.json'), ends, n) \
        if os.path.isdir(lot) else (None, 'not run')
    dev_file = DEV_CLONES_EXTENDED[ds] if ds in DEV_CLONES_EXTENDED and t['rule']['min_later'] < 5 else DEV_CLONES[ds]
    with open(dev_file) as fh:
        dev = set(int(c) for c in json.load(fh)['development'])
    heldout = ~np.isin(T.read_obs(ds)['clone'][rows], list(dev))
    lot_rows = lot_all[rows] if lot_all is not None else None
    lot_ok = np.all(np.isfinite(lot_rows), 1) if lot_rows is not None else None
    res = []
    for tool in sorted(os.listdir(base)) if os.path.isdir(base) else []:
        d = os.path.join(base, tool)
        if not os.path.isdir(d) or '_run' in tool or tool in ('perturbed', 'floors', 'lineageot') or \
                tool.startswith('.'):
            continue                                  # floors/ holds the one run that wrote the three floor_* folders
        st = os.path.join(base, 'floors' if tool.startswith('floor_') else tool, 'run_status.json')
        P, verdict = current_shares(d, st, ends, n)
        if P is None:
            res.append(dict(tool=tool, verdict=verdict, coverage=0.0))
            continue
        r = score_row(tool, P)
        r['verdict'] = verdict
        if r['coverage'] == 0:                        # rule 2 as proposed: not finished for the medians
            r['verdict'] = 'finished, no estimate for any scored cell (counts as not finished)'
            for k in ('skill', 'skill_ci95', 'skill_uncorrected', 'skill_pooled_correction',
                      'skill_correction_x_residual'):
                r[k] = None
        res.append(r)
    ref = np.full((n, len(ends)), np.nan)
    ref[rows] = mhat
    r = score_row('reference_trained_on_clones', ref)
    r['verdict'] = 'reference (cross-fitted by clone)'
    res.append(r)
    if lot_all is None:
        res.append(dict(tool='lineageot (reference; held-out clones)', coverage=0.0,
                        verdict=f'{lot_verdict} ({os.path.relpath(lot, ROOT)})'))
    else:
        sel = np.flatnonzero(heldout)
        r = score_row('lineageot (reference; held-out clones)', lot_all, sel)
        r['verdict'] = f'reference, given the development clones only ({os.path.relpath(lot, ROOT)})'
        res.append(r)
        r = score_row('reference_trained_on_clones (held-out clones)', ref, sel)
        r['verdict'] = 'reference, over the same cells as LineageOT'
        res.append(r)
    per_clone = {r['tool']: r.pop('_per_clone_score') for r in res if '_per_clone_score' in r}
    out = dict(dataset=ds, scored_cells=int(len(rows)), scored_clones=int(len(ucl)), ends=ends, rule=t['rule'],
               floor_abundance=floor_row.tolist(), floor_score_mean=float(S.by_clone(sf, clone)[1].mean()),
               rows_with_a_single_cell_stratum=int(np.isnan(S.correction_strata(t['strata_counts'])).sum()),
               plugin_overcorrection=plugin_block(t['strata_counts'], clone, sf),
               early_third=dict(cells=int(early.sum()), clones=int(len(np.unique(clone[early]))),
                                dpt_cut=float(np.quantile(dpt, 1 / 3))),
               heldout_for_lineageot=dict(cells=int(heldout.sum()), clones=int(len(np.unique(clone[heldout])))),
               strata=list(t['strata']), residual=RESIDUAL, results=res)
    with open(os.path.join(base, f'scores{suffix}.json'), 'w') as fh:
        json.dump(out, fh, indent=1)
    np.savez_compressed(os.path.join(base, f'per_clone_scores{suffix}.npz'), clones=ucl,
                        floor=S.by_clone(sf, clone)[1], **{k: np.array(v) for k, v in per_clone.items()})
    np.savez_compressed(os.path.join(base, f'per_cell{suffix}.npz'), rows=rows, clone=clone, y=y, mhat=mhat,
                        early=early, **{f'P__{k}': v for k, v in per_cell.items()})
    lines = [f'# Dry run, {ds}: {len(rows)} scored cells in {len(ucl)} clones (at least {t["rule"]["min_later"]} later '
             f'end-state cells); ends {", ".join(ends)}', '',
             '| Run | Verdict | Coverage | Skill (95% CI) | Skill, covered | Skill, uncorrected | Slope | c_ref | S2 | '
             'C2 early third: c_ref (95% CI), reading |',
             '|---|---|---|---|---|---|---|---|---|---|']
    fmt = lambda v: '-' if v is None or (isinstance(v, float) and not np.isfinite(v)) else f'{v:.3f}'
    for r in res:
        ci = r.get('skill_ci95')
        c2 = r.get('c2_early_third')
        c2s = f"{fmt(c2['c_ref'])} ({c2['c_ref_ci95'][0]:.2f} to {c2['c_ref_ci95'][1]:.2f}), {c2['reading']}" if c2 \
            else '-'
        lines.append(f"| {r['tool']} | {r.get('verdict', '')} | {fmt(r.get('coverage'))} | "
                     f"{fmt(r.get('skill'))}{f' ({ci[0]:.3f} to {ci[1]:.3f})' if ci else ''} | "
                     f"{fmt(r.get('skill_covered'))} | {fmt(r.get('skill_uncorrected'))} | "
                     f"{fmt(r.get('calibration_slope'))} | {fmt(r.get('c_ref'))} | {fmt(r.get('S2'))} | {c2s} |")
    with open(os.path.join(base, f'scores{suffix}.md'), 'w') as fh:
        fh.write('\n'.join(lines) + '\n')
    print('\n'.join(lines))


if __name__ == '__main__':
    args = sys.argv[1:]
    k = b = None
    if '--min-later' in args:
        i = args.index('--min-later')
        k = int(args[i + 1])
        del args[i:i + 2]
    if '--base' in args:                              # another folder of runs (e.g. the native arm's)
        i = args.index('--base')
        b = os.path.abspath(args[i + 1])
        del args[i:i + 2]
    main(args[0], k, b)
