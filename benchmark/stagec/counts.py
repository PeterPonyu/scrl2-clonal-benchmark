"""The counts of draws (plan, section 21): for each kind of repeated run, the smallest number of draws at which the
variation between draws adds less than a quarter to the standard error that the resampling of clones already gives the
dataset-level effect.

The rule. A dataset-level effect estimated from n draws has the standard error sqrt(SE_c^2 + s_d^2 / n): SE_c is the
part from the clones (the standard deviation of the effect over bootstrap resamplings of the clones, the draws held
fixed), s_d the standard deviation of the effect between draws. The variation between draws adds less than a quarter
when sqrt(SE_c^2 + s_d^2 / n) < 1.25 SE_c, that is n > s_d^2 / (0.5625 SE_c^2); the count is the smallest such n.
The count of a kind is the largest over entrants and the two discovery datasets. Few draws estimate s_d loosely (from
three draws, its one-sided 90% upper confidence bound is 3.1 times the estimate), so each count is also given at that
bound (chi-square, draws - 1 degrees of freedom), as a sensitivity: the largest over entrants of point estimates is
already an upward-leaning choice, and the bound would compound it.

The kinds, from the runs of benchmark/stagec/draws_dryrun.sh, draws_more.sh and draws_c3.sh, scored on the cells
scored at the primary minimum of later end-state cells (2). On each side of a comparison the entrant's run is its run at
the defaults, or its remedied run where its own check stopped the defaults on that side (rule 1, as accepted: the
remedies change no number where the defaults succeed; CellRank's direct solver, Palantir's fallback); the record names
the runs.
  - fraction_0.9, fraction_0.5, fraction_0.2: stability, the scale-free change of the shares when that fraction of the
    cells is kept, on the 50 principal components: the mean total-variation distance between the shares of the run
    on all cells and of the run on the kept cells, over the scored cells covered by both, divided by the spread of the
    run on all cells (the mean total-variation distance of its covered scored cells' shares from their mean);
  - c1_ratio: C1's endpoint, the scale-free change at 90% on the 2-D UMAP over that on the principal components,
    pairing the draws of the same seed (the dataset-level effect is the ratio of the means over draws);
  - embedding_seed: the scale-free change between the 2-D UMAP of seed 0 and of seed u (u = 1-4), all cells kept
    (the seed companion of C1);
  - depletion: C3's response index of the depleted end's share, against each entrant's run on all cells, 50% kept of
    the end population (CellTag: Failed and Reprogrammed; LARRY: Monocyte) or of its whole committed branch
    (CellTag: Reprogrammed; LARRY: Monocyte; benchmark/stageb/data/prepare.py, branch); one count for both forms;
  - mixing (LARRY): the response index when the Lin-Kit+ population's cells are kept at 50% and the scored cells are
    the Lin-Kit+Sca1+ population's (prepare.py, mix). Every end population is thinned by the share of its cells that
    population holds, so the reference is p'_k = p_k w_k / sum_j p_j w_j with w_k the kept fraction of end population k
    (for one lineage thinned to f this is f p / (1 - (1 - f) p)), and the index is read on the fate whose reference
    change summed over the scored cells is largest, as a ratio of sums over the cells whose reference change on it
    exceeds 0.01.
The clones' bootstrap (500 resamplings, seed 0, the same resamplings for every quantity of an entrant) recomputes the
mean change and the spread on the resampled clones' cells; for the response index, the ratio of sums.
Settings are not draws: a range over settings does not shrink as settings are added, so the rule fixes no count for
them; counts.json says so.
Writes results/benchmark/stagec/counts.json and prints a table.
Usage  env/matrix/bin/python -I benchmark/stagec/counts.py
"""
import csv
import json
import math
import os
import sys

import numpy as np
from scipy import stats as st

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'benchmark'))
sys.path.insert(0, os.path.join(ROOT, 'benchmark', 'stageb'))
import scores as S  # noqa: E402
import truth as T  # noqa: E402
from score_perturbed import REMEDIED, read_run  # noqa: E402

BOOT = 500
TOOLS = ('cellrank', 'palantir', 'slingshot', 'scrl', 'stemnet', 'fatecompass', 'moscot', 'wot', 'floor_absorption',
         'floor_centroid')
DEPLETE = {'celltag': (('deplete', 'Failed'), ('deplete', 'Reprogrammed'), ('branch', 'Reprogrammed')),
           'larry': (('deplete', 'Monocyte'), ('branch', 'Monocyte'))}
DRAWS = {0.9: range(5), 0.5: range(3), 0.2: range(3)}
SEEDS = range(1, 5)
INFLATION = 1.25                    # the total standard error at most a quarter above the clones' part
UPPER = 0.90                        # one-sided confidence of the upper bound of s_d


def perturbed_dir(ds, tag):
    return os.path.join(ROOT, 'results', 'benchmark', 'stageb', 'dryrun', ds, 'perturbed', tag)


def input_dir(ds, tag):
    return os.path.join(ROOT, 'results', 'benchmark', 'stageb', 'perturbed', ds, tag)


class Entrant:
    """One entrant on one dataset, read at the scored rows (full-data numbering) in any perturbation folder. suffix
    names a run of another seed (_seed<k>, benchmark/stageb/dryrun_perturbed.sh)."""

    def __init__(self, ds, tool, t, n_full, suffix=''):
        self.ds, self.tool, self.t, self.n_full, self.suffix = ds, tool, t, n_full, suffix
        self.runs = {}

    def shares(self, tag):
        """The shares at the scored rows (NaN where a row was not kept or has no estimate), the run's name and verdict:
        the run at the defaults, or the remedied run where the defaults stopped (not finished, or no estimate for any
        kept scored cell); None where neither gives an estimate."""
        if tag in self.runs:
            return self.runs[tag]
        d = perturbed_dir(self.ds, tag)
        out = None
        if os.path.exists(os.path.join(input_dir(self.ds, tag), 'obs.csv')):
            with open(os.path.join(input_dir(self.ds, tag), 'obs.csv'), newline='') as fh:
                fc = np.array([int(r['full_cell']) for r in csv.DictReader(fh)])
            pos = np.full(self.n_full, -1)
            pos[fc] = np.arange(len(fc))
            rows = self.t['rows']
            kept = pos[rows] >= 0
            names = [self.tool + self.suffix] + ([REMEDIED[self.tool] + self.suffix] if self.tool in REMEDIED else [])
            for name in names if kept.any() else []:
                P, verdict = read_run(d, name, self.t['ends'], len(fc))
                if P is not None and np.all(np.isfinite(P[pos[rows][kept]]), 1).any():
                    Q = np.full((len(rows), len(self.t['ends'])), np.nan)
                    Q[kept] = P[pos[rows][kept]]
                    out = dict(P=Q, run=name, verdict=verdict, kept=kept)
                    break
        self.runs[tag] = out
        return out


def weighted_change(F, Q, w):
    """Scale-free change with cell weights w: weighted mean TV(F, Q) over rows covered in both, over the weighted
    spread of F over its covered rows."""
    cf = np.all(np.isfinite(F), 1)
    both = cf & np.all(np.isfinite(Q), 1)
    if not both.any() or w[cf].sum() == 0 or w[both].sum() == 0:
        return np.nan
    mean_row = (w[cf, None] * F[cf]).sum(0) / w[cf].sum()
    spread = (w[cf] * S.tv(F[cf], np.tile(mean_row, (cf.sum(), 1)))).sum() / w[cf].sum()
    if spread <= 1e-6:                      # shares equal for every cell (the abundance floor): not defined
        return np.nan
    return float((w[both] * S.tv(F[both], Q[both])).sum() / w[both].sum() / spread)


def weighted_mixing_response(F, Q, wk, cells, w, clone, min_ref_change=0.01):
    """The mixing ratio's response index (PROTOCOL.md, section 6.3; scores.mixing_response_index) over the rows in
    `cells`, with bootstrap multiplicities w: the signed form, each clone counting once (1 over its cells among those
    the index uses, times its multiplicity, so each copy of a clone drawn twice counts once). The fate is the one with
    the largest clone-weighted sum of absolute reference changes over the covered cells, fixed from the point estimate
    (no multiplicities), as a median's entrants are (section 9)."""
    both = cells & np.all(np.isfinite(F), 1) & np.all(np.isfinite(Q), 1)
    if not both.any():
        return np.nan
    ref = F * wk[None, :]
    ref = ref / ref.sum(1, keepdims=True)
    d_ref = ref - F
    j = int(np.argmax((S.clone_weights(clone[both])[:, None] * np.abs(d_ref[both])).sum(0)))
    use = both & (np.abs(d_ref[:, j]) > min_ref_change)
    if not use.any():
        return np.nan
    ww = w[use] * S.clone_weights(clone[use])
    den = (ww * np.abs(d_ref[use, j])).sum()
    return float((ww * np.sign(d_ref[use, j]) * (Q[use, j] - F[use, j])).sum() / den) if den > 0 else np.nan


def weighted_response(F, Q, j, f, w, clone, min_ref_change=0.01):
    """The response index (PROTOCOL.md, section 6.3; scores.response_index) with bootstrap multiplicities w: the signed
    form, each clone counting once (1 over its cells among those the index uses, times its multiplicity)."""
    both = np.all(np.isfinite(F), 1) & np.all(np.isfinite(Q), 1)
    d_obs = Q[:, j] - F[:, j]
    d_ref = S.abundance_reference(F[:, j], f) - F[:, j]
    use = both & (np.abs(np.nan_to_num(d_ref)) > min_ref_change)
    if not use.any():
        return np.nan
    ww = w[use] * S.clone_weights(clone[use])
    den = (ww * np.abs(d_ref[use])).sum()
    return float((ww * np.sign(d_ref[use]) * d_obs[use]).sum() / den) if den > 0 else np.nan


def coverage(F, q, cells=None):
    """The share of the scored cells kept in the perturbed run (and in `cells`, where given) that are covered in both
    runs (PROTOCOL.md, section 6.1: an entrant enters a median over a perturbation only where it is at least 0.5)."""
    kept = q['kept'] if cells is None else q['kept'] & cells
    both = np.all(np.isfinite(F['P']), 1) & np.all(np.isfinite(q['P']), 1)
    return float(both[kept].mean()) if kept.any() else 0.0


COVERED = 0.5


def clone_weights(clone, reps=BOOT, seed=0):
    """Cell weights of `reps` bootstrap resamplings of the clones (a clone drawn k times weighs its cells k)."""
    u, inv = np.unique(clone, return_inverse=True)
    rng = np.random.default_rng(seed)
    for _ in range(reps):
        yield np.bincount(rng.integers(0, len(u), len(u)), minlength=len(u))[inv].astype(float)


def counts_needed(sd, se, k):
    """The smallest n with sqrt(se^2 + sd^2 / n) < 1.25 se, at the point estimate of sd and at its upper bound."""
    if not (np.isfinite(sd) and np.isfinite(se)) or se <= 0 or k < 2:
        return None, None
    ok = lambda s, n: math.sqrt(se ** 2 + s ** 2 / n) < INFLATION * se

    def n(s):
        m = max(1, math.ceil(s ** 2 / ((INFLATION ** 2 - 1) * se ** 2)))
        while not ok(s, m):
            m += 1
        while m > 1 and ok(s, m - 1):
            m -= 1
        return m
    sd_up = sd * math.sqrt((k - 1) / st.chi2.ppf(1 - UPPER, k - 1))
    return n(sd), n(sd_up)


def summarise(kind, per_draw, boot, effect_of_means, ids=None, cover=None):
    """per_draw: the effect per draw (ids: the draws' names; a draw whose effect is undefined is NaN and left out);
    boot: (reps,) the dataset-level effect under the clones' bootstrap, draws fixed; effect_of_means: the
    dataset-level effect over the draws; cover: each draw's coverage (the function coverage)."""
    raw = dict(_per_draw=np.asarray(per_draw, float), _boot=np.asarray(boot, float),
               _ids=list(ids) if ids is not None else list(range(len(per_draw))))
    per_draw = np.asarray(per_draw, float)
    ok = np.isfinite(per_draw)
    boot = np.asarray(boot, float)
    k = int(ok.sum())
    sd = float(np.std(per_draw[ok], ddof=1)) if k > 1 else float('nan')
    se = float(np.std(boot[np.isfinite(boot)], ddof=1)) if np.isfinite(boot).sum() > 1 else float('nan')
    n_point, n_upper = counts_needed(sd, se, k)
    cover = [round(float(c), 4) for c in cover] if cover is not None else None
    return dict(kind=kind, draws=k, per_draw=[round(float(v), 5) for v in per_draw], effect=effect_of_means,
                sd_between_draws=sd, se_clones=se, boot_not_finite=int((~np.isfinite(boot)).sum()),
                draws_needed=n_point, draws_needed_upper=n_upper, coverage=cover,
                enters_median=bool(k > 0 and (cover is None or np.mean(cover) >= COVERED)), **raw)


INHERITED = {'fraction_0.9': 10, 'fraction_0.5': 10, 'fraction_0.2': 10, 'c1_ratio': 10, 'embedding_seed': 4,
             'depletion': 3, 'mixing': 3, 'own_seed': 4, 'root': 4, 'pseudotime': 1}
SNAPSHOT_MEDIAN = ('cellrank', 'palantir', 'pba', 'fatecompass', 'statot', 'stemnet', 'scrl')
CLAIM1_MEDIAN = ('cellrank', 'palantir', 'pba', 'fatecompass', 'statot')
MEDIAN_SET = {'c1_ratio': CLAIM1_MEDIAN, 'embedding_seed': CLAIM1_MEDIAN}


def kind_key(k):
    return k['kind'] if k['kind'] != 'depletion' else f"depletion ({k['form']}, {k['end']})"


def median_counts(results):
    """Section 23: per kind and dataset, the median entrant's effect (over the entrants of MEDIAN_SET, else the snapshot
    entrants other than Slingshot, that have the draws), its standard deviation between draws (the median over
    entrants taken draw by draw, on draws every one of them has) and its clones' standard error (the median over
    entrants taken in each bootstrap resampling); the count is the smallest n >= 3 that keeps the median's standard
    error within a quarter of the clones' part, never above the inherited count; over datasets, the largest."""
    groups = {}
    for rec in results:
        for k in rec['kinds']:
            base = k['kind']
            if rec['tool'] not in MEDIAN_SET.get(base, SNAPSHOT_MEDIAN) or not k['enters_median']:
                continue
            k = dict(k, _tool=rec['tool'])
            groups.setdefault((kind_key(k), base, rec['dataset']), []).append(k)
    summary = {}
    for (key, base, ds), ks in sorted(groups.items()):
        inh = INHERITED.get(base)
        tr = np.log if base == 'c1_ratio' else (lambda v: v)          # claim 1 reads the log of the median ratio
        common = sorted(set.intersection(*[set(map(str, k['_ids'])) for k in ks]))
        per = []
        for d in common:                    # draw by draw, over the entrants whose effect on that draw is defined
            vals = np.array([tr(k['_per_draw'][list(map(str, k['_ids'])).index(d)]) for k in ks], float)
            per.append(np.median(vals[np.isfinite(vals)]) if np.isfinite(vals).any() else np.nan)
        per = np.asarray(per, float)
        B = np.vstack([tr(k['_boot']) for k in ks])
        boot = np.array([np.median(c[np.isfinite(c)]) if np.isfinite(c).any() else np.nan for c in B.T])
        sd = float(np.std(per[np.isfinite(per)], ddof=1)) if np.isfinite(per).sum() > 1 else float('nan')
        se = float(np.std(boot[np.isfinite(boot)], ddof=1)) if np.isfinite(boot).sum() > 1 else float('nan')
        n_point, _ = counts_needed(sd, se, int(np.isfinite(per).sum()))
        needed = None if n_point is None else min(inh, max(3, n_point))
        v = summary.setdefault(key, dict(inherited=inh, by_dataset={}))
        v['by_dataset'][ds] = dict(entrants=len(ks), tools=[k['_tool'] for k in ks], draws=len(common),
                                   sd_between_draws=sd,
                                   se_clones=se, needed_unbounded=n_point, needed=needed)
    for key, v in summary.items():
        got = [x['needed'] for x in v['by_dataset'].values() if x['needed'] is not None]
        v['count'] = max(got) if got else v['inherited']
        v['lowered'] = v['count'] < v['inherited']
    return summary


def entrant_counts(E, clone):
    """All kinds for one entrant on one dataset."""
    out = []
    W = list(clone_weights(clone))
    ones = np.ones(len(clone))

    def change_kind(kind, ref_tag, tags):
        F = E.shares(ref_tag)
        if F is None:
            return None
        Qs = [(tag, E.shares(tag)) for tag in tags]
        Qs = [(tag, q) for tag, q in Qs if q is not None]
        if len(Qs) < 2:
            return None
        per = [weighted_change(F['P'], q['P'], ones) for _, q in Qs]
        if not np.isfinite(per).any():
            return None
        boot = [np.nanmean([weighted_change(F['P'], q['P'], w) for _, q in Qs]) for w in W]
        rec = summarise(kind, per, boot, float(np.nanmean(per)), ids=[tag for tag, _ in Qs],
                        cover=[coverage(F, q) for _, q in Qs])
        rec['runs'] = {ref_tag: F['run'], **{tag: q['run'] for tag, q in Qs}}
        return rec

    for frac, seeds in DRAWS.items():
        r = change_kind(f'fraction_{frac}', 'full@pca', [f'keep_{frac}_{s}@pca' for s in seeds])
        if r:
            out.append(r)
    # C1: the ratio of the means over draws, the draws paired by seed
    Fp, Fu = E.shares('full@pca'), E.shares('full@umap2')
    if Fp is not None and Fu is not None:
        pairs = [(s, E.shares(f'keep_0.9_{s}@pca'), E.shares(f'keep_0.9_{s}@umap2')) for s in DRAWS[0.9]]
        pairs = [(s, a, b) for s, a, b in pairs if a is not None and b is not None]
        if len(pairs) >= 2:
            cp = np.array([weighted_change(Fp['P'], a['P'], ones) for _, a, _ in pairs])
            cu = np.array([weighted_change(Fu['P'], b['P'], ones) for _, _, b in pairs])
            if np.isfinite(cp).all() and np.isfinite(cu).all():
                boot = []
                for w in W:
                    bp = np.mean([weighted_change(Fp['P'], a['P'], w) for _, a, _ in pairs])
                    bu = np.mean([weighted_change(Fu['P'], b['P'], w) for _, _, b in pairs])
                    boot.append(bu / bp if bp > 0 else np.nan)
                rec = summarise('c1_ratio', cu / cp, boot, float(cu.mean() / cp.mean()), ids=[s for s, _, _ in pairs],
                                cover=[min(coverage(Fp, a), coverage(Fu, b)) for _, a, b in pairs])
                rec['seeds'] = [s for s, _, _ in pairs]
                out.append(rec)
    r = change_kind('embedding_seed', 'full@umap2', [f'full@umap2_{u}' for u in SEEDS])
    if r:
        out.append(r)
    # C3: the response index of the depleted end's share
    F = E.shares('full@pca')
    for form, end in DEPLETE[E.ds] if F is not None else ():
        j = E.t['ends'].index(end)
        draws = []
        for s in range(3):
            tag = f'{form}_{end}_0.5_{s}@pca'
            q = E.shares(tag)
            if q is None:
                continue
            with open(os.path.join(input_dir(E.ds, tag), 'manifest.json')) as fh:
                f = json.load(fh)['end_cells'][end] / float(E.t['end_cells'][j])
            draws.append((tag, q, f))
        if len(draws) >= 2:
            per = [weighted_response(F['P'], q['P'], j, f, ones, clone) for _, q, f in draws]
            boot = [np.nanmean([weighted_response(F['P'], q['P'], j, f, w, clone) for _, q, f in draws])
                    for w in W]
            rec = summarise('depletion', per, boot, float(np.nanmean(per)), ids=[tag for tag, _, _ in draws],
                            cover=[coverage(F, q) for _, q, _ in draws])
            rec.update(form='end cluster only' if form == 'deplete' else 'whole committed branch', end=end,
                       kept_fraction_of_end=[round(f, 4) for _, _, f in draws])
            out.append(rec)
    # C3's mixing ratio (LARRY): the response of the scored population's cells when the other population is thinned
    if F is not None and E.ds == 'larry':
        cohort = T.read_obs('larry')['cohort'][E.t['rows']]
        cells = cohort == 'LSK'
        draws = []
        for s in range(3):
            tag = f'mix_0.5_{s}@pca'
            q = E.shares(tag)
            if q is None:
                continue
            with open(os.path.join(input_dir(E.ds, tag), 'manifest.json')) as fh:
                kept = json.load(fh)['end_cells']
            wk = np.array([kept[e] for e in E.t['ends']], float) / E.t['end_cells']
            draws.append((tag, q, wk))
        if len(draws) >= 2:
            per = [weighted_mixing_response(F['P'], q['P'], wk, cells, ones, clone) for _, q, wk in draws]
            boot = [np.nanmean([weighted_mixing_response(F['P'], q['P'], wk, cells, w, clone)
                                for _, q, wk in draws])
                    for w in W]
            rec = summarise('mixing', per, boot, float(np.nanmean(per)), ids=[tag for tag, _, _ in draws],
                            cover=[coverage(F, q, cells) for _, q, _ in draws])
            rec['kept_fraction_by_end'] = [dict(zip(E.t['ends'], wk.round(4).tolist())) for _, _, wk in draws]
            out.append(rec)
    # The other stability sources, all cells kept (benchmark/stagec/draws_sources.sh): an exercise with two draws each
    # (one for the pseudotime), against the run at the shared defaults; their counts stay the protocol's.
    F = E.shares('full@pca')
    if F is not None:
        for kind, draws in (('own_seed', [(f'seed{k}', Entrant(E.ds, E.tool, E.t, E.n_full, f'_seed{k}')
                                           .shares('full@pca')) for k in (1, 2)]),
                            ('root', [(f'root_{k}', E.shares(f'root_{k}@pca')) for k in (1, 2)]),
                            ('pseudotime', [('palantir', E.shares('pseudotime_palantir@pca'))])):
            Qs = [(i, q) for i, q in draws if q is not None]
            if not Qs:
                continue
            per = [weighted_change(F['P'], q['P'], ones) for _, q in Qs]
            if not np.isfinite(per).any():
                continue
            boot = [np.nanmean([weighted_change(F['P'], q['P'], w) for _, q in Qs]) for w in W]
            out.append(dict(summarise(kind, per, boot, float(np.nanmean(per)), ids=[i for i, _ in Qs],
                                      cover=[coverage(F, q) for _, q in Qs]), source_runs=[q['run'] for _, q in Qs]))
    return out


def main():
    results = []
    for ds in ('celltag', 'larry'):
        t = T.load(ds, T.PRIMARY_MIN_LATER)
        n_full = int(T.manifest(ds)['cells'])
        for tool in TOOLS:
            E = Entrant(ds, tool, t, n_full)
            kinds = entrant_counts(E, t['clone_of_row'])
            if kinds:
                results.append(dict(dataset=ds, tool=tool, kinds=kinds))
    summary = median_counts(results)
    for rec in results:                              # each entrant's standard error at the count used (section 23)
        for k in rec['kinds']:
            key = kind_key(k)
            n = summary.get(key, {}).get('count', INHERITED.get(k['kind']))
            sd, se = k['sd_between_draws'], k['se_clones']
            k['count_used'] = n
            k['se_with_draws_at_count'] = (float(np.sqrt(se ** 2 + sd ** 2 / n)) if n and np.isfinite(sd)
                                           and np.isfinite(se) else None)
    clean = [dict(rec, kinds=[{a: b for a, b in k.items() if not a.startswith('_')} for k in rec['kinds']])
             for rec in results]
    out = dict(rule='plan, section 23: a count is never above the inherited one and may be lowered, to no fewer than '
                    '3, where the effect a claim reads (the median snapshot entrant\'s, per dataset) keeps its '
                    'standard error within a quarter of what the resampling of clones gives it: the smallest n >= 3 '
                    'with sqrt(SE_c^2 + s_d^2 / n) < 1.25 SE_c; each entrant\'s standard error with the variation '
                    'between draws is printed at the count used',
               inherited=INHERITED, median_sets={k: list(v) for k, v in MEDIAN_SET.items()},
               bootstrap=dict(resamplings=BOOT, seed=0, unit='clone'), results=clean, summary=summary)
    path = os.path.join(ROOT, 'results', 'benchmark', 'stagec', 'counts.json')
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, 'w') as fh:
        json.dump(out, fh, indent=1)
    for rec in clean:
        for k in rec['kinds']:
            label = k['kind'] + (f" ({k['form']}, {k['end']})" if 'form' in k else '')
            print(f"{rec['dataset']:8s} {rec['tool']:17s} {label:15s} draws {k['draws']}  effect {k['effect']:.3f}"
                  f"  sd {k['sd_between_draws']:.4f}  se {k['se_clones']:.4f}  needed {k['draws_needed']}"
                  f" (upper {k['draws_needed_upper']})")
    for kind, v in summary.items():
        print(f"{kind}: count {v['count']} (inherited {v['inherited']}); "
              + '; '.join(f"{d}: {x.get('needed')} needed (median of {x.get('entrants')}; s_d {x.get('sd_between_draws')}, "
                          f"SE_c {x.get('se_clones')})" for d, x in v['by_dataset'].items()))

if __name__ == '__main__':
    main()
