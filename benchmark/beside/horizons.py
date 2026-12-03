"""Item 1 beside the frozen verdicts, round 2 (notes/benchmark/BESIDE_ROUND2_2026-12-01.md): matched forecast
horizons.

**Which readouts target one time.** Section 3.7 lets the time tier's readouts target the last time point (moscot's
masses pulled from the end populations there, Waddington-OT's fate matrix to it, PRESCIENT's endpoints labelled by the
end cells observed there). The clonal truth of section 4 pools every later time point. LineageOT, given its development
clones, reads the same couplings and stands beside them, over its held-out clones.

**The last-time truth** (truth_at): score.truth with the clone's end-state cells at the last time point alone, over the
fates at L; the correction for sampling noise within that time point's strata alone (section 5.2). With every later time
point it is score.truth's own truth (benchmark/tests/test_beside_round2.py), and each run checks it again.

**The clones.** The scored clones that meet the primary minimum (section 4: 2 later end-state cells) at the last time
point alone, a subset of the scored clones. Over them, for every entrant's rule-1 run (score.shares_at; section 8.3):
- the skill against the pooled truth (section 5.3);
- the skill against the last-time truth;
- the last-time skill minus the pooled skill, paired over the same 2,000 bootstrap draws of those clones (seed 0), each
  truth with its own floor score (the floor's shares are the snapshot's end populations either way). A draw in which
  either floor score is not above 0 voids the interval (section 5.3's rule).

**The datasets.** Those whose scored clones have end-state cells at two or more later time points: C1 (days 9 and 16),
C2 (4 and 6), C4 (12 and 21) and C8 (10 and 17). C7 is read and set aside where its design has one later time point.

**The check.** The pooled skill over every scored clone, for every entrant and the reference trained on clones, is
rebuilt with score.Accuracy and checked against the frozen scores (results/benchmark/confirm/scores/<id>.json) before
anything is written (common.check_skill). Over the last-time clones, the pooled and the last-time skills computed here
are checked against score.Accuracy.score's over the same cells.

  env/matrix/bin/python -I benchmark/beside/horizons.py [ids...]    (default: C1 C2 C4 C8 C7)

Writes results/benchmark/beside/round2/horizons/: <id>.json, summary.md and record.md.
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common as C  # noqa: E402
import constant as K  # noqa: E402

SC, S = C.SC, C.S
OUT = os.path.join(C.OUT, 'round2', 'horizons')
LOT_RUNS = os.path.join(C.OUT, 'references', 'runs')
LINEAGEOT = 'lineageot'
IDS = ('C1', 'C2', 'C4', 'C8', 'C7')
TIME_TIER = ('moscot', 'wot', 'prescient')          # section 3.7: the readouts that target the last time point
# section 3.7's output rules, as the plan tables them (notes/benchmark/BESIDE_ROUND2_2026-12-01.md, item 1)
READOUTS = (('The tool\'s own probabilities, as returned', 'CellRank, Palantir, PBA, STEMNET'),
            ('The tool\'s own probabilities, divided by their sum over the given ends',
             'FateCompass, StationaryOT, moscot, Waddington-OT'),
            ('A quantity that is not a probability, converted by the harness',
             'Slingshot (curve weights summed per end, then divided by their sum); scRL (cell values divided by their '
             'sum); PRESCIENT (simulated endpoints labelled by their nearest end cells)'))


def truth_at(ds, days=None, minimum=SC.PRIMARY, inputs=None):
    """score.truth (benchmark/confirm/score.py) with the clone's later end-state cells taken at the time points `days`
    alone (None: every later time point, which is score.truth's own truth). The snapshot is checked as score.truth
    checks it (score.snapshot_checks), and every scored clone keeps the primary minimum over every later time point,
    as score.truth requires (TruthError otherwise). Section 4's truth over the given time points: the composition of
    the clone's end-state cells there over the fates at L; the rows are the snapshot's scored cells whose clones have
    at least `minimum` such cells, a subset of score.truth's rows; the strata of section 5.2's correction are the given
    time points' strata alone. Returns score.truth's layout, with `days` beside (the time points used)."""
    name = SC.NAME_OF.get(ds, ds)
    m = SC.reading(name)
    if m['tier'] == '2' or not m.get('later_days'):
        raise SC.TruthError(f"{ds}: no later time points (tier {m['tier']})")
    if m.get('stratum_column') is None:
        raise SC.TruthError(f'{ds}: meta.py names no stratum (section 14)')
    later = sorted(float(d) for d in m['later_days'])
    days = later if days is None else sorted(float(d) for d in days)
    if not days or not set(days) <= set(later):
        raise ValueError(f'{ds}: the time points {days} are not among its later time points {later}')
    held = SC.SNAP.dataset_set_aside(m)                  # the dataset's set-aside, decided once (section 2.6)
    if inputs is None:
        inputs = os.path.join(SC.PATHS['inputs'], f'{ds}_{SC.L}')
    man, obs = SC.read_manifest(inputs), SC.read_obs(inputs)
    checks = SC.snapshot_checks(m, obs, man, held)
    fates = list(man['ends'])
    key = SC.SNAP.clone_key(m).astype(str)
    cid, keys = SC.clone_ids(key)
    end_all = m['end_of'](m['label']).astype(str)
    _, late = SC.SNAP.masks(m, fates)                    # later end-state cells over the fates
    _, late_any = SC.SNAP.masks(m)                       # over every end state
    late, late_any = late & (cid >= 0), late_any & (cid >= 0)
    at = np.isin(np.asarray(m['day'], float), days)
    K_ = len(fates)

    def counts_of(mask):
        E = np.zeros((len(keys), K_))
        for j, e in enumerate(fates):
            np.add.at(E[:, j], cid[mask & (end_all == e)], 1)
        return E
    full = obs['full_cell'].to_numpy().astype(int)
    cells = full[obs['scored'].to_numpy()]
    n_all = counts_of(late)[cid[cells]].sum(1)
    if (n_all < SC.PRIMARY).any():
        raise SC.TruthError(f'{ds}: {int((n_all < SC.PRIMARY).sum())} scored cells whose clones have fewer than '
                            f'{SC.PRIMARY} later cells over the fates (section 2.5; the loader stops on this)')
    late_at, other = late & at, late_any & ~late & at
    E = counts_of(late_at)
    rows = cells[E[cid[cells]].sum(1) >= minimum]
    c = cid[rows]
    counts = E[c]
    sk = np.char.add(np.char.add(np.asarray(m['day']).astype(str), '|'), np.asarray(m['stratum']).astype(str))
    strata = {str(s): counts_of(late_at & (sk == s))[c] for s in np.unique(sk[late_at])}
    per_clone = np.bincount(cid[other], minlength=len(keys))
    uc = np.unique(c)
    out = dict(dataset=ds, name=name, medium=None, tier=m['tier'], ends=fates, rows=rows, counts=counts,
               n=counts.sum(1), clone_of_row=c, clone_key_of_row=keys[c], strata_counts=strata,
               strata=('time point', m['stratum_column']), scored_cells=int(len(rows)), scored_clones=int(len(uc)),
               rule=dict(minimum=int(minimum), over='the fates at L',
                         later='the later time points' if days == later else f'the time points {days} alone'),
               checks=checks, inputs=inputs,
               not_fates=dict(ends=list(man.get('not_fates', [])), clones=int((per_clone[uc] > 0).sum()),
                              cells=int(per_clone[uc].sum()),
                              by_end={e: int(np.bincount(cid[other & (end_all == e)], minlength=len(keys))[uc].sum())
                                      for e in man.get('not_fates', [])}),
               days=days)
    if name in SC.DESIGN_WEIGHTS:                        # section 2.5's stated sampling design, as score.truth
        w = np.array([SC.DESIGN_WEIGHTS[name].get(e, 1.0) for e in fates])
        out['weighted_counts'] = counts * w[None, :]
        out['design_weights'] = {e: float(x) for e, x in zip(fates, w)}
    return out


def same_truth(a, b):
    """The keys of b (score.truth's) whose values differ in a; [] where a reproduces b exactly."""
    bad = []
    for k, v in b.items():
        x = a.get(k)
        if isinstance(v, np.ndarray):
            same = isinstance(x, np.ndarray) and x.shape == v.shape and bool(np.array_equal(x, v))
        elif k == 'strata_counts':
            same = (isinstance(x, dict) and sorted(x) == sorted(v)
                    and all(np.array_equal(np.asarray(x[s]), np.asarray(v[s])) for s in v))
        else:
            same = x == v
        if not same:
            bad.append(k)
    return bad


def later_cells_by_day(ds, t):
    """The scored clones' later end-state cells over the fates at each later time point, summed over the clones."""
    m = SC.reading(SC.NAME_OF.get(ds, ds))
    cid, _ = SC.clone_ids(SC.SNAP.clone_key(m).astype(str))
    _, late = SC.SNAP.masks(m, t['ends'])
    sel = late & (cid >= 0) & np.isin(cid, np.unique(t['clone_of_row']))
    d, n = np.unique(np.asarray(m['day'], float)[sel], return_counts=True)
    return {f'{x:g}': int(k) for x, k in zip(d, n)}


def two_truths(a, b):
    """The skill against truth a and against truth b over the same cells, and b's minus a's, each with its 95%
    percentile interval over the same bootstrap draws of clones (section 5.3; an undefined draw voids the interval).
    a, b: common.per_row_scores of the same shares over the same cells, each against its own truth and floor score."""
    ua, ma = S.by_clone(a['sm'], a['cl'])
    _, fa = S.by_clone(a['sf'], a['cl'])
    ub, mb = S.by_clone(b['sm'], b['cl'])
    _, fb = S.by_clone(b['sf'], b['cl'])
    if not (np.array_equal(ua, ub) and np.array_equal(a['bidx'], b['bidx'])):
        raise C.Mismatch('the two truths are not over the same clones and the same draws')
    bidx = a['bidx']

    def skills(mm, mf):
        point = float(1 - mm.mean() / mf.mean()) if mf.mean() > 0 else float('nan')
        den = mf[bidx].mean(1)
        return point, np.where(den > 0, 1 - mm[bidx].mean(1) / np.where(den > 0, den, 1.0), np.nan)
    pa, da = skills(ma, fa)
    pb, db = skills(mb, fb)
    lo, hi = S.percentile_interval(db - da, 0.95, 'void')
    diff = dict(difference=pb - pa, ci95=[float(lo), float(hi)], above_zero=bool(np.isfinite(lo) and lo > 0),
                below_zero=bool(np.isfinite(hi) and hi < 0))
    return dict(a=dict(skill=pa, ci95=list(S.percentile_interval(da, 0.95, 'void'))),
                b=dict(skill=pb, ci95=list(S.percentile_interval(db, 0.95, 'void'))), b_minus_a=diff,
                clones=int(len(ua)), cells=int(len(a['sel'])), coverage=float(a['cov'].mean()))


def check_close(where, mine, scorer, tol=1e-12):
    """A value computed here against score.Accuracy.score's over the same cells (both NaN, or equal within tol)."""
    a, b = np.asarray(mine, float), np.asarray(scorer, float)
    if a.shape != b.shape or not np.allclose(a, b, rtol=0, atol=tol, equal_nan=True):
        raise C.Mismatch(f'{where}: computed here {mine!r}, score.Accuracy.score {scorer!r}')


def horizon(acc_p, acc_l, P, sel, sub=None, where=''):
    """One run's three values over the last-time clones. P: the run's shares at the pooled truth's rows; sel: the
    position of each last-time row among them; sub: a subset of the last-time rows (indices into them; None for
    all). Each skill and interval is checked against score.Accuracy.score's own over the same cells."""
    P = np.asarray(P, float)
    P_l = P[sel]                                         # the same shares at the last-time truth's rows
    sel_p = sel if sub is None else sel[sub]
    r = two_truths(C.per_row_scores(acc_p, P, sel_p), C.per_row_scores(acc_l, P_l, sub))
    sp, sl = acc_p.score(P, sel_p), acc_l.score(P_l, sub)
    check_close(f'{where}: the pooled skill over the last-time clones', [r['a']['skill']] + r['a']['ci95'],
                [sp['skill']] + list(sp['skill_ci95']))
    check_close(f'{where}: the last-time skill', [r['b']['skill']] + r['b']['ci95'],
                [sl['skill']] + list(sl['skill_ci95']))
    return dict(coverage=r['coverage'], cells=r['cells'], clones=r['clones'], pooled=r['a'], last_time=r['b'],
                last_minus_pooled=r['b_minus_a'])


def dataset(ds):
    name = SC.NAME_OF[ds]
    m = SC.reading(name)
    ctx = C.setup(ds)
    acc, tp, inputs, snap = ctx['acc'], ctx['tp'], ctx['inputs'], ctx['snap']
    days = later_cells_by_day(ds, tp)
    rec = dict(dataset=ds, name=name, tier=ctx['man']['tier'], later_time_points=[f'{float(d):g}' for d in
                                                                                    m['later_days']],
               later_cells_of_the_scored_clones_by_time_point=days, scored_clones=int(len(acc.ucl)),
               scored_cells=int(len(tp['rows'])), ends=list(acc.ends), checks=dict(frozen=0, scorer=0))
    if len(days) < 2:
        rec['set_aside'] = (f"its scored clones' later end-state cells lie at one time point ({', '.join(days)}): "
                            'no last-time truth apart from the pooled one')
        return rec
    fz = C.frozen(ds)
    again = truth_at(ds, inputs=inputs)                  # every later time point: score.truth's own truth
    bad = same_truth(again, tp)
    if bad:
        raise C.Mismatch(f'{ds}: truth_at over every later time point differs from score.truth in {bad}')
    rec['checks']['scorer'] += 1
    ref = acc.score(acc.mhat)
    C.check_skill(f'{ds}: the reference trained on clones', ref['skill'],
                  fz['min2']['rows']['reference trained on clones']['skill'])
    rec['checks']['frozen'] += 1
    last = max(float(d) for d in m['later_days'])
    tl = truth_at(ds, [last], inputs=inputs)
    at = {int(r): i for i, r in enumerate(tp['rows'])}
    if any(int(r) not in at for r in tl['rows']):
        raise C.Mismatch(f'{ds}: a last-time row that is not a scored cell')
    sel = np.array([at[int(r)] for r in tl['rows']], int)
    if not np.array_equal(np.asarray(tp['clone_key_of_row'])[sel], np.asarray(tl['clone_key_of_row'])):
        raise C.Mismatch(f'{ds}: a last-time row with another clone than in the pooled truth')
    acc_l = SC.Accuracy(tl, snap, SC.reference(tp, snap, tl['rows']))
    rec['last_time'] = dict(time_point=f'{last:g}', minimum=SC.PRIMARY, clones=int(len(acc_l.ucl)),
                            cells=int(len(tl['rows'])), strata=sorted(tl['strata_counts']),
                            floor=dict(zip(acc.ends, acc.floor_row.tolist())),
                            floor_score_mean=dict(pooled=float(S.by_clone(acc.sf[sel], acc.clone[sel])[1].mean()),
                                                  last_time=float(S.by_clone(acc_l.sf, acc_l.clone)[1].mean())))
    rec['entrants'] = {}
    for tool in SC.ENTRANTS:
        ch = SC.shares_at(inputs, ctx['timed'], tool, tp['rows'], tp['ends'])
        full = acc.score(ch['P']) if ch['P'] is not None else None
        C.check_skill(f'{ds}: {tool}, every scored clone', None if full is None else full['skill'],
                      K.frozen_skill(fz, SC.PRIMARY, 'matched', tool))
        rec['checks']['frozen'] += 1
        row = dict(run=ch['run'], verdict=C.relative(ch['verdict']), time_tier=tool in TIME_TIER)
        if full is not None:
            row['pooled_every_scored_clone'] = dict(skill=full['skill'], ci95=full['skill_ci95'],
                                                    coverage=full['coverage'])
            row.update(horizon(acc, acc_l, ch['P'], sel, where=f'{ds}: {tool}'))
            rec['checks']['scorer'] += 2
        rec['entrants'][tool] = row
    rec['lineageot_beside'] = lineageot_beside(ds, ctx, acc_l, tl, sel, rec)
    return rec


def lineageot_beside(ds, ctx, acc_l, tl, sel, rec):
    """LineageOT beside the time tier: over its held-out clones (section 2.6's other half; section 3.3) among the
    last-time clones, its run's pooled and last-time skills and their difference, as for the entrants."""
    acc, tp, inputs = ctx['acc'], ctx['tp'], ctx['inputs']
    dev = SC.development_half(ctx['man']['short'], tp['clone_key_of_row'])
    held_l = np.flatnonzero(~np.isin(np.asarray(tl['clone_key_of_row']), sorted(dev)))
    out = dict(development_clones=int(len(dev)), held_out_last_time_clones=int(len(np.unique(acc_l.clone[held_l]))),
               held_out_last_time_cells=int(len(held_l)))
    try:
        ch = SC.shares_at(inputs, os.path.join(LOT_RUNS, ds), LINEAGEOT, tp['rows'], tp['ends'])
    except SC.ScorerError as e:
        return dict(out, verdict=C.relative(f'not a result: {e}'))
    out.update(run=ch['run'], verdict=C.relative(ch['verdict']))
    if ch['P'] is None or not len(held_l):
        return out
    out.update(horizon(acc, acc_l, ch['P'], sel, held_l, f'{ds}: LineageOT'))
    rec['checks']['scorer'] += 2
    return out


def cell(x):
    return f"{C.fmt(x['skill'])} [{C.fmt_ci(x['ci95'])}]"


def summary(recs):
    md = ['# Matched forecast horizons beside the frozen verdicts (round 2, item 1)', '',
          'The clonal truth pools every later time point (section 4). Beside it, each entrant is scored against the '
          'last-time-only composition: the clone\'s end-state cells at the last time point alone, the correction for '
          'sampling noise within that time point\'s strata (section 5.2).', '',
          '- **Clones.** The scored clones that meet the primary minimum (2 later end-state cells) at the last time '
          'point alone.',
          '- **Values.** Over those clones, each entrant\'s rule-1 run against the pooled truth and against the '
          'last-time truth, each truth with its own floor score; the floor\'s shares are the snapshot\'s end '
          'populations either way.',
          '- **The difference.** Last-time minus pooled, paired over the same 2,000 bootstrap draws of those clones '
          '(seed 0), with its 95% percentile interval; an undefined draw voids it (section 5.3).',
          '- **The check.** The pooled skill over every scored clone equals the frozen scores for every entrant and '
          'the reference trained on clones.',
          '- **Time tier.** Marked * (moscot, Waddington-OT, PRESCIENT): section 3.7 lets their readouts target the '
          'last time point.', '']
    for r in recs:
        md += [f"## {r['dataset']} {r['name']}", '']
        days = ', '.join(f"day {d}: {n}" for d, n in r['later_cells_of_the_scored_clones_by_time_point'].items())
        md.append(f"Later end-state cells of its {r['scored_clones']} scored clones, over the fates: {days}.")
        if 'set_aside' in r:
            md += ['', f"Set aside: {r['set_aside']}.", '']
            continue
        lt = r['last_time']
        md += ['', f"Last time point: day {lt['time_point']}. {lt['clones']} of the {r['scored_clones']} scored "
               f"clones ({lt['cells']} of {r['scored_cells']} cells) meet the primary minimum there. The floor's mean "
               f"corrected score over them: {lt['floor_score_mean']['pooled']:.4f} against the pooled truth, "
               f"{lt['floor_score_mean']['last_time']:.4f} against the last-time truth.", '',
               '| entrant | covered | pooled truth [95%] | last-time truth [95%] | last − pooled [95%] | '
               'pooled, every scored clone (frozen) |', '|---|---|---|---|---|---|']
        for tool, x in r['entrants'].items():
            star = '*' if x['time_tier'] else ''
            if 'pooled' not in x:
                md.append(f"| {tool}{star} | — | {x['verdict']} | | | |")
                continue
            d = x['last_minus_pooled']
            md.append(f"| {tool}{star} | {x['coverage']:.0%} | {cell(x['pooled'])} | {cell(x['last_time'])} | "
                      f"{C.fmt(d['difference'])} [{C.fmt_ci(d['ci95'])}] | "
                      f"{C.fmt(x['pooled_every_scored_clone']['skill'])} |")
        lo = r['lineageot_beside']
        if 'pooled' in lo:
            d = lo['last_minus_pooled']
            md += ['', f"Beside: LineageOT over its {lo['clones']} held-out clones among them ({lo['cells']} cells): "
                   f"pooled {cell(lo['pooled'])}, last-time {cell(lo['last_time'])}, last − pooled "
                   f"{C.fmt(d['difference'])} [{C.fmt_ci(d['ci95'])}]."]
        else:
            md += ['', f"Beside: LineageOT: {lo.get('verdict', 'no held-out clone among them')}."]
        md.append('')
    md += ['## The readouts (section 3.7)', '', 'Which readouts are converted by the harness, from section 3.7\'s '
           'text (the plan\'s table).', '', '| kind | entrants |', '|---|---|']
    md += [f'| {k} | {e} |' for k, e in READOUTS]
    return '\n'.join(md) + '\n'


def main(ids):
    started = C.stamp()
    recs = []
    for ds in ids:
        rec = dataset(ds)
        recs.append(rec)
        C.write_json(os.path.join(OUT, f'{ds}.json'), rec)
        print(f'{C.stamp()} {ds}: written', flush=True)
    with open(os.path.join(OUT, 'summary.md'), 'w') as fh:
        fh.write(summary(recs))
    frozen = sum(r['checks']['frozen'] for r in recs)
    scorer = sum(r['checks']['scorer'] for r in recs)
    with open(os.path.join(OUT, 'record.md'), 'w') as fh:
        fh.write('# Record: matched forecast horizons beside the frozen verdicts (round 2, item 1)\n\n'
                 f'- Code: benchmark/beside/horizons.py at {C.commit()}.\n'
                 f'- Run: {started} to {C.stamp()}, `env/matrix/bin/python -I benchmark/beside/horizons.py '
                 f"{' '.join(ids)}`.\n"
                 '- Read: the truth of each dataset at L (score.truth, and truth_at here), its snapshot, the runs at '
                 'the defaults (results/benchmark/staged/timed/<id>/), LineageOT\'s runs (results/benchmark/beside/'
                 'references/runs/<id>/) and the frozen scores (results/benchmark/confirm/scores/<id>.json), all read '
                 'only.\n'
                 f'- Checks: {frozen} rebuilt skills over every scored clone against the frozen scores, all equal '
                 f'within {C.TOL:g}; {scorer} against the scorer\'s own functions (truth_at over every later time '
                 'point equals score.truth; each skill and interval computed here equals score.Accuracy.score\'s over '
                 'the same cells), all equal.\n'
                 f"- Written: {len(recs)} files <id>.json, summary.md and this record.\n")
    return recs


if __name__ == '__main__':
    main(sys.argv[1:] or list(IDS))
