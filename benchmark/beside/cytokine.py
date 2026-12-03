"""Item 4 beside the frozen verdicts, round 2 (notes/benchmark/BESIDE_ROUND2_2026-12-01.md): one worked cytokine
example, a table and a figure from the frozen scores of C2 and its media.

**The block, copied.** From results/benchmark/confirm/scores/C2.json's cytokine block (section 9.3;
score.cytokine_block): the media compared and the media left out with why, the pairs, and per entrant and pair its slope
(R_P's pair value), its uncorrected slope, its cells, clones and shared fates, and why where it has none; per entrant
its R_P and the runs the block read. Each copy is checked against the block and, where it holds them, against
results/benchmark/confirm/tables/T9d.tsv (the tables' rounding, tables.fmt_scalar). Each pair's slope is also rebuilt
with score.media_pair from the media's truths and runs and checked against the block.

**The interval of a pair's slope.** Neither the frozen block nor T9d holds an interval: section 9.3 gives each pair's
slope as a point value (and the mean over pairs no interval, the pairs not being independent). It is computed here,
beside, by section 5.7's rule for ratios (the coordinating session's reading of 2026-12-01), over 2,000
bootstrap draws of the clones the slope uses (seed 0), each cell keeping its point weight and counted as often as its
clone is drawn (section 5, as score.claim3_variance draws the response index). A draw whose corrected denominator is not
above 0 has no slope and counts at minus and plus infinity for the two ends (section 5.7's rule for its ratios, whose
denominators may likewise not be above 0; section 5.3's rule, which voids the interval on one such draw, would leave
every pair here without one). At one weight per clone the draw gives the frozen slope, which is checked.

**Per entrant and medium, computed afresh beside.** For each medium with a snapshot (results/benchmark/confirm/inputs/
C2_<medium>_12000) and runs (results/benchmark/staged/real/C2/medium_<medium>/<tool>): the medium's truth (score.truth
with medium=, section 2.5), score.Accuracy with the medium's own reference trained on clones (section 3.3), and each
claim-3 entrant's rule-1 run (score.shares_at) scored there:
- its coverage of the medium's scored cells (section 5.4);
- its skill with its 95% interval (section 5.3);
- its per-fate calibration slope and intercept and the pooled slope (section 5.6);
- its level per fate: the mean share against the mean truth, each clone once (common.levels).
The runs read for the three media in the estimates are checked against the block's.

**Outputs.** C2.json, table.tsv and table.md (one row per entrant and pair, per entrant and medium, and per entrant,
medium and fate), F-cytokine.pdf and .png with F-cytokine.provenance.tsv (benchmark/confirm/plots.py's house style and
record: every mark a value of C2.json here or of the frozen scores, named with its place), figures.md, manifest.json,
summary.md and record.md.

  env/matrix/bin/python -I benchmark/beside/cytokine.py

Writes results/benchmark/beside/round2/cytokine/.
"""
import csv
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common as C  # noqa: E402
import plots as FG  # noqa: E402  (the figures' house style: its palette, rcParams, record and helpers)
import tables as TB  # noqa: E402

SC, S = C.SC, C.S
plt = FG.plt
plt.rcParams.update({'font.family': 'sans-serif', 'font.sans-serif': ['Arial', 'Liberation Sans', 'DejaVu Sans']})
OUT = os.path.join(C.OUT, 'round2', 'cytokine')
DS = SC.CYTOKINE
T9D = os.path.join(SC.CONFIRM, 'tables', 'T9d.tsv')
ENTRANTS = SC.CLAIM23                                  # claim 3's entrants, the block's
PAIR_KEYS = ('slope', 'slope_uncorrected', 'cells', 'clones', 'cells_used', 'clones_used', 'fates', 'why')
TOL_SLOPE = 1e-9                                       # the bootstrap's point against the frozen slope (relative)
# the interval's label, in the coordinating session's words of 2026-12-01
INTERVAL_RULE = 'computed here, beside, by section 5.7\'s rule for ratios'
NO_FROZEN_INTERVAL = 'neither the frozen block nor T9d holds an interval'


def unbounded_everywhere(rec, key):
    """Whether every entrant with a slope on the pair has its interval unbounded at both ends."""
    ivs = [rec['entrants'][t]['pairs'][key].get('interval') or {} for t in ENTRANTS
           if rec['entrants'][t]['pairs'][key]['frozen']['slope'] is not None]
    return bool(ivs) and all(list(iv.get('unbounded') or [False, False]) == [True, True] for iv in ivs)


def slug(medium):
    return medium.replace(' ', '_')


def rel(path):
    return os.path.relpath(path, C.ROOT)


# ---------------------------------------------------------------------------------------------- the block, copied
def block_copy(block):
    """The values the plan reads from the frozen cytokine block, copied: media in and out, pairs, and per entrant its
    R_P, the runs read, and per pair its slope, uncorrected slope, cells, clones, fates, why and the beside slope."""
    out = dict(media_in=list(block['media_in']), media_out=dict(block['media_out']),
               pairs=[list(p) for p in block['pairs']], entrants={})
    for tool, e in block['entrants'].items():
        pairs = {}
        for key, p in e['pairs'].items():
            pairs[key] = {k: p.get(k) for k in PAIR_KEYS}
            pairs[key]['pooled_without_renormalising'] = (p.get('beside') or {}).get('pooled_without_renormalising')
        out['entrants'][tool] = dict(R_P=e.get('R_P'), pairs_with_a_slope=e.get('pairs_with_a_slope'),
                                     runs=dict(e.get('runs') or {}), pairs=pairs)
    return out


def check_copy(copy, block):
    """Every copied value against the block (Mismatch on a difference); returns the number of values checked."""
    n = 0

    def same(where, a, b):
        nonlocal n
        n += 1
        if a != b:
            raise C.Mismatch(f'the cytokine block, {where}: copied {a!r}, the block {b!r}')
    same('media_in', copy['media_in'], list(block['media_in']))
    same('media_out', copy['media_out'], dict(block['media_out']))
    same('pairs', copy['pairs'], [list(p) for p in block['pairs']])
    same('entrants', sorted(copy['entrants']), sorted(block['entrants']))
    for tool, e in copy['entrants'].items():
        b = block['entrants'][tool]
        same(f'{tool} R_P', e['R_P'], b.get('R_P'))
        same(f'{tool} pairs with a slope', e['pairs_with_a_slope'], b.get('pairs_with_a_slope'))
        same(f'{tool} runs', e['runs'], dict(b.get('runs') or {}))
        same(f'{tool} pairs', sorted(e['pairs']), sorted(b['pairs']))
        for key, p in e['pairs'].items():
            for k in PAIR_KEYS:
                same(f'{tool} {key} {k}', p[k], b['pairs'][key].get(k))
            same(f'{tool} {key} pooled_without_renormalising', p['pooled_without_renormalising'],
                 (b['pairs'][key].get('beside') or {}).get('pooled_without_renormalising'))
    return n


def t9d_rows(path=T9D, form='without Watermelon'):
    with open(path, newline='') as fh:
        return [r for r in csv.DictReader(fh, delimiter='\t') if r['form'] == form]


def check_t9d(copy, rows):
    """The copies against T9d's cells where it holds them (claim3_real.R_P: the pairs, the media left out, each
    entrant's R_P and each pair's slope, uncorrected slope, cells, clones, fates, why and the beside slope), in the
    tables' rounding (tables.fmt_scalar). Returns the number of cells checked."""
    by = {(r['part'], r['item']): r for r in rows}
    n = 0

    def same(where, mine, cell):
        nonlocal n
        n += 1
        if mine != cell:
            raise C.Mismatch(f'T9d, {where}: the copy reads {mine!r}, T9d {cell!r}')
    for k, (a, b) in enumerate(copy['pairs'], 1):
        same(f'pair {k}', f'{a}; {b}', by[(f'claim3_real.R_P.pairs #{k}', '')]['(value)'])
    for med, why in copy['media_out'].items():
        same(f'{med} left out', why, by[('claim3_real.R_P.media_out', med)]['(value)'])
    for tool, e in copy['entrants'].items():
        r = by[('claim3_real.R_P.entrants', tool)]
        same(f'{tool} R_P', TB.fmt_scalar(e['R_P']), r['R_P'])
        same(f'{tool} pairs with a slope', TB.fmt_scalar(e['pairs_with_a_slope']), r['pairs_with_a_slope'])
        for key, p in e['pairs'].items():
            r = by[(f'claim3_real.R_P.entrants.pairs.{key}', tool)]
            for k in ('slope', 'slope_uncorrected', 'cells', 'clones', 'why', 'pooled_without_renormalising'):
                same(f'{tool} {key} {k}', TB.fmt_scalar(p[k]), r[k])
            same(f'{tool} {key} fates', '; '.join(p['fates']), r['fates'])
    return n


# ------------------------------------------------------------------------------------ a pair's slope and interval
def slope_terms(ta, tb, Pa, Pb):
    """A pair's slope in per-cell terms, as score.media_pair hands it to scores.cytokine_slope: over the fates both
    media share, each run's rows divided by their sum there (score._footing), the day-2 cells whose clones meet the
    primary minimum there in both media, and of them the cells with an estimate in both runs. Returns (each used
    cell's clone key, w dp.dy, w (|dy|^2 - v_a - v_b)), w the clone weights over the used cells and v section 5.2's
    estimator within each medium's strata over the shared fates; the slope is the sum of the second over the sum of
    the third."""
    shared = [e for e in ta['ends'] if e in tb['ends']]
    ia, ib = [ta['ends'].index(e) for e in shared], [tb['ends'].index(e) for e in shared]
    rows = np.intersect1d(ta['rows'], tb['rows'])
    pos_a = {int(r): i for i, r in enumerate(ta['rows'])}
    pos_b = {int(r): i for i, r in enumerate(tb['rows'])}
    xa, xb = np.array([pos_a[int(r)] for r in rows], int), np.array([pos_b[int(r)] for r in rows], int)
    ca, cb = np.asarray(ta['counts'], float)[xa][:, ia], np.asarray(tb['counts'], float)[xb][:, ib]
    keep = (ca.sum(1) >= SC.PRIMARY) & (cb.sum(1) >= SC.PRIMARY)
    keys = np.asarray(ta['clone_key_of_row'])[xa][keep].astype(str)
    sa = {k: np.asarray(v, float)[xa][keep][:, ia] for k, v in ta['strata_counts'].items()}
    sb = {k: np.asarray(v, float)[xb][keep][:, ib] for k, v in tb['strata_counts'].items()}
    qa = SC._footing(np.asarray(Pa, float)[xa][keep], ia)
    qb = SC._footing(np.asarray(Pb, float)[xb][keep], ib)
    c_a, c_b = ca[keep], cb[keep]
    y_a, y_b = c_a / c_a.sum(1, keepdims=True), c_b / c_b.sum(1, keepdims=True)
    v_a, v_b = S.correction_strata_plugin(sa), S.correction_strata_plugin(sb)
    use = np.all(np.isfinite(qa), 1) & np.all(np.isfinite(qb), 1)
    w = S.clone_weights(keys[use])
    dp, dy = (qb - qa)[use], (y_b - y_a)[use]
    return keys[use], w * (dp * dy).sum(1), w * ((dy * dy).sum(1) - v_a[use] - v_b[use])


def slope_interval(keys, num, den, reps=SC.REPS, seed=0):
    """The slope's 95% percentile interval over `reps` bootstrap draws of the clones it uses (seed 0): each cell keeps
    its point weight and counts as often as its clone is drawn. A draw whose corrected denominator is not above 0 has no
    slope; it is never dropped and counts at minus infinity for the lower end and plus infinity for the upper end
    (section 5.7's rule for its ratios, whose denominators may likewise not be above 0), so an end is finite only while
    at most 49 of the 2,000 draws have no slope. Returns the slope at one weight per clone, the interval (an unbounded
    end None, named in `unbounded`) and the number of draws without a slope."""
    uk, inv = np.unique(np.asarray(keys).astype(str), return_inverse=True)
    nc = len(uk)
    if not nc:
        return dict(slope_at_one_weight=None, ci95=[None, None], unbounded=[False, False], draws=reps,
                    draws_without_a_slope=None, clones=0)
    num_c = np.bincount(inv, weights=num, minlength=nc)
    den_c = np.bincount(inv, weights=den, minlength=nc)
    idx = np.random.default_rng(seed).integers(0, nc, (reps, nc))
    mult = np.zeros((reps, nc))
    np.add.at(mult, (np.repeat(np.arange(reps), nc), idx.ravel()), 1.0)
    nb, db = mult @ num_c, mult @ den_c
    draws = np.where(db > 0, nb / np.where(db > 0, db, 1.0), np.nan)
    lo, hi = S.percentile_interval(draws, 0.95, 'unbounded')
    point = float(num_c.sum() / den_c.sum()) if den_c.sum() > 0 else None
    return dict(slope_at_one_weight=point, ci95=[lo if np.isfinite(lo) else None, hi if np.isfinite(hi) else None],
                unbounded=[bool(np.isinf(lo)), bool(np.isinf(hi))], draws=reps,
                draws_without_a_slope=int(np.isnan(draws).sum()), clones=int(nc))


# ------------------------------------------------------------------------------------------------- the media
def medium_context(med):
    """The medium's truth at the primary minimum, its snapshot and score.Accuracy (the medium's own reference trained
    on clones), or the reason there is none."""
    inputs = os.path.join(SC.PATHS['inputs'], f'{DS}_{slug(med)}_{SC.L}')
    runs = os.path.join(SC.PATHS['runs'], DS, f'medium_{slug(med)}')
    if not os.path.exists(os.path.join(inputs, 'manifest.json')):
        return dict(why='its snapshot is not built')
    if not os.path.isdir(runs):
        return dict(why='no runs')
    t = SC.truth(DS, SC.PRIMARY, medium=med)
    snap = SC.Snapshot(inputs)
    acc = SC.Accuracy(t, snap, SC.reference(t, snap, t['rows']))
    return dict(t=t, snap=snap, acc=acc, inputs=inputs, runs=runs)


KEEP = ('coverage', 'cells', 'clones', 'skill', 'skill_ci95', 'skill_covered', 'calibration_slope',
        'calibration_by_fate')


def score_medium(mc, tool):
    """An entrant's rule-1 run on the medium (score.shares_at) scored there, with its levels per fate."""
    t, acc = mc['t'], mc['acc']
    ch = SC.shares_at(mc['inputs'], mc['runs'], tool, t['rows'], t['ends'])
    row = dict(run=ch['run'], verdict=C.relative(ch['verdict']))
    if ch['P'] is None:
        return row, None
    r = acc.score(ch['P'])
    if r is None:
        return dict(row, note='no estimate for any scored cell (rule 2: no score)'), ch['P']
    row.update({k: r[k] for k in KEEP if k in r})
    row['levels'] = C.levels(acc, ch['P'])
    return row, ch['P']


def compute():
    fz = C.frozen(DS)
    block = fz['cytokine']
    copy = block_copy(block)
    checks = dict(block_copy=check_copy(copy, block), t9d=check_t9d(copy, t9d_rows()), runs=0, slopes=0,
                  slope_at_one_weight=0)
    media, ctx, shares = {}, {}, {}
    for med in SC.MEDIA:
        mc = medium_context(med)
        if 'why' in mc:
            media[med] = dict(why=mc['why'])
            continue
        ctx[med] = mc
        t = mc['t']
        media[med] = dict(in_the_estimates=med in copy['media_in'], left_out=copy['media_out'].get(med),
                          scored_clones=t['scored_clones'], scored_cells=t['scored_cells'], fates=list(t['ends']),
                          floor=dict(zip(mc['acc'].ends, mc['acc'].floor_row.tolist())), entrants={})
        for tool in ENTRANTS:
            row, P = score_medium(mc, tool)
            shares[(med, tool)] = P
            if med in copy['media_in']:
                want = copy['entrants'][tool]['runs'].get(med)
                if row['run'] != want:
                    raise C.Mismatch(f'{DS} {med} {tool}: rule 1 reads {row["run"]!r}, the block read {want!r}')
                checks['runs'] += 1
            media[med]['entrants'][tool] = row
    entrants = {}
    for tool in ENTRANTS:
        pairs = {}
        for a, b in copy['pairs']:
            key = f'{a} | {b}'
            frozen = copy['entrants'][tool]['pairs'][key]
            rec = dict(frozen=frozen)
            Pa, Pb = shares.get((a, tool)), shares.get((b, tool))
            if Pa is None or Pb is None:
                pairs[key] = dict(rec, interval=None, why='no run with an estimate in one of the two media')
                continue
            again = SC.media_pair(ctx[a]['t'], ctx[b]['t'], Pa, Pb)
            for k in ('slope', 'slope_uncorrected', 'cells', 'clones', 'fates', 'why'):
                if again.get(k) != frozen[k]:
                    raise C.Mismatch(f'{tool} {key}: score.media_pair rebuilds {k} {again.get(k)!r}, the block holds '
                                     f'{frozen[k]!r}')
            checks['slopes'] += 1
            iv = slope_interval(*slope_terms(ctx[a]['t'], ctx[b]['t'], Pa, Pb))
            if frozen['slope'] is not None:
                p = iv['slope_at_one_weight']
                if p is None or abs(p - frozen['slope']) > TOL_SLOPE * max(1.0, abs(frozen['slope'])):
                    raise C.Mismatch(f'{tool} {key}: the bootstrap at one weight per clone gives {p!r}, the block '
                                     f"{frozen['slope']!r}")
                checks['slope_at_one_weight'] += 1
            else:
                iv.update(ci95=[None, None], unbounded=[False, False],
                          note=f"no slope (the block: {frozen['why']}), so no interval")
            pairs[key] = dict(rec, interval=iv)
        entrants[tool] = dict(R_P=copy['entrants'][tool]['R_P'], pairs=pairs)
    out = dict(dataset=DS, block=copy, media=media, entrants=entrants, checks=checks,
               slope_interval=dict(rule=f'{INTERVAL_RULE}: 2,000 bootstrap draws of the clones the slope uses (seed '
                                        '0), each cell keeping its point weight; a draw without a slope counts at '
                                        'minus and plus infinity, so an end is unbounded where more than 49 draws have '
                                        'none',
                                   frozen=NO_FROZEN_INTERVAL))
    out['slope_interval']['unbounded_for_every_entrant'] = [f'{a} | {b}' for a, b in copy['pairs']
                                                            if unbounded_everywhere(out, f'{a} | {b}')]
    return out


# ------------------------------------------------------------------------------------------------------ the table
COLS = ('part', 'entrant', 'pair_or_medium', 'fate', 'run', 'cells', 'clones', 'coverage', 'skill', 'skill_ci95',
        'slope', 'slope_ci95', 'slope_uncorrected', 'calibration_slope', 'calibration_intercept', 'mean_share',
        'mean_truth', 'share_minus_truth', 'note')


def table_rows(rec):
    """One row per entrant and pair (the frozen slope and the interval computed here), per entrant and medium
    (coverage, skill, the pooled calibration slope) and per entrant, medium and fate (the per-fate calibration and
    level)."""
    rows = []
    for tool in ENTRANTS:
        for key, p in rec['entrants'][tool]['pairs'].items():
            f, iv = p['frozen'], p.get('interval') or {}
            note = f['why'] or (f"interval: {iv.get('draws_without_a_slope')} of {iv.get('draws')} draws without a "
                                f"slope" if iv.get('draws_without_a_slope') else '')
            rows.append(dict(part='pair', entrant=tool, pair_or_medium=key, fate='; '.join(f['fates']),
                             cells=f['cells'], clones=f['clones'], slope=f['slope'], slope_ci95=ci_text(iv),
                             slope_uncorrected=f['slope_uncorrected'], note=note))
    for med, m in rec['media'].items():
        if 'entrants' not in m:
            continue
        tag = 'in the estimates' if m['in_the_estimates'] else f"left out: {m['left_out']}"
        for tool in ENTRANTS:
            r = m['entrants'][tool]
            rows.append(dict(part='medium', entrant=tool, pair_or_medium=med, run=r.get('run'), cells=r.get('cells'),
                             clones=r.get('clones'), coverage=r.get('coverage'), skill=r.get('skill'),
                             skill_ci95=r.get('skill_ci95'), calibration_slope=r.get('calibration_slope'),
                             note=tag if 'skill' in r else f"{tag}; {r.get('note') or r.get('verdict')}"))
            for fate in m['fates']:
                cal = (r.get('calibration_by_fate') or {}).get(fate) or {}
                lv = (r.get('levels') or {}).get(fate) or {}
                if not cal and not lv:
                    continue
                rows.append(dict(part='fate', entrant=tool, pair_or_medium=med, fate=fate,
                                 calibration_slope=cal.get('slope'), calibration_intercept=cal.get('intercept'),
                                 mean_share=lv.get('share'), mean_truth=lv.get('truth'),
                                 share_minus_truth=lv.get('share_minus_truth')))
    return rows


def ci_text(iv):
    """A slope's interval as text, an unbounded end as −∞ or +∞; '' where it has none."""
    if not iv or not iv.get('ci95'):
        return ''
    (lo, hi), ub = iv['ci95'], iv.get('unbounded') or [False, False]
    if (lo is None and not ub[0]) or (hi is None and not ub[1]):
        return ''
    return f"{'−∞' if ub[0] else f'{lo:+.3g}'} to {'+∞' if ub[1] else f'{hi:+.3g}'}"


def fmt(v):
    if v is None:
        return ''
    if isinstance(v, float):
        return f'{v:.3g}' if np.isfinite(v) else ''
    if isinstance(v, (list, tuple)):
        return '' if len(v) != 2 or v[0] is None or v[1] is None else f'{v[0]:.3g} to {v[1]:.3g}'
    return str(v).replace('\t', ' ').replace('\n', ' ')


def write_table(rows, out):
    with open(os.path.join(out, 'table.tsv'), 'w') as fh:
        fh.write('\t'.join(COLS) + '\n')
        for r in rows:
            fh.write('\t'.join(fmt(r.get(c)) for c in COLS) + '\n')
    parts = (('pair', f'Per entrant and pair of media: the slope (frozen) with its 95% interval ({INTERVAL_RULE}; '
                      f'{NO_FROZEN_INTERVAL})',
              ('entrant', 'pair_or_medium', 'slope', 'slope_ci95', 'slope_uncorrected', 'cells', 'clones', 'note')),
             ('medium', 'Per entrant and medium: coverage, skill and the pooled calibration slope (computed here)',
              ('entrant', 'pair_or_medium', 'run', 'coverage', 'skill', 'skill_ci95', 'calibration_slope', 'note')),
             ('fate', 'Per entrant, medium and fate: the calibration slope and intercept, and the level (each clone '
                      'once; computed here)',
              ('entrant', 'pair_or_medium', 'fate', 'calibration_slope', 'calibration_intercept', 'mean_share',
               'mean_truth', 'share_minus_truth')))
    md = ['# The cytokine example: the table', '',
          f'table.tsv holds every row ({len(rows)} rows, {len(COLS)} columns; "part" says which of the three it is). '
          'Values to three significant digits; C2.json holds them in full.', '']
    for part, title, cols in parts:
        sub = [r for r in rows if r['part'] == part]
        md += [f'## {title}', '', '| ' + ' | '.join(cols) + ' |', '|' + '---|' * len(cols)]
        md += ['| ' + ' | '.join(fmt(r.get(c)).replace('|', '\\|') for c in cols) + ' |' for r in sub] + ['']
    with open(os.path.join(out, 'table.md'), 'w') as fh:
        fh.write('\n'.join(md) + '\n')
    return len(rows), len(COLS)


# ----------------------------------------------------------------------------------------------------- the figure
MEDIUM_STYLE = {'full cocktail': (FG.S1, 'o'), 'G-csf': (FG.S2, 's'), 'M-csf': (FG.S3, 'D'), 'Epo': (FG.MUTED, 'v'),
                'SCF': (FG.MUTED, '^')}
PAIR_MARKERS = ('P', 'h', '*')
# (a) and (d) on symmetric log axes, linear within +-LINTHRESH and logarithmic beyond: the slopes lie within -1 to 1 and
# some intervals reach 10; some fates' calibration slopes reach 50
SYMLOG = dict(a=dict(linthresh=1, ticks=(-1, -0.5, 0, 0.5, 1, 2, 5, 10, 20)),
              d=dict(linthresh=2, ticks=(-2, -1, 0, 1, 2, 5, 10, 20, 50)))


def unbounded_interval(F, panel, series, item, x, iv, src, place, colour):
    """A slope's interval with an end at minus or plus infinity (more than 49 of the 2,000 draws without a slope): a
    dotted line from its finite end, or the panel's foot, to the panel's top, or from its finite end to the foot. Drawn
    once the panel's axis is fixed."""
    ax = F.axes[panel]
    lo, hi = ax.get_ylim()
    (a, b), (ua, ub) = iv['ci95'], iv['unbounded']
    ax.vlines([x], [lo if ua else a], [hi if ub else b], colors=colour, linewidth=0.9, linestyles=':', zorder=3,
              gid=f'interval_unbounded|{series}|{item}')
    F.record(panel, series, item, 'interval, unbounded', x, None, src, place,
             note=f"{'-inf' if ua else f'{a:.4g}'} to {'+inf' if ub else f'{b:.4g}'}: "
                  f"{iv['draws_without_a_slope']} of {iv['draws']} draws without a slope (section 5.7's rule)")


def figure(rec, src, frozen_src):
    """F-cytokine from C2.json here (rec, src) and the frozen scores (frozen_src): five panels over the claim-3
    entrants, one column per entrant, so that an entrant's slopes read down its column beside its coverage, skill,
    calibration and level in each medium."""
    media = [m for m in SC.MEDIA if 'entrants' in rec['media'].get(m, {})]
    pairs = [f'{a} | {b}' for a, b in rec['block']['pairs']]
    F = FG.Figure('F-cytokine', 'One worked cytokine example: each entrant\'s R_P per pair of media beside its '
                                'coverage, skill, calibration and level in each medium',
                  ['(a) The slope of each pair of media is the frozen one (results/benchmark/confirm/scores/C2.json\'s '
                   f'cytokine block; section 9.3). Its 95% interval is {INTERVAL_RULE} ({NO_FROZEN_INTERVAL}): '
                   '2,000 bootstrap draws of the clones the slope uses (seed 0), each cell keeping its point weight; a '
                   'draw without a slope counts at minus and plus infinity, so an end is unbounded (dotted to the '
                   'panel\'s edge) where more than 49 draws have none. Unbounded at both ends for every entrant: '
                   + ('; '.join(rec.get('slope_interval', {}).get('unbounded_for_every_entrant') or []) or 'no pair')
                   + '.',
                   '(b)-(e) Each entrant\'s rule-1 run on each medium\'s snapshot, scored against that medium\'s '
                   'truth (score.truth with the medium, section 2.5): coverage of its scored cells (section 5.4), '
                   'skill with its 95% interval (section 5.3), the calibration slope of each fate (small) and pooled '
                   '(large; section 5.6), and each fate\'s level, the mean share minus the mean truth (each clone '
                   'once).',
                   '(a) and (d) are drawn on symmetric log axes, linear between -1 and 1 in (a) and between -2 and 2 '
                   'in (d), logarithmic beyond; the values are plotted as they are.',
                   'Epo and SCF (grey) enter no estimate: ' + '; '.join(f'{m}, {w}' for m, w in
                                                                         rec['block']['media_out'].items()) + '.',
                   'A cross on a panel\'s foot: no value.'])
    F.fig, axs = plt.subplots(5, 1, figsize=(7.4, 10.6), sharex=True,
                              gridspec_kw=dict(height_ratios=(1.25, 0.8, 1.0, 1.15, 1.0)))
    names = ('a', 'b', 'c', 'd', 'e')
    for k, ax in zip(names, axs):
        F.axes[k] = ax
    n = len(ENTRANTS)
    off_p = {p: (k - (len(pairs) - 1) / 2) * 0.24 for k, p in enumerate(pairs)}
    off_m = {m: (k - (len(media) - 1) / 2) * 0.15 for k, m in enumerate(media)}
    later = []                                         # the unbounded intervals, drawn once (a)'s axis is fixed
    for i, tool in enumerate(ENTRANTS):
        for k, key in enumerate(pairs):
            x = i + off_p[key]
            p = rec['entrants'][tool]['pairs'][key]
            iv = p.get('interval') or {}
            place = ('entrants', tool, 'pairs', key, 'interval', 'ci95')
            if any(iv.get('unbounded') or ()):
                later.append((f'{tool} {key}', x, iv, place))
            elif iv.get('ci95') and None not in iv['ci95']:
                F.interval('a', 'interval (here)', f'{tool} {key}', x, src, place, iv['ci95'], FG.INK2)
            F.point('a', 'slope (frozen)', f'{tool} {key}', x, frozen_src,
                    ('cytokine', 'entrants', tool, 'pairs', key, 'slope'), p['frozen']['slope'], FG.INK,
                    marker=PAIR_MARKERS[k], size=28, note=p['frozen']['why'] or '')
        for med in media:
            x = i + off_m[med]
            colour, marker = MEDIUM_STYLE[med]
            r = rec['media'][med]['entrants'][tool]
            base = ('media', med, 'entrants', tool)
            F.point('b', med, tool, x, src, base + ('coverage',), FG.number(r.get('coverage')), colour, marker,
                    size=16)
            F.interval('c', med, tool, x, src, base + ('skill_ci95',), r.get('skill_ci95'), colour)
            F.point('c', med, tool, x, src, base + ('skill',), FG.number(r.get('skill')), colour, marker, size=16)
            for fate in rec['media'][med]['fates']:
                for panel, place, size, alpha in (('d', base + ('calibration_by_fate', fate, 'slope'), 5, 0.55),
                                                  ('e', base + ('levels', fate, 'share_minus_truth'), 6, 0.7)):
                    v = FG.number(FG.value_at(r, place[len(base):]))
                    if v is None:
                        F.record(panel, med, f'{tool} {fate}', 'no value', x, None, src, place,
                                 note='no run with an estimate, or (d) shares that do not vary in this fate')
                        continue
                    F.axes[panel].scatter([x], [v], s=size, marker=marker, color=colour, alpha=alpha, linewidths=0,
                                          zorder=3, gid=f'fate|{panel}|{med}|{tool}|{fate}')
                    F.record(panel, med, f'{tool} {fate}', 'fate point', x, v, src, place)
            F.point('d', med, f'{tool} pooled', x, src, base + ('calibration_slope',),
                    FG.number(r.get('calibration_slope')), colour, marker, size=20)
    F.line('a', 0, 'slope 0: the shares do not follow the clones\' change (section 9.3)')
    F.line('b', 0.5, 'half of the scored cells covered (section 5.4)')
    F.line('c', 0, 'skill 0: the abundance floor (section 5.3)')
    F.line('d', 1, 'calibration slope 1: the truth follows the share one for one (section 5.6)')
    F.line('e', 0, 'level 0: the mean share equals the mean truth')
    for k, s in SYMLOG.items():                        # the scale set once drawn: vlines' limits are then right
        F.axes[k].set_yscale('symlog', linthresh=s['linthresh'], linscale=1.0)
        lo, hi = F.axes[k].get_ylim()
        ticks = [t for t in s['ticks'] if lo <= t <= hi]
        F.axes[k].set_yticks(ticks)
        F.axes[k].set_yticklabels([f'{t:g}' for t in ticks])
        F.axes[k].yaxis.set_minor_locator(plt.NullLocator())
        F.axes[k].set_ylim(lo, hi)
    for item, x, iv, place in later:
        unbounded_interval(F, 'a', 'interval (here)', item, x, iv, src, place, FG.INK2)
    axs[1].set_ylim(-0.04, 1.06)
    titles = dict(a=f'(a) R_P per pair of media: the slope (frozen) with its 95% interval ({INTERVAL_RULE})',
                  b='(b) coverage of each medium\'s scored cells',
                  c='(c) skill against each medium\'s truth, with its 95% interval',
                  d='(d) calibration slope against each medium\'s truth: each fate (small), pooled (large)',
                  e='(e) level per fate: mean share minus mean truth, each clone once')
    labels = dict(a='slope', b='coverage', c='skill', d='calibration slope', e='share − truth')
    for k, ax in zip(names, axs):
        ax.set_title(titles[k], loc='left', fontsize=7.5)
        ax.set_ylabel(labels[k], fontsize=7)
        ax.tick_params(labelsize=6.5)
        for i in range(n - 1):
            ax.axvline(i + 0.5, color=FG.GRID, linewidth=0.6, zorder=1)
    FG.finish_axes(axs[-1], [FG.short(t) for t in ENTRANTS], rotate=0)
    axs[-1].tick_params(axis='x', labelsize=7)
    for ax in axs:
        ax.grid(axis='x', visible=False)
    handles = ([FG.handle(p, FG.INK, PAIR_MARKERS[k]) for k, p in enumerate(pairs)]
               + [FG.Line2D([], [], color=FG.INK2, linestyle=':', linewidth=0.9, label='an unbounded end (a)')]
               + [FG.handle(m + ('' if rec['media'][m]['in_the_estimates'] else ' (no estimate)'), *MEDIUM_STYLE[m])
                  for m in media] + [FG.handle('no value', FG.MUTED, 'x')])
    F.fig.legend(handles=handles, loc='lower center', ncol=5, bbox_to_anchor=(0.5, 0.0), fontsize=6.5,
                 columnspacing=1.2, handletextpad=0.3)
    F.fig.tight_layout(rect=(0, 0.045, 1, 1), h_pad=0.6)
    return F


# ------------------------------------------------------------------------------------------------------ the record
def draws_text(rec, key):
    """A pair's draws without a slope: the number most entrants share, the others named with theirs."""
    from collections import Counter
    n = {t: (rec['entrants'][t]['pairs'][key].get('interval') or {}).get('draws_without_a_slope') for t in ENTRANTS
         if rec['entrants'][t]['pairs'][key]['frozen']['slope'] is not None}
    if not n:
        return f'{key}: no slope for any entrant'
    mode = Counter(n.values()).most_common(1)[0][0]
    other = [f'{FG.short(t)} {v}' for t, v in n.items() if v != mode]
    none = [FG.short(t) for t in ENTRANTS if t not in n]
    return (f'{key} {mode}' + (f" ({', '.join(other)})" if other else '')
            + (f"; no slope: {', '.join(none)}" if none else ''))


def summary(rec, shape):
    b = rec['block']
    md = ['# One worked cytokine example beside the frozen verdicts (round 2, item 4)', '',
          f"- **The media compared** (the frozen block): {', '.join(b['media_in'])}; pairs "
          f"{'; '.join(' | '.join(p) for p in b['pairs'])}. Left out: " +
          '; '.join(f'{m}, {w}' for m, w in b['media_out'].items()) + '.',
          '- **The slope** of each pair is the frozen one, copied and checked against the block and T9d, and rebuilt '
          f'with score.media_pair. Its 95% interval is {INTERVAL_RULE}: {NO_FROZEN_INTERVAL}.',
          '- **Coverage, skill, calibration and level** per entrant and medium are computed afresh, beside, against '
          'each medium\'s own truth.',
          f'- **Outputs.** table.tsv ({shape[0]} rows, {shape[1]} columns) and table.md; F-cytokine.pdf and .png '
          'with its provenance; C2.json.', '',
          '## R_P per pair of media', '',
          '| entrant | R_P (frozen) | ' + ' | '.join(' \\| '.join(p) for p in b['pairs']) + ' |',
          '|---|---|' + '---|' * len(b['pairs'])]
    for tool in ENTRANTS:
        cells = []
        for a, c in b['pairs']:
            p = rec['entrants'][tool]['pairs'][f'{a} | {c}']
            iv = p.get('interval') or {}
            cells.append(f"{C.fmt(p['frozen']['slope'])} [{ci_text(iv) or 'undefined'}]"
                         if p['frozen']['slope'] is not None else f"— ({p['frozen']['why']})")
        md.append(f"| {tool} | {C.fmt(rec['entrants'][tool]['R_P'])} | " + ' | '.join(cells) + ' |')
    every = [f'{a} | {c}' for a, c in b['pairs'] if unbounded_everywhere(rec, f'{a} | {c}')]
    md += ['', f'Each cell: the frozen slope [its 95% interval, {INTERVAL_RULE}: a draw without a slope counts at −∞ '
           'and +∞, so an end is unbounded where more than 49 of the 2,000 draws have none]. The draws without a '
           'slope, per pair: ' + '; '.join(draws_text(rec, f'{a} | {c}') for a, c in b['pairs']) + '. The clones and '
           'cells of each pair are in the table.', '',
           f"Unbounded at both ends for every entrant with a slope: {'; '.join(every) if every else 'no pair'}.", '',
           '## Per entrant and medium', '',
           'Each cell: coverage; skill [95%]; the pooled calibration slope.', '',
           '| entrant | ' + ' | '.join(m + ('' if rec['media'][m].get('in_the_estimates') else ' (no estimate)')
                                       for m in rec['media'] if 'entrants' in rec['media'][m]) + ' |',
           '|---|' + '---|' * sum('entrants' in m for m in rec['media'].values())]
    for tool in ENTRANTS:
        cells = []
        for med, m in rec['media'].items():
            if 'entrants' not in m:
                continue
            r = m['entrants'][tool]
            cells.append(f"{r['coverage']:.0%}; {C.fmt(r['skill'])} [{C.fmt_ci(r['skill_ci95'])}]; "
                         f"{C.fmt(r.get('calibration_slope'), 2)}" if 'skill' in r else
                         (r.get('note') or r.get('verdict') or '—'))
        md.append(f'| {tool} | ' + ' | '.join(cells) + ' |')
    md += ['', 'Clones and cells per medium: ' + '; '.join(
        f"{med} {m['scored_clones']} clones, {m['scored_cells']} cells, {len(m['fates'])} fates"
        for med, m in rec['media'].items() if 'entrants' in m) + '.', '']
    return '\n'.join(md) + '\n'


def main(argv=()):
    started = C.stamp()
    os.makedirs(OUT, exist_ok=True)
    rec = compute()
    path = os.path.join(OUT, f'{DS}.json')
    C.write_json(path, rec)
    with open(path) as fh:                             # the figure and the table are drawn from the file written
        on_disk = json.load(fh)
    shape = write_table(table_rows(on_disk), OUT)
    frozen_path = os.path.join(C.SCORES, f'{DS}.json')
    F = figure(on_disk, rel(path), rel(frozen_path))
    meta = [dict(label=rel(p), path=rel(p), bytes=os.path.getsize(p), sha256=TB.sha256(p))
            for p in (path, frozen_path, T9D)]
    FG.save([F], OUT, meta)
    with open(os.path.join(OUT, 'summary.md'), 'w') as fh:
        fh.write(summary(on_disk, shape))
    ck = rec['checks']
    with open(os.path.join(OUT, 'record.md'), 'w') as fh:
        fh.write('# Record: one worked cytokine example beside the frozen verdicts (round 2, item 4)\n\n'
                 f'- Code: benchmark/beside/cytokine.py at {C.commit()}.\n'
                 f'- Run: {started} to {C.stamp()}, `env/matrix/bin/python -I benchmark/beside/cytokine.py`.\n'
                 '- Read: the frozen scores of C2 (results/benchmark/confirm/scores/C2.json) and T9d '
                 '(results/benchmark/confirm/tables/T9d.tsv); each medium\'s truth (score.truth with the medium) and '
                 'snapshot (results/benchmark/confirm/inputs/C2_<medium>_12000); the media\'s runs '
                 '(results/benchmark/staged/real/C2/medium_<medium>/); all read only.\n'
                 f"- Checks, all equal: {ck['block_copy']} copied values against the block; {ck['t9d']} against T9d's "
                 f"cells; {ck['runs']} runs read against the block's; {ck['slopes']} pairs' slopes rebuilt with "
                 f"score.media_pair against the block; {ck['slope_at_one_weight']} bootstrap slopes at one weight per "
                 f'clone against the block (within {TOL_SLOPE:g}, relative).\n'
                 f'- Written: C2.json, table.tsv ({shape[0]} rows, {shape[1]} columns), table.md, F-cytokine.pdf, '
                 'F-cytokine.png, F-cytokine.provenance.tsv, figures.md, manifest.json, summary.md and this record.\n')
    return on_disk


if __name__ == '__main__':
    main(sys.argv[1:])
