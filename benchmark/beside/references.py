"""Item 2 beside the frozen verdicts (notes/benchmark/BESIDE_2026-12-01.md): the references of section 3.3 that the
matrix never ran on the confirmation data, scored; and two flags.

**The runs** (installed code, LEDGER 2026-12-01), in results/benchmark/beside/references/runs/<id>/:
- benchmark/stageb/floors.py, on the twelve snapshots with clones;
- LineageOT's two steps, on tier 1 and C7.

**How they are scored,** with the scorer's own functions (score.rows_with_verdict):
- the three floors over every scored cell (the abundance floor's skill is 0 by construction, a check);
- LineageOT over the cells of the clones outside its development half (section 2.6), beside the reference trained on
  clones over the same cells (section 3.3);
- LineageOT minus that reference, paired over the same bootstrap draws of clones;
- section 3.3's last clause: each claim entrant's section 5.7 quantities over those cells' earliest third, with
  LineageOT's shares in place of the reference trained on clones, beside the same against that reference.

A run whose record is not yet a result (score.result_yet: for example stopped at a scheduling cap below 32 GiB) is
tabled with its reason and has no score.

**The flags,** read from the runs the matrix made; nothing is run.
- **Not probabilities.** Every run at the defaults (both arms), the grid's settings on C2, C3 and C5, and the runs
  above, whose rows as stored at the scored cells hold:
  - a value below 0;
  - a value above 1 + 1e-3;
  - or, among the rows with an estimate (finite, and not zero for every end: deviation 7), a sum off 1 by more than
    1e-3 (float32's rounding of a sum, about 1e-6, is not a flag).

  Each is tabled with the rows' count and range, whether the scorer used that run for its entrant, and its skill with
  those rows divided by their sum (where the sum is above 0) beside the frozen skill.
- **Low coverage.** Every entrant's row in the frozen scores that covers under half of the scored cells, with:
  - its skill, its cells without an estimate filled with the floor's shares (section 5.4);
  - its skill over the covered cells.

  env/matrix/bin/python -I benchmark/beside/references.py [ids...]    (default: every dataset with clones)

Writes results/benchmark/beside/references/: <id>.json, flags.json, summary.md and record.md.
"""
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common as C  # noqa: E402

SC, S = C.SC, C.S
OUT = os.path.join(C.OUT, 'references')
RUNS = os.path.join(OUT, 'runs')
FLOORS = ('floor_abundance', 'floor_centroid', 'floor_absorption')
LINEAGEOT = 'lineageot'
LOT_DATASETS = C.TIER1 + C.BESIDE_TIER1                 # the snapshots whose cells carry consecutive sampling days
EPS_SUM, EPS_VAL = 1e-3, 1e-3                        # above float32's rounding of a sum (CellRank's rows: about 1e-6)


def row_or_reason(acc, runs, inputs, name, sel=None):
    """score.rows_with_verdict's row of one run, or its reason where its record is not yet a result."""
    try:
        res = SC.rows_with_verdict(acc, runs, inputs, [name], {name: sel} if sel is not None else None)
    except SC.ScorerError as e:
        return dict(verdict=C.relative(f'not a result: {e}'))
    return res[name]


def dataset(ds):
    ctx = C.setup(ds)
    acc, t, inputs, man = ctx['acc'], ctx['t'], ctx['inputs'], ctx['man']
    fz = C.frozen(ds)
    runs = os.path.join(RUNS, ds)
    rec = dict(dataset=ds, name=ctx['name'], tier=man['tier'], scored_cells=int(len(t['rows'])),
               scored_clones=int(len(acc.ucl)), ends=list(acc.ends), floors={}, checks=0)
    for nm in FLOORS:
        rec['floors'][nm] = row_or_reason(acc, runs, inputs, nm)
    ab = rec['floors']['floor_abundance'].get('skill')
    if ab is None or abs(ab) > 1e-9:
        raise C.Mismatch(f'{ds}: the abundance floor run scores {ab!r}, not 0')
    rec['checks'] += 1
    ref = acc.score(acc.mhat)
    ref.pop('_per_clone_score', None)
    C.check_skill(f'{ds}: the reference trained on clones', ref['skill'],
                  fz['min2']['rows']['reference trained on clones']['skill'])
    rec['checks'] += 1
    rec['reference'] = {k: ref[k] for k in ('skill', 'skill_ci95', 'coverage')}
    for nm in ('floor_centroid', 'floor_absorption'):
        P = SC.shares_at(inputs, runs, nm, t['rows'], t['ends'])['P']
        if P is not None:
            rec['floors'][nm]['minus_reference'] = C.paired_difference(acc, P, acc.mhat)
    if ds in LOT_DATASETS:
        dev = SC.development_half(man['short'], t['clone_key_of_row'])
        held = np.flatnonzero(~np.isin(t['clone_key_of_row'], sorted(dev)))
        r2 = acc.score(acc.mhat, held)
        r2.pop('_per_clone_score', None)
        C.check_skill(f'{ds}: the reference over the held-out clones', r2['skill'],
                      fz['min2']['rows']['reference trained on clones (held-out clones)']['skill'])
        rec['checks'] += 1
        lot = row_or_reason(acc, runs, inputs, LINEAGEOT, held)
        rec['lineageot'] = dict(held_out_cells=int(len(held)), held_out_clones=int(len(np.unique(acc.clone[held]))),
                                development_clones=int(len(dev)), run=lot,
                                reference_same_cells={k: r2[k] for k in ('skill', 'skill_ci95', 'coverage')})
        if 'skill' in lot:
            P = SC.shares_at(inputs, runs, LINEAGEOT, t['rows'], t['ends'])['P']
            rec['lineageot']['minus_reference'] = C.paired_difference(acc, P, acc.mhat, held)
            rec['lineageot']['c_ref_against_lineageot'] = c_ref_beside(ctx, P, held)
    else:
        rec['lineageot'] = dict(not_applicable='tier 1b: clone-mates share one sample, so no pair of sampling days '
                                               'exists for LineageOT\'s couplings')
    return rec, ctx


HALF = 0.5          # section 5.4: a quantity over cells covered below half is reported and enters no verdict


def c2_brief(block, covered):
    """The section 5.7 quantities kept beside (c_ref and Cov(reference, y) with their intervals, the reading), the
    share covered of the held-out earliest third, and, where a value is empty, why."""
    out = dict(covered_share=covered, below_half=bool(covered < HALF))
    if block is None:
        return dict(out, why='fewer than 10 covered cells in the held-out earliest third (score.c2_block_text)')
    keep = ('cells', 'clones', 'c_ref', 'c_ref_ci95', 'cov_my', 'cov_my_ci95', 'reading')
    out.update({k: block[k] for k in keep if k in block})
    if not np.isfinite(block.get('c_ref', np.nan)):
        out['why'] = (f"c_ref undefined: Cov(reference, y) is {block.get('cov_my'):.3g}, not above 0, over "
                      f"{block.get('cells')} cells")
    return out


def c_ref_beside(ctx, L, held):
    """Section 3.3's last clause: over LineageOT's held-out cells, each claim entrant's section 5.7 quantities with
    LineageOT's shares in place of the reference trained on clones (score.c2_block_text), beside the same quantities
    against that reference over the same cells. The cells are the dataset's earliest third (its tertile cut of the
    diffusion pseudotime over all its scored cells, score.Accuracy.early) restricted to the held-out cells; a cell
    without LineageOT's shares is left out of both, so that the two read the same cells. The entrant's run is rule 1's
    (score.shares_at). Section 5.4's half rule is applied as a label: a value over cells covered below half is
    reported and would enter no verdict (none of these enters one)."""
    acc, t, inputs = ctx['acc'], ctx['t'], ctx['inputs']
    L = np.asarray(L, float)
    has_l = np.all(np.isfinite(L), 1)
    early = acc.early[held]
    out = dict(_cells=dict(held_out_earliest_third=int(early.sum()),
                           lineageot_covered_share=float(has_l[held][early].mean()) if early.any() else None))
    for tl in SC.CLAIM23:
        ch = SC.shares_at(inputs, ctx['timed'], tl, t['rows'], t['ends'])
        if ch['P'] is None:
            out[tl] = dict(verdict=C.relative(ch['verdict']), why='no run with an estimate (rule 2)')
            continue
        P = np.array(ch['P'], float)
        P[~has_l] = np.nan                              # the cells LineageOT gives no shares leave both readings
        Ph = P[held]
        cov = float(np.all(np.isfinite(Ph[early]), 1).mean()) if early.any() else 0.0
        a = SC.c2_block_text(Ph, acc.y[held], L[held], acc.clone[held], early)
        b = SC.c2_block_text(Ph, acc.y[held], acc.mhat[held], acc.clone[held], early)
        out[tl] = dict(run=ch['run'], against_lineageot=c2_brief(a, cov), against_the_reference=c2_brief(b, cov))
    return out


def used_runs(fz):
    """Every run the frozen scores read at the primary minimum, by its folder: {('defaults' | 'grid', run name): [what
    read it]}. The matched and native arms' runs (rule 1's choice); the grid's rows, each setting's run (the defaults'
    rows read the runs at the defaults, the other settings the grid's folder), which feed each entrant's range; and
    the tuned setting's row among them."""
    out = {}

    def add(name, label):
        where = 'grid' if SC.split_setting(name)[1] else 'defaults'
        out.setdefault((where, name), []).append(label)
    m = fz.get('min2') or {}
    for arm, key in (('matched', 'entrants'), ('native', 'native')):
        for tl, r in (m.get(key) or {}).items():
            if r.get('run'):
                add(r['run'], f'{arm} {tl}')
    grid = fz.get('grid') or {}
    tuned = {tl: (x or {}).get('setting') for tl, x in ((grid.get('tuned') or {}) if isinstance(grid.get('tuned'), dict)
                                                         else {}).items()}
    for tl, rows in (grid.get('rows') or {}).items():
        for r in rows:
            if r.get('run') and r.get('scores'):
                add(r['run'], f"grid {tl} {r['setting']}" + (' (tuned)' if tuned.get(tl) == r['setting'] else ''))
    return out


def frozen_grid_skill(fz, name):
    """The frozen grid row's skill of a run the grid read (None where no row reads it)."""
    for rows in ((fz.get('grid') or {}).get('rows') or {}).values():
        for r in rows:
            if r.get('run') == name and r.get('scores'):
                return r['scores'].get('skill')
    return None


def probability_flags(ds, ctx, extra_folders=()):
    """Every run in the dataset's folders whose rows as stored at the scored cells are not probabilities."""
    acc, inputs, t = ctx['acc'], ctx['inputs'], ctx['t']
    fz = C.frozen(ds)
    used = used_runs(fz)
    folders = [('defaults', ctx['timed'])] + ([('grid', ctx['grid'])] if ds in C.GRID else []) + list(extra_folders)
    out = []
    for where, folder in folders:
        if not os.path.isdir(folder):
            continue
        for name in SC.run_folders(folder):
            d = os.path.join(folder, name)
            try:
                P, _ = SC._read_shares_as_stored(d, acc.ends, acc.snap.n)
            except (OSError, ValueError, KeyError):
                continue                                    # no shares: not finished, or no estimate written
            if P is None:
                continue
            X = P[acc.r]
            fin = np.all(np.isfinite(X), 1)
            zero = fin & np.all(X == 0, 1)
            est = fin & ~zero
            s = np.where(est, np.nansum(X, 1), np.nan)
            neg = np.isfinite(X) & (X < 0)
            above = np.isfinite(X) & (X > 1 + EPS_VAL)
            off = est & (np.abs(s - 1) > EPS_SUM)
            if not (neg.any() or above.any() or off.any()):
                continue
            rec = dict(where=where, run=name, rows_scored=int(len(X)), rows_with_estimate=int(est.sum()),
                       rows_sum_off_1=int(off.sum()), rows_with_value_below_0=int(neg.any(1).sum()),
                       rows_with_value_above_1=int(above.any(1).sum()),
                       sum_range_of_off_rows=([float(np.nanmin(s[off])), float(np.nanmax(s[off]))] if off.any()
                                              else None),
                       min_value=float(np.nanmin(X[fin])) if fin.any() else None,
                       max_value=float(np.nanmax(X[fin])) if fin.any() else None,
                       used_by_the_scorer=used.get((where, name)))
            if rec['used_by_the_scorer']:
                ch = SC.shares_at(inputs, folder, name, t['rows'], t['ends'])
                if ch.get('P') is not None:
                    Q = np.array(ch['P'], float)
                    sums = Q.sum(1)
                    fix = np.isfinite(sums) & (sums > 0) & (np.abs(sums - 1) > EPS_SUM)
                    Q[fix] = Q[fix] / sums[fix, None]
                    a = acc.score(ch['P'])
                    b = acc.score(Q)
                    if where == 'grid' or any(u.startswith('grid') for u in rec['used_by_the_scorer']):
                        g = frozen_grid_skill(fz, name)
                        if g is not None:                     # the grid's row read this run: the same skill
                            C.check_skill(f'{ds}: the grid row of {name}', None if a is None else a['skill'], g)
                    rec['skill_as_scored'] = None if a is None else a['skill']
                    rec['skill_rows_divided_by_their_sum'] = None if b is None else b['skill']
            out.append(rec)
    return out


def coverage_flags(ds):
    """Every entrant's row in the frozen scores (primary minimum, both arms) covering under half of the scored cells,
    and every entrant whose chosen run gives no estimate for any scored cell (covered 0%: rule 2, no score)."""
    fz = C.frozen(ds)
    out = []
    m = fz.get('min2') or {}
    for arm, key in (('matched', 'entrants'), ('native', 'native')):
        for tl, r in (m.get(key) or {}).items():
            row = r.get('row') or {}
            cov = row.get('coverage')
            if cov is not None and cov < 0.5:
                out.append(dict(arm=arm, entrant=tl, run=r.get('run'), coverage=cov, skill=row.get('skill'),
                                skill_ci95=row.get('skill_ci95'), skill_covered=row.get('skill_covered')))
            elif not row and 'no estimate for any scored cell' in str(r.get('verdict') or r.get('verdicts') or ''):
                out.append(dict(arm=arm, entrant=tl, run=r.get('run'), coverage=0.0, skill=None, skill_ci95=None,
                                skill_covered=None, note='no estimate for any scored cell: no score (rule 2)'))
    return out


def summary(recs, flags):
    md = ['# The references of section 3.3 on the confirmation data, and two flags (item 2)', '',
          'Beside the frozen verdicts; the matrix never ran these references on the confirmation data.',
          '',
          '- **Skill.** Section 5.3\'s, at the primary minimum.',
          '- **The floors.** They read no clone and are scored over every scored cell.',
          '- **LineageOT.** It is given the clones of section 2.6\'s development half and scored over the other '
          'clones\' cells, beside the reference trained on clones over the same cells.',
          '- **The differences.** Each is paired over the same 2,000 bootstrap draws of clones.', '',
          '## The floors and the reference', '',
          '| dataset | clones | nearest centroid | undirected absorption | reference trained on clones |',
          '|---|---|---|---|---|']
    for r in recs:
        cells = []
        for nm in ('floor_centroid', 'floor_absorption'):
            f = r['floors'][nm]
            cells.append(f"{C.fmt(f.get('skill'))} [{C.fmt_ci(f.get('skill_ci95'))}]" if 'skill' in f
                         else f.get('verdict', '—'))
        md.append(f"| {r['dataset']} {r['name']} | {r['scored_clones']} | {cells[0]} | {cells[1]} | "
                  f"{C.fmt(r['reference']['skill'])} [{C.fmt_ci(r['reference']['skill_ci95'])}] |")
    md += ['', 'Coverage of the undirected absorption (cells that reach no end cell on the undirected graph have no '
           'estimate, filled with the floor\'s shares):', '']
    md.append(', '.join(f"{r['dataset']} {r['floors']['floor_absorption'].get('coverage', float('nan')):.0%}"
                        for r in recs))
    md += ['', '## LineageOT on its held-out clones', '',
           '| dataset | held-out clones (cells) | LineageOT | reference, same cells | LineageOT − reference |',
           '|---|---|---|---|---|']
    for r in recs:
        lo = r['lineageot']
        if 'not_applicable' in lo:
            continue
        run = lo['run']
        a = (f"{C.fmt(run['skill'])} [{C.fmt_ci(run['skill_ci95'])}]; {run['coverage']:.0%} covered" if 'skill' in run
             else C.relative(run.get('verdict', '—')))
        d = lo.get('minus_reference')
        md.append(f"| {r['dataset']} {r['name']} | {lo['held_out_clones']} ({lo['held_out_cells']}) | {a} | "
                  f"{C.fmt(lo['reference_same_cells']['skill'])} "
                  f"[{C.fmt_ci(lo['reference_same_cells']['skill_ci95'])}] | "
                  f"{(C.fmt(d['difference']) + ' [' + C.fmt_ci(d['ci95']) + ']') if d else '—'} |")
    md += ['', '### Section 5.7\'s c_ref against LineageOT, over its held-out cells', '',
           'The cells: the dataset\'s earliest third (the tertile cut of the diffusion pseudotime over all its scored '
           'cells) restricted to LineageOT\'s held-out cells; a cell without LineageOT\'s shares leaves both readings. '
           'Each cell of the table: c_ref [95%], Cov(reference, y) [95%], the reading; the reference is LineageOT in '
           'the '
           'first column and the reference trained on clones in the second, over the same cells. "covered" is the '
           'entrant\'s share of those cells with an estimate; below half, section 5.4\'s rule is applied as a label '
           '(reported, it would enter no verdict; none of these enters one). An empty value says why.', '']
    for r in recs:
        cr = (r['lineageot'] or {}).get('c_ref_against_lineageot')
        if not cr:
            continue
        cells0 = cr.get('_cells') or {}
        md += [f"**{r['dataset']} {r['name']}**: {cells0.get('held_out_earliest_third')} held-out cells in the "
               f"earliest third; LineageOT covers {C.pct(cells0.get('lineageot_covered_share'))}", '',
               '| entrant | covered | against LineageOT | against the reference |', '|---|---|---|---|']
        for tl, x in cr.items():
            if tl.startswith('_'):
                continue
            if 'run' not in x:
                md.append(f"| {tl} | — | {x.get('why')} | {x.get('why')} |")
                continue
            cov = x['against_lineageot']['covered_share']
            cells = []
            for k in ('against_lineageot', 'against_the_reference'):
                b = x[k]
                if 'c_ref' not in b or b.get('why'):
                    cells.append(b.get('why', '—'))
                    continue
                cells.append(f"{C.fmt(b.get('c_ref'))} [{C.fmt_ci(b.get('c_ref_ci95'))}]; Cov "
                             f"{b.get('cov_my'):.3g} [{C.fmt_ci(b.get('cov_my_ci95'), 3, 'g')}]; {b.get('reading')}")
            md.append(f"| {tl} | {C.pct(cov)}{' (below half)' if cov < 0.5 else ''} | " + ' | '.join(cells) + ' |')
        md.append('')
    md += ['', 'Tier 1b has no LineageOT run: its clone-mates share one sample, so no pair of sampling days exists.',
           '', '## Flag: rows that are not probabilities', '',
           'Rows as stored at the scored cells: a value below 0 or above 1.001, or a sum off 1 by more than 0.001 '
           '(float32\'s rounding is not counted). A row zero for every end is a cell without an estimate (deviation 7) '
           'and is not counted either.', '',
           '| dataset | where | run | rows off 1 / with an estimate | sums of those rows | below 0 | above 1 | '
           'used by the scorer | skill as scored | rows divided by their sum |',
           '|---|---|---|---|---|---|---|---|---|---|']
    for ds, fl in flags['not_probabilities'].items():
        for f in fl:
            rng = f['sum_range_of_off_rows']
            md.append(f"| {ds} | {f['where']} | {f['run']} | {f['rows_sum_off_1']} / {f['rows_with_estimate']} | "
                      f"{('%.4g to %.4g' % tuple(rng)) if rng else '—'} | {f['rows_with_value_below_0']} | "
                      f"{f['rows_with_value_above_1']} | "
                      f"{'; '.join(f['used_by_the_scorer']) if f['used_by_the_scorer'] else 'no'} | "
                      f"{C.fmt(f.get('skill_as_scored'))} | {C.fmt(f.get('skill_rows_divided_by_their_sum'))} |")
    md += ['', '## Flag: entrants covering under half of the scored cells', '',
           'A cell without an estimate receives the floor\'s shares (section 5.4), so a low coverage pulls the skill '
           'towards 0. A run with no estimate for any scored cell (covered 0%) has no score (rule 2).', '',
           '| dataset | arm | entrant | run | covered | skill (filled) | skill over covered cells |',
           '|---|---|---|---|---|---|---|']
    for ds, fl in flags['low_coverage'].items():
        for f in fl:
            md.append(f"| {ds} | {f['arm']} | {f['entrant']} | {f['run'] or '—'} | {f['coverage']:.1%} | "
                      f"{C.fmt(f['skill'])} | {C.fmt(f['skill_covered'])} |")
    return '\n'.join(md) + '\n'


def main(ids):
    started = C.stamp()
    recs, flags = [], dict(not_probabilities={}, low_coverage={})
    for ds in ids:
        rec, ctx = dataset(ds)
        recs.append(rec)
        C.write_json(os.path.join(OUT, f'{ds}.json'), rec)
        flags['not_probabilities'][ds] = probability_flags(ds, ctx, [('references', os.path.join(RUNS, ds))])
        flags['low_coverage'][ds] = coverage_flags(ds)
        print(f'{C.stamp()} {ds}: written', flush=True)
    C.write_json(os.path.join(OUT, 'flags.json'), flags)
    with open(os.path.join(OUT, 'summary.md'), 'w') as fh:
        fh.write(summary(recs, flags))
    checks = sum(r['checks'] for r in recs)
    with open(os.path.join(OUT, 'record.md'), 'w') as fh:
        fh.write('# Record: item 2 beside the frozen verdicts\n\n'
                 f'- Code: benchmark/beside/references.py at {C.commit()}.\n'
                 f'- Run: {started} to {C.stamp()}, `env/matrix/bin/python -I benchmark/beside/references.py '
                 f"{' '.join(ids)}`.\n"
                 '- The runs it scores: results/benchmark/beside/references/runs/<id>/ (benchmark/stageb/floors.py; '
                 'LineageOT\'s run.py and fates.py), made on master with installed code (LEDGER, 2026-12-01).\n'
                 '- Read: the truth of each dataset at L, its snapshot, those runs, the runs at the defaults and the '
                 'grid\'s runs (as stored, for the first flag), the frozen scores, all read only.\n'
                 f'- Checks: {checks} (the abundance floor\'s run scores 0; the reference, over every scored cell and '
                 'over the held-out clones, equals the frozen scores).\n'
                 f'- Written: {len(recs)} files <id>.json, flags.json, summary.md and this record.\n')
    return recs, flags


if __name__ == '__main__':
    main(sys.argv[1:] or list(C.WITH_CLONES))
