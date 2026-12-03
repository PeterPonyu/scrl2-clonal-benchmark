"""Item 1 beside the frozen verdicts (notes/benchmark/BESIDE_2026-12-01.md): a clone-mean constant, cross-fitted on
the reference's folds.

**The constant.** The reference trained on clones has five folds (common.folds_of: truth.clone_reference's draw over
the primary minimum's clones). For each fold, the constant is the mean composition of the other folds' clones:
- each clone counts once, its composition the mean truth of its scored cells;
- every scored cell of the held-out fold gets that mean.

It reads no expression, so it marks what the fates' levels in the clones alone give. It sits beside the floor (the
snapshot's end populations) and the reference (cell state). Like the reference, it reads the training clones' outcomes:
it is a reference trained on clones, never an entrant.

**What is reported,** per dataset of tiers 1 and 1b (C7 beside), at the primary minimum and at 5:
- the constant's scores (score.Accuracy.score);
- beside them, the in-sample constant's skill: the clones' mean over all of them, as the review's +0.145 on C4 was
  computed;
- the reference's skill minus the constant's;
- each entrant's skill minus the constant's, in the matched arm, the native arm and, on C2, C3 and C5, the frozen
  tuned setting. Each difference is paired over the scorer's own bootstrap draws of clones (common.paired_difference);
- coverage;
- per fate:
  - each run's level: its mean share against the mean truth over its covered cells, each clone once;
  - the calibration slope the scores hold;
  - the floor's shares and the clones' mean composition.

Every rebuilt skill that the frozen scores hold is checked against them before anything is written
(common.check_skill).

  env/matrix/bin/python -I benchmark/beside/constant.py [ids...]    (default: every dataset with clones)

Writes results/benchmark/beside/constant/: <id>.json, summary.md and record.md.
"""
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common as C  # noqa: E402

SC, S = C.SC, C.S
OUT = os.path.join(C.OUT, 'constant')
ARMS = ('matched', 'native', 'tuned')


def clone_compositions(t):
    """Each scored clone's composition (the mean truth of its scored cells) by clone key, in sorted key order."""
    y = t['counts'] / t['counts'].sum(1, keepdims=True)
    keys = np.asarray(t['clone_key_of_row']).astype(str)
    K, inv = np.unique(keys, return_inverse=True)
    Y = np.zeros((len(K), y.shape[1]))
    np.add.at(Y, inv, y)
    Y /= np.bincount(inv, minlength=len(K))[:, None]
    return K, Y


def constant_shares(tp, t, folds=5, seed=0):
    """The cross-fitted constant at t's rows, the in-sample constant there (the mean over t's own clones, each once),
    and each fold's constant. The folds are the reference's, drawn over the primary minimum's clones (tp); t's rows may
    be the primary's or those at 5."""
    f = C.folds_of(tp['clone_of_row'], folds, seed)
    keys_p = np.asarray(tp['clone_key_of_row']).astype(str)
    fold_of = {}
    for k, q in zip(keys_p, f):
        if fold_of.setdefault(k, q) != q:
            raise ValueError(f'clone {k} in two folds')
    K, Y = clone_compositions(tp)
    F = np.array([fold_of[k] for k in K])
    const = {int(q): Y[F != q].mean(0) for q in range(folds)}
    rows_keys = np.asarray(t['clone_key_of_row']).astype(str)
    missing = sorted(set(rows_keys) - set(fold_of))
    if missing:
        raise ValueError(f'{len(missing)} clones at these rows are not scored at the primary minimum')
    P = np.stack([const[fold_of[k]] for k in rows_keys])
    _, Yt = clone_compositions(t)                      # in-sample: the clones scored at t's own minimum
    inside = np.tile(Yt.mean(0), (len(rows_keys), 1))
    return P, inside, const


def runs_of(ctx):
    """shares_at's choice (rule 1) for every entrant in the matched arm, the native arm, and on the grid's datasets
    the frozen tuned setting (grid_tuned.json; a tuned setting that is the tool's default is its matched run)."""
    rows, ends, inputs = ctx['t']['rows'], ctx['t']['ends'], ctx['inputs']
    out = {}
    for tl in SC.ENTRANTS:
        out[('matched', tl)] = SC.shares_at(inputs, ctx['timed'], tl, rows, ends)
    for tl in SC.NATIVE:
        out[('native', tl)] = SC.shares_at(inputs, ctx['timed'], tl + '_native', rows, ends)
    if ctx['ds'] in C.GRID and ctx['minimum'] == SC.PRIMARY:
        with open(SC.GRID_TUNED) as fh:
            tuned = json.load(fh)['tuned']
        for tl in SC.ENTRANTS:
            sid = (tuned.get(tl) or {}).get('setting')
            if sid is None:
                continue
            if sid in SC.GRID_IDS.get(tl, ()):
                out[('tuned', tl)] = dict(SC.shares_at(inputs, ctx['grid'], f'{tl}_{sid}', rows, ends), setting=sid)
            else:
                out[('tuned', tl)] = dict(out[('matched', tl)], setting=sid,
                                          note="the tuned setting is the tool's default: its matched run")
    return out


def frozen_skill(fz, minimum, arm, tl):
    """The frozen scores' skill of an entrant's row (None where rule 2 left it without one)."""
    block = fz.get(f'min{minimum}') or {}
    if arm == 'tuned':                             # the grid's rows hold their scores under 'scores'
        rec = ((fz.get('grid') or {}).get('tuned') or {}).get(tl) or {}
        return ((rec.get('row') or {}).get('scores') or {}).get('skill')
    rec = (block.get('entrants' if arm == 'matched' else 'native') or {}).get(tl) or {}
    return (rec.get('row') or {}).get('skill')


def score_block(acc, P, sel=None):
    r = acc.score(P, sel)
    if r is None:
        return None
    r.pop('_per_clone_score', None)
    keep = ('coverage', 'cells', 'clones', 'skill', 'skill_ci95', 'skill_covered', 'skill_uncorrected',
            'calibration_slope', 'calibration_by_fate')
    return {k: r[k] for k in keep if k in r}


def dataset(ds, minimum):
    ctx = C.setup(ds, minimum)
    acc, t, tp = ctx['acc'], ctx['t'], ctx['tp']
    fz = C.frozen(ds)
    if not len(t['rows']):
        return dict(dataset=ds, minimum=minimum, note='no scored cell at this minimum')
    checks = 0
    P, inside, const = constant_shares(tp, t)
    rec = dict(dataset=ds, name=ctx['name'], tier=ctx['man']['tier'], minimum=minimum,
               scored_cells=int(len(t['rows'])), scored_clones=int(len(acc.ucl)), ends=list(acc.ends),
               floor=dict(zip(acc.ends, acc.floor_row.tolist())))
    K, Y = clone_compositions(t)
    rec['clones_mean_composition'] = dict(zip(acc.ends, Y.mean(0).tolist()))
    sc_const = score_block(acc, P)
    for k in ('calibration_slope', 'calibration_by_fate'):    # a constant has no spread within a fold: no slope
        sc_const.pop(k, None)
    rec['constant'] = dict(per_fold={str(q): dict(zip(acc.ends, v.tolist())) for q, v in const.items()},
                           scores=sc_const, levels=C.levels(acc, P),
                           note='no calibration slope: the constant does not vary within a fold')
    rec['constant_in_sample'] = dict(shares=dict(zip(acc.ends, inside[0].tolist())),
                                     skill=score_block(acc, inside)['skill'])
    ref = score_block(acc, acc.mhat)
    frozen_ref = ((fz.get(f'min{minimum}') or {}).get('rows') or {}).get('reference trained on clones', {})
    C.check_skill(f'{ds} min{minimum}: the reference trained on clones', ref['skill'], frozen_ref.get('skill'))
    checks += 1
    rec['reference'] = dict(**ref, minus_constant=C.paired_difference(acc, acc.mhat, P), levels=C.levels(acc, acc.mhat))
    rec['runs'] = {a: {} for a in ARMS}
    for (arm, tl), ch in runs_of(ctx).items():
        row = dict(run=ch.get('run'), verdict=ch.get('verdict'))
        for k in ('setting', 'note'):
            if k in ch:
                row[k] = ch[k]
        sc = score_block(acc, ch['P']) if ch.get('P') is not None else None
        C.check_skill(f'{ds} min{minimum}: {arm} {tl}', None if sc is None else sc['skill'],
                      frozen_skill(fz, minimum, arm, tl))
        checks += 1
        if sc is not None:
            row.update(sc)
            row['minus_constant'] = C.paired_difference(acc, ch['P'], P)
            row['levels'] = C.levels(acc, ch['P'])
        rec['runs'][arm][tl] = row
    rec['rebuilt_skills_checked_against_the_frozen_scores'] = checks
    return rec


def summary(recs):
    md = ['# A clone-mean constant beside the frozen verdicts (item 1)', '',
          'The constant is cross-fitted on the reference\'s five folds of clones. In each fold it is the mean '
          'composition of the other folds\' clones, each clone counting once; it reads no expression.',
          '',
          '- Skill is section 5.3\'s, against the abundance floor.',
          '- Each difference is a run\'s skill minus the constant\'s, paired over the scorer\'s 2,000 bootstrap draws '
          'of clones (seed 0); its 95% percentile interval is beside it.',
          '- The tuned setting is the culture\'s, frozen; its runs exist on C2, C3 and C5 only.',
          '- Every skill rebuilt here that the frozen scores hold was checked against them and agreed.', '']
    md += ['## Per dataset, at the primary minimum', '',
           '| dataset | clones | constant: skill [95%] | in-sample constant | reference | reference − constant |',
           '|---|---|---|---|---|---|']
    for r in recs:
        if r.get('minimum') != SC.PRIMARY or 'constant' not in r:
            continue
        c = r['constant']['scores']
        md.append(f"| {r['dataset']} {r['name']} | {r['scored_clones']} | {C.fmt(c['skill'])} "
                  f"[{C.fmt_ci(c['skill_ci95'])}] | {C.fmt(r['constant_in_sample']['skill'])} | "
                  f"{C.fmt(r['reference']['skill'])} | {C.fmt(r['reference']['minus_constant']['difference'])} "
                  f"[{C.fmt_ci(r['reference']['minus_constant']['ci95'])}] |")
    md += ['', '## The entrants against the constant, at the primary minimum', '',
           'Each cell is skill, then skill − constant [95%], then the share of scored cells covered. "—" means no '
           'score (rule 2, or no run in that arm).', '']
    for r in recs:
        if r.get('minimum') != SC.PRIMARY or 'runs' not in r:
            continue
        md += [f"### {r['dataset']} {r['name']} (tier {r['tier']}; {r['scored_clones']} clones)", '',
               '| entrant | matched | native | tuned |', '|---|---|---|---|']
        for tl in SC.ENTRANTS:
            cells = []
            for arm in ARMS:
                row = r['runs'][arm].get(tl)
                if not row or 'skill' not in row:
                    cells.append('—' if arm != 'tuned' or r['dataset'] in C.GRID else '')
                    continue
                d = row['minus_constant']
                cells.append(f"{C.fmt(row['skill'])}; {C.fmt(d['difference'])} [{C.fmt_ci(d['ci95'])}]; "
                             f"{row['coverage']:.0%}")
            md.append(f'| {tl} | ' + ' | '.join(cells) + ' |')
        lv = r['constant']['levels']
        md += ['', 'Levels per fate (each clone once): the floor\'s share, the clones\' mean composition, and the '
               'constant\'s share.', '', '| fate | floor | clones\' mean | constant |', '|---|---|---|---|']
        for e in r['ends']:
            md.append(f"| {e} | {r['floor'][e]:.3f} | {r['clones_mean_composition'][e]:.3f} | "
                      f"{lv[e]['share']:.3f} |")
        md.append('')
    md += ['## At 5 later cells (the sensitivity minimum)', '',
           '| dataset | clones | constant | reference | reference − constant |', '|---|---|---|---|---|']
    for r in recs:
        if r.get('minimum') != SC.SENSITIVITY:
            continue
        if 'constant' not in r:
            md.append(f"| {r['dataset']} | — | {r.get('note', '')} | | |")
            continue
        c = r['constant']['scores']
        md.append(f"| {r['dataset']} {r['name']} | {r['scored_clones']} | {C.fmt(c['skill'])} "
                  f"[{C.fmt_ci(c['skill_ci95'])}] | {C.fmt(r['reference']['skill'])} | "
                  f"{C.fmt(r['reference']['minus_constant']['difference'])} "
                  f"[{C.fmt_ci(r['reference']['minus_constant']['ci95'])}] |")
    return '\n'.join(md) + '\n'


def main(ids):
    started = C.stamp()
    recs = []
    for ds in ids:
        for m in (SC.PRIMARY, SC.SENSITIVITY):
            rec = dataset(ds, m)
            recs.append(rec)
            C.write_json(os.path.join(OUT, f'{ds}_min{m}.json'), rec)
            print(f'{C.stamp()} {ds} min{m}: written', flush=True)
    with open(os.path.join(OUT, 'summary.md'), 'w') as fh:
        fh.write(summary(recs))
    checks = sum(r.get('rebuilt_skills_checked_against_the_frozen_scores', 0) for r in recs)
    with open(os.path.join(OUT, 'record.md'), 'w') as fh:
        fh.write('# Record: item 1 beside the frozen verdicts\n\n'
                 f'- Code: benchmark/beside/constant.py at {C.commit()}.\n'
                 f'- Run: {started} to {C.stamp()}, `env/matrix/bin/python -I benchmark/beside/constant.py '
                 f"{' '.join(ids)}`.\n"
                 '- Read: the truth of each dataset at L (score.truth), its snapshot, the runs at the defaults and '
                 'the native runs (results/benchmark/staged/timed/<id>/), the grid\'s tuned runs on C2, C3 and C5 '
                 '(results/benchmark/staged/grid/<id>/), the frozen scores (results/benchmark/confirm/scores/<id>.json'
                 ') and grid_tuned.json, all read only.\n'
                 f'- Checks: {checks} rebuilt skills against the frozen scores, all equal within {C.TOL:g}.\n'
                 f"- Written: {len(recs)} files <id>_min<m>.json, summary.md and this record.\n")
    return recs


if __name__ == '__main__':
    main(sys.argv[1:] or list(C.WITH_CLONES))
