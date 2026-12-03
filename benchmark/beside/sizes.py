"""Item 3 beside the frozen verdicts (notes/benchmark/BESIDE_2026-12-01.md), its part that needs no new run: the runs
at L against the runs at a larger size, on the same scored cells, fates and entrants.

**The runs compared.** The matrix ran every entrant at the defaults, in the matched arm, at 49,116 cells (section 2.7)
on three datasets:
- C2, the cytokine experiment, of 65,075 cells;
- C3, CellTag-multi LSK, of 61,695 cells;
- C5, CREST, at its true size of 47,893 cells.

**How each dataset is read,** for every entrant that finished at both sizes:
- **The truth is L's** (score.truth over L's fates): the same scored cells, every one kept at both sizes, and the same
  clones. A later cell in an end state that is not a fate at L counts towards nothing, at either size.
- **The common fates.** Both runs' shares are taken over L's fates and divided by their sum there, the same step on
  each side (at L it changes only rows as returned that do not sum to 1). At 49,116, C2 adds Eos and pDC2 as fates and
  C3 adds Mast; C5 has the same 11. The mean share the larger run put on the added fates is tabled beside.
- **The scoring.** Both runs are scored with L's Accuracy: the same floor, correction and bootstrap draws. The skill
  at L as the frozen scores hold it (rows as returned) is checked against them and tabled beside.
- **What is tabled.** Each run's coverage at both sizes; the difference, larger minus L, paired over the same draws;
  and the mean total-variation distance between the two runs' shares over the cells covered in both. A coverage below
  half is marked: such a skill rests on few cells (a cell without an estimate takes the floor's shares).

The entrants that did not finish at the larger size are tabled with their verdict (section 2.7's scaling result).

  env/matrix/bin/python -I benchmark/beside/sizes.py [ids...]    (default: C2 C3 C5)
  env/matrix/bin/python -I benchmark/beside/sizes.py --true-size <id>:<cells> [...] [--box-return DIR]
      the true-size runs that item 3 makes beside (results/benchmark/beside/truesize/: the snapshot
      inputs/<id>_<cells>/ by benchmark/confirm/inputs.py, its runs in runs/<id>/), read the same way. With
      --box-return (option B: a rental's returned capsule folder, results/benchmark/box/rentals/<name>/return/capsule),
      an entrant whose laptop run is no result (not made, not started, stopped at a cap below 32 GiB) is read from the
      box's run of the same name, once the box's snapshot is checked to be the laptop's (the same cells, by their row
      in the file, and the same fates); each row says which machine its larger run is from

Writes results/benchmark/beside/sizes/: <id>.json, summary.md and record.md.
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common as C  # noqa: E402

SC = C.SC
OUT = os.path.join(C.OUT, 'sizes')
LARGER = 49116
DATASETS = ('C2', 'C3', 'C5')


def common_fates(P, ends_big, ends):
    """Shares over ends_big taken over ends (each in ends_big) and divided by their sum there; a row without an
    estimate, or whose sum over ends is not above 0, has none. Returns (shares, the mean share left on the other fates
    over the rows with an estimate)."""
    idx = [list(ends_big).index(e) for e in ends]
    Q = np.asarray(P, float)[:, idx]
    s = Q.sum(1)
    ok = np.isfinite(s) & (s > 0)
    out = np.full_like(Q, np.nan)
    out[ok] = Q[ok] / s[ok, None]
    full = np.asarray(P, float)
    fin = np.all(np.isfinite(full), 1)
    left = float((1 - Q[fin].sum(1) / full[fin].sum(1)).mean()) if fin.any() else None
    return out, left


TRUE_SIZE = os.path.join(C.OUT, 'truesize')


def box_snapshot_check(big, box_inputs):
    """The box's true-size snapshot is the laptop's: the same cells (their rows in the file) and the same fates."""
    a, b = SC.read_manifest(big), SC.read_manifest(box_inputs)
    if (a['cells'], list(a['ends'])) != (b['cells'], list(b['ends'])):
        raise ValueError(f"{box_inputs}: the box's snapshot ({b['cells']} cells, fates {b['ends']}) is not the "
                         f"laptop's ({a['cells']} cells, fates {a['ends']})")
    fa, fb = SC.read_obs(big)['full_cell'].to_numpy(), SC.read_obs(box_inputs)['full_cell'].to_numpy()
    if not np.array_equal(fa, fb):
        raise ValueError(f"{box_inputs}: the box's snapshot holds other cells than the laptop's")


def larger_run(big, runs_b, box_runs, tl, rows, ends_b):
    """The larger run of an entrant (rule 1, score.shares_at) from the laptop, or from the box where the laptop's is no
    result and the box made one. Returns (shares_at's choice, 'laptop' | 'box')."""
    try:
        ch = SC.shares_at(big, runs_b, tl, rows, ends_b)
        if ch['P'] is not None or box_runs is None:
            return ch, 'laptop'
        why = ch['verdict']
    except SC.ScorerError as e:                         # not a result yet on the laptop (finding F1)
        if box_runs is None:
            return dict(P=None, run=None, verdict=C.relative(f'not a result: {e}')), 'laptop'
        why = C.relative(str(e))
    if box_runs is not None and os.path.isdir(os.path.join(box_runs, tl)):
        ch = SC.shares_at(big, box_runs, tl, rows, ends_b)
        return dict(ch, laptop_verdict=why), 'box'
    return dict(P=None, run=None, verdict=why), 'laptop'


def dataset(ds, cells=None, box_root=None):
    """L against the matrix's runs at 49,116 cells (cells None), or against item 3's true-size runs at `cells`, with
    the box's runs (option B) where the laptop's are no result."""
    ctx = C.setup(ds)
    acc, t = ctx['acc'], ctx['t']
    fz = C.frozen(ds)
    big = (os.path.join(SC.PATHS['inputs'], f'{ds}_{LARGER}') if cells is None
           else os.path.join(TRUE_SIZE, 'inputs', f'{ds}_{cells}'))
    size = f'{cells or LARGER:,} cells'
    man_b = SC.read_manifest(big)
    ends_b = list(man_b['ends'])
    missing = [e for e in acc.ends if e not in ends_b]
    if missing:
        raise ValueError(f'{ds}: fates at L not fates at {size}: {missing}')
    kept = SC.Snapshot(big).pos(t['rows']) >= 0
    if not kept.all():
        raise ValueError(f'{ds}: {int((~kept).sum())} scored cells are not in the snapshot at {size}')
    runs_b = os.path.join(SC.STAGED, 'scale', ds) if cells is None else os.path.join(TRUE_SIZE, 'runs', ds)
    box_runs = None
    if box_root is not None and cells is not None:
        box_snapshot_check(big, os.path.join(box_root, 'results', 'benchmark', 'beside', 'truesize', 'inputs',
                                             f'{ds}_{cells}'))
        box_runs = os.path.join(box_root, 'results', 'benchmark', 'beside', 'truesize', 'runs', ds)
    rec = dict(dataset=ds, name=ctx['name'], cells_L=int(ctx['snap'].n), cells_larger=int(man_b['cells']),
               cells_full=int(man_b['cells_full']), larger=('the matrix\'s runs at 49,116 cells' if cells is None
                                                            else 'item 3\'s true-size runs'),
               runs_larger=C.relative(runs_b), fates_L=list(acc.ends), fates_larger=ends_b,
               fates_added=[e for e in ends_b if e not in acc.ends], scored_cells=int(len(t['rows'])),
               scored_clones=int(len(acc.ucl)), entrants={}, checks=0)
    for tl in SC.ENTRANTS:
        a = SC.shares_at(ctx['inputs'], ctx['timed'], tl, t['rows'], acc.ends)
        b, machine = larger_run(big, runs_b, box_runs, tl, t['rows'], ends_b)
        row = dict(run_L=a['run'], verdict_L=C.relative(a['verdict']), run_larger=b['run'],
                   verdict_larger=C.relative(b['verdict']), machine_larger=machine)
        if 'laptop_verdict' in b:
            row['laptop_verdict'] = b['laptop_verdict']
        sa = acc.score(a['P']) if a['P'] is not None else None
        fr = ((fz['min2'].get('entrants') or {}).get(tl) or {}).get('row', {}).get('skill')
        C.check_skill(f'{ds}: {tl} at L', None if sa is None else sa['skill'], fr)
        rec['checks'] += 1
        if sa is None:
            rec['entrants'][tl] = row
            continue
        Pa, _ = common_fates(a['P'], acc.ends, acc.ends)          # the same step as on the larger side
        sa2 = acc.score(Pa)
        row.update(skill_L_as_frozen=sa['skill'], skill_L=sa2['skill'], skill_L_ci95=sa2['skill_ci95'],
                   coverage_L=sa2['coverage'])
        if b['P'] is not None:
            Pb, left = common_fates(b['P'], ends_b, acc.ends)
            sb = acc.score(Pb)
            if sb is not None:
                row.update(skill_larger=sb['skill'], skill_larger_ci95=sb['skill_ci95'], coverage_larger=sb['coverage'],
                           share_on_added_fates=left if rec['fates_added'] else None)
                row['larger_minus_L'] = C.paired_difference(acc, Pb, Pa)
                both = np.all(np.isfinite(Pa), 1) & np.all(np.isfinite(Pb), 1)
                row['cells_covered_in_both'] = int(both.sum())
                row['mean_tv_distance'] = (float(0.5 * np.abs(Pa[both] - Pb[both]).sum(1).mean())
                                           if both.any() else None)
        rec['entrants'][tl] = row
    return rec


def summary(recs):
    larger = recs[0]['larger'] if recs else 'the larger runs'
    md = [f'# The runs at L against {larger} (item 3)', '',
          '- **Same cells, truth and clones.** Every scored cell is kept at both sizes; the truth and the clones are '
          'L\'s.',
          '- **Common fates.** Both runs\' shares are taken over L\'s fates and divided by their sum there.',
          '- **Same scoring.** Both runs are scored with L\'s floor, correction and bootstrap draws.',
          '- **The difference.** Larger minus L, paired over 2,000 draws of clones.',
          '- **The change.** The mean total-variation distance between the two runs\' shares, over the cells covered '
          'in both (their number beside it).',
          '- **Coverage.** Each run\'s share of the scored cells with an estimate, at both sizes; "(low)" marks one '
          'below half, whose skill rests on few cells.', '']
    for r in recs:
        md += [f"## {r['dataset']} {r['name']}: {r['cells_L']:,} cells against {r['cells_larger']:,} "
               f"(the dataset holds {r['cells_full']:,}); {r['scored_clones']} clones",
               '', f"Runs compared: {r['runs_larger']}. Fates added at the larger size: "
                   f"{', '.join(r['fates_added']) or 'none'}.", '',
               '| entrant | skill at L | covered at L | skill, larger | covered, larger | larger − L [95%] | '
               'change (TV; cells) | share on the added fates | verdict at the larger size | machine |',
               '|---|---|---|---|---|---|---|---|---|---|']
        for tl, e in r['entrants'].items():
            d = e.get('larger_minus_L')

            def cov(x):
                return '—' if x is None else f"{x:.1%}" + (' (low)' if x < 0.5 else '')
            md.append(f"| {tl} | {C.fmt(e.get('skill_L'))} | {cov(e.get('coverage_L'))} | "
                      f"{C.fmt(e.get('skill_larger'))} | {cov(e.get('coverage_larger'))} | "
                      f"{(C.fmt(d['difference']) + ' [' + C.fmt_ci(d['ci95']) + ']') if d else '—'} | "
                      f"{C.fmt(e.get('mean_tv_distance'))}{'; ' + str(e['cells_covered_in_both']) if d else ''} | "
                      f"{C.fmt(e.get('share_on_added_fates'))} | "
                      f"{e['verdict_larger'] if e.get('skill_larger') is None else 'finished'} | "
                      f"{e.get('machine_larger', 'laptop')} |")
        md.append('')
    return '\n'.join(md) + '\n'


def main(ids):
    started = C.stamp()
    recs = []
    box_root = None
    if '--box-return' in ids:
        k = ids.index('--box-return')
        box_root, ids = ids[k + 1], ids[:k] + ids[k + 2:]
    true_size = bool(ids) and ids[0] == '--true-size'
    out = os.path.join(TRUE_SIZE, 'scores') if true_size else OUT
    pairs = [(x.split(':')[0], int(x.split(':')[1])) for x in ids[1:]] if true_size else [(ds, None) for ds in ids]
    for ds, cells in pairs:
        rec = dataset(ds, cells, box_root)
        recs.append(rec)
        C.write_json(os.path.join(out, f'{ds}.json'), rec)
        print(f'{C.stamp()} {ds}: written', flush=True)
    with open(os.path.join(out, 'summary.md'), 'w') as fh:
        fh.write(summary(recs))
    with open(os.path.join(out, 'record.md'), 'w') as fh:
        what = 'true-size runs' if true_size else 'the matrix runs at 49,116 cells'
        fh.write(f"# Record: item 3 beside the frozen verdicts ({what})\n\n"
                 f'- Code: benchmark/beside/sizes.py at {C.commit()}.\n'
                 f'- Run: {started} to {C.stamp()}, `env/matrix/bin/python -I benchmark/beside/sizes.py '
                 f"{' '.join(ids)}`.\n"
                 '- Read: the truth of each dataset at L, its snapshot at L and the larger one, the runs at the '
                 'defaults at L (results/benchmark/staged/timed/<id>/) and the larger runs ('
                 + ('results/benchmark/beside/truesize/runs/<id>/, on the snapshots results/benchmark/beside/truesize/'
                    'inputs/<id>_<cells>/' if true_size else 'results/benchmark/staged/scale/<id>/, at 49,116 cells')
                 + '), the frozen scores, all read only.\n'
                 f"- Checks: {sum(r['checks'] for r in recs)} skills at L against the frozen scores, all equal.\n"
                 f'- Written: {len(recs)} files <id>.json, summary.md and this record.\n')
    return recs


if __name__ == '__main__':
    main(sys.argv[1:] or list(DATASETS))
