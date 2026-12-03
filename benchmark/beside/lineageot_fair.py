"""Item 2 beside the frozen verdicts, round 2 (notes/benchmark/BESIDE_ROUND2_2026-12-01.md): a fair LineageOT
comparison.

On LineageOT's held-out clones the frozen comparison's reference is the cross-fitted one (section 3.3: five folds over
every scored clone, seed 0), so each of its predictions was trained on about 80% of the clones, held-out clones among
them. LineageOT was given the development half alone (section 2.6).

**The fair reference.** The same k-nearest-neighbour regression (k = 15) on the snapshot's 50 shared principal
components (section 3.6), predicting each cell's truth as the mean of its neighbours' clone compositions, as
truth.clone_reference predicts within a fold. It is trained on exactly the scored cells of LineageOT's development
clones (score.development_half, at the primary minimum, as benchmark/beside/references.py takes them) and predicts the
held-out clones' scored cells.

**What is reported,** per dataset with a LineageOT run (C1, C2, C3, C4, C5, C8 and C7), over the same held-out cells:
- the fair reference's scores (score.Accuracy.score);
- LineageOT's run scored as score.rows_with_verdict scores it there;
- LineageOT minus the fair reference, paired over the same 2,000 bootstrap draws of the held-out clones (seed 0;
  common.paired_difference);
- beside them, the cross-fitted reference over the same cells, checked against the frozen row "reference trained on
  clones (held-out clones)" (results/benchmark/confirm/scores/<id>.json), and over every scored clone against the frozen
  row "reference trained on clones". LineageOT's skill there is checked against round 1's
  (results/benchmark/beside/references/<id>.json).

  env/matrix/bin/python -I benchmark/beside/lineageot_fair.py [ids...]    (default: C1 C2 C3 C4 C5 C8 C7)

Writes results/benchmark/beside/round2/lineageot_fair/: <id>.json, summary.md and record.md.
"""
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common as C  # noqa: E402
import references as R  # noqa: E402

SC = C.SC
OUT = os.path.join(C.OUT, 'round2', 'lineageot_fair')
IDS = R.LOT_DATASETS                                  # tier 1 and C7: the snapshots with a LineageOT run
KEEP = ('coverage', 'cells', 'clones', 'skill', 'skill_ci95', 'skill_covered', 'skill_uncorrected',
        'calibration_slope')


def fair_reference(X, y, keys, dev, k=15):
    """The k-nearest-neighbour regression of section 3.3 trained on the rows of the development clones alone: each
    other row's prediction is the mean of its k nearest training rows' compositions y in X (truth.clone_reference's
    prediction within a fold). Returns (predictions, NaN at the training rows; the training rows)."""
    from sklearn.neighbors import NearestNeighbors
    X, y = np.asarray(X, float), np.asarray(y, float)
    train = np.isin(np.asarray(keys).astype(str), sorted(str(d) for d in dev))
    out = np.full_like(y, np.nan)
    if not train.any() or train.all():
        raise ValueError('the development half leaves no training row or no held-out row')
    nn = NearestNeighbors(n_neighbors=min(k, int(train.sum()))).fit(X[train])
    idx = nn.kneighbors(X[~train], return_distance=False)
    out[~train] = y[train][idx].mean(1)
    return out, np.flatnonzero(train)


def brief(r):
    return None if r is None else {k: r[k] for k in KEEP if k in r}


def round1(ds):
    """Round 1's LineageOT row on ds (results/benchmark/beside/references/<id>.json), or None."""
    path = os.path.join(C.OUT, 'references', f'{ds}.json')
    if not os.path.exists(path):
        return None
    with open(path) as fh:
        return ((json.load(fh).get('lineageot') or {}).get('run')) or None


def dataset(ds):
    ctx = C.setup(ds)
    acc, t, snap, man, inputs = ctx['acc'], ctx['t'], ctx['snap'], ctx['man'], ctx['inputs']
    fz = C.frozen(ds)
    rows = fz['min2']['rows']
    checks = dict(frozen=0, round1=0)
    ref_all = acc.score(acc.mhat)
    C.check_skill(f'{ds}: the reference trained on clones', ref_all['skill'],
                  rows['reference trained on clones']['skill'])
    checks['frozen'] += 1
    keys = np.asarray(t['clone_key_of_row']).astype(str)
    dev = SC.development_half(man['short'], t['clone_key_of_row'])
    held = np.flatnonzero(~np.isin(keys, sorted(dev)))
    X = snap.array('pca50.npy')[snap.pos(t['rows'])]
    y = t['counts'] / t['counts'].sum(1, keepdims=True)
    P_fair, train = fair_reference(X, y, keys, dev)
    if np.intersect1d(train, held).size or set(keys[train]) & set(keys[held]):
        raise C.Mismatch(f'{ds}: a held-out clone among the fair reference\'s training rows')
    cross = acc.score(acc.mhat, held)
    C.check_skill(f'{ds}: the cross-fitted reference over the held-out clones', cross['skill'],
                  rows['reference trained on clones (held-out clones)']['skill'])
    checks['frozen'] += 1
    rec = dict(dataset=ds, name=ctx['name'], tier=man['tier'], scored_cells=int(len(t['rows'])),
               scored_clones=int(len(acc.ucl)), ends=list(acc.ends),
               development=dict(clones=int(len(np.unique(keys[train]))), cells=int(len(train))),
               held_out=dict(clones=int(len(np.unique(keys[held]))), cells=int(len(held))),
               fair_reference=brief(acc.score(P_fair, held)),
               cross_fitted_reference_frozen=dict(brief(cross), frozen_row='reference trained on clones (held-out '
                                                                           'clones)'),
               fair_minus_cross_fitted=C.paired_difference(acc, P_fair, acc.mhat, held))
    runs = os.path.join(R.RUNS, ds)
    lot = R.row_or_reason(acc, runs, inputs, R.LINEAGEOT, held)
    rec['lineageot'] = dict(run=R.LINEAGEOT, verdict=C.relative(lot.get('verdict')), **(brief(lot) or {}))
    if 'skill' in lot:
        r1 = round1(ds)
        if r1 is not None and 'skill' in r1:
            C.check_skill(f"{ds}: LineageOT against round 1's references/{ds}.json", lot['skill'], r1['skill'])
            checks['round1'] += 1
        P = SC.shares_at(inputs, runs, R.LINEAGEOT, t['rows'], t['ends'])['P']
        rec['lineageot_minus_fair_reference'] = C.paired_difference(acc, P, P_fair, held)
    rec['checks'] = checks
    return rec


def ci(x):
    return f"{C.fmt(x['skill'])} [{C.fmt_ci(x['skill_ci95'])}]"


def diff(d):
    return f"{C.fmt(d['difference'])} [{C.fmt_ci(d['ci95'])}]" if d else '—'


def summary(recs):
    md = ['# A fair LineageOT comparison beside the frozen verdicts (round 2, item 2)', '',
          '- **The fair reference.** The k-nearest-neighbour regression of section 3.3 (k = 15, the shared principal '
          'components) trained on exactly the scored cells of LineageOT\'s development clones (section 2.6), '
          'predicting the held-out clones\' scored cells.',
          '- **The cross-fitted reference.** The frozen one: five folds over every scored clone, held-out clones among '
          'its training rows.',
          '- **The comparison.** All three are scored over the same held-out cells (section 5.3). Each difference is '
          'paired over the same 2,000 bootstrap draws of the held-out clones (seed 0), with its 95% percentile '
          'interval; an undefined draw voids it.', '',
          '| dataset | development clones (cells) | held-out clones (cells) | LineageOT | fair reference | '
          'LineageOT − fair reference | cross-fitted reference (frozen) | fair − cross-fitted |',
          '|---|---|---|---|---|---|---|---|']
    for r in recs:
        lo = r['lineageot']
        md.append(f"| {r['dataset']} {r['name']} | {r['development']['clones']} ({r['development']['cells']}) | "
                  f"{r['held_out']['clones']} ({r['held_out']['cells']}) | "
                  f"{ci(lo) if 'skill' in lo else lo['verdict']} | {ci(r['fair_reference'])} | "
                  f"{diff(r.get('lineageot_minus_fair_reference'))} | {ci(r['cross_fitted_reference_frozen'])} | "
                  f"{diff(r['fair_minus_cross_fitted'])} |")
    md += ['', 'Coverage over the held-out cells: LineageOT ' + ', '.join(
        f"{r['dataset']} {r['lineageot'].get('coverage', float('nan')):.0%}" for r in recs) + '; the fair reference '
        + ', '.join(f"{r['dataset']} {r['fair_reference']['coverage']:.0%}" for r in recs) + '.', '',
        '"fair − cross-fitted" is what training on the development half alone costs the reference over the same '
        'cells, paired over the same draws.', '']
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
    r1 = sum(r['checks']['round1'] for r in recs)
    with open(os.path.join(OUT, 'record.md'), 'w') as fh:
        fh.write('# Record: a fair LineageOT comparison beside the frozen verdicts (round 2, item 2)\n\n'
                 f'- Code: benchmark/beside/lineageot_fair.py at {C.commit()}.\n'
                 f'- Run: {started} to {C.stamp()}, `env/matrix/bin/python -I benchmark/beside/lineageot_fair.py '
                 f"{' '.join(ids)}`.\n"
                 '- Read: the truth of each dataset at L (score.truth), its snapshot (pca50.npy for the fair '
                 'reference), LineageOT\'s runs (results/benchmark/beside/references/runs/<id>/lineageot), the frozen '
                 'scores (results/benchmark/confirm/scores/<id>.json) and round 1\'s references/<id>.json, all read '
                 'only.\n'
                 f'- Checks: {frozen} against the frozen scores (the cross-fitted reference over every scored clone '
                 f'and over the held-out clones) and {r1} against round 1\'s output (LineageOT\'s skill), all equal '
                 f'within {C.TOL:g}; no held-out clone among the fair reference\'s training rows.\n'
                 f"- Written: {len(recs)} files <id>.json, summary.md and this record.\n")
    return recs


if __name__ == '__main__':
    main(sys.argv[1:] or list(IDS))
