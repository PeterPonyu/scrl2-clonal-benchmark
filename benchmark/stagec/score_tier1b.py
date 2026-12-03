"""Tier 1b on discovery data: scoring with clone-mates in the same sample (plan, section 5; benchmark/truth.py,
load_same_sample). One time point of a discovery dataset stands for a single-time design: the entrants ran on that
day's cells alone (benchmark/stageb/data/prepare.py, day:<day>; benchmark/stagec/draws_tier1b.sh), and each scored
cell's truth is the end-state composition of its clone-mates of the same day.

Per entrant, at both minima of end-state clone-mates (2, the primary, and 5): the skill (the noise-corrected Brier score
per clone against the abundance floor's, the floor reading that day's end populations), its 95% interval over 2,000
bootstrap draws of clones (seed 0), the uncorrected and size-weighted forms, and the coverage; a cell without an
estimate gets the abundance floor (section 19). The reference trained on clones (truth.clone_reference: k-nearest
neighbours, k = 15, on that day's 50 principal components, cross-fitted by clone in five folds, seed 0, trained on the
primary minimum's clones) is scored beside them. Each entrant's run is its run at the defaults, or its remedied run
where its own check stopped the default (rule 1).
Writes results/benchmark/stagec/tier1b/<dataset>_day<day>.json and prints a table.
Usage  env/matrix/bin/python -I benchmark/stagec/score_tier1b.py <celltag|larry> <day>
"""
import csv
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'benchmark'))
sys.path.insert(0, os.path.join(ROOT, 'benchmark', 'stageb'))
import scores as S  # noqa: E402
import truth as T  # noqa: E402
from score_perturbed import REMEDIED, entrant_run  # noqa: E402

REPS = 2000
TOOLS = ('cellrank', 'palantir', 'scrl', 'stemnet', 'fatecompass', 'slingshot', 'floor_absorption', 'floor_centroid')


def score(P, t, floor_row, reps=REPS):
    """Skill and its interval for shares P at the scored rows (NaN where no estimate)."""
    y = t['counts'] / t['counts'].sum(1, keepdims=True)
    clone = t['clone_of_row']
    plug = S.correction_strata_plugin(t['strata_counts'])
    Pf, cov = T.fill_missing(P, floor_row)
    raw = ((Pf - y) ** 2).sum(1)
    raw_f = ((floor_row[None, :] - y) ** 2).sum(1)
    _, mm = S.by_clone(raw - plug, clone)
    _, mf = S.by_clone(raw_f - plug, clone)
    idx = np.random.default_rng(0).integers(0, len(mf), (reps, len(mf)))
    b = 1 - mm[idx].mean(1) / mf[idx].mean(1)
    _, mr = S.by_clone(raw, clone)
    _, mrf = S.by_clone(raw_f, clone)
    nc = S.by_clone(t['n'].astype(float), clone)[1]
    return dict(coverage=float(cov.mean()), cells=int(len(y)), clones=int(len(mf)),
                skill=float(1 - mm.mean() / mf.mean()),
                skill_ci95=[float(np.quantile(b, 0.025)), float(np.quantile(b, 0.975))],
                skill_uncorrected=float(1 - mr.mean() / mrf.mean()),
                skill_size_weighted=float(1 - (nc * mm).sum() / (nc * mf).sum()))


def main(ds, day):
    day = int(day)
    tag = f'day_{day}@pca'
    base = os.path.join(ROOT, 'results', 'benchmark', 'stageb', 'dryrun', ds, 'perturbed', tag)
    inp = os.path.join(ROOT, 'results', 'benchmark', 'stageb', 'perturbed', ds, tag)
    with open(os.path.join(inp, 'obs.csv'), newline='') as fh:
        fc = np.array([int(r['full_cell']) for r in csv.DictReader(fh)])
    n_full = int(T.manifest(ds)['cells'])
    pos = np.full(n_full, -1)
    pos[fc] = np.arange(len(fc))
    X = np.load(os.path.join(inp, 'pca50.npy')).astype(float)
    t2 = T.load_same_sample(ds, day, T.PRIMARY_MIN_LATER)
    assert (pos[t2['rows']] >= 0).all()
    y2 = t2['counts'] / t2['counts'].sum(1, keepdims=True)
    ref2 = T.clone_reference(X[pos[t2['rows']]], y2, t2['clone_of_row'])
    out = dict(dataset=ds, day=day, design='same sample', snapshot_cells=int(len(fc)), minima={})
    for m in (T.PRIMARY_MIN_LATER, 5):
        t = T.load_same_sample(ds, day, m)
        floor_row = t['end_cells'] / t['end_cells'].sum()
        sel = np.searchsorted(t2['rows'], t['rows'])
        assert np.array_equal(t2['rows'][sel], t['rows'])
        rows_here = pos[t['rows']]
        res = dict(scored_cells=t['scored_cells'], scored_clones=t['scored_clones'], strata=list(t['strata']),
                   floor_row=dict(zip(t['ends'], floor_row.round(4).tolist())), entrants=[])
        for tool in TOOLS:
            if not (os.path.isdir(os.path.join(base, tool)) or
                    (tool in REMEDIED and os.path.isdir(os.path.join(base, REMEDIED[tool])))):
                continue
            name, P, verdict = entrant_run(base, tool, t['ends'], len(fc), rows_here)
            r = dict(tool=tool, run=name, verdict=verdict)
            if P is not None:
                r.update(score(P[rows_here], t, floor_row))
                if r['coverage'] == 0:
                    r['verdict'] = 'finished, no estimate for any scored cell (counts as not finished)'
            res['entrants'].append(r)
        r = dict(tool='reference_trained_on_clones', run='cross-fitted by clone', verdict='reference')
        r.update(score(ref2[sel], t, floor_row))
        res['entrants'].append(r)
        out['minima'][str(m)] = res
    path = os.path.join(ROOT, 'results', 'benchmark', 'stagec', 'tier1b', f'{ds}_day{day}.json')
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, 'w') as fh:
        json.dump(out, fh, indent=1)
    for m, res in out['minima'].items():
        print(f"{ds} day {day}, at least {m} end-state clone-mates: {res['scored_cells']} cells in "
              f"{res['scored_clones']} clones")
        for r in res['entrants']:
            sk = f"{r['skill']:+.3f} ({r['skill_ci95'][0]:+.3f} to {r['skill_ci95'][1]:+.3f}), coverage " \
                 f"{r['coverage']:.2f}" if 'skill' in r else '-'
            print(f"  {r['tool']:28s} {r['run']:24s} {r['verdict'][:40]:40s} {sk}")


if __name__ == '__main__':
    main(sys.argv[1], sys.argv[2])
