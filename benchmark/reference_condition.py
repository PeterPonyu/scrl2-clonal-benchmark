"""The condition a dataset meets on its own data before it enters any verdict (plan, sections 21 and 5.5): the
reference trained on clones must have its skill's 95% interval above 0 on the dataset's analysed clones, at the
primary minimum of later end-state cells (2).

The reference is a k-nearest-neighbour regression (k = 15) from cell state (the shared principal components) to the
clonal composition, cross-fitted by clone in five folds (seed 0), so that no cell's own clone informs its prediction
(truth.clone_reference). Its skill is computed as every entrant's: the Brier score against the clone's composition
with the sampling noise removed (within strata, the plug-in rule for a one-cell stratum), per-clone means, 1 - its
mean over the abundance floor's; the interval is the 2.5% and 97.5% quantiles of 2,000 bootstrap draws of clones
(seed 0). The script reads the truth and the shared principal components only, never an entrant's output, and is
run once per dataset before any entrant's score on that dataset is read; its result is entered in the ledger.
Writes results/benchmark/reference_condition/<dataset>.json and prints the ledger line.
Usage  env/matrix/bin/python -I benchmark/reference_condition.py <dataset>
"""
import datetime
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..'))
sys.path.insert(0, HERE)
import scores as S  # noqa: E402
import truth as T  # noqa: E402

REPS = 2000


def condition(ds):
    t = T.load(ds, T.PRIMARY_MIN_LATER)
    rows, counts, clone = t['rows'], t['counts'], t['clone_of_row']
    y = counts / counts.sum(1, keepdims=True)
    floor_row = t['end_cells'] / t['end_cells'].sum()
    plug = S.correction_strata_plugin(t['strata_counts'])
    sf = ((floor_row[None, :] - y) ** 2).sum(1) - plug
    m = T.primary_reference(ds, rows)
    sm = ((m - y) ** 2).sum(1) - plug
    _, mm = S.by_clone(sm, clone)
    _, mf = S.by_clone(sf, clone)
    skill = float(1 - mm.mean() / mf.mean())
    draws = np.random.default_rng(0).integers(0, len(mm), (REPS, len(mm)))
    b = 1 - mm[draws].mean(1) / mf[draws].mean(1)
    lo, hi = float(np.quantile(b, 0.025)), float(np.quantile(b, 0.975))
    return dict(dataset=ds, minimum_later_cells=T.PRIMARY_MIN_LATER, scored_cells=int(len(rows)),
                clones=int(len(mm)), reference_skill=skill, ci95=[lo, hi], condition_met=bool(lo > 0),
                computed=datetime.datetime.now().strftime('%Y-%m-%d %H:%M'))


def main(ds):
    r = condition(ds)
    out = os.path.join(ROOT, 'results', 'benchmark', 'reference_condition', f'{ds}.json')
    os.makedirs(os.path.dirname(out), exist_ok=True)
    with open(out, 'w') as fh:
        json.dump(r, fh, indent=1)
    print(f"| {ds} | `benchmark/reference_condition.py` | the reference trained on clones, at {r['minimum_later_cells']} "
          f"or more later end-state cells ({r['scored_cells']} cells in {r['clones']} clones): skill "
          f"{r['reference_skill']:.3f} (95% interval {r['ci95'][0]:.3f} to {r['ci95'][1]:.3f}); condition "
          f"{'met' if r['condition_met'] else 'not met'}; no entrant's output read | {r['computed']} |")


if __name__ == '__main__':
    main(sys.argv[1])
