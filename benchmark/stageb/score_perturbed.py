"""Stage B, the dry run's perturbed runs, scored against each entrant's full-data run (plan sections 3, 6, 12 and 19).

For every perturbation folder results/benchmark/stageb/dryrun/<dataset>/perturbed/<tag>/, each entrant's perturbed run
is compared, over the full data's scored cells that the perturbation kept, with the same entrant's full-data run. The
perturbed run's cells map to the full data's by obs.csv's full_cell in the perturbed inputs. On either side the
entrant's run is its run at the defaults, or the remedied run where the default was stopped there: not finished, or
finished without an estimate for any scored cell (gate-2 proposal, rule 1: cellrank_remedy_direct, palantir_fallback).
Only a finished run is read, from shares written after it started (score_dryrun.current_shares). The floors are scored
too (their status is the floors run's): the abundance floor's response index is 1 by construction, a check of f, the
full_cell mapping and the reader together.
- keep_<fraction>_<seed> (stability, C1's endpoint on the shared PCs): the mean total-variation change of the shares
  over the cells covered in both runs, with the share covered in both, and its scale-free companion (section 12;
  PREREGISTRATION.md, amendment 1): the change over the entrant's spread on the full data, the mean TV distance of
  the covered scored cells' shares from their mean shares;
- deplete_<end>_<fraction>_<seed> (abundance, C3's real-data depletion): the response index of the depleted end's
  share, the observed change over the change a share following abundance would show, p' = f p / (1 - (1 - f) p)
  with f the kept fraction of that end population, over the cells covered in both runs (section 19), each clone
  counting once among the cells it uses (scores.response_index; gate 3, S7 and S11), with the share covered.
Writes results/benchmark/stageb/dryrun/<dataset>/perturbed/scores.json and prints a table.
Usage  env/matrix/bin/python -I benchmark/stageb/score_perturbed.py <dataset>
"""
import csv
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'benchmark'))
sys.path.insert(0, HERE)
import scores as S  # noqa: E402
import truth as T  # noqa: E402
from score_dryrun import current_shares, no_estimate_zero_rows  # noqa: E402

REMEDIED = {'cellrank': 'cellrank_remedy_direct', 'palantir': 'palantir_fallback'}


def read_run(base, name, ends, n, zero_rows_none=False):
    """(shares or None, verdict) of one run. zero_rows_none: deviation 7's reading (score_dryrun.no_estimate_zero_rows:
    a row finite and zero for every end is a cell without an estimate), which stage D's readers ask for; stage B's and
    C's own scorers read the rows as stored."""
    d = os.path.join(base, name)
    if not os.path.isdir(d):
        return None, 'no run'
    status = os.path.join(base, 'floors' if name.startswith('floor_') else name, 'run_status.json')
    P, verdict = current_shares(d, status, ends, n)
    return (no_estimate_zero_rows(P) if zero_rows_none else P), verdict


def entrant_run(base, tool, ends, n, rows, zero_rows_none=False):
    """The entrant's run in folder base: the default run, or the remedied run where the default was stopped (not
    finished, or no estimate for any of the scored cells `rows`, given in the folder's own cell numbering) and the
    remedied run finished (second review, N2 and N6). Whether the default stopped is asked of its rows as stored; with
    zero_rows_none the run so chosen is returned under deviation 7's reading (a row zero for every end, no estimate: the
    coordinating session, 2026-11-28: whether a remedy follows is asked of the rows as stored, whether there is an
    estimate under the rule)."""
    name, (P, verdict) = tool, read_run(base, tool, ends, n)
    stopped = P is None or not np.all(np.isfinite(P[rows]), 1).any()
    if stopped and tool in REMEDIED:
        P2, v2 = read_run(base, REMEDIED[tool], ends, n)
        if P2 is not None:
            name, P, verdict = REMEDIED[tool], P2, v2
    return name, (no_estimate_zero_rows(P) if zero_rows_none else P), verdict


def parse_tag(tag):
    """keep_<fraction>_<seed> or deplete_<end>_<fraction>_<seed>; an end name may contain '_'."""
    kind, rest = tag.split('_', 1)
    if kind == 'keep':
        frac, seed = rest.rsplit('_', 1)
        return kind, None, float(frac), int(seed)
    end, frac, seed = rest.rsplit('_', 2)
    return kind, end, float(frac), int(seed)


def main(ds):
    t = T.load(ds)
    ends = t['ends']
    rows = t['rows']
    n_full = int(T.manifest(ds)['cells'])
    base = os.path.join(ROOT, 'results', 'benchmark', 'stageb', 'dryrun', ds)
    pbase = os.path.join(base, 'perturbed')
    out = []
    for tag in sorted(os.listdir(pbase)) if os.path.isdir(pbase) else []:
        if '@' in tag:          # the repeated draws in a named state space (stage C) are read by stagec/counts.py
            continue
        inp = os.path.join(ROOT, 'results', 'benchmark', 'stageb', 'perturbed', ds, tag)
        if not os.path.isdir(os.path.join(pbase, tag)) or not os.path.exists(os.path.join(inp, 'obs.csv')):
            continue
        kind, end, frac, seed = parse_tag(tag)
        with open(os.path.join(inp, 'obs.csv'), newline='') as fh:
            full_cell = np.array([int(r['full_cell']) for r in csv.DictReader(fh)])
        pos = np.full(n_full, -1)
        pos[full_cell] = np.arange(len(full_cell))
        kept = pos[rows] >= 0
        kept_rows, kept_clone = rows[kept], t['clone_of_row'][kept]
        names = {d for d in os.listdir(os.path.join(pbase, tag)) if os.path.isdir(os.path.join(pbase, tag, d))
                 and '_run' not in d and not d.startswith('.') and d != 'floors'}
        back = {v: k for k, v in REMEDIED.items()}
        tools = sorted({back.get(d, d) for d in names})          # a remedy run alone still names its entrant
        for tool in tools:
            name1, P1, v1 = entrant_run(os.path.join(pbase, tag), tool, ends, len(full_cell), pos[kept_rows])
            name0, P0, v0 = entrant_run(base, tool, ends, n_full, kept_rows)
            rec = dict(perturbation=tag, tool=tool, run_full=name0, verdict_full=v0, run_perturbed=name1,
                       verdict_perturbed=v1, scored_cells_kept=int(len(kept_rows)))
            if P1 is None or P0 is None:
                rec['note'] = 'no finished run on one of the two sides'
                out.append(rec)
                continue
            a = P0[kept_rows]
            b = P1[pos[kept_rows]]
            both = np.all(np.isfinite(a), 1) & np.all(np.isfinite(b), 1)
            rec['covered_in_both'] = float(both.mean())
            if kind == 'keep':
                full_cov = P0[rows][np.all(np.isfinite(P0[rows]), 1)]
                spread = S.spread(full_cov) if len(full_cov) else float('nan')
                change = float(S.tv(a[both], b[both]).mean()) if both.any() else None
                # A run whose shares are the same for every cell (the abundance floor) has no spread, and the
                # scale-free change is not defined.
                rec.update(mean_tv_change=change, spread_full=spread,
                           scale_free_change=change / spread if change is not None and spread > 1e-6 else None)
            else:
                j = ends.index(end)
                with open(os.path.join(inp, 'manifest.json')) as fh:
                    kept_end = json.load(fh)['end_cells'][end]
                f = kept_end / float(t['end_cells'][j])
                ref = S.abundance_reference(a[both, j], f)
                rec['kept_fraction_of_end'] = f
                # each clone counts once among the cells the index uses (gate 3, S7)
                rec['response_index'] = S.response_index(a[both, j], b[both, j], ref, clone=kept_clone[both]) \
                    if both.any() else None
                rec['mean_share_before'] = float(a[both, j].mean()) if both.any() else None
                rec['mean_share_after'] = float(b[both, j].mean()) if both.any() else None
                rec['mean_share_abundance_reference'] = float(ref.mean()) if both.any() else None
            out.append(rec)
    with open(os.path.join(pbase, 'scores.json'), 'w') as fh:
        json.dump(out, fh, indent=1)
    for r in out:
        print({k: (round(v, 4) if isinstance(v, float) else v) for k, v in r.items()})


if __name__ == '__main__':
    main(sys.argv[1])
