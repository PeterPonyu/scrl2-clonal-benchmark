"""Claim 3's check at the hidden level, printed alone for the record of R8 (section 9.3; the coordinating session's
plan of 2026-11-30, its step 4): decide.claim3_check on the simulations' summaries (results/benchmark/confirm/
simulations.json, benchmark/confirm/simulations.py), on their claim3['hidden'] and claim3['seeds']['hidden'] exactly as
decide.decide calls it. Printed: the number k of entrants the check covers, those it covers and those not evaluable,
each covered entrant's state with its d summary (d = R_P - R_B over its evaluated seeds of Wright-Fisher at s = 0: n,
the mean, its SE, the 90% interval, and the t that departing needs at 0.05 / k), the bounded and the departing entrants,
and whether the check passes. Nothing else of the summaries is read: nothing of the calibrated level and nothing of
claims 1 and 2. The coordinating session writes notes/benchmark/claim3_check_record.json from it (decision.py's
claim3_record: departs, fault_found, rerun) before any dataset of the confirmation data is scored.
Usage  env/matrix/bin/python -I -W ignore benchmark/confirm/claim3_check.py [simulations.json]
"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'benchmark'))
import decide as DEC  # noqa: E402

SIMULATIONS = os.path.join(ROOT, 'results', 'benchmark', 'confirm', 'simulations.json')


def hidden_of(path):
    """The two keys the check reads, and only those: claim3['hidden'] and claim3['seeds']['hidden']."""
    with open(path) as fh:
        sims = json.load(fh)
    c3 = sims['claim3']
    return c3['hidden'], c3['seeds']['hidden']


def lines(chk, seeds):
    def names(xs):
        return ', '.join(xs) if xs else 'none'
    out = [f"Claim 3's check at the hidden level (Wright-Fisher at s = 0, {seeds} seeds; section 9.3): "
           f"k = {chk['k']} entrants covered",
           f"covered: {names(chk['covered'])}",
           f"not evaluable (fewer than two thirds of the seeds evaluated): {names(chk['not_evaluable'])}"]
    for e in chk['covered']:
        s = chk['states'][e]
        lo, hi = s['ci90']
        out.append(f"  {e}: {s['state']}; d = R_P - R_B over {s['n']} evaluated seeds: mean {s['mean']:+.4f}, "
                   f"SE {s['se']:.4f}, 90% interval [{lo:+.4f}, {hi:+.4f}]; departing needs |mean| - "
                   f"{s['t_departs']:.3f} SE above 0.1")
    out.append(f"bounded: {names(chk['bounded'])}")
    out.append(f"departs: {names(chk['departs'])}")
    out.append(f"the check passes (at least one bounded, none departing): {chk['passes']}")
    return out


def main(argv):
    path = argv[0] if argv else SIMULATIONS
    hidden, seeds = hidden_of(path)
    chk = DEC.claim3_check(hidden, seeds)
    print('\n'.join(lines(chk, seeds)))
    return 0


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))
