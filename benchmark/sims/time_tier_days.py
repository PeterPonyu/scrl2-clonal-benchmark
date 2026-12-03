"""Correction C3 (notes/benchmark/DEVIATIONS.md, deviation 3 and the corrections of code): the time tier's days in a file
of each LineageSim member, time_tier_days.csv (columns cell, day; obs.csv's order), which only the three time-tier
runners read (moscot, Waddington-OT, PRESCIENT, through benchmark/stageb/include/shared.py's time_tier_days).
obs.csv's 'day' and every other tool's input are unchanged.

The rule: on simulated data the time-tier tools are given the truth's samples as their time points. In LineageSim the
early time point is every cell up to and including the early depth (the member's early_days: depth 6), and the later
time point every cell past it (depths 7 to the last). Each is written as the depth at which its sample ends: the early
depth, and the member's last depth (the last of its manifest's days), so that the days stay among the manifest's days
and end on its last, as the runners' own checks require (the tools read only their order: moscot and Waddington-OT
at their defaults have no growth prior, and PRESCIENT ranks the days).

Only a LineageSim member is written (its manifest's generator names LineageSim); anything else stops the script. A file
already there with the same contents is left as it is; one with other contents stops the script.
Usage  env/matrix/bin/python -I benchmark/sims/time_tier_days.py <member folder> [<member folder> ...]
"""
import csv
import json
import os
import sys

import numpy as np

NAME = 'time_tier_days.csv'


def days_of(folder):
    """(cells, the time tier's day of each cell, record) for a LineageSim member."""
    with open(os.path.join(folder, 'manifest.json')) as fh:
        man = json.load(fh)
    if 'lineagesim' not in str(man.get('generator', '')).lower():
        raise SystemExit(f'{folder}: not a LineageSim member (generator {man.get("generator")!r})')
    with open(os.path.join(folder, 'obs.csv'), newline='') as fh:
        rd = csv.reader(fh)
        head = next(rd)
        ic, iday = head.index('cell'), head.index('day')
        rows = [(int(r[ic]), float(r[iday])) for r in rd]
    cells = np.array([c for c, _ in rows])
    day = np.array([d for _, d in rows])
    assert np.array_equal(cells, np.arange(len(cells))), folder
    early = float(max(man['early_days']))
    last = float(max(float(d) for d in man['days']))
    assert float(day.max()) == last and early < last, (folder, early, last)
    tt = np.where(day <= early, early, last)
    rec = dict(early_depth=early, last_depth=last, early_cells=int((day <= early).sum()),
               later_cells=int((day > early).sum()))
    return cells, tt, rec


def text(cells, tt):
    def num(d):
        return str(int(d)) if float(d).is_integer() else repr(float(d))
    return 'cell,day\n' + ''.join(f'{c},{num(d)}\n' for c, d in zip(cells, tt))


def write(folder):
    cells, tt, rec = days_of(folder)
    body = text(cells, tt)
    path = os.path.join(folder, NAME)
    if os.path.exists(path):
        with open(path) as fh:
            if fh.read() != body:
                raise SystemExit(f'{path}: already there with other contents')
        return dict(rec, written=False)
    tmp = path + '.part'
    with open(tmp, 'w') as fh:
        fh.write(body)
    os.rename(tmp, path)
    return dict(rec, written=True)


if __name__ == '__main__':
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    for f in sys.argv[1:]:
        r = write(f)
        print(os.path.basename(os.path.normpath(f)), json.dumps(r))
