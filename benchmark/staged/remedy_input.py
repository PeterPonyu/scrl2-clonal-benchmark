"""Rule 1 on one of claim 1's simulated inputs (notes/benchmark/PROTOCOL.md, sections 8.3 and 9.1;
benchmark/stageb/score_perturbed.entrant_run): the remedied runs to make after the defaults, where a default run stopped
(not finished, or no estimate for any of the base member's scored cells as they lie in the input, through its
full_cell.npy, as benchmark/stagec/claim1_dev.py reads them) and the remedied run has not been made.
Usage  env/matrix/bin/python -I benchmark/staged/remedy_input.py <input folder> <base member folder> --runs DIR
Prints one line per remedied run to make: <input folder> <remedied tool>.
"""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'benchmark', 'stageb'))
from score_perturbed import REMEDIED, read_run  # noqa: E402


def needed(inp, base, runs):
    with open(os.path.join(inp, 'manifest.json')) as fh:
        man = json.load(fh)
    ends, n = list(man['ends']), int(man['cells'])
    full = np.load(os.path.join(inp, 'full_cell.npy'))
    scored = np.asarray(np.load(os.path.join(base, 'truth.npz'))['scored'], int)
    rows = np.flatnonzero(np.isin(full, scored))
    d = os.path.join(runs, os.path.basename(os.path.normpath(inp)))
    out = []
    for tool, remedy in REMEDIED.items():
        P, _ = read_run(d, tool, ends, n)
        stopped = P is None or not np.all(np.isfinite(P[rows]), 1).any()
        if stopped and not os.path.exists(os.path.join(d, remedy, 'run_status.json')):
            out.append((inp, remedy))
    return out


if __name__ == '__main__':
    a = sys.argv[1:]
    runs = a[a.index('--runs') + 1]
    for folder, remedy in needed(a[0], a[1], runs):
        print(folder, remedy)
