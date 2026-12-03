"""Rule 1 on a simulated triplet (notes/benchmark/PROTOCOL.md, section 8.3; benchmark/stageb/score_perturbed.entrant_run):
the remedied runs to make, after the defaults, where a default run stopped (not finished, or no estimate for any of the
progenitors the triplet's scorer reads in that member: benchmark/stagec/score_triplet.py). The remedy follows a
failure only, so it is made for those members alone.
Usage  env/matrix/bin/python -I benchmark/staged/remedy_needed.py <base> <changed> <thinned> --runs DIR
Prints one line per remedied run to make: <member folder> <remedied tool>.
"""
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'benchmark', 'stageb'))
sys.path.insert(0, os.path.join(ROOT, 'benchmark', 'stagec'))
from score_perturbed import REMEDIED, read_run  # noqa: E402
from score_triplet import Member  # noqa: E402


def needed(folders, runs):
    B, C, H = (Member(f) for f in folders)
    keys = [k for k in B.early if k in C.key and k in H.key]
    out = []
    for M in (B, C, H):
        rows = np.array([M.key[k] for k in keys], int)
        for tool, remedy in REMEDIED.items():
            base = os.path.join(runs, M.name)
            P, _ = read_run(base, tool, M.ends, M.n)
            stopped = P is None or not np.all(np.isfinite(P[rows]), 1).any()
            if stopped and not os.path.exists(os.path.join(base, remedy, 'run_status.json')):
                out.append((M.folder, remedy))
    return out


if __name__ == '__main__':
    a = sys.argv[1:]
    runs = a[a.index('--runs') + 1]
    for folder, remedy in needed(a[:3], runs):
        print(folder, remedy)
