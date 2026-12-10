"""Check one method's run on a simulated dataset against the simulator's exact truth.

A quick installation check, not the study's scoring (that is benchmark/confirm/score.py). It reads the run's shares
(shares.npz from the Python runners, shares.csv from the R runners) and the dataset's truth.npz, and prints:
  cells, with_estimate     how many cells the method gave fate probabilities for (some methods cover only some cells)
  row_sum_range            each row should sum to 1
  brier_vs_truth           mean Brier score against the exact fate probabilities, on the cells that are not end cells
  brier_abundance_floor    the same for a guess that ignores the cell and uses only how many cells reach each fate

Usage  env/matrix/bin/python -I benchmark/sims/check_run.py <dataset folder> <run folder>
"""
import json
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
import scores as S  # noqa: E402


def read_shares(run):
    if os.path.exists(os.path.join(run, 'shares.npz')):
        z = np.load(os.path.join(run, 'shares.npz'), allow_pickle=True)
        return z['shares'], [str(f) for f in z['fates']], None
    d = pd.read_csv(os.path.join(run, 'shares.csv'))
    fates = [c for c in d.columns if c != 'cell']
    return d[fates].to_numpy(float), fates, d['cell'].astype(str).to_numpy()


def main(sim, run):
    ends = list(json.load(open(os.path.join(sim, 'manifest.json')))['ends'])
    truth = np.load(os.path.join(sim, 'truth.npz'))['p_true']
    obs = pd.read_csv(os.path.join(sim, 'obs.csv'))
    X, fates, cells = read_shares(run)
    if cells is not None and not (cells == obs['cell'].astype(str).to_numpy()).all():
        sys.exit('the run lists its cells in another order than obs.csv')
    if X.shape[0] != truth.shape[0]:
        sys.exit(f'the run has {X.shape[0]} rows, the dataset {truth.shape[0]} cells')
    X = X[:, [fates.index(e) for e in ends]]
    has = np.all(np.isfinite(X), 1)
    end = obs['end'].fillna('').astype(str).to_numpy()
    rows = has & (end == '')
    counts = np.array([(end == e).sum() for e in ends], float)
    floor = np.tile(counts / counts.sum(), (rows.sum(), 1))
    print(json.dumps(dict(
        cells=int(X.shape[0]), with_estimate=int(has.sum()),
        row_sum_range=[round(float(X[has].sum(1).min()), 6), round(float(X[has].sum(1).max()), 6)],
        brier_vs_truth=round(float(S.brier(X[rows], truth[rows]).mean()), 4),
        brier_abundance_floor=round(float(S.brier(floor, truth[rows]).mean()), 4))))


if __name__ == '__main__':
    main(sys.argv[1], sys.argv[2])
