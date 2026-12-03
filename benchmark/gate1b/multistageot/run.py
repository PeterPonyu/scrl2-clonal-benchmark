"""Gate 1b, try tool 3: MultistageOT, one run on the shared CellTag inputs.

Feasibility only (notes/benchmark/GATE1B.md): no score, no truth read, and the clone column of obs.csv is never read
(only the columns named in KEEP are kept from each row).

Tool: github.com/dahlinlab/MultistageOT at 5c4e6be (last commit, 2026-11-01), packages/models/multistageot.py used as
the README shows (`from packages.models.multistageot import MultistageOT`, the repository root on sys.path). No
change to the code.

Parameters. MultistageOT(initial_cells, terminal_cells, n_groups, epsilon) has no default for n_groups or epsilon
(both None). The values are those of the repository's real-data tutorial
(scripts/notebooks/real_data/paul2015/main.ipynb): n_groups = 20, epsilon = 0.055, on the 50 principal components.
fit() runs at its own defaults (verbose True, patience 1, tolerance 1e-8); the tutorial's extra proximal-point step
(proximal_sinkhorn) is not a default and is not run.
  initial_cells  = the 1,700 start cells; terminal_cells = the 3,418 end cells (Reprogrammed and Failed);
  fate_groups    = {'Reprogrammed': its end cells, 'Failed': its end cells}.
Input: pca50.npy as a DataFrame (cells x 50), index = cell index, as the tutorial passes adata.obsm['X_pca'].

Output: results/benchmark/gate1b/multistageot/shares.npz (shares = cell_fate_probabilities in the order
Reprogrammed, Failed; cells = the DataFrame's index).

Usage (from the repository root, through the wrapper):
  bash benchmark/gate1b/run_capped.sh multistageot 0 -- env/bench-msot/bin/python -I benchmark/gate1b/multistageot/run.py
"""
import csv
import json
import os
import sys
import time

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..', '..'))
INP = os.path.join(ROOT, 'results', 'benchmark', 'gate1b', 'inputs', 'celltag')
OUT = os.path.join(ROOT, 'results', 'benchmark', 'gate1b', 'multistageot')
SRC = os.path.join(ROOT, 'env', 'bench-src', 'multistageot')
FATES = ('Reprogrammed', 'Failed')
KEEP = ('cell', 'is_start', 'end')   # never 'clone'
N_GROUPS = 20
EPSILON = 0.055


def read_obs():
    with open(os.path.join(INP, 'obs.csv'), newline='') as fh:
        rd = csv.reader(fh)
        head = next(rd)
        idx = [head.index(k) for k in KEEP]
        rows = [[row[i] for i in idx] for row in rd]
    cell = np.asarray([r[0] for r in rows], int)
    assert np.array_equal(cell, np.arange(len(cell)))
    return cell, np.asarray([r[1] for r in rows]) == 'True', np.asarray([r[2] for r in rows], dtype=object)


def main():
    t0 = time.time()
    os.makedirs(OUT, exist_ok=True)
    sys.path.insert(0, SRC)
    from packages.models.multistageot import MultistageOT

    cell, is_start, end = read_obs()
    pcs = np.load(os.path.join(INP, 'pca50.npy'))
    data = pd.DataFrame(pcs, index=cell)
    initial = [int(i) for i in cell[is_start]]
    fate_groups = {f: [int(i) for i in cell[end == f]] for f in FATES}
    terminal = sorted(fate_groups[FATES[0]] + fate_groups[FATES[1]])
    info = dict(cells=int(len(cell)), dims=int(pcs.shape[1]), initial_cells=len(initial), terminal_cells=len(terminal),
                intermediate_cells=int(len(cell) - len(initial) - len(terminal)), n_groups=N_GROUPS, epsilon=EPSILON)
    print('## inputs', json.dumps(info), flush=True)

    msot = MultistageOT(initial_cells=initial, terminal_cells=terminal, n_groups=N_GROUPS, epsilon=EPSILON)
    t1 = time.time()
    msot.fit(data)
    print('\n## fit done in %.1f s' % (time.time() - t1), flush=True)
    t2 = time.time()
    cfp = msot.cell_fate_probabilities(fate_groups)
    print('## cell_fate_probabilities done in %.1f s' % (time.time() - t2), flush=True)

    raw = cfp.loc[:, list(FATES)].to_numpy(dtype=np.float64)
    cells = np.asarray(cfp.index, dtype=np.int64)
    rs = raw.sum(1)
    ok = np.isfinite(raw).all(1) & (rs > 0)
    np.savez(os.path.join(OUT, 'shares.npz'), shares=raw, cells=cells, fates=np.asarray(FATES))
    info.update(output_shape=list(raw.shape), rowsum_min=float(np.nanmin(rs)), rowsum_max=float(np.nanmax(rs)),
                cells_without_estimate=int(len(cell) - ok.sum()), seconds=round(time.time() - t0, 1))
    with open(os.path.join(OUT, 'run_info.json'), 'w') as fh:
        json.dump(info, fh, indent=1)
    print('## done', json.dumps(info), flush=True)


if __name__ == '__main__':
    main()
