"""Gate 1b, try tool 1: population balance analysis (PBA), one run on the shared CellTag inputs.

Feasibility only (notes/benchmark/GATE1B.md): no score, no truth read, and the clone column of obs.csv is never read
(only the columns named in KEEP are kept from each row).

Tool: github.com/AllonKleinLab/PBA at ad85593 (last commit, 2019-04-25), in env/bench-src/pba with
benchmark/gate1b/pba/py3_print.patch applied (print statements ported to Python 3; nothing else changed).

Steps, as the README's "run each step separately" path (PBA_pipeline.py calls the same scripts through
os.system('python ...'), which would pick whatever `python` is on PATH, so each script is called with this
interpreter instead):
  compute_Linv.py -e edge_list.csv                   -> Linv.npy (dense pseudo-inverse of the graph Laplacian)
  compute_potential.py -R R.npy                      -> V.npy
  compute_fate_probabilities.py -S S.npy -e edge_list.csv -D 1.0   -> B.npy (cells x fates)
compute_mean_first_passage_times.py is not run (PBA_pipeline.py skips it above 1,000 cells).

Inputs built here (PBA has no default for R or S; the rule follows the README's bifurcation example, the one with a
start population and sinks: R > 0 on the sources, R < 0 on the sinks, sum(R) = 0, S = -R on each sink's own fate):
  - edge list: the shared 15-NN graph (knn15_distances.npz: each cell's 15 nearest neighbours), self pairs dropped,
    each undirected pair written once as "i,j" with i < j, as PBA's compute_knn_graph.py writes it;
  - R: +0.2 on each start cell (the example's per-source value), -0.2 * n_start / n_end on each end cell, 0 elsewhere;
  - S: n x 2 (Reprogrammed, Failed), S[i, fate(i)] = -R[i] on the end cells, 0 elsewhere;
  - D = 1.0 (the README's default).
Output: results/benchmark/gate1b/pba/shares.npz (shares = B, cells = all indices, raw = B). Linv.npy (n x n float64,
2.8 GB) is deleted after B is read.

Usage (from the repository root, through the wrapper):
  bash benchmark/gate1b/run_capped.sh pba 0 -- env/bench-pba/bin/python -I benchmark/gate1b/pba/run.py
"""
import csv
import json
import os
import subprocess
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..', '..'))
INP = os.path.join(ROOT, 'results', 'benchmark', 'gate1b', 'inputs', 'celltag')
OUT = os.path.join(ROOT, 'results', 'benchmark', 'gate1b', 'pba')
WORK = os.path.join(OUT, 'work')
SRC = os.path.join(ROOT, 'env', 'bench-src', 'pba')
FATES = ('Reprogrammed', 'Failed')
KEEP = ('cell', 'day', 'is_start', 'end', 'is_root')   # never 'clone'
SOURCE_RATE = 0.2
D = 1.0


def read_obs():
    with open(os.path.join(INP, 'obs.csv'), newline='') as fh:
        rd = csv.reader(fh)
        head = next(rd)
        idx = [head.index(k) for k in KEEP]
        rows = [[row[i] for i in idx] for row in rd]
    cols = {k: [r[j] for r in rows] for j, k in enumerate(KEEP)}
    cell = np.asarray(cols['cell'], int)
    assert np.array_equal(cell, np.arange(len(cell)))
    return dict(cell=cell, day=np.asarray(cols['day'], int), is_start=np.asarray(cols['is_start']) == 'True',
                end=np.asarray(cols['end'], dtype=object), is_root=np.asarray(cols['is_root']) == 'True')


def knn_pairs():
    z = np.load(os.path.join(INP, 'knn15_distances.npz'), allow_pickle=False)
    assert z['format'].item() in (b'csr', 'csr')
    n = int(z['shape'][0])
    rows = np.repeat(np.arange(n), np.diff(z['indptr']))
    cols = z['indices'].astype(np.int64)
    m = rows != cols
    a, b = np.minimum(rows[m], cols[m]), np.maximum(rows[m], cols[m])
    key = np.unique(a * n + b)
    return n, key // n, key % n


def step(script, *args):
    cmd = [sys.executable, '-I', os.path.join(SRC, script)] + list(args)
    print('## running', ' '.join(cmd), flush=True)
    t0 = time.time()
    rc = subprocess.call(cmd)
    print('## %s exit %d after %.1f s' % (script, rc, time.time() - t0), flush=True)
    if rc != 0:
        sys.exit(rc)


def main():
    t0 = time.time()
    os.makedirs(WORK, exist_ok=True)
    obs = read_obs()
    n, ei, ej = knn_pairs()
    assert n == len(obs['cell'])
    with open(os.path.join(WORK, 'edge_list.csv'), 'w') as fh:
        fh.write('\n'.join('%d,%d' % (i, j) for i, j in zip(ei, ej)))
    start = obs['is_start']
    endm = np.isin(obs['end'], FATES)
    n_start, n_end = int(start.sum()), int(endm.sum())
    R = np.zeros(n)
    R[start] = SOURCE_RATE
    R[endm] = -SOURCE_RATE * n_start / n_end
    S = np.zeros((n, len(FATES)))
    for j, f in enumerate(FATES):
        S[obs['end'] == f, j] = -R[obs['end'] == f]
    np.save(os.path.join(WORK, 'R.npy'), R)
    np.save(os.path.join(WORK, 'S.npy'), S)
    info = dict(cells=n, edges=int(len(ei)), start_cells=n_start, end_cells=n_end, R_source=SOURCE_RATE,
                R_sink=float(-SOURCE_RATE * n_start / n_end), R_sum=float(R.sum()), D=D,
                S_colsums=[float(x) for x in S.sum(0)])
    print('## inputs', json.dumps(info), flush=True)

    el = os.path.join(WORK, 'edge_list.csv')
    step('compute_Linv.py', '-e', el)
    step('compute_potential.py', '-R', os.path.join(WORK, 'R.npy'))
    step('compute_fate_probabilities.py', '-S', os.path.join(WORK, 'S.npy'), '-e', el, '-D', repr(D))

    B = np.load(os.path.join(WORK, 'B.npy'))
    linv = os.path.join(WORK, 'Linv.npy')
    if os.path.exists(linv):
        info['Linv_bytes'] = os.path.getsize(linv)
        os.remove(linv)
    fin = np.isfinite(B).all(1)
    rs = B.sum(1)
    info.update(B_shape=list(B.shape), rows_nonfinite=int((~fin).sum()),
                rowsum_min=float(np.nanmin(rs)), rowsum_max=float(np.nanmax(rs)),
                B_min=float(np.nanmin(B)), B_max=float(np.nanmax(B)))
    ok = fin & (rs > 0)
    info['cells_without_estimate'] = int((~ok).sum())
    np.savez(os.path.join(OUT, 'shares.npz'), shares=B, cells=np.arange(n), raw=B, fates=np.asarray(FATES))
    info['seconds'] = round(time.time() - t0, 1)
    with open(os.path.join(OUT, 'run_info.json'), 'w') as fh:
        json.dump(info, fh, indent=1)
    print('## done', json.dumps(info), flush=True)


if __name__ == '__main__':
    main()
