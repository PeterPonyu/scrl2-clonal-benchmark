"""Stage B entrant: population balance analysis (PBA), gate 1b's runner (benchmark/gate1b/pba/run.py) ported to any
dataset's shared inputs (benchmark/stageb/include/shared.py; the dataset is named by BENCH_DATASET).

No truth is read and no score is computed. The clone column of obs.csv is never read (shared.obs keeps only the
columns named in its KEEP).

Tool: github.com/AllonKleinLab/PBA at ad85593 (last commit, 2019-04-25), in env/bench-src/pba with
benchmark/gate1b/pba/py3_print.patch applied (print statements ported to Python 3; nothing else changed).

Steps, as the README's "run each step separately" path (PBA_pipeline.py calls the same scripts through
os.system('python ...'), which would pick whatever `python` is on PATH, so each script is called with this
interpreter instead):
  compute_Linv.py -e edge_list.csv                   -> Linv.npy (dense pseudo-inverse of the graph Laplacian)
  compute_potential.py -R R.npy                      -> V.npy
  compute_fate_probabilities.py -S S.npy -e edge_list.csv -D 1.0   -> B.npy (cells x ends)
compute_mean_first_passage_times.py is not run (PBA_pipeline.py skips it above 1,000 cells).

Inputs built here (PBA has no default for R or S; the rule follows the README's bifurcation example, the one with a
start population and sinks: R > 0 on the sources, R < 0 on the sinks, sum(R) = 0, S = -R on each sink's own fate):
  - edge list: the shared 15-NN graph (knn15_distances.npz: each cell's 15 nearest neighbours), self pairs dropped,
    each undirected pair written once as "i,j" with i < j, as PBA's compute_knn_graph.py writes it;
  - R: +0.2 on each start cell (is_start; the example's per-source value), -0.2 * n_start / n_end on each end cell (the
    cells of every end in the manifest), 0 elsewhere;
  - S: n x K, one column per end in the manifest's order, S[i, end(i)] = -R[i] on the end cells, 0 elsewhere;
  - D = 1.0 (the README's default).
Output (S.out_dir('pba'), i.e. $BENCH_OUT/pba): shares.npz with shares = B as written (rows already sum to 1, so no
renormalisation; a row that is not finite or has no positive mass is NaN, i.e. no estimate), fates, and raw = B;
summary.json; run_info.json; work/ (edge_list.csv, R.npy, S.npy, V.npy, B.npy). Linv.npy (n x n float64) is deleted
after B is read.

Changed from gate 1b's runner, and why:
  - The dataset, its inputs folder, its ends and the output folder come from shared.py, so one runner serves every
    dataset. obs is read by shared.obs (the same columns; the clone column is never read).
  - The sinks are the cells of every end in the manifest, and S has one column per end in the manifest's order (gate 1b
    hard-coded Reprogrammed and Failed, which is CellTag's manifest order, so CellTag's inputs are unchanged).
  - shares are written by S.save_shares: a cells x ends array whose rows without an estimate are NaN. Gate 1b wrote B as
    it is and counted the rows that were not finite or had no positive mass as without an estimate in run_info.json;
    those rows are now NaN in shares (none on CellTag in gate 1b), and B itself is kept as raw. The array `cells`
    (= all indices) is dropped: row i is cell i.
  - env/bench-pba holds numpy only (PBA's scripts need nothing else). shared.py imports scipy only inside the two
    readers that need it (graph, x_log1p), which this runner does not call; the graph is read from the .npz arrays
    with numpy as gate 1b read it.
Size: Linv is a dense n x n float64 (2.8 GB at CellTag's 18,803 cells; 19.3 GB at LARRY's 49,116 cells), and
np.linalg.pinv needs several such matrices, so time grows as n^3 and memory as n^2 (gate 1b, CellTag: 18 min and
23.5 GiB of the 30 min and 32 GiB caps).

Usage (from the repository root, through the wrapper):
  BENCH_DATASET=<celltag|larry> BENCH_OUT=<folder> BENCH_RUN_DIR=<folder> \
    bash benchmark/stageb/run_capped.sh pba -- env/bench-pba/bin/python -I benchmark/stageb/entrants/pba/run.py
"""
import json
import os
import subprocess
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', '..', 'include'))
import shared as S  # noqa: E402

SRC = os.path.join(S.ROOT, 'env', 'bench-src', 'pba')
SOURCE_RATE = 0.2
D = 1.0
# The settings grid (notes/benchmark/SETTINGS_GRID.md, PBA ad85593), copied from that file: setting 1, the defaults,
# then reading A's source rate halved and doubled (the sinks rescale to keep R's sum at 0, and S follows).
# BENCH_SETTING=<id> writes to pba_<id>.
SETTINGS = {
    'PBA-1': {},
    'PBA-A1': {'sources': {'source_rate': 0.1}},
    'PBA-A2': {'sources': {'source_rate': 0.4}},
}


def knn_pairs():
    """The shared 15-NN graph as undirected pairs (i < j), self pairs dropped, each pair once (gate 1b's reading)."""
    z = np.load(os.path.join(S.INP, 'knn15_distances.npz'), allow_pickle=False)
    assert z['format'].item() in (b'csr', 'csr')
    n = int(z['shape'][0])
    rows = np.repeat(np.arange(n), np.diff(z['indptr']))
    cols = z['indices'].astype(np.int64)
    m = rows != cols
    a, b = np.minimum(rows[m], cols[m]), np.maximum(rows[m], cols[m])
    key = np.unique(a * n + b)
    return n, key // n, key % n


NATIVE = os.environ.get('BENCH_PBA_NATIVE', '') == '1'
NAME = 'pba_native' if NATIVE else 'pba'


def native_pairs():
    """The native arm (BENCH_PBA_NATIVE=1; plan, section 22): the graph of the README's first step,
    compute_knn_graph.py, at its code's defaults, its steps reproduced in Python 3 (the script is Python 2 and stops
    on a SyntaxError in this environment), vectorised where the script loops, with the same result:
      the expression as stored, every gene expressed in at least one cell (shared.full_expression), dense;
      -N False: no row normalisation; -E -10000 and -V 0: genes with mean above -10000 and variance / (|mean| + 1e-4)
      above 0 (genes with any variance); -p 50: PCA by the script's own fallback without scikit-learn (absent here, as
      in the script's except branch): centred, covariance, numpy eigh, the top 50 eigenvectors; Euclidean distances;
      -k 10: for each cell, every cell at a distance at most its 11th smallest (itself included), self pairs dropped,
      each undirected pair once (the script's set of sorted pairs).
    The README's thresholds (-E 0.05, -V 2) and the pipeline script's -p 60 differ from the code's defaults; the
    code's defaults are the released function's (section 22, line 2)."""
    # env/bench-pba holds numpy only: the exported matrix of expressed genes (benchmark/stagec/native/export_genes.py),
    # a CSR .npz, is rebuilt dense with numpy.
    z = np.load(os.path.join(S.ROOT, 'results', 'benchmark', 'stagec', 'native_inputs', S.DATASET,
                             'X_expressed_stored.npz'), allow_pickle=False)
    assert z['format'].item() in (b'csr', 'csr')
    n_rows, n_cols = (int(v) for v in z['shape'])
    E = np.zeros((n_rows, n_cols), dtype=np.float64)
    E[np.repeat(np.arange(n_rows), np.diff(z['indptr'])), z['indices']] = z['data']
    mean = E.mean(0)
    keep = (mean > -10000) & (E.var(0) / (np.abs(mean + 1e-4)) > 0)
    E = E[:, keep]
    E -= E.mean(0)
    C = np.cov(E, rowvar=False)
    evals, evecs = np.linalg.eigh(C)
    del C
    order = np.argsort(evals)[::-1][:50]
    P = E @ evecs[:, order]
    del E, evecs
    n = P.shape[0]
    sq = (P * P).sum(1)
    pairs = set()
    for i0 in range(0, n, 2000):                    # distances by blocks of rows, as the script's rows
        blk = slice(i0, min(n, i0 + 2000))
        d = np.sqrt(np.maximum(sq[blk, None] + sq[None, :] - 2 * P[blk] @ P.T, 0))
        kth = np.sort(d, axis=1)[:, 10][:, None]
        rr, cc = np.nonzero(d <= kth)
        rr = rr + i0
        m = rr != cc
        a, b = np.minimum(rr[m], cc[m]), np.maximum(rr[m], cc[m])
        pairs.update(zip(a.tolist(), b.tolist()))
    key = np.array(sorted(a * n + b for a, b in pairs), dtype=np.int64)
    S.stamp('native graph: genes kept', int(keep.sum()), '; PCA 50; k 10; pairs', len(key))
    return n, key // n, key % n


def sources_and_sinks(o, n, rate=SOURCE_RATE):
    """R (sources +rate, 0.2 at the defaults, on the start cells, sinks on the end cells of every end, summing to 0)
    and S (n x ends)."""
    start = o['is_start']
    endm = np.isin(o['end'], S.FATES)
    n_start, n_end = int(start.sum()), int(endm.sum())
    R = np.zeros(n)
    R[start] = rate
    R[endm] = -rate * n_start / n_end
    sink = np.zeros((n, len(S.FATES)))
    for j, f in enumerate(S.FATES):
        sink[o['end'] == f, j] = -R[o['end'] == f]
    return R, sink, n_start, n_end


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
    S.setting(SETTINGS)
    calls = dict(sources=S.call('sources', {'source_rate': SOURCE_RATE}),
                 compute_fate_probabilities=S.call('compute_fate_probabilities', {'D': D}))
    S.plan()
    rate = calls['sources']['source_rate']
    out = S.out_dir(NAME)
    work = os.path.join(out, 'work')
    os.makedirs(work, exist_ok=True)
    o = S.obs()
    n, ei, ej = native_pairs() if NATIVE else knn_pairs()
    assert n == len(o['cell'])
    S.stamp('dataset', S.DATASET, '; inputs', S.INP, '; ends', list(S.FATES))
    with open(os.path.join(work, 'edge_list.csv'), 'w') as fh:
        fh.write('\n'.join('%d,%d' % (i, j) for i, j in zip(ei, ej)))
    R, sink, n_start, n_end = sources_and_sinks(o, n, rate)
    np.save(os.path.join(work, 'R.npy'), R)
    np.save(os.path.join(work, 'S.npy'), sink)
    info = dict(dataset=S.DATASET, cells=n, edges=int(len(ei)), fates=list(S.FATES), start_cells=n_start,
                end_cells=n_end, end_cells_by_fate={f: int((o['end'] == f).sum()) for f in S.FATES},
                R_source=rate, R_sink=float(-rate * n_start / n_end), R_sum=float(R.sum()), D=D,
                S_colsums=[float(x) for x in sink.sum(0)])
    print('## inputs', json.dumps(info), flush=True)

    el = os.path.join(work, 'edge_list.csv')
    step('compute_Linv.py', '-e', el)
    step('compute_potential.py', '-R', os.path.join(work, 'R.npy'))
    step('compute_fate_probabilities.py', '-S', os.path.join(work, 'S.npy'), '-e', el, '-D',
         repr(calls['compute_fate_probabilities']['D']))

    B = np.load(os.path.join(work, 'B.npy'))
    linv = os.path.join(work, 'Linv.npy')
    if os.path.exists(linv):
        info['Linv_bytes'] = os.path.getsize(linv)
        os.remove(linv)
    assert B.shape == (n, len(S.FATES)), B.shape
    fin = np.isfinite(B).all(1)
    rs = B.sum(1)
    info.update(B_shape=list(B.shape), rows_nonfinite=int((~fin).sum()),
                rowsum_min=float(np.nanmin(rs)), rowsum_max=float(np.nanmax(rs)),
                B_min=float(np.nanmin(B)), B_max=float(np.nanmax(B)))
    ok = fin & (rs > 0)
    info['cells_without_estimate'] = int((~ok).sum())
    shares = np.where(ok[:, None], B, np.nan)
    S.save_shares(NAME, shares,
                  note='PBA fate probabilities B over the ends, rows as written (no renormalisation); rows that are '
                       'not finite or have no positive mass are NaN',
                  versions=dict(pba='github.com/AllonKleinLab/PBA ad85593 + benchmark/gate1b/pba/py3_print.patch',
                                numpy=np.__version__, python=sys.version.split()[0]),
                  settings=dict(steps='compute_Linv, compute_potential, compute_fate_probabilities (README, separate '
                                      'steps); mean first passage times not run',
                                edges=("compute_knn_graph.py's code defaults (-E -10000, -V 0, -N False, -p 50, "
                                       '-k 10) on every expressed gene as stored' if NATIVE else
                                       'shared 15-NN graph (knn15_distances), undirected, self pairs dropped'),
                                R='+%g on each start cell, -%g * n_start / n_end on each end cell, 0 elsewhere'
                                  % (rate, rate),
                                S='n x ends, -R on each end cell in its own end', D=D,
                                start_cells=n_start, end_cells=n_end),
                  raw=dict(raw=B))
    info['seconds'] = round(time.time() - t0, 1)
    with open(os.path.join(out, 'run_info.json'), 'w') as fh:
        json.dump(info, fh, indent=1)
    print('## done', json.dumps(info), flush=True)


if __name__ == '__main__':
    main()
