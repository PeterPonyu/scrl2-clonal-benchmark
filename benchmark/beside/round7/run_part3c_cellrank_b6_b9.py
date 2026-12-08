#!/usr/bin/env python3
"""A5 Part 3c: CellRank 2.4.0 documented alternative solver checks on B6 and B9.

In the frozen benchmark matrix, CellRank failed on B6_12000 and B9_12000 under both:
  - default: solver='gmres', use_petsc=False (petsc4py absent), tol=1e-6, check_sum_tol=1e-3
  - remedy:  solver='direct', use_petsc=False, check_sum_tol=1e-3

This script tests CellRank 2.4.0's four documented SciPy alternative solver settings
(cellrank/_utils/_docs.py::_absorption_utils, use_petsc=False, show_progress_bar=False):
  1. gmres_tol1e-12    : solver='gmres',    tol=1e-12, check_sum_tol=1e-3
  2. lgmres_tol1e-12   : solver='lgmres',   tol=1e-12, check_sum_tol=1e-3
  3. bicgstab_tol1e-12 : solver='bicgstab', tol=1e-12, check_sum_tol=1e-3
  4. gcrotmk_tol1e-12  : solver='gcrotmk',  tol=1e-12, check_sum_tol=1e-3

Also performs a non-mutating Markov-chain structural reachability diagnostic on (Q, S)
to distinguish iterative-solver non-convergence from exact structural non-reachability
(absorbing transient components where I - Q is mathematically singular).

If any solver finishes cleanly, scores shares on open clones ONLY via benchmark/confirm/score.py.
Explicitly records scRL on B6 as not rerun (end population 'Cholinergic cells' labels no grid point).

Usage:
  env/matrix/bin/python -I benchmark/beside/round7/run_part3c_cellrank_b6_b9.py --dry-run
  env/matrix/bin/python -I benchmark/beside/round7/run_part3c_cellrank_b6_b9.py --cores 22
"""
import argparse
import json
import os
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..', '..'))
BENCH = os.path.join(ROOT, 'benchmark')
OUT = os.path.join(ROOT, 'results', 'benchmark', 'beside', 'round7', 'fills', 'cellrank_solvers')
CONFIRM_IN = os.path.join(ROOT, 'results', 'benchmark', 'confirm', 'inputs')
PY_MAIN = os.path.join(ROOT, 'env', 'bench-main', 'bin', 'python')

DATASETS = ('B6', 'B9')
SOLVERS = (
    ('gmres_tol1e-12', dict(solver='gmres', use_petsc=False, tol=1e-12, check_sum_tol=1e-3, show_progress_bar=False)),
    ('lgmres_tol1e-12', dict(solver='lgmres', use_petsc=False, tol=1e-12, check_sum_tol=1e-3, show_progress_bar=False)),
    ('bicgstab_tol1e-12', dict(solver='bicgstab', use_petsc=False, tol=1e-12, check_sum_tol=1e-3, show_progress_bar=False)),
    ('gcrotmk_tol1e-12', dict(solver='gcrotmk', use_petsc=False, tol=1e-12, check_sum_tol=1e-3, show_progress_bar=False)),
)

WORKER_CODE = r"""
import json, os, sys, time, traceback
import numpy as np
import pandas as pd
import scipy.sparse as sp
import scipy.sparse.csgraph as csg
import anndata as ad
import cellrank as cr

ROOT = sys.argv[1]
DS = sys.argv[2]
INP = sys.argv[3]
RUN_DIR = sys.argv[4]
MODE = sys.argv[5]
SOLVER_NAME = sys.argv[6]
SOLVER_KW = json.loads(sys.argv[7])

sys.path.insert(0, os.path.join(ROOT, 'benchmark', 'stageb', 'include'))
os.environ['BENCH_DATASET'] = DS
os.environ['BENCH_INPUTS_DIR'] = INP
os.environ['BENCH_INPUTS'] = INP
os.environ['BENCH_PARTITION'] = os.path.join(INP, 'partition.csv')
os.environ['BENCH_OUT'] = RUN_DIR
os.environ['BENCH_RUN_DIR'] = RUN_DIR
import shared as S

o = S.obs()
conn, dist = S.graph()
n = len(o['cell'])
names = np.array([str(i) for i in range(n)])
a = ad.AnnData(obs=pd.DataFrame({'dpt_pseudotime': S.dpt()}, index=names),
               obsp={'connectivities': conn, 'distances': dist})
pk = cr.kernels.PseudotimeKernel(a, time_key='dpt_pseudotime').compute_transition_matrix(show_progress_bar=False)
g = cr.estimators.GPCCA(pk)
g.set_terminal_states({f: list(names[o['end'] == f]) for f in S.FATES})

if MODE == 'diagnose':
    data = g._rec_trans_states(None, ctx='fate_probs')
    q = sp.csr_matrix(data.q)
    s_mat = np.asarray(data.s, float)
    n_trans = q.shape[0]
    n_rec = len(data.rec_indices)
    # Reverse BFS on Q from transient nodes with direct positive transition to any recurrent state (row_sum(S) > 0)
    direct = np.flatnonzero(s_mat.sum(1) > 0)
    # Build reversed adjacency of Q (edge j -> i if Q[i, j] > 0)
    qt = q.T.tocsr()
    reach = np.zeros(n_trans, dtype=bool)
    stack = list(direct)
    reach[direct] = True
    while stack:
        u = stack.pop()
        for v in qt.indices[qt.indptr[u]:qt.indptr[u + 1]]:
            if not reach[v]:
                reach[v] = True
                stack.append(v)
    unreach_trans_idx = data.trans_indices[~reach]
    obs_df = pd.read_csv(os.path.join(INP, 'obs.csv'), keep_default_na=False)
    scored_mask = obs_df['scored'].astype(str).isin(['True', 'true']).to_numpy()
    unreach_scored = int(scored_mask[unreach_trans_idx].sum())
    # Count strongly connected components among unreachable transient cells
    n_scc, labels = csg.connected_components(q, directed=True, connection='strong')
    unreach_sccs = int(len(np.unique(labels[~reach]))) if (~reach).any() else 0
    # Check row sums of T on transient cells
    t_row_sums = np.asarray(q.sum(1)).ravel() + s_mat.sum(1)
    # Check self-loops / sinks among unreachable
    diag = dict(
        dataset=DS,
        cellrank_version=cr.__version__,
        n_cells=int(n),
        n_fates=int(len(S.FATES)),
        n_recurrent=int(n_rec),
        n_transient=int(n_trans),
        n_transient_direct_to_recurrent=int(len(direct)),
        n_transient_reachable=int(reach.sum()),
        n_transient_unreachable=int((~reach).sum()),
        n_scored_cells_unreachable=unreach_scored,
        n_unreachable_sccs=unreach_sccs,
        T_row_sum_min=float(t_row_sums.min()),
        T_row_sum_max=float(t_row_sums.max()),
        I_minus_Q_structurally_singular=bool((~reach).any()),
    )
    print('DIAG_JSON:' + json.dumps(diag))
    sys.exit(0)

# Solver run mode
t0 = time.time()
print(f"[cellrank {cr.__version__}] {DS} {SOLVER_NAME}: kwargs={SOLVER_KW}", flush=True)
g.compute_fate_probabilities(**SOLVER_KW)
fp = g.fate_probabilities
fp_names = [str(x) for x in fp.names]
if set(fp_names) != set(S.FATES) or len(fp_names) != len(S.FATES):
    raise SystemExit(f"column mismatch: {fp_names} vs {list(S.FATES)}")
P = np.asarray(fp.X)[:, [fp_names.index(f) for f in S.FATES]]
S.save_shares(
    SOLVER_NAME, P,
    note=f'CellRank 2.4.0 alternative solver {SOLVER_NAME} on {DS}',
    versions=dict(cellrank=cr.__version__, anndata=ad.__version__, numpy=np.__version__),
    settings=dict(kernel='PseudotimeKernel, defaults', terminal_states='all end cells',
                  fate_probabilities=SOLVER_KW),
)
print(f"[cellrank] {DS} {SOLVER_NAME}: FINISHED in {time.time() - t0:.2f}s, shape={P.shape}", flush=True)
"""


def parse_cores(spec):
    cores = []
    for part in str(spec).split(','):
        part = part.strip()
        if not part:
            continue
        if '-' in part:
            a, b = part.split('-', 1)
            cores.extend(range(int(a), int(b) + 1))
        else:
            cores.append(int(part))
    return sorted(set(cores))


def cpus_str(grp):
    if len(grp) == 1:
        return str(grp[0])
    if grp == list(range(grp[0], grp[-1] + 1)):
        return f'{grp[0]}-{grp[-1]}'
    return ','.join(str(c) for c in grp)


def extract_last_error(log_text):
    lines = [ln.strip() for ln in log_text.splitlines() if ln.strip()]
    for ln in reversed(lines):
        if any(tok in ln for tok in ('Error:', 'Exception:', 'SystemExit:')):
            return ln
    return lines[-1] if lines else ''


def run_all(cores, timeout_s=600, dry_run=False):
    cstr = cpus_str(cores)
    n_threads = min(len(cores), 8)
    print(f'[part3c] Datasets={DATASETS}, solvers={[s[0] for s in SOLVERS]}, cores={cstr}, threads={n_threads}, '
          f'timeout={timeout_s}s', flush=True)

    if dry_run:
        ok = True
        for ds in DATASETS:
            inp = os.path.join(CONFIRM_IN, f'{ds}_12000')
            exists = os.path.exists(os.path.join(inp, 'manifest.json'))
            print(f'  {ds}: inp={os.path.relpath(inp, ROOT)} exists={exists}')
            ok &= exists
        print(f'  py_main={os.path.relpath(PY_MAIN, ROOT)} exists={os.path.exists(PY_MAIN)}')
        return 0 if (ok and os.path.exists(PY_MAIN)) else 1

    os.makedirs(OUT, exist_ok=True)
    os.makedirs(os.path.join(OUT, 'runs'), exist_ok=True)
    os.makedirs(os.path.join(OUT, 'scores'), exist_ok=True)

    setting = dict(
        made=time.strftime('%Y-%m-%d %H:%M:%S'),
        item='3c_cellrank_solvers',
        post_hoc=True,
        datasets=list(DATASETS),
        solvers={name: kw for name, kw in SOLVERS},
        cores=cstr,
        threads=n_threads,
        time_limit_s=int(timeout_s),
        host=os.uname().nodename,
        excluded=dict(
            B6_scrl="not rerun: end population 'Cholinergic cells' labels no grid point under default grid "
                    "(changing the grid is a different method setting)"
        ),
    )
    with open(os.path.join(OUT, 'setting.json'), 'w') as fh:
        json.dump(setting, fh, indent=1)

    env = os.environ.copy()
    env.update(dict(
        OMP_NUM_THREADS=str(n_threads),
        MKL_NUM_THREADS=str(n_threads),
        OPENBLAS_NUM_THREADS=str(n_threads),
        NUMBA_NUM_THREADS=str(n_threads),
        VECLIB_MAXIMUM_THREADS=str(n_threads),
        NUMEXPR_NUM_THREADS=str(n_threads),
        CUDA_VISIBLE_DEVICES='',
    ))

    tsv_rows = ['started\tdataset\tsolver\tcores\trc\tverdict\telapsed_s\tmax_rss_kb\terror_summary\n']
    diagnostics = {}
    solver_results = {}

    for ds in DATASETS:
        inp = os.path.join(CONFIRM_IN, f'{ds}_12000')
        ds_runs = os.path.join(OUT, 'runs', ds)
        os.makedirs(ds_runs, exist_ok=True)

        # 1. Non-mutating structural Markov-chain reachability diagnostic
        print(f'[part3c] Diagnosing PseudotimeKernel Markov chain on {ds}...', flush=True)
        proc = subprocess.run(
            ['taskset', '-c', cstr, PY_MAIN, '-I', '-c', WORKER_CODE, ROOT, ds, inp, ds_runs, 'diagnose', 'diag', '{}'],
            cwd=ROOT, env=env, capture_output=True, text=True, timeout=timeout_s,
        )
        if proc.returncode != 0:
            raise SystemExit(f'Diagnostic failed on {ds}: {proc.stderr}')
        diag_lines = [ln[len('DIAG_JSON:'):] for ln in proc.stdout.splitlines() if ln.startswith('DIAG_JSON:')]
        if not diag_lines:
            raise SystemExit(f'Diagnostic output missing DIAG_JSON on {ds}:\n{proc.stdout}\n{proc.stderr}')
        diag = json.loads(diag_lines[-1])
        diagnostics[ds] = diag
        print(f'  {ds} diagnostic: transient={diag["n_transient"]}, unreachable={diag["n_transient_unreachable"]} '
              f'(scored_unreachable={diag["n_scored_cells_unreachable"]}, '
              f'singular={diag["I_minus_Q_structurally_singular"]})', flush=True)

        # 2. Try each documented alternative solver setting once
        solver_results[ds] = {}
        for sname, skw in SOLVERS:
            sdir = os.path.join(ds_runs, sname)
            os.makedirs(sdir, exist_ok=True)
            logf = os.path.join(sdir, 'run.log')
            timef = os.path.join(sdir, 'time.txt')
            started = time.strftime('%Y-%m-%d %H:%M:%S')
            t0 = time.time()
            cmd = [
                '/usr/bin/time', '-v', '-o', timef,
                'taskset', '-c', cstr, 'timeout', '-k', '30', str(timeout_s),
                PY_MAIN, '-I', '-c', WORKER_CODE, ROOT, ds, inp, ds_runs, 'solve', sname, json.dumps(skw),
            ]
            with open(logf, 'w') as fh:
                rc = subprocess.run(cmd, cwd=ROOT, env=env, stdout=fh, stderr=subprocess.STDOUT).returncode
            elapsed_s = round(time.time() - t0, 2)
            finished = time.strftime('%Y-%m-%d %H:%M:%S')
            rss_kb = None
            if os.path.exists(timef):
                for ln in open(timef):
                    if 'Maximum resident set size' in ln:
                        rss_kb = int(ln.strip().split()[-1])
            log_txt = open(logf, errors='replace').read()
            if rc == 0:
                verdict = 'finished'
                err = ''
            elif rc in (124, 137) and elapsed_s >= timeout_s - 1:
                verdict = f'exceeded {timeout_s} s (the time limit)'
                err = verdict
            else:
                verdict = f'failed (exit {rc})'
                err = extract_last_error(log_txt)

            status_obj = dict(
                tool=sname,
                dataset=ds,
                exit_code=rc,
                verdict=verdict,
                elapsed=f'{int(elapsed_s // 60)}:{elapsed_s % 60:05.2f}',
                elapsed_s=elapsed_s,
                max_rss_kb=rss_kb,
                started=started,
                finished=finished,
                alone=1,
                scheduling_cap_gib=32,
                cpus=cstr,
                threads=n_threads,
                solver_kwargs=skw,
                error_summary=err,
            )
            with open(os.path.join(sdir, 'run_status.json'), 'w') as fh:
                json.dump(status_obj, fh, indent=1)

            solver_results[ds][sname] = status_obj
            tsv_rows.append(f"{started}\t{ds}\t{sname}\t{cstr}\t{rc}\t{verdict}\t{elapsed_s}\t{rss_kb}\t{err}\n")
            print(f'  {ds} {sname:18s}: rc={rc} verdict={verdict} ({elapsed_s:.2f}s) {err[:120]}', flush=True)

    with open(os.path.join(OUT, 'RUNS.tsv'), 'w') as fh:
        fh.writelines(tsv_rows)

    # 3. Score any finished solver on open clones ONLY via benchmark/confirm/score.py
    sys.path.insert(0, os.path.join(BENCH, 'confirm'))
    sys.path.insert(0, os.path.join(BENCH, 'beside'))
    import common as C
    import score as SC
    SC.confirmation_guard('part3c.score')

    scores_out = {}
    for ds in DATASETS:
        inp = os.path.join(CONFIRM_IN, f'{ds}_12000')
        obs = SC.read_obs(inp)
        assert not (obs['scored'].to_numpy() & obs['set_aside'].to_numpy()).any(), f'{ds}: RESERVED CLONE BREACH'
        scores_out[ds] = {}
        any_finished = any(v['verdict'] == 'finished' for v in solver_results[ds].values())
        if any_finished:
            ctx = C.setup(ds)
            acc, t = ctx['acc'], ctx['t']
            ds_runs = os.path.join(OUT, 'runs', ds)
            for sname, _ in SOLVERS:
                if solver_results[ds][sname]['verdict'] != 'finished':
                    continue
                P, v = SC.run_of(ds_runs, sname, acc.ends, ctx['snap'].n)
                if P is not None:
                    row = acc.score(P[acc.r])
                    if row is not None:
                        row.pop('_per_clone_score', None)
                        scores_out[ds][sname] = dict(verdict=v, skill=row['skill'], skill_ci95=row['skill_ci95'],
                                                     coverage=row['coverage'], calibration_slope=row['calibration_slope'])
        with open(os.path.join(OUT, 'scores', f'{ds}.json'), 'w') as fh:
            json.dump(SC.jsonable(dict(dataset=ds, diagnostic=diagnostics[ds], solvers=solver_results[ds],
                                       scores=scores_out[ds])), fh, indent=1)

    analysis = dict(
        made=time.strftime('%Y-%m-%d %H:%M:%S'),
        item='3c_cellrank_solvers',
        diagnostics=diagnostics,
        solvers=solver_results,
        scores=scores_out,
        excluded=setting['excluded'],
    )
    with open(os.path.join(OUT, 'analysis.json'), 'w') as fh:
        json.dump(SC.jsonable(analysis), fh, indent=1)

    # 4. Write REPORT.md
    md = [
        '# Report: A5 Part 3c — CellRank 2.4.0 Alternative Solver Checks on B6 and B9 (Post Hoc)',
        '',
        f"Generated: {analysis['made']} | Cores: `{cstr}` (`{n_threads}` threads) | Timeout: `{timeout_s} s`.",
        '',
        '## Structural Markov-Chain Diagnostics (`PseudotimeKernel`, default parameters)',
        '',
        '| dataset | cells | fates | recurrent cells | transient cells | unreachable transient cells | unreachable scored cells | unreachable SCCs | `I - Q` structurally singular? |',
        '|---|---:|---:|---:|---:|---:|---:|---:|---|',
    ]
    for ds in DATASETS:
        dg = diagnostics[ds]
        md.append(
            f"| {ds} | {dg['n_cells']} | {dg['n_fates']} | {dg['n_recurrent']} | {dg['n_transient']} | "
            f"{dg['n_transient_unreachable']} | {dg['n_scored_cells_unreachable']} | {dg['n_unreachable_sccs']} | "
            f"**{dg['I_minus_Q_structurally_singular']}** |"
        )
    md += [
        '',
        '## Alternative Solver Attempts (`use_petsc=False`, `tol=1e-12`, `check_sum_tol=1e-3`, `show_progress_bar=False`)',
        '',
        '| dataset | solver | verdict | elapsed (s) | max RSS (KiB) | open-clone skill [95% CI] | error summary |',
        '|---|---|---|---:|---:|---|---|',
    ]
    for ds in DATASETS:
        for sname, _ in SOLVERS:
            st = solver_results[ds][sname]
            sc = scores_out[ds].get(sname)
            sk_s = f"{C.fmt(sc['skill'])} [{C.fmt_ci(sc['skill_ci95'])}]" if sc else '—'
            md.append(
                f"| {ds} | `{sname}` | {st['verdict']} | {st['elapsed_s']} | {st['max_rss_kb']} | {sk_s} | "
                f"{st['error_summary'] or '—'} |"
            )
    md += [
        '',
        '## Excluded Item (Per Plan)',
        '',
        "- **scRL on B6:** Not rerun. Its frozen log (`results/benchmark/staged/timed/B6/scrl/run.log`) records `ValueError: Cluster(s) ['Cholinergic cells'] label no grid point` under the default grid; changing the grid is a different method setting.",
        '',
    ]
    with open(os.path.join(OUT, 'REPORT.md'), 'w') as fh:
        fh.write('\n'.join(md))
    print(f'[part3c] Wrote analysis.json and REPORT.md in {os.path.relpath(OUT, ROOT)}', flush=True)
    return 0


def main(argv):
    ap = argparse.ArgumentParser(description='A5 Part 3c: CellRank alternative solver checks on B6 & B9')
    ap.add_argument('--cores', default='22', help='CPU core(s) to pin to (default: 22)')
    ap.add_argument('--timeout', type=int, default=600, help='Timeout per solver attempt in seconds (default: 600)')
    ap.add_argument('--dry-run', action='store_true')
    a = ap.parse_args(argv)
    return run_all(parse_cores(a.cores), timeout_s=a.timeout, dry_run=a.dry_run)


if __name__ == '__main__':
    raise SystemExit(main(sys.argv[1:]))
