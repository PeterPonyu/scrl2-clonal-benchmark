"""A5 Part 1 orchestrator: runs all growth-informed & CellRank kernel variants on C2, C3, C4, C5, C8.

Strictly pinned to local cores 0-11 in two 6-core slots (0-5 and 6-11, max 6 threads/slot,
12 threads total), leaving cores 12-23 completely clear. PRESCIENT runs sequentially on cuda:0
while pinned to one 6-core slot. Writes setting.json and RUNS.tsv under
results/benchmark/beside/round7/growth/.
"""
import argparse
import concurrent.futures
import json
import os
import queue
import subprocess
import sys
import threading
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = '.'
sys.path.insert(0, HERE)
import exec_helper as EX  # noqa: E402

OUT = os.path.join(ROOT, 'results', 'benchmark', 'beside', 'round7', 'growth')
RUNS_DIR = os.path.join(OUT, 'runs')
RUNS_TSV = os.path.join(OUT, 'RUNS.tsv')
GROWTH_DIR = os.path.join(OUT, 'growth_scores')

COHORTS = (
    ('C2', 'cytokine', 'mouse'),
    ('C3', 'ctm_lsk', 'mouse'),
    ('C4', 'ctm_iep', 'mouse'),
    ('C5', 'crest', 'mouse'),
    ('C8', 'cordblood', 'human'),
)

PY_MOSCOT = os.path.join(ROOT, 'env', 'bench-moscot', 'bin', 'python')
PY_WOT = os.path.join(ROOT, 'env', 'bench-wot', 'bin', 'python')
PY_PRESCIENT = os.path.join(ROOT, 'env', 'bench-prescient', 'bin', 'python')
PY_MAIN = os.path.join(ROOT, 'env', 'bench-main', 'bin', 'python')

TSV_LOCK = threading.Lock()


def check_gpu_free_mib(min_mib=6000):
    out = subprocess.check_output(
        ['nvidia-smi', '--query-gpu=memory.free', '--format=csv,noheader,nounits'],
        text=True,
    ).strip().splitlines()
    free_mib = int(out[0].strip())
    return free_mib >= min_mib, free_mib


def build_jobs(cohorts, groups):
    cpu_jobs = []
    gpu_jobs = []
    for cid, name, org in cohorts:
        inp = os.path.join(ROOT, 'results', 'benchmark', 'confirm', 'inputs', f'{cid}_12000')
        gnpz = os.path.join(GROWTH_DIR, f'{cid}.npz')
        out_c = os.path.join(RUNS_DIR, cid)
        base_env = os.environ.copy()
        base_env.pop('BENCH_SEED', None)
        base_env.pop('BENCH_SETTING', None)
        base_env.update(BENCH_DATASET=name, BENCH_INPUTS_DIR=inp, BENCH_OUT=out_c)

        if 'moscot' in groups:
            for v in ('moscot_growth', 'moscot_growth_unbalanced'):
                cpu_jobs.append((
                    cid, v,
                    [PY_MOSCOT, '-I', os.path.join(HERE, 'run_moscot_growth.py'),
                     '--cohort', cid, '--variant', v, '--growth-npz', gnpz],
                    os.path.join(out_c, v), base_env,
                ))
        if 'wot' in groups:
            for v in ('wot_growth', 'wot_growth_gi3'):
                cpu_jobs.append((
                    cid, v,
                    [PY_WOT, '-I', os.path.join(HERE, 'run_wot_growth.py'),
                     '--cohort', cid, '--variant', v, '--growth-npz', gnpz],
                    os.path.join(out_c, v), base_env,
                ))
        if 'rtk' in groups:
            for v in ('cellrank_rtk_balanced', 'cellrank_rtk_growth', 'cellrank_rtk_growth_unbalanced'):
                cmd = [PY_MOSCOT, '-I', os.path.join(HERE, 'run_cellrank_rtk.py'),
                       '--cohort', cid, '--variant', v]
                if v != 'cellrank_rtk_balanced':
                    cmd += ['--growth-npz', gnpz]
                cpu_jobs.append((cid, v, cmd, os.path.join(out_c, v), base_env))
        if 'cytotrace' in groups:
            for v in ('cellrank_cytotrace_knn15', 'cellrank_cytotrace_X'):
                cpu_jobs.append((
                    cid, v,
                    [PY_MAIN, '-I', os.path.join(HERE, 'run_cytotrace_proxy.py'),
                     '--cohort', cid, '--variant', v],
                    os.path.join(out_c, v), base_env,
                ))
        if 'prescient' in groups:
            gpu_jobs.append((
                cid, 'prescient_growth',
                [PY_PRESCIENT, '-I', os.path.join(HERE, 'run_prescient_growth.py'),
                 '--cohort', cid, '--growth-npz', gnpz],
                os.path.join(out_c, 'prescient_growth'), base_env,
            ))
    return cpu_jobs, gpu_jobs


def write_setting():
    setting = dict(
        generated=time.strftime('%Y-%m-%d %H:%M:%S'),
        post_hoc_outside_protocol=True,
        note='A5 Part 1: post hoc and outside the protocol; frozen confirmation files untouched.',
        cohorts=[dict(id=c, dataset=n, organism=o) for c, n, o in COHORTS],
        cpu_allocation='local cores 0-11 (two 6-core slots: 0-5 and 6-11, max 6 threads/slot, 12 threads total; cores 12-23 left clear)',
        gpu_allocation='cuda:0 sequential for prescient_growth only (matching stored default hardware)',
        limits=dict(wall_clock_s=1800, memory_cap_gib=32),
        growth_estimation=dict(
            package='moscot 0.5.2 (TemporalProblem.score_genes_for_marginals)',
            matrix='X_expressed_stored.npz (normalize_total if storage.case==counts, then log1p; 0.0 max diff vs X_hvg_log1p.npz)',
            species=dict(C2='mouse', C3='mouse', C4='mouse', C5='mouse', C8='human'),
            birth_death_formula='beta(p)=0.3+1.4/(1+exp(-8*(p-0.25))), delta(a)=0.3+1.4/(1+exp(-20*(a-0.1)))',
        ),
        variants=dict(
            moscot_growth=dict(env='env/bench-moscot', epsilon=1e-3, tau_a=1.0, tau_b=1.0, scale_cost='mean', marginals='birth-death source marginals a=True, b=True'),
            moscot_growth_unbalanced=dict(env='env/bench-moscot', epsilon=1e-3, tau_a=0.95, tau_b=0.95, scale_cost='mean', marginals='birth-death source marginals a=True, b=True'),
            wot_growth=dict(env='env/bench-wot', epsilon=0.05, lambda1=1, lambda2=50, local_pca=30, growth_iters=1, solver='duality_gap', growth='wot.ot.compute_growth_scores(p,a)'),
            wot_growth_gi3=dict(env='env/bench-wot', epsilon=0.05, lambda1=1, lambda2=50, local_pca=30, growth_iters=3, solver='duality_gap', growth='wot.ot.compute_growth_scores(p,a)'),
            prescient_growth=dict(env='env/bench-prescient', device='cuda:0', growth='w = beta(p) - delta(a) via --growth_path growth_bd.pt', layers=1, k_dim=500, epochs=2500, seed=2, fate_seed=0),
            cellrank_rtk_balanced=dict(env='env/bench-moscot', source='moscot default balanced', threshold='auto', self_transitions='connectivities', conn_kwargs=dict(use_rep='X_pca', n_neighbors=15, random_state=0)),
            cellrank_rtk_growth=dict(env='env/bench-moscot', source='moscot_growth', threshold='auto', self_transitions='connectivities', conn_kwargs=dict(use_rep='X_pca', n_neighbors=15, random_state=0)),
            cellrank_rtk_growth_unbalanced=dict(env='env/bench-moscot', source='moscot_growth_unbalanced', threshold='auto', self_transitions='connectivities', conn_kwargs=dict(use_rep='X_pca', n_neighbors=15, random_state=0)),
            cellrank_cytotrace_cellmapper=dict(status='PENDING', reason='CellRank 2.4.0 documented imputer cellmapper (and scvelo) absent from frozen env/bench-main'),
            cellrank_cytotrace_knn15=dict(env='env/bench-main', proxy=True, layer='imputed = row-norm(I + knn15_connectivities) @ X_expressed_log1p'),
            cellrank_cytotrace_X=dict(env='env/bench-main', proxy=True, layer='X (unimputed X_expressed_log1p)'),
        ),
        reading_rule='Variant rescues method on cohort iff 95% clone-bootstrap CI lies strictly above 0 (ci95[0] > 0) where stored default did not.',
    )
    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, 'setting.json'), 'w') as fh:
        json.dump(setting, fh, indent=1)
        fh.write('\n')


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--groups', default='moscot,wot,rtk,cytotrace,prescient')
    ap.add_argument('--cohorts', default='C2,C3,C4,C5,C8')
    ap.add_argument('--slots', default='0-5,6-11')
    args = ap.parse_args()

    write_setting()
    groups = set(x.strip() for x in args.groups.split(',') if x.strip())
    want = set(x.strip() for x in args.cohorts.split(',') if x.strip())
    cohorts = [c for c in COHORTS if c[0] in want]
    slot_list = [s.strip() for s in args.slots.split(',') if s.strip()]

    cpu_jobs, gpu_jobs = build_jobs(cohorts, groups)
    print(f'Launching A5 Part 1: {len(cpu_jobs)} CPU jobs across slots {slot_list}, {len(gpu_jobs)} GPU jobs on cuda:0',
          flush=True)

    q_slots = queue.Queue()
    for sl in slot_list:
        q_slots.put(sl)

    def run_cpu_job(job):
        cid, v, cmd, rdir, benv = job
        sl = q_slots.get()
        try:
            a, b = [int(x) for x in sl.split('-')]
            nt = b - a + 1
            with TSV_LOCK:
                pass
            # Run pinned; serialize only the RUNS.tsv append inside run_pinned by locking a wrapper?
            # run_pinned writes RUNS.tsv at the end; avoid race by passing a lock or writing safely.
            return EX.run_pinned(
                cmd, rdir, RUNS_TSV, cid, v, cwd=ROOT, env=benv,
                cores=sl, threads=nt, time_limit_s=1800, mem_cap_gib=32, cuda_visible_devices='',
            )
        finally:
            q_slots.put(sl)

    def run_gpu_worker():
        results = []
        for cid, v, cmd, rdir, benv in gpu_jobs:
            sl = q_slots.get()
            try:
                ok_vram, free_mib = check_gpu_free_mib(6000)
                print(f'[gpu check] {cid} {v}: free VRAM={free_mib} MiB (ok={ok_vram})', flush=True)
                if not ok_vram:
                    raise RuntimeError(f'Insufficient free GPU VRAM: {free_mib} MiB')
                a, b = [int(x) for x in sl.split('-')]
                nt = b - a + 1
                res = EX.run_pinned(
                    cmd, rdir, RUNS_TSV, cid, v, cwd=ROOT, env=benv,
                    cores=sl, threads=nt, time_limit_s=1800, mem_cap_gib=32, cuda_visible_devices='0',
                )
                results.append(res)
            finally:
                q_slots.put(sl)
        return results

    with concurrent.futures.ThreadPoolExecutor(max_workers=len(slot_list) + (1 if gpu_jobs else 0)) as ex:
        futs = []
        if gpu_jobs:
            futs.append(ex.submit(run_gpu_worker))
        futs.extend(ex.submit(run_cpu_job, j) for j in cpu_jobs)
        for fut in futs:
            fut.result()

    print('A5 Part 1 execution complete.', flush=True)


if __name__ == '__main__':
    main()
