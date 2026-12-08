"""A5 Part 2 orchestrator: runs VIA 0.2.4 (in env/bench-via-scipy112) on C2, C3, C4, C5, C8.

Strictly pinned to local cores 0-11 (slots 0-5 and 6-11, max 6 threads/slot, 12 threads total).
Pass 1 enforces the protocol's 30-min (1800 s) limit; any cohort exceeding 30 min is automatically
rerun in Pass 2 with a 4-hour (14400 s) limit. Records every exact package pin of
env/bench-via-scipy112 in results/benchmark/beside/round7/via/setting.json.
"""
import argparse
import concurrent.futures
import json
import os
import queue
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = '.'
sys.path.insert(0, HERE)
import exec_helper as EX  # noqa: E402

OUT = os.path.join(ROOT, 'results', 'benchmark', 'beside', 'round7', 'via')
RUNS_DIR = os.path.join(OUT, 'runs')
RUNS_TSV = os.path.join(OUT, 'RUNS.tsv')
ENV_DIR = os.path.join(ROOT, 'env', 'bench-via-scipy112')
PY_VIA = os.path.join(ENV_DIR, 'bin', 'python')

COHORTS = (
    ('C2', 'cytokine'),
    ('C3', 'ctm_lsk'),
    ('C4', 'ctm_iep'),
    ('C5', 'crest'),
    ('C8', 'cordblood'),
)
VARIANTS = (
    ('via', 15),
    ('via_knn30', 30),
)


def write_setting():
    py_ver = subprocess.check_output([PY_VIA, '--version'], text=True).strip()
    freeze_txt = subprocess.check_output([PY_VIA, '-I', '-m', 'pip', 'freeze'], text=True).strip()
    pins = {}
    for ln in freeze_txt.splitlines():
        ln = ln.strip()
        if not ln or ln.startswith('#'):
            continue
        if '==' in ln:
            k, v = ln.split('==', 1)
            pins[k] = v
        else:
            pins[ln] = 'direct'

    install_log = os.path.join(OUT, 'install_bench_via_scipy112.log')
    idx_used = 'unknown'
    if os.path.exists(install_log):
        for ln in open(install_log, errors='replace'):
            if ln.startswith('PIP_INDEX_USED='):
                idx_used = ln.strip().split('=', 1)[1]

    setting = dict(
        generated=time.strftime('%Y-%m-%d %H:%M:%S'),
        post_hoc_outside_protocol=True,
        note=(
            'A5 Part 2: VIA 0.2.4 in dedicated scipy<1.13 environment (env/bench-via-scipy112); '
            'post hoc and outside the protocol; existing env/bench-via untouched; '
            'VIA is reported beside the panels, never inside them.'
        ),
        environment_path=ENV_DIR,
        existing_bench_via_untouched=True,
        python_version=py_ver,
        pip_index_used=idx_used,
        core_packages=dict(
            pyVIA=pins.get('pyVIA'),
            scipy=pins.get('scipy'),
            numpy=pins.get('numpy'),
            s_gd2=pins.get('s-gd2', pins.get('s_gd2')),
            hnswlib=pins.get('hnswlib'),
            igraph=pins.get('igraph'),
            leidenalg=pins.get('leidenalg'),
            pandas=pins.get('pandas'),
        ),
        all_pip_pins=pins,
        cpu_allocation='local cores 0-11 (two 6-core slots: 0-5 and 6-11, max 6 threads/slot, 12 threads total; cores 12-23 clear)',
        limits=dict(pass1_wall_clock_s=1800, pass2_wall_clock_s=14400, memory_cap_gib=32),
        variants=dict(
            via=dict(knn=15, random_seed=42, num_threads=6, inputs='pca50, partition (15-NN), root, S.FATES; defaults otherwise'),
            via_knn30=dict(knn=30, random_seed=42, num_threads=6, inputs='pca50, partition (15-NN), root, S.FATES; VIA default knn=30'),
        ),
        cohorts=[dict(id=c, dataset=n) for c, n in COHORTS],
    )
    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, 'setting.json'), 'w') as fh:
        json.dump(setting, fh, indent=1)
        fh.write('\n')


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--cohorts', default='C2,C3,C4,C5,C8')
    ap.add_argument('--slots', default='0-5,6-11')
    args = ap.parse_args()

    write_setting()
    want = set(x.strip() for x in args.cohorts.split(',') if x.strip())
    cohorts = [c for c in COHORTS if c[0] in want]
    slot_list = [s.strip() for s in args.slots.split(',') if s.strip()]

    jobs = []
    for cid, name in cohorts:
        inp = os.path.join(ROOT, 'results', 'benchmark', 'confirm', 'inputs', f'{cid}_12000')
        out_c = os.path.join(RUNS_DIR, cid)
        benv = os.environ.copy()
        benv.pop('BENCH_SEED', None)
        benv.pop('BENCH_SETTING', None)
        benv.update(BENCH_DATASET=name, BENCH_INPUTS_DIR=inp, BENCH_OUT=out_c)
        for vname, knn in VARIANTS:
            jobs.append((cid, name, vname, knn, out_c, benv))

    q_slots = queue.Queue()
    for sl in slot_list:
        q_slots.put(sl)

    def exec_job(job):
        cid, name, vname, knn, out_c, benv = job
        sl = q_slots.get()
        try:
            a, b = [int(x) for x in sl.split('-')]
            nt = b - a + 1
            cmd = [
                PY_VIA, '-I', os.path.join(HERE, 'run_via.py'),
                '--cohort', cid, '--variant', vname, '--knn', str(knn),
                '--num-threads', str(nt), '--seed', '42',
            ]
            rdir = os.path.join(out_c, vname)
            rec = EX.run_pinned(
                cmd, rdir, RUNS_TSV, cid, vname, cwd=ROOT, env=benv,
                cores=sl, threads=nt, time_limit_s=1800, mem_cap_gib=32, cuda_visible_devices='',
            )
            # Pass 2: 4-hour limit if Pass 1 exceeded 30 minutes
            if str(rec.get('verdict', '')).startswith('exceeded'):
                out_c_4h = os.path.join(RUNS_DIR, f'{cid}_4h')
                benv4 = dict(benv, BENCH_OUT=out_c_4h)
                rdir4 = os.path.join(out_c_4h, vname)
                print(f'[pass2 4h] {cid} {vname} exceeded 30 min; retrying with 14400 s limit', flush=True)
                EX.run_pinned(
                    cmd, rdir4, RUNS_TSV, cid, f'{vname}_4h', cwd=ROOT, env=benv4,
                    cores=sl, threads=nt, time_limit_s=14400, mem_cap_gib=32, cuda_visible_devices='',
                )
        finally:
            q_slots.put(sl)

    with concurrent.futures.ThreadPoolExecutor(max_workers=len(slot_list)) as ex:
        futs = [ex.submit(exec_job, j) for j in jobs]
        for fut in futs:
            fut.result()

    print('A5 Part 2 VIA execution complete.', flush=True)


if __name__ == '__main__':
    main()
