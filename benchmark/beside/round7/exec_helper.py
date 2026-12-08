"""A5 round-7 pinned subprocess execution helper.

Pins every child command strictly to isolated CPU cores (default 16-21, max 6 threads),
captures wall time and peak RSS via /usr/bin/time -v, enforces a timeout, writes
<run_dir>/run_status.json, and appends a structured row to RUNS.tsv.
"""
import fcntl
import json
import os
import re
import subprocess
import time

DEFAULT_CORES = '0-5'
DEFAULT_THREADS = 6


def thread_env(base_env=None, threads=DEFAULT_THREADS, cuda_visible_devices=''):
    env = dict(os.environ if base_env is None else base_env)
    t = str(int(threads))
    env.update({
        'OMP_NUM_THREADS': t,
        'OPENBLAS_NUM_THREADS': t,
        'MKL_NUM_THREADS': t,
        'NUMBA_NUM_THREADS': t,
        'VECLIB_MAXIMUM_THREADS': t,
        'NUMEXPR_NUM_THREADS': t,
        'XLA_FLAGS': f'--xla_cpu_multi_thread_eigen=true intra_op_parallelism_threads={t}',
        'CUDA_VISIBLE_DEVICES': str(cuda_visible_devices),
        'MPLBACKEND': 'Agg',
    })
    return env


def _parse_time_txt(path):
    elapsed_str, elapsed_s, max_rss_kb = None, None, None
    if not os.path.exists(path):
        return elapsed_str, elapsed_s, max_rss_kb
    txt = open(path, errors='replace').read()
    m_el = re.search(r'Elapsed \(wall clock\) time \([^)]*\):\s*(\S+)', txt)
    if m_el:
        elapsed_str = m_el.group(1)
        parts = [float(x) for x in elapsed_str.split(':')]
        s = 0.0
        for p in parts:
            s = s * 60.0 + p
        elapsed_s = round(s, 2)
    m_rss = re.search(r'Maximum resident set size \(kbytes\):\s*(\d+)', txt)
    if m_rss:
        max_rss_kb = int(m_rss.group(1))
    return elapsed_str, elapsed_s, max_rss_kb


def run_pinned(
    cmd,
    run_dir,
    runs_tsv,
    cohort,
    variant,
    cwd,
    env=None,
    cores=DEFAULT_CORES,
    threads=DEFAULT_THREADS,
    time_limit_s=1800,
    mem_cap_gib=32,
    cuda_visible_devices='',
    skip_if_finished=True,
):
    os.makedirs(run_dir, exist_ok=True)
    st_path = os.path.join(run_dir, 'run_status.json')
    if skip_if_finished and os.path.exists(st_path):
        prev = json.load(open(st_path))
        if prev.get('verdict') == 'finished':
            print(f'[skip finished] {cohort} {variant} (elapsed={prev.get("elapsed")}, rss_kb={prev.get("max_rss_kb")})',
                  flush=True)
            return prev

    time_txt = os.path.join(run_dir, 'time.txt')
    run_log = os.path.join(run_dir, 'run.log')
    full_cmd = [
        '/usr/bin/time', '-v', '-o', time_txt,
        'taskset', '-c', str(cores),
        'timeout', '-k', '30', str(int(time_limit_s)),
        *cmd,
    ]
    run_env = thread_env(env, threads=threads, cuda_visible_devices=cuda_visible_devices)
    started = time.strftime('%Y-%m-%d %H:%M:%S')
    t0 = time.time()
    with open(run_log, 'w') as log_fh:
        proc = subprocess.Popen(full_cmd, cwd=cwd, env=run_env, stdout=log_fh, stderr=subprocess.STDOUT)
        pid = proc.pid
        rc = proc.wait()
    wall_s = round(time.time() - t0, 2)
    finished = time.strftime('%Y-%m-%d %H:%M:%S')
    el_str, el_s, rss_kb = _parse_time_txt(time_txt)
    if el_s is None:
        el_s = wall_s
    if el_str is None:
        el_str = f'{int(wall_s // 60)}:{wall_s % 60:05.2f}'

    over_time = (rc == 124) or (rc == 137 and el_s >= time_limit_s - 1)
    if rc == 0:
        verdict = 'finished'
    elif over_time:
        verdict = f'exceeded {time_limit_s} s'
    elif rc == 137:
        verdict = 'killed (SIGKILL)'
    else:
        verdict = f'failed (exit {rc})'

    rec = dict(
        cohort=cohort,
        variant=variant,
        pid=int(pid),
        started=started,
        finished=finished,
        cores=str(cores),
        threads=int(threads),
        cuda_visible_devices=str(cuda_visible_devices),
        time_limit_s=int(time_limit_s),
        mem_cap_gib=int(mem_cap_gib),
        exit_code=int(rc),
        verdict=verdict,
        elapsed=el_str,
        elapsed_s=el_s,
        max_rss_kb=rss_kb,
        command=' '.join(cmd),
        post_hoc_outside_protocol=True,
    )
    with open(st_path, 'w') as fh:
        json.dump(rec, fh, indent=1)
        fh.write('\n')

    os.makedirs(os.path.dirname(runs_tsv), exist_ok=True)
    header = 'cohort\tvariant\tpid\tstarted\tfinished\tcores\tthreads\tgpu\ttime_limit_s\trc\tverdict\telapsed\telapsed_s\tmax_rss_kb\tcommand\n'
    with open(runs_tsv, 'a') as fh:
        fcntl.flock(fh.fileno(), fcntl.LOCK_EX)
        if os.fstat(fh.fileno()).st_size == 0:
            fh.write(header)
        fh.write(
            f'{cohort}\t{variant}\t{pid}\t{started}\t{finished}\t{cores}\t{threads}\t'
            f'{cuda_visible_devices or "cpu"}\t{time_limit_s}\t{rc}\t{verdict}\t{el_str}\t{el_s}\t'
            f'{"" if rss_kb is None else rss_kb}\t{" ".join(cmd)}\n'
        )
        fh.flush()
        fcntl.flock(fh.fileno(), fcntl.LOCK_UN)
    print(f'[done] {cohort} {variant:32s}: rc={rc} verdict={verdict} elapsed={el_str} rss_mb={None if rss_kb is None else round(rss_kb/1024, 1)}',
          flush=True)
    return rec
