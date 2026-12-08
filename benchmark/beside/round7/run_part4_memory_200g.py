#!/usr/bin/env python3
"""A5 Part 4: Runs stopped at 32 GiB, rerun under a 200 GiB memory window (remote L20 box).

Executes through benchmark/staged/run_real.sh + benchmark/stageb/run_capped.sh with:
  BENCH_LOCAL_L20=1, BENCH_LOCAL_L20_MAX_GIB=200, BENCH_CAP_GIB=200,
  BENCH_WINDOW=1, BENCH_ALONE=1, 8-core slot pinned via BOX_CPUS + benchmark/box/shim.

Exact run order:
  Tier A — StationaryOT (1 h = 3,600 s, 200 GiB cap):
    1. C2_49116_statot      (results/benchmark/confirm/inputs/C2_49116)
    2. C3_49116_statot      (results/benchmark/confirm/inputs/C3_49116)
    3. C5_47893_statot      (results/benchmark/confirm/inputs/C5_49116)
    4. larry_49116_statot   (results/benchmark/stageb/perturbed/larry/full@pca — 4th 49k OOM in T13.tsv)
    5. C1_49116_statot      (built via confirm/inputs.py invivo 49116; included if --include-c1-49116)
  Tier B — PBA (8 h = 28,800 s, 200 GiB cap):
    6. C5_47893_pba         (47,893 cells)
    7. C2_49116_pba         (49,116 cells)
    8. C3_49116_pba         (49,116 cells)
    9. larry_49116_pba      (49,116 cells)
   10. C1_49116_pba         (49,116 cells; included if --include-c1-49116)
  Tier C — PBA at true size C2_65075 (24 h = 86,400 s, 200 GiB cap, if time remains):
   11. C2_65075_pba         (results/benchmark/beside/truesize/inputs/C2_65075)
  Tier D (Optional, last) — iEP (C4) larger snapshot at 49,116 cells (--include-iep-49k):
   Build C4_49116 via confirm/inputs.py ctm_iep 49116 and run all 11 entrants (prescient PENDING if no GPU).

Never modifies frozen files or existing result folders. Scores confirmation runs strictly on open clones
via benchmark/confirm/score.py & benchmark/beside/sizes.py.

Usage:
  env/matrix/bin/python -I benchmark/beside/round7/run_part4_memory_200g.py --dry-run
  env/matrix/bin/python -I benchmark/beside/round7/run_part4_memory_200g.py --phase all --cores 77-84
  env/matrix/bin/python -I benchmark/beside/round7/run_part4_memory_200g.py --phase all --cores 77-84 --include-iep-49k
  env/matrix/bin/python -I benchmark/beside/round7/run_part4_memory_200g.py --phase score
"""
import argparse
import json
import os
import shutil
import subprocess
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..', '..'))
BENCH = os.path.join(ROOT, 'benchmark')
OUT = os.path.join(ROOT, 'results', 'benchmark', 'beside', 'round7', 'fills', 'memory_200g')
CONFIRM_IN = os.path.join(ROOT, 'results', 'benchmark', 'confirm', 'inputs')
TRUESIZE_IN = os.path.join(ROOT, 'results', 'benchmark', 'beside', 'truesize', 'inputs')
LARRY_49K = os.path.join(ROOT, 'results', 'benchmark', 'stageb', 'perturbed', 'larry', 'full@pca')
SHIM_DIR = os.path.join(BENCH, 'box', 'shim')
PY_MATRIX = os.path.join(ROOT, 'env', 'matrix', 'bin', 'python')

sys.path.insert(0, os.path.join(BENCH, 'confirm'))
sys.path.insert(0, os.path.join(BENCH, 'beside'))
import common as C  # noqa: E402
import score as SC  # noqa: E402
import sizes as SZ  # noqa: E402

IEP_ENTRANTS = (
    ('cellrank', ['cellrank', 'cellrank_remedy_direct'], 1800),
    ('palantir', ['palantir', 'palantir_fallback'], 1800),
    ('scrl', ['scrl'], 1800),
    ('fatecompass', ['fatecompass'], 1800),
    ('wot', ['wot'], 3600),
    ('moscot', ['moscot'], 3600),
    ('statot', ['statot'], 3600),
    ('stemnet', ['stemnet'], 28800),
    ('pba', ['pba'], 28800),
    ('slingshot', ['slingshot'], 28800),
    ('prescient', ['prescient'], 3600),
)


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
    if grp == list(range(grp[0], grp[-1] + 1)):
        return f'{grp[0]}-{grp[-1]}'
    return ','.join(str(c) for c in grp)


def effective_avail_gib():
    """Return min(MemAvailable, cgroup free RAM) in GiB."""
    mem_avail_b = None
    with open('/proc/meminfo') as fh:
        for ln in fh:
            if ln.startswith('MemAvailable:'):
                mem_avail_b = int(ln.split()[1]) * 1024
                break
    cg_free_b = None
    # cgroup v1
    stat_p = '/sys/fs/cgroup/memory/memory.stat'
    if os.path.exists(stat_p):
        kv = {}
        for ln in open(stat_p):
            parts = ln.split()
            if len(parts) == 2:
                kv[parts[0]] = int(parts[1])
        lim = kv.get('hierarchical_memory_limit')
        rss = kv.get('total_rss')
        if lim and rss is not None and lim < (1 << 60):
            cg_free_b = max(0, lim - rss)
    # cgroup v2
    max_p, cur_p = '/sys/fs/cgroup/memory.max', '/sys/fs/cgroup/memory.current'
    if cg_free_b is None and os.path.exists(max_p) and os.path.exists(cur_p):
        m = open(max_p).read().strip()
        if m.isdigit():
            cg_free_b = max(0, int(m) - int(open(cur_p).read().strip()))
    vals = [v for v in (mem_avail_b, cg_free_b) if v is not None]
    return min(vals) / (2 ** 30) if vals else 0.0


def build_snapshot_if_needed(ds_name, cells, dest, cstr):
    man_p = os.path.join(dest, 'manifest.json')
    if os.path.exists(man_p):
        return dest
    os.makedirs(os.path.dirname(dest), exist_ok=True)
    shutil.rmtree(dest, ignore_errors=True)
    logf = dest + '.log'
    env = os.environ.copy()
    env.update(dict(OMP_NUM_THREADS='8', MKL_NUM_THREADS='8', OPENBLAS_NUM_THREADS='8', NUMBA_NUM_THREADS='8'))
    cmd = ['taskset', '-c', cstr, PY_MATRIX, '-I', '-W', 'ignore',
           os.path.join(BENCH, 'confirm', 'inputs.py'), ds_name, str(cells), dest]
    print(f'[part4] Building snapshot {ds_name} ({cells} cells) -> {os.path.relpath(dest, ROOT)}...', flush=True)
    with open(logf, 'w') as fh:
        rc = subprocess.run(cmd, cwd=ROOT, env=env, stdout=fh, stderr=subprocess.STDOUT).returncode
    if rc != 0 or not os.path.exists(man_p):
        raise SystemExit(f'Snapshot build failed for {ds_name} at {cells} (rc={rc}; see {logf})')
    obs = SC.read_obs(dest)
    assert not (obs['scored'].to_numpy() & obs['set_aside'].to_numpy()).any(), f'{ds_name}: RESERVED CLONE BREACH'
    print(f'[part4] Built {ds_name} ({cells} cells) cleanly.', flush=True)
    return dest


def build_queue(include_c1=True, include_c2_65k=True, include_iep_49k=False, allow_gpu=False):
    c1_49k = os.path.join(OUT, 'inputs', 'C1_49116')
    c4_49k = os.path.join(OUT, 'inputs', 'C4_49116')
    q = [
        # Tier A: StationaryOT (1h = 3600s, 200 GiB)
        dict(tier='A_statot_49k', key='C2_49116_statot', ds='C2', tool='statot', tools=['statot'],
             inp=os.path.join(CONFIRM_IN, 'C2_49116'), build_spec=None, time_limit=3600, needs_gpu=False),
        dict(tier='A_statot_49k', key='C3_49116_statot', ds='C3', tool='statot', tools=['statot'],
             inp=os.path.join(CONFIRM_IN, 'C3_49116'), build_spec=None, time_limit=3600, needs_gpu=False),
        dict(tier='A_statot_49k', key='C5_47893_statot', ds='C5', tool='statot', tools=['statot'],
             inp=os.path.join(CONFIRM_IN, 'C5_49116'), build_spec=None, time_limit=3600, needs_gpu=False),
        dict(tier='A_statot_49k', key='larry_49116_statot', ds='larry', tool='statot', tools=['statot'],
             inp=LARRY_49K, build_spec=None, time_limit=3600, needs_gpu=False),
    ]
    if include_c1:
        q.append(dict(tier='A_statot_49k', key='C1_49116_statot', ds='C1', tool='statot', tools=['statot'],
                      inp=c1_49k, build_spec=('invivo', 49116), time_limit=3600, needs_gpu=False))

    # Tier B: PBA (8h = 28800s, 200 GiB)
    q += [
        dict(tier='B_pba_49k', key='C5_47893_pba', ds='C5', tool='pba', tools=['pba'],
             inp=os.path.join(CONFIRM_IN, 'C5_49116'), build_spec=None, time_limit=28800, needs_gpu=False),
        dict(tier='B_pba_49k', key='C2_49116_pba', ds='C2', tool='pba', tools=['pba'],
             inp=os.path.join(CONFIRM_IN, 'C2_49116'), build_spec=None, time_limit=28800, needs_gpu=False),
        dict(tier='B_pba_49k', key='C3_49116_pba', ds='C3', tool='pba', tools=['pba'],
             inp=os.path.join(CONFIRM_IN, 'C3_49116'), build_spec=None, time_limit=28800, needs_gpu=False),
        dict(tier='B_pba_49k', key='larry_49116_pba', ds='larry', tool='pba', tools=['pba'],
             inp=LARRY_49K, build_spec=None, time_limit=28800, needs_gpu=False),
    ]
    if include_c1:
        q.append(dict(tier='B_pba_49k', key='C1_49116_pba', ds='C1', tool='pba', tools=['pba'],
                      inp=c1_49k, build_spec=('invivo', 49116), time_limit=28800, needs_gpu=False))

    # Tier C: PBA on C2_65075 (24h = 86400s, 200 GiB)
    if include_c2_65k:
        q.append(dict(tier='C_pba_65k', key='C2_65075_pba', ds='C2', tool='pba', tools=['pba'],
                      inp=os.path.join(TRUESIZE_IN, 'C2_65075'), build_spec=None, time_limit=86400, needs_gpu=False))

    # Tier D (Optional, last): iEP (C4) 49,116 cells — all 11 methods
    if include_iep_49k:
        for tool, seq, lim in IEP_ENTRANTS:
            q.append(dict(tier='D_iep_49k', key=f'C4_49116_{tool}', ds='C4', tool=tool, tools=seq,
                          inp=c4_49k, build_spec=('ctm_iep', 49116), time_limit=lim,
                          needs_gpu=(tool == 'prescient' and not allow_gpu)))
    return q


def run_status_of(run_dir, tool):
    p = os.path.join(run_dir, tool, 'run_status.json')
    if not os.path.exists(p):
        return None
    try:
        return json.load(open(p))
    except (OSError, ValueError):
        return None


def is_final(st):
    if not st or not isinstance(st, dict):
        return False
    v = str(st.get('verdict', ''))
    return v == 'finished' or v.startswith(('failed (exit', 'exceeded', 'killed by the memory limit', 'not run'))


def check_envs(q):
    needed = set()
    for it in q:
        t = it['tool']
        if t == 'pba':
            needed.add(('env/bench-pba/bin/python', 'env/bench-src/pba/compute_Linv.py'))
        elif t == 'statot':
            needed.add(('env/bench-statot/bin/python',))
        elif t in ('cellrank', 'palantir', 'scrl'):
            needed.add(('env/bench-main/bin/python',))
        elif t == 'moscot':
            needed.add(('env/bench-moscot/bin/python',))
        elif t == 'wot':
            needed.add(('env/bench-wot/bin/python',))
        elif t == 'fatecompass':
            needed.add(('env/bench-fatecompass/bin/python',))
        elif t == 'stemnet':
            needed.add(('env/bench-r-conda/stemnet/bin/Rscript',))
        elif t == 'slingshot':
            needed.add(('env/bench-r-conda/include/bin/Rscript',))
        elif t == 'prescient' and not it['needs_gpu']:
            needed.add(('env/bench-prescient/bin/python',))
    missing = []
    for grp in sorted(needed):
        for rel in grp:
            if not os.path.exists(os.path.join(ROOT, rel)):
                missing.append(rel)
    return missing


def run_queue(cores, cap_gib, include_c1, include_c2_65k, include_iep_49k, allow_gpu, only=None,
              max_wall_hours=None, dry_run=False):
    if len(cores) < 8:
        raise SystemExit(f'Need at least 8 booked cores for run_capped.sh (THREADS=8); got {len(cores)}: {cores}')
    slot = cores[:8]
    cstr = cpus_str(slot)
    q = build_queue(include_c1=include_c1, include_c2_65k=include_c2_65k,
                    include_iep_49k=include_iep_49k, allow_gpu=allow_gpu)
    if only:
        q = [it for it in q if it['key'] in only]

    avail = effective_avail_gib()
    env_missing = check_envs(q)
    print(f'[part4] Host={os.uname().nodename}, effective_avail_ram={avail:.1f} GiB, cap={cap_gib} GiB, '
          f'cores={cstr}, items={len(q)}', flush=True)

    if dry_run:
        ok = True
        if avail < cap_gib + 8:
            print(f'  NOTE: host effective available RAM ({avail:.1f} GiB) < cap+8 ({cap_gib + 8} GiB). '
                  f'Part 4 must run on batchcom-direct (432 GiB cgroup, ~404 GiB free).')
        if env_missing:
            print(f'  MISSING ENVS on this host: {env_missing}')
            ok = False
        for i, it in enumerate(q, 1):
            exists = os.path.exists(os.path.join(it['inp'], 'manifest.json'))
            st = 'EXISTS' if exists else (f'WILL_BUILD({it["build_spec"]})' if it['build_spec'] else 'MISSING!')
            if st == 'MISSING!':
                ok = False
            gpu_note = ' [PENDING: no GPU booked]' if it['needs_gpu'] else ''
            print(f"  {i:2d}. [{it['tier']:12s}] {it['key']:20s} lim={it['time_limit']:5d}s "
                  f"inp={os.path.relpath(it['inp'], ROOT)} ({st}){gpu_note}")
        return 0 if ok else 1

    if avail < cap_gib + 8:
        raise SystemExit(
            f'REFUSED: effective available RAM is {avail:.1f} GiB, below cap+8 ({cap_gib + 8} GiB). '
            f'Run Part 4 on batchcom-direct under the 200 GiB memory window.'
        )
    if env_missing:
        raise SystemExit(f'REFUSED: missing required environments on this host: {env_missing}')

    slot_tag = cstr.replace(',', '_')
    os.makedirs(OUT, exist_ok=True)
    os.makedirs(os.path.join(OUT, 'runs'), exist_ok=True)
    os.makedirs(os.path.join(OUT, 'logs'), exist_ok=True)
    os.makedirs(os.path.join(OUT, 'slots', f'slot_{slot_tag}'), exist_ok=True)
    os.makedirs(os.path.join(OUT, 'shim-journal'), exist_ok=True)

    setting = dict(
        made=time.strftime('%Y-%m-%d %H:%M:%S'),
        item='4_memory_200g',
        post_hoc=True,
        cores=cstr,
        threads=8,
        cap_gib=int(cap_gib),
        host=os.uname().nodename,
        effective_avail_gib_at_start=round(avail, 1),
        include_c1_49116=bool(include_c1),
        include_c2_65075=bool(include_c2_65k),
        include_iep_49116=bool(include_iep_49k),
        allow_gpu=bool(allow_gpu),
        order=[it['key'] for it in q],
    )
    with open(os.path.join(OUT, 'setting.json'), 'w') as fh:
        json.dump(setting, fh, indent=1)

    tsv_path = os.path.join(OUT, 'RUNS.tsv')
    if not os.path.exists(tsv_path):
        with open(tsv_path, 'w') as fh:
            fh.write('started\ttier\tkey\tdataset\ttool\tcores\tlim_s\tcap_gib\trc\tverdict\telapsed\tmax_rss_kb\tscope_peak\n')

    t_start_all = time.time()
    for it in q:
        key = it['key']
        rdir = os.path.join(OUT, 'runs', key)
        os.makedirs(rdir, exist_ok=True)

        if max_wall_hours is not None and (time.time() - t_start_all) >= max_wall_hours * 3600.0:
            print(f'[part4] Budget {max_wall_hours}h reached; stopping before {key} (marked PENDING in REPORT.md)',
                  flush=True)
            break

        if it['needs_gpu']:
            print(f'[part4] {key}: PENDING (no GPU booked)', flush=True)
            continue

        if it['build_spec'] is not None:
            build_snapshot_if_needed(it['build_spec'][0], it['build_spec'][1], it['inp'], cstr)

        for t in it['tools']:
            prev = run_status_of(rdir, t)
            if is_final(prev):
                print(f'[part4] {key}/{t}: already final ({prev.get("verdict")})', flush=True)
                continue
            env = os.environ.copy()
            env['PATH'] = f"{SHIM_DIR}:{env.get('PATH', '/usr/bin:/bin')}"
            env.update(dict(
                SLOT_DIR=os.path.join(OUT, 'slots', f'slot_{slot_tag}'),
                BOX_CPUS=cstr,
                BOX_JOURNAL_DIR=os.path.join(OUT, 'shim-journal'),
                BENCH_CPU_BASE=str(slot[0]),
                BENCH_CORES='8',
                BENCH_SLOTS='1',
                BENCH_SLOTS_USED='1',
                BENCH_WINDOW='1',
                BENCH_ALONE='1',
                BENCH_LOCAL_L20='1',
                BENCH_LOCAL_L20_MAX_GIB=str(cap_gib),
                BENCH_CAP_GIB=str(cap_gib),
                BENCH_TIME_LIMIT=str(it['time_limit']),
                CUDA_VISIBLE_DEVICES=('0' if (t == 'prescient' and allow_gpu) else ''),
            ))
            logf = os.path.join(OUT, 'logs', f'{key}_{t}.log')
            started = time.strftime('%Y-%m-%d %H:%M:%S')
            print(f'[part4] Starting {key}/{t} on cores {cstr} (cap={cap_gib}G, limit={it["time_limit"]}s)...',
                  flush=True)
            with open(logf, 'w') as fh:
                rc = subprocess.run(
                    ['bash', os.path.join(BENCH, 'staged', 'run_real.sh'), it['ds'], it['inp'], rdir, t],
                    cwd=ROOT, env=env, stdout=fh, stderr=subprocess.STDOUT,
                ).returncode
            st = run_status_of(rdir, t) or {}
            verdict = st.get('verdict') or ('remedy_not_needed' if t.endswith(('_remedy_direct', '_fallback')) else 'unknown')
            with open(tsv_path, 'a') as fh:
                fh.write(f"{started}\t{it['tier']}\t{key}\t{it['ds']}\t{t}\t{cstr}\t{it['time_limit']}\t{cap_gib}\t"
                         f"{rc}\t{verdict}\t{st.get('elapsed')}\t{st.get('max_rss_kb')}\t{st.get('scope_memory_peak')}\n")
            print(f'[part4] Done {key}/{t}: rc={rc} verdict={verdict} elapsed={st.get("elapsed")} '
                  f'peak={st.get("scope_memory_peak")}', flush=True)
    return 0


def score_all(include_c1, include_c2_65k, include_iep_49k, allow_gpu):
    SC.confirmation_guard('part4.score')
    os.makedirs(os.path.join(OUT, 'scores'), exist_ok=True)
    q = build_queue(include_c1=include_c1, include_c2_65k=include_c2_65k,
                    include_iep_49k=include_iep_49k, allow_gpu=allow_gpu)
    results = {}
    ctx_cache = {}

    def get_ctx(ds):
        if ds not in ctx_cache:
            ctx_cache[ds] = C.setup(ds)
        return ctx_cache[ds]

    for it in q:
        key, ds, tool, inp = it['key'], it['ds'], it['tool'], it['inp']
        rdir = os.path.join(OUT, 'runs', key)
        st = run_status_of(rdir, tool)
        if st is None:
            reason = 'no GPU booked' if it['needs_gpu'] else 'not started'
            results[key] = dict(key=key, tier=it['tier'], dataset=ds, tool=tool, status='PENDING', verdict=reason)
            continue

        rec = dict(key=key, tier=it['tier'], dataset=ds, tool=tool,
                   elapsed=st.get('elapsed'), scope_memory_peak=st.get('scope_memory_peak'),
                   max_rss_kb=st.get('max_rss_kb'), verdict=st.get('verdict'))

        # Handle non-finished (including 200 GiB OOM where score.py _cap_of only lists 4/8/12/32)
        if st.get('verdict') != 'finished' and not any(
            (run_status_of(rdir, t2) or {}).get('verdict') == 'finished' for t2 in it['tools']
        ):
            rec['status'] = f"still empty ({st.get('verdict')})"
            results[key] = rec
            with open(os.path.join(OUT, 'scores', f'{key}.json'), 'w') as fh:
                json.dump(SC.jsonable(rec), fh, indent=1)
            continue

        if ds == 'larry':
            # Discovery dataset (49,116 cells): record completion & shares summary (no confirmation reserved clones)
            man_b = SC.read_manifest(inp)
            P, v = SC.run_of(rdir, tool, list(man_b['ends']), int(man_b['cells']))
            cov = float(np.all(np.isfinite(P), 1).mean()) if P is not None else 0.0
            rec.update(status='filled' if P is not None else f'still empty ({v})',
                       cells_larger=int(man_b['cells']), coverage_all_cells=cov, verdict=v)
        else:
            obs = SC.read_obs(inp)
            assert not (obs['scored'].to_numpy() & obs['set_aside'].to_numpy()).any(), f'{key}: RESERVED CLONE BREACH'
            ctx = get_ctx(ds)
            acc, t = ctx['acc'], ctx['t']
            man_b = SC.read_manifest(inp)
            ends_b = list(man_b['ends'])
            a = SC.shares_at(ctx['inputs'], ctx['timed'], tool, t['rows'], acc.ends)
            try:
                b = SC.shares_at(inp, rdir, tool, t['rows'], ends_b)
            except SC.ScorerError as exc:
                b = dict(P=None, run=None, verdict=str(exc))
            rec.update(cells_larger=int(man_b['cells']), run_L=a['run'], run_larger=b['run'], verdict=b['verdict'])
            if b['P'] is not None:
                Pb, left = SZ.common_fates(b['P'], ends_b, acc.ends)
                sb = acc.score(Pb)
                if sb is not None:
                    sb.pop('_per_clone_score', None)
                    rec.update(status='filled', skill_larger=sb['skill'], skill_larger_ci95=sb['skill_ci95'],
                               coverage_larger=sb['coverage'],
                               share_on_added_fates=(left if set(ends_b) - set(acc.ends) else None))
                    if a['P'] is not None:
                        Pa, _ = SZ.common_fates(a['P'], acc.ends, acc.ends)
                        sa = acc.score(Pa)
                        rec.update(skill_L=sa['skill'], larger_minus_L=C.paired_difference(acc, Pb, Pa))
                        both = np.all(np.isfinite(Pa), 1) & np.all(np.isfinite(Pb), 1)
                        rec['cells_covered_in_both'] = int(both.sum())
                        rec['mean_tv_distance'] = (float(0.5 * np.abs(Pa[both] - Pb[both]).sum(1).mean())
                                                   if both.any() else None)
                else:
                    rec['status'] = 'still empty (no estimate for any scored cell)'
            else:
                rec['status'] = f"still empty ({b['verdict']})"

        results[key] = rec
        with open(os.path.join(OUT, 'scores', f'{key}.json'), 'w') as fh:
            json.dump(SC.jsonable(rec), fh, indent=1)

    analysis = dict(made=time.strftime('%Y-%m-%d %H:%M:%S'), item='4_memory_200g', runs=results)
    with open(os.path.join(OUT, 'analysis.json'), 'w') as fh:
        json.dump(SC.jsonable(analysis), fh, indent=1)

    md = [
        '# Report: A5 Part 4 — 200 GiB Memory Window Runs (Post Hoc)',
        '',
        f"Generated: {analysis['made']}. Confirmation runs scored strictly on open clones via `benchmark/beside/sizes.py` / `benchmark/confirm/score.py`.",
        '',
        '| tier | key | dataset | tool | status | skill at L | skill larger [95% CI] | larger − L | elapsed | peak mem | verdict |',
        '|---|---|---|---|---|---:|---|---:|---|---|---|',
    ]
    for it in q:
        r = results[it['key']]
        sk_l = C.fmt(r.get('skill_L'))
        sk_b = (f"{C.fmt(r.get('skill_larger'))} [{C.fmt_ci(r.get('skill_larger_ci95'))}]"
                if r.get('skill_larger') is not None else '—')
        dl = r.get('larger_minus_L')
        dl_s = C.fmt(dl['difference']) if dl else '—'
        md.append(f"| {it['tier']} | {it['key']} | {it['ds']} | {it['tool']} | {r.get('status')} | {sk_l} | {sk_b} | "
                  f"{dl_s} | {r.get('elapsed') or '—'} | {r.get('scope_memory_peak') or '—'} | {r.get('verdict')} |")
    md.append('')
    with open(os.path.join(OUT, 'REPORT.md'), 'w') as fh:
        fh.write('\n'.join(md))
    print(f'[part4] Wrote analysis.json and REPORT.md in {os.path.relpath(OUT, ROOT)}', flush=True)
    return 0


def main(argv):
    ap = argparse.ArgumentParser(description='A5 Part 4: 200 GiB memory window runs')
    ap.add_argument('--phase', choices=('all', 'run', 'score'), default='all')
    ap.add_argument('--cores', default='77-84', help='Booked 8-core slot (default 77-84 on L20 box)')
    ap.add_argument('--cap-gib', type=int, default=200, help='Memory cap GiB (default 200)')
    ap.add_argument('--no-c1-49116', action='store_true', help='Skip building/running C1 (invivo) at 49,116')
    ap.add_argument('--no-c2-65k', action='store_true', help='Skip 24h PBA run on C2 at 65,075')
    ap.add_argument('--include-iep-49k', action='store_true', help='Include optional Tier D (C4 iEP at 49,116, all 11 methods)')
    ap.add_argument('--allow-gpu', action='store_true', help='Allow PRESCIENT on GPU 0 for optional C4_49116')
    ap.add_argument('--only', default='', help='Comma-separated subset of keys to run')
    ap.add_argument('--max-wall-hours', type=float, default=None)
    ap.add_argument('--dry-run', action='store_true')
    a = ap.parse_args(argv)

    only = {x.strip() for x in a.only.split(',') if x.strip()} or None
    if a.phase in ('all', 'run'):
        rc = run_queue(parse_cores(a.cores), a.cap_gib, include_c1=not a.no_c1_49116,
                       include_c2_65k=not a.no_c2_65k, include_iep_49k=a.include_iep_49k,
                       allow_gpu=a.allow_gpu, only=only, max_wall_hours=a.max_wall_hours, dry_run=a.dry_run)
        if rc != 0:
            return rc
    if a.phase in ('all', 'score') and not a.dry_run:
        return score_all(include_c1=not a.no_c1_49116, include_c2_65k=not a.no_c2_65k,
                         include_iep_49k=a.include_iep_49k, allow_gpu=a.allow_gpu)
    return 0


if __name__ == '__main__':
    raise SystemExit(main(sys.argv[1:]))
