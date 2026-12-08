#!/usr/bin/env python3
"""A5 Part 3a: Unscheduled tier-2 stability blocks (T1, T2, T4, T5).

Builds only the missing perturbed snapshots (keep_0.5_{0..4}@pca, full@umap3, keep_0.9_{0..2}@umap3)
via benchmark/confirm/perturb.py into results/benchmark/beside/round7/fills/tier2_stability/perturbed/,
reads existing keep_0.9_{0..9}@pca inputs from results/benchmark/confirm/perturbed/ read-only,
reads existing all-cells @pca baselines from results/benchmark/staged/real/T*/snapshot/ read-only,
runs every unscheduled stability tile through benchmark/staged/run_real.sh across 8-core slots,
and scores scaled change with benchmark/confirm/score.py's exact stability rules into F5.provenance.tsv layout.

Never touches frozen files or existing result folders. Resumable at every step.

Usage:
  env/matrix/bin/python -I benchmark/beside/round7/run_part3a_tier2_stability.py --dry-run
  env/matrix/bin/python -I benchmark/beside/round7/run_part3a_tier2_stability.py --phase all --cores 0-15
  env/matrix/bin/python -I benchmark/beside/round7/run_part3a_tier2_stability.py --phase build --cores 0-7
  env/matrix/bin/python -I benchmark/beside/round7/run_part3a_tier2_stability.py --phase run --cores 77-92
  env/matrix/bin/python -I benchmark/beside/round7/run_part3a_tier2_stability.py --phase score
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

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..', '..'))
BENCH = os.path.join(ROOT, 'benchmark')
OUT = os.path.join(ROOT, 'results', 'benchmark', 'beside', 'round7', 'fills', 'tier2_stability')
CONFIRM_IN = os.path.join(ROOT, 'results', 'benchmark', 'confirm', 'inputs')
CONFIRM_PERT = os.path.join(ROOT, 'results', 'benchmark', 'confirm', 'perturbed')
STAGED_REAL = os.path.join(ROOT, 'results', 'benchmark', 'staged', 'real')
SHIM_DIR = os.path.join(BENCH, 'box', 'shim')
PY_MATRIX = os.path.join(ROOT, 'env', 'matrix', 'bin', 'python')

sys.path.insert(0, os.path.join(BENCH, 'confirm'))
import score as SC  # noqa: E402

DATASETS = ('T1', 'T2', 'T4', 'T5')
DS_ROW_IDX = {'T1': 7, 'T2': 8, 'T4': 9, 'T5': 10}
RERUN_COLS = ('cellrank', 'palantir', 'pba', 'fatecompass', 'statot', 'stemnet', 'scrl', 'moscot', 'wot')
CLAIM1 = ('cellrank', 'palantir', 'pba', 'statot')
SNAP_CORE = ('cellrank', 'palantir', 'pba', 'statot', 'stemnet', 'scrl')
TIME_ONLY = ('moscot', 'wot')
REMEDIES = {'cellrank': 'cellrank_remedy_direct', 'palantir': 'palantir_fallback'}
L = 12000

BUILD_SPECS = (
    [f'keep:0.5:{s}@pca' for s in range(5)]
    + ['full@umap3']
    + [f'keep:0.9:{s}@umap3' for s in range(3)]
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


def make_slots(cores):
    """Partition booked cores into 8-core slots (run_capped.sh sets THREADS=8)."""
    if len(cores) < 8:
        raise SystemExit(f'Need at least 8 booked cores for run_capped.sh (THREADS=8); got {len(cores)}: {cores}')
    slots = []
    for i in range(0, len(cores), 8):
        grp = cores[i:i + 8]
        if len(grp) == 8:
            slots.append(grp)
    return slots


def cpus_str(grp):
    if grp == list(range(grp[0], grp[-1] + 1)):
        return f'{grp[0]}-{grp[-1]}'
    return ','.join(str(c) for c in grp)


def has_sampling_times(tid):
    man = SC.read_manifest(os.path.join(CONFIRM_IN, f'{tid}_{L}'))
    return str((man.get('time_tier') or {}).get('status', '')).startswith('run')


def pert_input_dir(tid, tag):
    """Return read-only confirm/perturbed path for keep_0.9_*@pca, else new fills/tier2_stability/perturbed path."""
    if tag.startswith('keep_0.9_') and tag.endswith('@pca'):
        return os.path.join(CONFIRM_PERT, f'{tid}_{L}', tag)
    return os.path.join(OUT, 'perturbed', f'{tid}_{L}', tag)


def run_status_of(run_dir, tool):
    p = os.path.join(run_dir, tool, 'run_status.json')
    if not os.path.exists(p):
        return None
    try:
        return json.load(open(p))
    except (OSError, ValueError):
        return None


def is_final_verdict(st):
    if not st or not isinstance(st, dict):
        return False
    v = str(st.get('verdict', ''))
    return v == 'finished' or v.startswith(('failed (exit', 'exceeded', 'killed by the memory limit', 'not run'))


def write_not_run(run_dir, tool, why):
    d = os.path.join(run_dir, tool)
    st_p = os.path.join(d, 'run_status.json')
    if os.path.exists(st_p):
        return
    os.makedirs(d, exist_ok=True)
    rec = dict(
        tool=tool,
        exit_code=None,
        verdict=f'not run: {why}',
        elapsed='0:00',
        max_rss_kb=None,
        recorded=time.strftime('%Y-%m-%d %H:%M:%S'),
    )
    with open(st_p, 'w') as fh:
        json.dump(rec, fh, indent=1)


def build_perturbed_inputs(datasets, slots, dry_run=False):
    pert_root = os.path.join(OUT, 'perturbed')
    log_dir = os.path.join(OUT, 'logs', 'build')
    if not dry_run:
        os.makedirs(pert_root, exist_ok=True)
        os.makedirs(log_dir, exist_ok=True)

    todo_ds = []
    for tid in datasets:
        base = os.path.join(CONFIRM_IN, f'{tid}_{L}')
        dest = os.path.join(pert_root, f'{tid}_{L}')
        missing = []
        for spec in BUILD_SPECS:
            tag = spec.replace(':', '_')
            if not os.path.exists(os.path.join(dest, tag, 'manifest.json')):
                missing.append(spec)
        todo_ds.append((tid, base, dest, missing))
        print(f'[build] {tid}: {len(BUILD_SPECS) - len(missing)}/{len(BUILD_SPECS)} present, {len(missing)} to build',
              flush=True)

    if dry_run:
        for tid, base, dest, missing in todo_ds:
            if not os.path.exists(os.path.join(base, 'manifest.json')):
                print(f'  ERROR: missing base snapshot {base}', file=sys.stderr)
                return 1
            for s in missing:
                print(f'  would build {tid} {s} -> {os.path.relpath(dest, ROOT)}')
        return 0

    slot = slots[0]
    cstr = cpus_str(slot)
    for tid, base, dest, missing in todo_ds:
        if not missing:
            continue
        env = os.environ.copy()
        env.update(dict(
            OMP_NUM_THREADS='8',
            MKL_NUM_THREADS='8',
            OPENBLAS_NUM_THREADS='8',
            NUMBA_NUM_THREADS='8',
            VECLIB_MAXIMUM_THREADS='8',
            NUMEXPR_NUM_THREADS='8',
        ))
        logf = os.path.join(log_dir, f'{tid}_build.log')
        cmd = ['taskset', '-c', cstr, PY_MATRIX, '-I', '-W', 'ignore',
               os.path.join(BENCH, 'confirm', 'perturb.py'), base, dest] + missing
        print(f'[build] {tid}: running perturb.py ({len(missing)} specs) on cores {cstr} ...', flush=True)
        t0 = time.time()
        with open(logf, 'a') as fh:
            rc = subprocess.run(cmd, cwd=ROOT, env=env, stdout=fh, stderr=subprocess.STDOUT).returncode
        dt = time.time() - t0
        print(f'[build] {tid}: rc={rc} ({dt:.1f}s) log={os.path.relpath(logf, ROOT)}', flush=True)
        if rc == 3:
            raise SystemExit(
                f'STOP: perturb.py exit 3 on {tid} (base snapshot rebuilt differs from frozen input). '
                f'Build must run on the local workstation CPU that originally built confirm/inputs/{tid}_12000. '
                f'See {logf}.'
            )
        if rc != 0:
            raise SystemExit(f'STOP: perturb.py failed on {tid} (exit {rc}); see {logf}')
    return 0


def enumerate_plan(datasets, blocks, include_fatecompass=True):
    """Return ordered list of run groups: (block, tid, tag, tools_seq, note)."""
    items = []
    # Block 3: keep 0.9 @pca (STEMNET, scRL) — 8 tiles x 10 draws = 80 runs (inputs already exist)
    if 'keep09_pca_extra' in blocks:
        for tid in datasets:
            for s in range(10):
                tag = f'keep_0.9_{s}@pca'
                for t in ('stemnet', 'scrl'):
                    items.append(('keep09_pca_extra', tid, tag, [t], 'existing confirm/perturbed'))

    # Block 4: keep 0.9 @pca (moscot, WOT on T4) — 2 tiles x 10 draws = 20 runs (inputs already exist)
    if 'keep09_pca_t4_time' in blocks:
        for tid in datasets:
            if not has_sampling_times(tid):
                continue
            for s in range(10):
                tag = f'keep_0.9_{s}@pca'
                for t in TIME_ONLY:
                    items.append(('keep09_pca_t4_time', tid, tag, [t], 'existing confirm/perturbed'))

    # Block 2: full@umap3 + keep 0.9 @umap3 (CLAIM1) — 16 tiles (16 ref + 48 draw runs)
    if 'keep09_umap3' in blocks:
        for tid in datasets:
            for t in CLAIM1:
                seq = [t, REMEDIES[t]] if t in REMEDIES else [t]
                items.append(('keep09_umap3_ref', tid, 'full@umap3', seq, 'reference @umap3'))
        for tid in datasets:
            for s in range(3):
                tag = f'keep_0.9_{s}@umap3'
                for t in CLAIM1:
                    seq = [t, REMEDIES[t]] if t in REMEDIES else [t]
                    items.append(('keep09_umap3_draw', tid, tag, seq, 'gated on full@umap3'))

    # Block 1: keep 0.5 @pca — 32 Fig S2 tiles (26 runnable + 6 not run: no sampling times) + 4 fatecompass
    if 'keep05_pca' in blocks:
        for tid in datasets:
            timed = has_sampling_times(tid)
            tools = list(SNAP_CORE)
            if include_fatecompass:
                tools.append('fatecompass')
            if timed:
                tools.extend(TIME_ONLY)
            for s in range(5):
                tag = f'keep_0.5_{s}@pca'
                for t in tools:
                    seq = [t, REMEDIES[t]] if t in REMEDIES else [t]
                    items.append(('keep05_pca', tid, tag, seq, 'new perturbed'))
    return items


def run_all(datasets, blocks, slots, time_limit, cap_gib, include_fatecompass=True, dry_run=False):
    items = enumerate_plan(datasets, blocks, include_fatecompass=include_fatecompass)
    print(f'[run] Planned {len(items)} primary task groups across {len(slots)} x 8-core slot(s) '
          f'(time_limit={time_limit}s, cap={cap_gib or "auto(4->32)"} GiB)', flush=True)

    # Check non-applicable moscot/wot on T1, T2, T5 for keep_0.5
    if dry_run:
        counts = {}
        for blk, tid, tag, seq, note in items:
            counts[(blk, tid)] = counts.get((blk, tid), 0) + 1
            inp = pert_input_dir(tid, tag)
            if blk in ('keep09_pca_extra', 'keep09_pca_t4_time') and not os.path.exists(os.path.join(inp, 'manifest.json')):
                print(f'  ERROR: missing existing input {inp}', file=sys.stderr)
                return 1
        for (blk, tid), n in sorted(counts.items()):
            print(f'  {blk:22s} {tid}: {n:3d} primary runs')
        return 0

    os.makedirs(OUT, exist_ok=True)
    os.makedirs(os.path.join(OUT, 'runs'), exist_ok=True)
    os.makedirs(os.path.join(OUT, 'slots'), exist_ok=True)
    os.makedirs(os.path.join(OUT, 'logs', 'runs'), exist_ok=True)
    os.makedirs(os.path.join(OUT, 'shim-journal'), exist_ok=True)

    setting = dict(
        made=time.strftime('%Y-%m-%d %H:%M:%S'),
        item='3a_tier2_stability',
        post_hoc=True,
        datasets=list(datasets),
        blocks=list(blocks),
        include_fatecompass=bool(include_fatecompass),
        slots=[cpus_str(s) for s in slots],
        threads_per_slot=8,
        time_limit_s=int(time_limit),
        cap_gib=(int(cap_gib) if cap_gib else 'auto_4_8_12_32'),
        host=os.uname().nodename,
    )
    with open(os.path.join(OUT, 'setting.json'), 'w') as fh:
        json.dump(setting, fh, indent=1)

    # Record structurally non-applicable time-tier entries on keep_0.5 @pca
    if 'keep05_pca' in blocks:
        for tid in datasets:
            if not has_sampling_times(tid):
                for s in range(5):
                    rdir = os.path.join(OUT, 'runs', tid, f'keep_0.5_{s}@pca')
                    for t in TIME_ONLY:
                        write_not_run(rdir, t, 'no sampling times (deviation 5: time tier on tier 2 only where recorded)')

    # Separate umap3 refs (must complete before umap3 draws for Rule 2 check!)
    phase1 = [x for x in items if x[0] != 'keep09_umap3_draw']
    phase2 = [x for x in items if x[0] == 'keep09_umap3_draw']

    q_slots = queue.Queue()
    for idx, sl in enumerate(slots):
        sdir = os.path.join(OUT, 'slots', f'slot_{idx}')
        os.makedirs(sdir, exist_ok=True)
        q_slots.put((idx, sl, sdir))

    tsv_path = os.path.join(OUT, 'RUNS.tsv')
    tsv_lock = threading.Lock()
    if not os.path.exists(tsv_path):
        with open(tsv_path, 'w') as fh:
            fh.write('started\tblock\tdataset\ttag\ttool\tcores\trc\tverdict\telapsed\tmax_rss_kb\tscope_peak\n')

    def exec_group(blk, tid, tag, seq, _note):
        inp = pert_input_dir(tid, tag)
        if not os.path.exists(os.path.join(inp, 'manifest.json')):
            raise RuntimeError(f'Missing perturbed input {inp}; run --phase build first')
        rdir = os.path.join(OUT, 'runs', tid, tag)
        os.makedirs(rdir, exist_ok=True)
        slot_idx, sl, sdir = q_slots.get()
        cstr = cpus_str(sl)
        try:
            for t in seq:
                st_prev = run_status_of(rdir, t)
                if is_final_verdict(st_prev):
                    continue
                env = os.environ.copy()
                env['PATH'] = f"{SHIM_DIR}:{env.get('PATH', '/usr/bin:/bin')}"
                env.update(dict(
                    SLOT_DIR=sdir,
                    BOX_CPUS=cstr,
                    BOX_JOURNAL_DIR=os.path.join(OUT, 'shim-journal'),
                    BENCH_CPU_BASE=str(sl[0]),
                    BENCH_CORES='8',
                    BENCH_SLOTS='1',
                    BENCH_SLOTS_USED='1',
                    BENCH_CAPS_BUDGET_GIB='32',
                    BENCH_WINDOW='1',
                    BENCH_TIME_LIMIT=str(time_limit),
                    CUDA_VISIBLE_DEVICES='',
                ))
                if cap_gib:
                    env['BENCH_CAP_GIB'] = str(cap_gib)
                else:
                    env.pop('BENCH_CAP_GIB', None)
                logf = os.path.join(OUT, 'logs', 'runs', f'{tid}_{tag}_{t}.log')
                started = time.strftime('%Y-%m-%d %H:%M:%S')
                with open(logf, 'w') as fh:
                    rc = subprocess.run(
                        ['bash', os.path.join(BENCH, 'staged', 'run_real.sh'), tid, inp, rdir, t],
                        cwd=ROOT, env=env, stdout=fh, stderr=subprocess.STDOUT,
                    ).returncode
                st = run_status_of(rdir, t) or {}
                verdict = st.get('verdict')
                if verdict is None and t in REMEDIES.values():
                    # Remedy not needed -> run_real.sh prints JSON without writing run_status.json
                    verdict = 'remedy_not_needed'
                with tsv_lock:
                    with open(tsv_path, 'a') as fh:
                        fh.write(f"{started}\t{blk}\t{tid}\t{tag}\t{t}\t{cstr}\t{rc}\t{verdict}\t"
                                 f"{st.get('elapsed')}\t{st.get('max_rss_kb')}\t{st.get('scope_memory_peak')}\n")
                print(f'[{blk}] {tid} {tag:18s} {t:24s} ({cstr}): rc={rc} verdict={verdict} elapsed={st.get("elapsed")}',
                      flush=True)
        finally:
            q_slots.put((slot_idx, sl, sdir))

    with concurrent.futures.ThreadPoolExecutor(max_workers=len(slots)) as ex:
        futs = [ex.submit(exec_group, *it) for it in phase1]
        for fut in futs:
            fut.result()

    # Check Rule 2 on full@umap3 before launching keep_0.9_*@umap3 draws
    if phase2:
        umap3_ok = {}
        for tid in datasets:
            inp_u3 = pert_input_dir(tid, 'full@umap3')
            runs_u3 = os.path.join(OUT, 'runs', tid, 'full@umap3')
            man = SC.read_manifest(os.path.join(CONFIRM_IN, f'{tid}_{L}'))
            rows = SC.tier2_rows(tid, os.path.join(CONFIRM_IN, f'{tid}_{L}'))
            for t in CLAIM1:
                ch = SC.shares_at(inp_u3, runs_u3, t, rows, man['ends'])
                umap3_ok[(tid, t)] = (ch['P'] is not None)
                if not umap3_ok[(tid, t)]:
                    print(f'[rule2 @umap3] {tid} {t}: full@umap3 had no estimate ({ch["verdict"]}); skipping draws',
                          flush=True)

        runnable_p2 = []
        for it in phase2:
            blk, tid, tag, seq, note = it
            base_t = seq[0]
            if not umap3_ok.get((tid, base_t), False):
                rdir = os.path.join(OUT, 'runs', tid, tag)
                write_not_run(rdir, base_t, 'rule 2 (full@umap3 did not finish with an estimate for a scored cell)')
            else:
                runnable_p2.append(it)

        with concurrent.futures.ThreadPoolExecutor(max_workers=len(slots)) as ex:
            futs = [ex.submit(exec_group, *it) for it in runnable_p2]
            for fut in futs:
                fut.result()
    return 0


def score_all(datasets, blocks, include_fatecompass=True):
    SC.confirmation_guard('part3a.score')
    os.makedirs(os.path.join(OUT, 'scores'), exist_ok=True)
    prov_rows = ['panel\tseries\titem\tkind\tx\ty\tfile\tplace\tnote']
    analysis = dict(made=time.strftime('%Y-%m-%d %H:%M:%S'), item='3a_tier2_stability', datasets={})

    for tid in datasets:
        snap_dir = os.path.join(CONFIRM_IN, f'{tid}_{L}')
        man = SC.read_manifest(snap_dir)
        ends = list(man['ends'])
        rows = SC.tier2_rows(tid, snap_dir)
        timed = has_sampling_times(tid)
        base_runs = os.path.join(STAGED_REAL, tid, 'snapshot')

        pert_records = []
        # 1. keep 0.5 @pca
        if 'keep05_pca' in blocks:
            tools_05 = list(SNAP_CORE) + (['fatecompass'] if include_fatecompass else []) + (list(TIME_ONLY) if timed else [])
            for t in tools_05:
                A = SC.shares_at(snap_dir, base_runs, t, rows, ends)
                for s in range(5):
                    tag = f'keep_0.5_{s}@pca'
                    inp = pert_input_dir(tid, tag)
                    rdir = os.path.join(OUT, 'runs', tid, tag)
                    B = SC.shares_at(inp, rdir, t, rows, ends)
                    p = SC.parse_tag(tag)
                    rec = dict(perturbation=tag, tool=t, **p, **SC.compare(A, B, None, p['kind'], None, None, ends))
                    pert_records.append(rec)

        # 2. keep 0.9 @umap3
        if 'keep09_umap3' in blocks:
            inp_u3 = pert_input_dir(tid, 'full@umap3')
            runs_u3 = os.path.join(OUT, 'runs', tid, 'full@umap3')
            for t in CLAIM1:
                A = SC.shares_at(inp_u3, runs_u3, t, rows, ends)
                for s in range(3):
                    tag = f'keep_0.9_{s}@umap3'
                    inp = pert_input_dir(tid, tag)
                    rdir = os.path.join(OUT, 'runs', tid, tag)
                    B = SC.shares_at(inp, rdir, t, rows, ends)
                    p = SC.parse_tag(tag)
                    rec = dict(perturbation=tag, tool=t, **p, **SC.compare(A, B, None, p['kind'], None, None, ends))
                    pert_records.append(rec)

        # 3 & 4. keep 0.9 @pca (stemnet, scrl + T4 moscot, wot)
        tools_09 = []
        if 'keep09_pca_extra' in blocks:
            tools_09 += ['stemnet', 'scrl']
        if 'keep09_pca_t4_time' in blocks and timed:
            tools_09 += list(TIME_ONLY)
        for t in tools_09:
            A = SC.shares_at(snap_dir, base_runs, t, rows, ends)
            for s in range(10):
                tag = f'keep_0.9_{s}@pca'
                inp = pert_input_dir(tid, tag)
                rdir = os.path.join(OUT, 'runs', tid, tag)
                B = SC.shares_at(inp, rdir, t, rows, ends)
                p = SC.parse_tag(tag)
                rec = dict(perturbation=tag, tool=t, **p, **SC.compare(A, B, None, p['kind'], None, None, ends))
                pert_records.append(rec)

        # Use tier='1' draw expectations (keep 0.9 @pca: 10, keep 0.5 @pca: 5, keep 0.9 @umap3: 3)
        stab = SC.stability(pert_records, tier='1', named=False)
        ds_out = dict(
            dataset=tid,
            name=man['dataset'],
            tier='2',
            cells=int(man['cells']),
            scored_cells=int(len(rows)),
            ends=ends,
            sampling_times=timed,
            stability=stab,
            perturbed=pert_records,
        )
        with open(os.path.join(OUT, 'scores', f'{tid}.json'), 'w') as fh:
            json.dump(SC.jsonable(ds_out), fh, indent=1)
        analysis['datasets'][tid] = dict(name=man['dataset'], sampling_times=timed, stability=stab)

        # Emit exact F5.provenance.tsv rows
        ridx = DS_ROW_IDX[tid]
        for panel, col_order in (
            ('keep 0.5 @pca', RERUN_COLS),
            ('keep 0.9 @pca', RERUN_COLS),
            ('keep 0.9 @umap3', CLAIM1),
        ):
            blk_obj = stab.get(panel)
            if not blk_obj:
                continue
            for cidx, ent in enumerate(col_order):
                if ent not in blk_obj['entrants']:
                    if panel == 'keep 0.5 @pca' and ent in TIME_ONLY and not timed:
                        prov_rows.append(
                            f'{panel}\tcell\t{tid} {ent}\tno value\t({ridx}, {cidx})\t\t'
                            f'scores/{tid}.json\t["stability", "{panel}", "entrants", "{ent}", "value"]\t'
                            f'not run: no sampling times (deviation 5)'
                        )
                    continue
                ev = blk_obj['entrants'][ent]
                val = ev.get('value')
                kind = 'cell' if val is not None else 'no value'
                y_str = '' if val is None else repr(float(val))
                note = ''
                if val is not None and ev.get('spread_all') is not None and ev['spread_all'] < SC.DEC.FLAT:
                    note = f"flat spread ({ev['spread_all']:.3g} < 0.01)"
                elif val is None and ev.get('left_out'):
                    note = '; '.join(f'draw {k}: {w}' for k, w in sorted(ev['left_out'].items()))[:200]
                prov_rows.append(
                    f'{panel}\tcell\t{tid} {ent}\t{kind}\t({ridx}, {cidx})\t{y_str}\t'
                    f'scores/{tid}.json\t["stability", "{panel}", "entrants", "{ent}", "value"]\t{note}'
                )

    prov_path = os.path.join(OUT, 'F5.provenance.tsv')
    with open(prov_path, 'w') as fh:
        fh.write('\n'.join(prov_rows) + '\n')
    with open(os.path.join(OUT, 'analysis.json'), 'w') as fh:
        json.dump(SC.jsonable(analysis), fh, indent=1)

    # Write REPORT.md
    md = [
        '# Report: A5 Part 3a — Tier-2 Stability Blocks (Post Hoc)',
        '',
        f"Generated: {analysis['made']}. Scored with `benchmark/confirm/score.py` stability rules (Section 6.1, R15).",
        '',
        '| panel | dataset | entrant | scaled change | draws defined | spread_all | status |',
        '|---|---|---|---:|---:|---:|---|',
    ]
    for tid in datasets:
        st_all = analysis['datasets'][tid]['stability']
        for panel in ('keep 0.5 @pca', 'keep 0.9 @umap3', 'keep 0.9 @pca'):
            if panel not in st_all:
                continue
            for ent, ev in st_all[panel]['entrants'].items():
                v = ev['value']
                v_s = f'{v:.4f}' if v is not None else '—'
                sp = ev.get('spread_all')
                sp_s = f'{sp:.4f}' if sp is not None else '—'
                status = 'filled' if v is not None else 'still empty (see scores/<id>.json)'
                md.append(f"| {panel} | {tid} | {ent} | {v_s} | {ev['draws_defined']}/{ev['draws']} | {sp_s} | {status} |")
            if panel == 'keep 0.5 @pca' and not analysis['datasets'][tid]['sampling_times']:
                for ent in TIME_ONLY:
                    md.append(f'| {panel} | {tid} | {ent} | — | 0/5 | — | not run: no sampling times (deviation 5) |')
    md.append('')
    with open(os.path.join(OUT, 'REPORT.md'), 'w') as fh:
        fh.write('\n'.join(md))
    print(f'[score] Wrote {os.path.relpath(prov_path, ROOT)}, analysis.json, and REPORT.md', flush=True)
    return 0


def main(argv):
    ap = argparse.ArgumentParser(description='A5 Part 3a: Tier-2 stability blocks')
    ap.add_argument('--phase', choices=('all', 'build', 'run', 'score'), default='all')
    ap.add_argument('--cores', default='0-7', help='Booked CPU cores (partitioned into 8-core slots)')
    ap.add_argument('--datasets', default='T1,T2,T4,T5')
    ap.add_argument('--blocks', default='keep09_pca_extra,keep09_pca_t4_time,keep09_umap3,keep05_pca')
    ap.add_argument('--time-limit', type=int, default=1800, help='Per-run wall-clock limit in seconds (default 1800)')
    ap.add_argument('--cap-gib', type=int, default=0, help='Fixed memory cap GiB (0 = auto 4->8->12->32 via caps.sh)')
    ap.add_argument('--no-fatecompass', action='store_true', help='Skip fatecompass on keep_0.5 @pca')
    ap.add_argument('--dry-run', action='store_true')
    a = ap.parse_args(argv)

    datasets = tuple(x.strip() for x in a.datasets.split(',') if x.strip())
    blocks = tuple(x.strip() for x in a.blocks.split(',') if x.strip())
    slots = make_slots(parse_cores(a.cores)) if a.phase != 'score' else []

    if a.phase in ('all', 'build'):
        rc = build_perturbed_inputs(datasets, slots, dry_run=a.dry_run)
        if rc != 0:
            return rc
    if a.phase in ('all', 'run'):
        rc = run_all(
            datasets, blocks, slots, a.time_limit, a.cap_gib,
            include_fatecompass=not a.no_fatecompass, dry_run=a.dry_run,
        )
        if rc != 0:
            return rc
    if a.phase in ('all', 'score') and not a.dry_run:
        return score_all(datasets, blocks, include_fatecompass=not a.no_fatecompass)
    return 0


if __name__ == '__main__':
    raise SystemExit(main(sys.argv[1:]))
