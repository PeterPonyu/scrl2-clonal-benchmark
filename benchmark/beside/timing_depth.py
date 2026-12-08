"""A4: Two-step simulation-gated commitment timing depth study (seeds 1111-1130, depths 1x, 4x, 8x).

Implements results/benchmark/beside/timing_depth/PLAN.md without modifying timing.py or generators:
  check-seeds  Assert seeds 1111..1130 have never appeared in prior manifests.
  generate     Generate 240 base members (2 families x 2 signal levels x 3 depths x 20 seeds).
  run          Run DEC.CLAIM23 (+ rule-1 remedies) across 6 x 8-core CPU slots under staged/run_real.sh.
  score-gate   Evaluate Step 1 equal-clones readout, tertile reference skill, readability, gate verdict, & plot.
  real-data    Strictly gated Step 2: exits 3 unless gate passed; outside-snapshot claim 2 on eligible cohorts.
"""
import argparse
import concurrent.futures
import glob
import json
import os
import queue
import subprocess
import sys
import threading
import time

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
BENCH = os.path.join(ROOT, 'benchmark')
OUT = os.path.join(ROOT, 'results', 'benchmark', 'beside', 'timing_depth')

sys.path.insert(0, HERE)
sys.path.insert(0, BENCH)
sys.path.insert(0, os.path.join(BENCH, 'confirm'))
sys.path.insert(0, os.path.join(ROOT, 'manuscript_benchmark', 'reviews', 'round4_2026_12_06'))

import common as C  # noqa: E402
import decide as DEC  # noqa: E402
import score as SC  # noqa: E402
import scores as S  # noqa: E402
import simulations as SIM  # noqa: E402
import stats as STATS  # noqa: E402
import timing as TIM  # noqa: E402
import truth as T  # noqa: E402

SEEDS = list(range(1111, 1131))
FAMILIES = ('wf', 'diffusion')
VISIBILITY = dict(wf=dict(calibrated=0.39, higher=1.0), diffusion=dict(calibrated=0.59, higher=1.0))
GENERATORS = dict(wf=os.path.join(BENCH, 'sims', 'wf_clones.py'),
                  diffusion=os.path.join(BENCH, 'sims', 'branching_diffusion.py'))
DEPTHS = (1, 4, 8)
DRAWS = 10
READINGS_READABLE = frozenset({'later', 'wrong rather than late', 'c_ref above 1: not later', 'undecided', 'opposite direction'})


class SeedCollisionError(RuntimeError):
    pass


def plan_rows():
    rows = []
    for fam in FAMILIES:
        for level in ('calibrated', 'higher'):
            vis = VISIBILITY[fam][level]
            for scale in DEPTHS:
                for seed in SEEDS:
                    prefix = 'wf' if fam == 'wf' else 'diff'
                    nm = f"{prefix}_M100_K3_r{seed}_base_{'s' if fam == 'wf' else 'v'}{int(round(100 * vis)):03d}_d{scale}"
                    rows.append(dict(
                        name=nm, family=fam, level=level, visibility=float(vis),
                        later_scale=float(scale), seed=int(seed), generator=TIM.GENERATOR[fam],
                        cell=TIM.cell_of(fam, vis, scale),
                    ))
    return rows


def check_seeds():
    """Verify none of 1111..1130 appear in any prior manifest.json under results/benchmark/."""
    used = {}
    target_set = set(SEEDS)
    results_root = os.path.join(ROOT, 'results', 'benchmark')
    own_sims = os.path.realpath(os.path.join(OUT, 'sims'))
    for mp in glob.glob(os.path.join(results_root, '**', 'manifest.json'), recursive=True):
        if os.path.realpath(mp).startswith(own_sims + os.sep):
            continue
        try:
            man = json.load(open(mp))
        except Exception:
            continue
        sd = man.get('seed')
        if isinstance(sd, int) and sd in target_set:
            used.setdefault(sd, []).append(os.path.relpath(mp, ROOT))
    if used:
        raise SeedCollisionError(f'Seed collision detected in results/benchmark: {used}')
    print(f'check-seeds OK: 0 collisions across prior manifests for seeds {SEEDS[0]}..{SEEDS[-1]}', flush=True)
    return 0


def _parse_cores(spec):
    out = []
    for part in str(spec).split(','):
        if '-' in part:
            a, b = part.split('-', 1)
            out.extend(range(int(a), int(b) + 1))
        elif part.strip():
            out.append(int(part))
    return out


# --------------------------------------------------------------------------------------------------------- generate
def generate(cores_spec):
    check_seeds()
    cores = _parse_cores(cores_spec)
    sims_dir = os.path.join(OUT, 'sims')
    os.makedirs(sims_dir, exist_ok=True)
    os.makedirs(os.path.join(OUT, 'logs', 'generate'), exist_ok=True)
    py = os.path.join(ROOT, 'env', 'matrix', 'bin', 'python')
    box_env = os.path.join(ROOT, 'results', 'benchmark', 'l20-local', 'box_env_l20.sh')
    rows = plan_rows()
    todo = [r for r in rows if not os.path.exists(os.path.join(sims_dir, r['name'], 'manifest.json'))]
    print(f'generate: {len(todo)}/{len(rows)} members across {len(cores)} cores', flush=True)
    if not todo:
        return 0

    q_c = queue.Queue()
    for c in cores:
        q_c.put(c)

    def _one(r):
        c = q_c.get()
        try:
            mp = os.path.join(sims_dir, r['name'], 'manifest.json')
            if os.path.exists(mp):
                return r['name'], 0
            logf = os.path.join(OUT, 'logs', 'generate', f"{r['name']}.log")
            env = os.environ.copy()
            env.update(dict(
                OMP_NUM_THREADS='1', MKL_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1', NUMBA_NUM_THREADS='1',
                CUDA_VISIBLE_DEVICES='',
            ))
            cmd = (
                f'. "{box_env}" 2>/dev/null || true; '
                f'taskset -c {c} "{py}" -I "{r["generator"]}" '
                f'--seed {r["seed"]} --visibility {r["visibility"]} --members base '
                f'--later-scale {r["later_scale"]:g} --name "{r["name"]}" --out "{sims_dir}"'
            )
            with open(logf, 'w') as fh:
                rc = subprocess.run(['bash', '-c', cmd], cwd=ROOT, env=env, stdout=fh, stderr=subprocess.STDOUT).returncode
            return r['name'], rc
        finally:
            q_c.put(c)

    failures = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=len(cores)) as ex:
        for nm, rc in ex.map(_one, todo):
            if rc != 0 or not os.path.exists(os.path.join(sims_dir, nm, 'manifest.json')):
                failures.append((nm, rc))
            else:
                print(f'generated {nm}', flush=True)
    if failures:
        raise SystemExit(f'generate failures: {failures[:10]}')
    return 0


# -------------------------------------------------------------------------------------------------------------- run
def run(cores_spec, max_gib, filter_prefix='', reverse=False, slot_offset=0, worker_tag=''):
    check_seeds()
    cores = _parse_cores(cores_spec)
    slots = [cores[i:i + 8] for i in range(0, len(cores), 8) if len(cores[i:i + 8]) >= 8]
    if not slots:
        slots = [cores]
    cc_p = os.path.join(ROOT, 'results', 'benchmark', 'l20-local', 'crosscheck', 'crosscheck.json')
    r_ratio = float(json.load(open(cc_p)).get('r', 1.5)) if os.path.exists(cc_p) else 1.5
    time_lim = int(round(1800 * r_ratio))

    os.makedirs(OUT, exist_ok=True)
    os.makedirs(os.path.join(OUT, 'slots'), exist_ok=True)
    os.makedirs(os.path.join(OUT, 'logs', 'runs'), exist_ok=True)
    os.makedirs(os.path.join(OUT, 'locks'), exist_ok=True)
    if not worker_tag:
        with open(os.path.join(OUT, 'setting.json'), 'w') as fh:
            json.dump(dict(made=time.strftime('%Y-%m-%d %H:%M:%S'), cpu_cores=cores, slots=len(slots),
                           max_gib=max_gib, time_limit_s=time_lim, r_ratio=r_ratio), fh, indent=1)

    sims_dir = os.path.join(OUT, 'sims')
    runs_root = os.path.join(OUT, 'runs')
    box_env = os.path.join(ROOT, 'results', 'benchmark', 'l20-local', 'box_env_l20.sh')
    rows = plan_rows()
    for r in rows:
        if not os.path.exists(os.path.join(sims_dir, r['name'], 'manifest.json')):
            raise SystemExit(f"missing generated member {r['name']}; run generate first")
    if filter_prefix:
        rows = [r for r in rows if r['name'].startswith(filter_prefix)]
    if reverse:
        rows = list(reversed(rows))

    tool_groups = [
        ['cellrank', 'cellrank_remedy_direct'],
        ['palantir', 'palantir_fallback'],
        ['pba'],
        ['fatecompass'],
        ['statot'],
        ['stemnet'],
        ['scrl'],
    ]
    jobs = [(r['name'], grp) for r in rows for grp in tool_groups]
    q_slots = queue.Queue()
    for i, sl in enumerate(slots):
        idx = slot_offset + i
        sdir = os.path.join(OUT, 'slots', f'slot_{idx}')
        os.makedirs(sdir, exist_ok=True)
        q_slots.put((idx, sl[0], sdir))

    tsv_rows = ['member\ttool\trc\tverdict\telapsed\tmax_rss_kb\thardware\n']
    tsv_lock = threading.Lock()

    def _exec(job):
        nm, grp = job
        inp = os.path.join(sims_dir, nm)
        runs = os.path.join(runs_root, nm)
        # Atomic per-(member, group) lock so parallel forward/reverse runners never collide
        lock_p = os.path.join(OUT, 'locks', f'{nm}__{grp[0]}.lock')
        try:
            fd = os.open(lock_p, os.O_CREAT | os.O_EXCL | os.O_WRONLY)
            os.write(fd, f'{os.getpid()}\n'.encode())
            os.close(fd)
        except FileExistsError:
            return
        slot_idx, cbase, sdir = q_slots.get()
        try:
            for t in grp:
                st_f = os.path.join(runs, t, 'run_status.json')
                if os.path.exists(st_f):
                    v = json.load(open(st_f)).get('verdict', '')
                    if v and not str(v).startswith('not started'):
                        continue
                env = os.environ.copy()
                env.update(dict(
                    SLOT_DIR=sdir,
                    BENCH_CPU_BASE=str(cbase),
                    BENCH_CORES='8',
                    BENCH_WINDOW='1',
                    BENCH_CAP_GIB='32',
                    BENCH_TIME_LIMIT=str(time_lim),
                    BENCH_LOCAL_L20='1',
                    BENCH_LOCAL_L20_MAX_GIB=str(max_gib),
                    BENCH_SLOTS='1',
                    BENCH_SLOTS_USED='1',
                    CUDA_VISIBLE_DEVICES='',
                ))
                logf = os.path.join(OUT, 'logs', 'runs', f'{nm}_{t}.log')
                cmd = f'. "{box_env}" 2>/dev/null || true; bash "{BENCH}/staged/run_real.sh" sim "{inp}" "{runs}" "{t}"'
                with open(logf, 'w') as fh:
                    rc = subprocess.run(['bash', '-c', cmd], cwd=ROOT, env=env, stdout=fh, stderr=subprocess.STDOUT).returncode
                st = json.load(open(st_f)) if os.path.exists(st_f) else {}
                with tsv_lock:
                    tsv_rows.append(
                        f"{nm}\t{t}\t{rc}\t{st.get('verdict')}\t{st.get('elapsed')}\t"
                        f"{st.get('max_rss_kb')}\tcpu:{cbase}-{cbase+7}\n")
        finally:
            q_slots.put((slot_idx, cbase, sdir))
            try:
                os.remove(lock_p)
            except OSError:
                pass

    with concurrent.futures.ThreadPoolExecutor(max_workers=len(slots)) as ex:
        list(ex.map(_exec, jobs))
    tsv_name = f'RUNS_{worker_tag}.tsv' if worker_tag else 'RUNS.tsv'
    with open(os.path.join(OUT, tsv_name), 'w') as fh:
        fh.writelines(tsv_rows)
    return 0


# ------------------------------------------------------------------------------------------------------ score-gate
def _tertile_ref_skills(member, rows, counts, clone):
    """Noise-corrected reference skill (pooled correction, 2000 clone bootstrap draws seed=0) in 3 DPT thirds."""
    snap = SC.Snapshot(member)
    ends = list(SC.read_manifest(member)['ends'])
    rows = np.asarray(rows, int)
    counts = np.asarray(counts, float)
    clone = np.asarray(clone)
    y = counts / counts.sum(1, keepdims=True)
    mhat = T.clone_reference(snap.array('pca50.npy')[rows], y, clone)
    dpt = snap.array('dpt.npy')[rows]
    floor = snap.floor(ends)
    q1, q2 = float(np.quantile(dpt, 1.0 / 3.0)), float(np.quantile(dpt, 2.0 / 3.0))
    masks = dict(earliest=(dpt <= q1), middle=((dpt > q1) & (dpt <= q2)), latest=(dpt > q2))
    pooled = S.correction_pooled(y, counts.sum(1))
    raw_f = ((floor[None, :] - y) ** 2).sum(1)
    raw_m = ((mhat - y) ** 2).sum(1)
    sf = raw_f - pooled
    sm = raw_m - pooled
    out = {}
    for k, sel in masks.items():
        cl = clone[sel]
        uc = np.unique(cl)
        _, mm = S.by_clone(sm[sel], cl)
        _, mf = S.by_clone(sf[sel], cl)
        pt = float(1.0 - mm.mean() / mf.mean()) if mf.mean() > 0 else float('nan')
        boot = np.random.default_rng(0).integers(0, len(uc), (SC.REPS, len(uc)))
        num, den = mm[boot].mean(1), mf[boot].mean(1)
        b = np.where(den > 0, 1.0 - num / np.where(den > 0, den, 1.0), np.nan)
        lo, hi = S.percentile_interval(b, 0.95, 'void')
        out[k] = dict(
            cells=int(sel.sum()), clones=int(len(uc)),
            skill=pt, ci95=[None if not np.isfinite(lo) else float(lo), None if not np.isfinite(hi) else float(hi)],
            ci_above_zero=bool(np.isfinite(lo) and lo > 0.0),
        )
    return out


def _plot_early_skill(cell_summaries):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    plt.rcParams['font.family'] = 'sans-serif'
    plt.rcParams['font.sans-serif'] = ['Arial', 'DejaVu Sans']

    fig, axes = plt.subplots(1, len(FAMILIES), figsize=(11.0, 4.8), sharey=True, constrained_layout=True)
    prov = ['family\tlevel\tvisibility\tdepth\tref_early_mean\tref_early_ci95_lo\tref_early_ci95_hi\t'
            'ref_early_gt0_seeds\treadable_share\tpasses_gate']
    for fi, fam in enumerate(FAMILIES):
        ax = axes[fi]
        ax.axhline(0.0, color='#333333', linestyle='--', linewidth=1.0)
        for level, col, mrk in (('calibrated', '#2b83ba', 'o'), ('higher', '#d7191c', 's')):
            sub = sorted([c for c in cell_summaries if c['family'] == fam and c['level'] == level],
                         key=lambda x: x['later_scale'])
            xs = [c['later_scale'] for c in sub]
            ys = [c['tertile_equal_clones']['earliest']['mean'] for c in sub]
            los = [c['tertile_equal_clones']['earliest']['ci95'][0] for c in sub]
            his = [c['tertile_equal_clones']['earliest']['ci95'][1] for c in sub]
            yerr = [np.array(ys) - np.array(los), np.array(his) - np.array(ys)]
            ax.errorbar(xs, ys, yerr=yerr, color=col, marker=mrk, linewidth=2.0, markersize=6,
                        capsize=4, label=f"{level} ({VISIBILITY[fam][level]:g})")
            for c in sub:
                e = c['tertile_equal_clones']['earliest']
                prov.append(f"{fam}\t{level}\t{c['visibility']}\t{c['later_scale']:g}\t{e['mean']:.6g}\t"
                            f"{e['ci95'][0]:.6g}\t{e['ci95'][1]:.6g}\t{e['gt0_seeds_mean']:.3f}\t"
                            f"{c['readable_share']:.6g}\t{c['passes_gate']}")
        ax.set_xscale('log', base=2)
        ax.set_xticks(DEPTHS)
        ax.set_xticklabels([f'{d}x' for d in DEPTHS])
        ax.set_xlabel('Later-sample depth multiplier')
        if fi == 0:
            ax.set_ylabel('Earliest-third reference skill (equal clones)')
        ax.set_title(TIM.NAMES[fam], fontsize=10, fontweight='bold')
        ax.grid(True, linestyle=':', alpha=0.4)
        ax.legend(loc='lower right', fontsize=8.5, frameon=True)

    fig.suptitle('A4 Step 1: Earliest-Third Reference Skill Across Depth Multipliers (Seeds 1111–1130)',
                 fontsize=11, fontweight='bold')
    for ext in ('svg', 'png'):
        fig.savefig(os.path.join(OUT, f'timing_depth_early_skill.{ext}'), dpi=300)
    plt.close(fig)
    with open(os.path.join(OUT, 'timing_depth_early_skill.provenance.tsv'), 'w') as fh:
        fh.write('\n'.join(prov) + '\n')



def _pair_one(arg):
    key, rr, sims_dir, runs_dir = arg
    rr = sorted(rr, key=lambda r: (FAMILIES.index(r['family']), r['seed']))
    fam_out, beside, rec = TIM.score_level_depth(rr, sims_dir, runs_dir)
    cond = TIM.condition_both(fam_out)
    un_rows = []
    for f in FAMILIES:
        fr = [r for r in rr if r['family'] == f]
        un_rows.append((fr, TIM.cell_record(fr, fam_out, beside, rec, cond)))
    return key, rec, un_rows


def _eq_one(arg):
    r, sims_dir, runs_dir, n_tgt, rec_r, draws = arg
    return r['name'], TIM.equal_member(r, sims_dir, runs_dir, n_tgt, rec_r, draws)


def _tert_one(arg):
    r, sims_dir, n_tgt, s_tab, draws = arg
    nm = r['name']
    m = os.path.join(sims_dir, nm)
    r0, c0, cl0, _ = TIM.clone_inputs(m)
    tu = _tertile_ref_skills(m, r0, c0, cl0)
    if s_tab is not None and np.isfinite(s_tab):
        assert abs(tu['earliest']['skill'] - s_tab) <= 1e-12, (nm, tu['earliest']['skill'], s_tab)
    uc = np.unique(cl0)
    whole = len(uc) == n_tgt
    t_draws = []
    for d in ([0] if whole else range(draws)):
        if whole:
            t_draws.append(tu)
        else:
            keep = np.isin(cl0, TIM.draw_clones(cl0, n_tgt, r['seed'], r['later_scale'], d))
            t_draws.append(_tertile_ref_skills(m, r0[keep], c0[keep], cl0[keep]))
    return nm, tu, (t_draws, whole)


def score_gate():
    SC.confirmation_guard('timing_depth.score_gate')
    rows = plan_rows()
    sims_dir = os.path.join(OUT, 'sims')
    runs_dir = os.path.join(OUT, 'runs')
    scores_dir = os.path.join(OUT, 'scores')
    os.makedirs(scores_dir, exist_ok=True)
    TIM.listed(rows, sims_dir, runs_dir)

    unequal = []
    recs = {}
    pairs = {}
    for r in rows:
        pairs.setdefault((r['level'], r['later_scale']), []).append(r)

    import concurrent.futures as _cf
    print(f"[score-gate] Step 1/3: scoring {len(pairs)} (level,scale) cells in parallel...", flush=True)
    pair_args = [(k, rr, sims_dir, runs_dir) for k, rr in sorted(pairs.items())]
    with _cf.ProcessPoolExecutor(max_workers=min(12, len(pair_args))) as _ex:
        for _k, rec, un_rows in _ex.map(_pair_one, pair_args):
            recs.update(rec)
            unequal.extend(un_rows)

    print(f"[score-gate] Step 2/3: equal_member across 48 cores ({len(rows)} sims)...", flush=True)
    targets = TIM.target_counts(rows, sims_dir)
    eq_args = [(r, sims_dir, runs_dir, targets[(r['family'], r['level'], r['seed'])]['n'], recs[r['name']], DRAWS) for r in rows]
    with _cf.ProcessPoolExecutor(max_workers=48) as _ex:
        eq = dict(_ex.map(_eq_one, eq_args, chunksize=2))

    print(f"[score-gate] Step 3/3: tertile skills across 48 cores ({len(rows)} sims)...", flush=True)
    t_args = [(r, sims_dir, targets[(r['family'], r['level'], r['seed'])]['n'], recs[r['name']]['claim2']['table1'].get('skill_early'), DRAWS) for r in rows]
    tertile_unequal = {}
    tertile_equal = {}
    with _cf.ProcessPoolExecutor(max_workers=48) as _ex:
        for nm, tu, teq in _ex.map(_tert_one, t_args, chunksize=2):
            tertile_unequal[nm] = tu
            tertile_equal[nm] = teq
    print("[score-gate] All 3 parallel scoring stages DONE!", flush=True)
    import pickle as _pkl; _pkl.dump((recs, unequal, targets, eq, tertile_unequal, tertile_equal), open(os.path.join(scores_dir, '_stage_cache.pkl'), 'wb'))

    cell_summaries = []
    for fr, u in unequal:
        ec = TIM.equal_cell(fr, eq, targets, DRAWS)
        fam, level, scale = fr[0]['family'], fr[0]['level'], fr[0]['later_scale']
        # Aggregate readable readings across 20 seeds x 10 draws x 7 entrants = 1400
        total_eval = 0
        total_read = 0
        per_ent_read = {}
        for ent in DEC.CLAIM23:
            rd_map = ec['readings'][ent]
            n_tot = len(fr) * DRAWS
            n_r = sum(rd_map[k]['mean'] for k in READINGS_READABLE) * DRAWS / DRAWS
            # Sum exact integer counts per draw over readable categories: mean * DRAWS
            cnt_r = sum(int(round(sum(rd_map[k]['per_draw']))) for k in READINGS_READABLE)
            per_ent_read[ent] = float(cnt_r / n_tot)
            total_eval += n_tot
            total_read += cnt_r
        readable_share = float(total_read / total_eval)

        # Tertile equal-clones summary: draw means per seed, then t-CI across 20 seeds, plus gt0 counts per draw
        tert_sum = {}
        for tk in ('earliest', 'middle', 'latest'):
            gt0_per_draw = []
            for d in range(DRAWS):
                cnt = sum(1 for r in fr
                          if (tertile_equal[r['name']][0][0] if tertile_equal[r['name']][1] else tertile_equal[r['name']][0][d])[tk]['ci_above_zero'])
                gt0_per_draw.append(cnt)
            seed_means = [
                float(np.mean([td[tk]['skill'] for td in tertile_equal[r['name']][0]]))
                for r in fr
            ]
            ti = STATS.t_test(seed_means, null=0.0)
            un_gt0 = sum(1 for r in fr if tertile_unequal[r['name']][tk]['ci_above_zero'])
            tert_sum[tk] = dict(
                mean=float(ti['mu']),
                ci95=[float(ti['ci95'][0]), float(ti['ci95'][1])],
                gt0_seeds_mean=float(np.mean(gt0_per_draw)),
                gt0_seeds_min=int(min(gt0_per_draw)),
                gt0_seeds_max=int(max(gt0_per_draw)),
                unequal_gt0_seeds=int(un_gt0),
            )

        # Gate rule (fixed before any run)
        cond1 = bool(tert_sum['earliest']['gt0_seeds_mean'] >= 16.0)
        cond2 = bool(readable_share >= 0.80)
        passed = bool(cond1 and cond2)

        cell_obj = dict(
            {k: u[k] for k in TIM.ID_KEYS},
            equal_clones=ec,
            unequalised=u,
            tertile_equal_clones=tert_sum,
            tertile_unequalised={r['name']: tertile_unequal[r['name']] for r in fr},
            readable_share=readable_share,
            readable_share_by_entrant=per_ent_read,
            gate=dict(cond1_ref_ge_16=cond1, cond2_readable_ge_80pct=cond2, passes=passed),
        )
        with open(os.path.join(scores_dir, f"{u['cell']}.json"), 'w') as fh:
            json.dump(cell_obj, fh, indent=1, default=lambda o: o.tolist() if hasattr(o, 'tolist') else str(o))
        cell_summaries.append(dict(
            cell=u['cell'], family=fam, level=level, visibility=u['visibility'], later_scale=scale,
            tertile_equal_clones=tert_sum, readable_share=readable_share, readable_share_by_entrant=per_ent_read,
            usable_mean=ec['usable']['mean'], median_D=ec['median_D']['mean'], median_E=ec['median_E']['mean'],
            cond1_ref_ge_16=cond1, cond2_readable_ge_80pct=cond2, passes_gate=passed,
        ))

    # Passing sets & zero crossing report
    passing_any = sorted({int(c['later_scale']) for c in cell_summaries if c['passes_gate']})
    passing_cal_any = sorted({int(c['later_scale']) for c in cell_summaries
                              if c['level'] == 'calibrated' and c['passes_gate']})
    passing_cal_both = sorted([
        int(d) for d in DEPTHS
        if all(any(c['family'] == f and c['level'] == 'calibrated' and c['later_scale'] == d and c['passes_gate']
                   for c in cell_summaries) for f in FAMILIES)
    ])
    zero_cross = {}
    for fam in FAMILIES:
        for level in ('calibrated', 'higher'):
            pts = sorted([(c['later_scale'], c['tertile_equal_clones']['earliest']['mean'])
                          for c in cell_summaries if c['family'] == fam and c['level'] == level])
            cross = None
            for (d0, y0), (d1, y1) in zip(pts[:-1], pts[1:]):
                if (y0 <= 0 < y1) or (y0 < 0 <= y1):
                    frac = (0.0 - y0) / (y1 - y0)
                    cross = dict(bracket=[d0, d1], linear=float(d0 + frac * (d1 - d0)),
                                 log2=float(2.0 ** (np.log2(d0) + frac * (np.log2(d1) - np.log2(d0)))))
                    break
            zero_cross[f'{fam}|{level}'] = dict(points=pts, crossing=cross)

    gate_out = dict(
        made=time.strftime('%Y-%m-%d %H:%M:%S'),
        cells=cell_summaries,
        passing_depths_any=passing_any,
        passing_depths_calibrated_any=passing_cal_any,
        passing_depths_calibrated_both=passing_cal_both,
        smallest_passing_depth=(min(passing_any) if passing_any else None),
        any_depth_passed=bool(len(passing_any) > 0),
        zero_crossing=zero_cross,
    )
    with open(os.path.join(OUT, 'gate_scores.json'), 'w') as fh:
        json.dump(gate_out, fh, indent=1)
    _plot_early_skill(cell_summaries)

    lines = ['# A4 Report: Simulation Timing-Depth Gate (Seeds 1111–1130)', '',
             f"Generated: {gate_out['made']} | Any depth passed Step-1 gate: **{gate_out['any_depth_passed']}** "
             f"(passing depths: `{passing_any}`, calibrated both: `{passing_cal_both}`)", '',
             '| family | level | depth | early ref skill (CI95) | seeds CI>0 (/20) | readable (/1400) | usable D/E | median D | median E | passes gate? |',
             '|---|---|---|---|---|---|---|---|---|---|']
    for c in cell_summaries:
        e = c['tertile_equal_clones']['earliest']
        md = f"{c['median_D']:+.3f}" if c['median_D'] is not None else '—'
        me = f"{c['median_E']:+.3f}" if c['median_E'] is not None else '—'
        lines.append(
            f"| {c['family']} | {c['level']} | {c['later_scale']:g}x | "
            f"{e['mean']:+.3f} [{e['ci95'][0]:+.3f}, {e['ci95'][1]:+.3f}] | "
            f"{e['gt0_seeds_mean']:.1f} [{e['gt0_seeds_min']}-{e['gt0_seeds_max']}] | "
            f"{100*c['readable_share']:.1f}% | {c['usable_mean']:.1f} | {md} | {me} | **{c['passes_gate']}** |")
    lines += ['', '## Zero-Crossing Analysis (Earliest-Third Reference Skill)', '']
    for k, zc in zero_cross.items():
        lines.append(f"- `{k}`: points `{zc['points']}`, crossing `{zc['crossing']}`")
    if not gate_out['any_depth_passed']:
        lines += ['', '**STOP BEFORE STEP 2 (`RULES.md` item 12):** No simulated depth passed the fixed gate; real data is NOT touched.']
    with open(os.path.join(OUT, 'REPORT.md'), 'w') as fh:
        fh.write('\n'.join(lines) + '\n')
    print(open(os.path.join(OUT, 'REPORT.md')).read(), flush=True)
    return 0


# ------------------------------------------------------------------------------------------------------- real-data
def real_data(require_cal_both=False):
    SC.confirmation_guard('timing_depth.real_data')
    gs_p = os.path.join(OUT, 'gate_scores.json')
    if not os.path.exists(gs_p):
        print('STOP: gate_scores.json missing; run score-gate first.', file=sys.stderr)
        return 3
    gs = json.load(open(gs_p))
    pool = gs['passing_depths_calibrated_both'] if require_cal_both else gs['passing_depths_any']
    if not pool:
        print('STOP AFTER STEP 1: Step-1 simulation gate did NOT pass; refusing to open real data for Step 2.',
              flush=True)
        return 3
    min_depth = min(pool)

    import a1_outside_snapshot as A1O  # noqa: E402
    timed_root = os.path.join(ROOT, 'results', 'benchmark', 'staged', 'timed')
    cohorts_out = {}
    for cid in A1O.COHORTS:
        ds = C.DATASET_NAMES[cid] if hasattr(C, 'DATASET_NAMES') else {'C2': 'cytokine', 'C3': 'ctm_lsk', 'C4': 'ctm_iep', 'C5': 'crest', 'C8': 'cordblood'}[cid]
        inp = os.path.join(ROOT, 'results', 'benchmark', 'confirm', 'inputs', f'{cid}_12000')
        runs = os.path.join(timed_root, cid)
        obs = SC.read_obs(inp)
        assert not (obs['scored'].to_numpy() & obs['set_aside'].to_numpy()).any(), f'{cid}: RESERVED CLONE BREACH'
        man = SC.read_manifest(inp)
        t_snap = SC.truth(cid, SC.PRIMARY, inputs=inp)
        snap = SC.Snapshot(inp)
        ctx = dict(id=cid, name=ds, inputs=inp, man=man, obs=obs, t=t_snap, snap=snap)
        F = A1O.file_masks(ctx)
        # Machinery parity check against score.truth
        in_snap_file = np.zeros(F['n_file'], bool)
        in_snap_file[snap.full_cell] = True
        in_mask = F['late'] & in_snap_file
        out_mask = F['late'] & ~in_snap_file
        E_in, st_in = A1O.counts_from(F, in_mask, t_snap['clone_of_row'])
        assert np.array_equal(E_in[t_snap['clone_of_row']], t_snap['counts']), f'{cid}: in-snap counts mismatch'
        E_out, st_out = A1O.counts_from(F, out_mask, t_snap['clone_of_row'])
        E_full, _ = A1O.counts_from(F, F['late'], t_snap['clone_of_row'])
        n_snap = float(t_snap['n'].sum())
        n_full = float(E_full[t_snap['clone_of_row']].sum())
        n_out = float(E_out[t_snap['clone_of_row']].sum())
        M_d = n_full / n_snap if n_snap > 0 else float('nan')
        M_out = n_out / n_snap if n_snap > 0 else float('nan')
        eligible = bool(M_d >= min_depth)
        rec = dict(dataset=ds, status='exploratory, beside the frozen verdict',
                   M_d=float(M_d), M_d_out=float(M_out), threshold_depth=min_depth, eligible=eligible,
                   in_snap_later_cells=int(n_snap), outside_snap_later_cells=int(n_out), full_later_cells=int(n_full))
        if eligible:
            c_out = E_out[t_snap['clone_of_row']]
            keep = c_out.sum(1) >= SC.PRIMARY
            t_out = A1O.restricted(t_snap, keep, counts=c_out, strata=st_out)
            mhat_out = SC.reference(t_out, snap, t_out['rows'])
            acc_out = SC.Accuracy(t_out, snap, mhat_out, neu_mono=(SC.NEU_MONO[ds] if ds in SC.NEU_MONO else None))
            cond = SC.claim2_condition(acc_out)
            rec['outside_claim2_condition'] = cond
            shares = {e: SC.shares_at(inp, runs, e, t_out['rows'], t_out['ends'])['P'] for e in DEC.CLAIM23}
            boot = SC.claim2_bootstrap(acc_out, shares)
            c2_vals = {}
            for e in DEC.CLAIM23:
                pt, cr_d, sr_d = boot[e]
                sub_fin = np.all(np.isfinite(shares[e][acc_out.early]), 1) if shares[e] is not None else np.zeros(len(t_out['rows']), bool)
                cov_e = float(sub_fin.mean()) if len(sub_fin) else 0.0
                if cov_e >= 0.5 and np.isfinite(pt[1]) and np.isfinite(pt[2]):
                    c2_vals[e] = (float(pt[1]), float(pt[2]))
            med_d = float(1.0 - np.median([v[0] for v in c2_vals.values()])) if len(c2_vals) >= 5 else None
            med_e = float(1.0 - np.median([v[1] for v in c2_vals.values()])) if len(c2_vals) >= 5 else None
            rec['outside_claim2'] = dict(usable_entrants=len(c2_vals), D=med_d, E=med_e,
                                         D_ci95=(SC.claim2_interval({k: v[1] for k, v in boot.items()}, list(c2_vals)) if len(c2_vals) >= 5 else None),
                                         E_ci95=(SC.claim2_interval({k: v[2] for k, v in boot.items()}, list(c2_vals)) if len(c2_vals) >= 5 else None))
        cohorts_out[cid] = rec

    out = dict(status='exploratory, beside the frozen verdict', made=time.strftime('%Y-%m-%d %H:%M:%S'),
               min_passing_depth=min_depth, cohorts=cohorts_out)
    with open(os.path.join(OUT, 'real_data_claim2.json'), 'w') as fh:
        json.dump(out, fh, indent=1)
    return 0


def main(argv):
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest='act', required=True)
    sub.add_parser('check-seeds')
    p_g = sub.add_parser('generate')
    p_g.add_argument('--cores', default='0-47')
    p_r = sub.add_parser('run')
    p_r.add_argument('--cores', default='0-47')
    p_r.add_argument('--max-gib', type=int, default=200)
    p_r.add_argument('--filter-prefix', default='')
    p_r.add_argument('--reverse', action='store_true')
    p_r.add_argument('--slot-offset', type=int, default=0)
    p_r.add_argument('--worker-tag', default='')
    sub.add_parser('score-gate')
    p_rd = sub.add_parser('real-data')
    p_rd.add_argument('--require-calibrated-both', action='store_true')
    a = ap.parse_args(argv)
    if a.act == 'check-seeds':
        return check_seeds()
    if a.act == 'generate':
        return generate(a.cores)
    if a.act == 'run':
        return run(a.cores, a.max_gib, a.filter_prefix, a.reverse, a.slot_offset, a.worker_tag)
    if a.act == 'score-gate':
        return score_gate()
    if a.act == 'real-data':
        return real_data(a.require_calibrated_both)
    return 2


if __name__ == '__main__':
    raise SystemExit(main(sys.argv[1:]))
