"""A2: 12,000-cell background snapshot redraws across five scored tier-1 cohorts (seeds 0-4).

Implements results/benchmark/beside/redraws/PLAN.md without modifying frozen confirmation files or inputs.py:
  build        Build L=12000 snapshots for seeds 0-4 via confirm/inputs.py helpers (temporary seed override on limit_keep).
  run          Execute CPU entrants across 6 x 8-core slots + serial GPU 0 PRESCIENT via staged/run_real.sh.
  check-seed0  STOP gate comparing box seed-0 snapshots & shares against laptop frozen inputs & timed runs.
  score        Score every seed with confirm/score.py (open clones only), compute SD_draw vs SE_boot,0, medians, strip plots & REPORT.md.
"""
import argparse
import concurrent.futures
import json
import os
import queue
import shutil
import subprocess
import sys
import threading
import time

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
BENCH = os.path.join(ROOT, 'benchmark')
OUT = os.path.join(ROOT, 'results', 'benchmark', 'beside', 'redraws')
CONFIRM_IN = os.path.join(ROOT, 'results', 'benchmark', 'confirm', 'inputs')
TIMED_RUNS = os.path.join(ROOT, 'results', 'benchmark', 'staged', 'timed')

sys.path.insert(0, HERE)
sys.path.insert(0, BENCH)
sys.path.insert(0, os.path.join(BENCH, 'confirm'))
sys.path.insert(0, os.path.join(BENCH, 'box'))

import common as C  # noqa: E402
import crosscheck_compare as XCHK  # noqa: E402
import inputs as INP  # noqa: E402
import score as SC  # noqa: E402
import scores as S  # noqa: E402
import snapshot as SNAP  # noqa: E402

COHORTS = {'C2': 'cytokine', 'C3': 'ctm_lsk', 'C4': 'ctm_iep', 'C5': 'crest', 'C8': 'cordblood'}
SEEDS = (0, 1, 2, 3, 4)
L = 12000
ENTRANTS_ALL = ('cellrank', 'cellrank_remedy_direct', 'palantir', 'palantir_fallback',
                'pba', 'fatecompass', 'statot', 'stemnet', 'slingshot', 'scrl', 'moscot', 'wot', 'prescient')
ENTRANTS_C5 = ('cellrank', 'cellrank_remedy_direct', 'pba', 'statot', 'stemnet', 'scrl', 'moscot', 'wot', 'prescient')
COMMON8 = ('cellrank', 'moscot', 'pba', 'prescient', 'scrl', 'statot', 'stemnet', 'wot')
TOL_MAP = None


def _read_r_ratio():
    cc_path = os.path.join(ROOT, 'results', 'benchmark', 'l20-local', 'crosscheck', 'crosscheck.json')
    if os.path.exists(cc_path):
        r = json.load(open(cc_path)).get('r', 1.5)
        if isinstance(r, (int, float)) and r > 0:
            return float(r)
    return 1.5


def snap_dir(cid, seed):
    return os.path.join(OUT, 'inputs', f'{cid}_{L}_s{seed}')


def run_dir(cid, seed):
    return os.path.join(OUT, 'runs', f'{cid}_s{seed}')


def entrants_for(cid):
    return ENTRANTS_C5 if cid == 'C5' else ENTRANTS_ALL


# ----------------------------------------------------------------------------------------------------------- build
def build(cohorts, seeds):
    os.makedirs(os.path.join(OUT, 'inputs'), exist_ok=True)
    fates_log = {}
    orig_limit_keep = INP.SNAP.limit_keep
    try:
        for cid in cohorts:
            ds = COHORTS[cid]
            ref_man = json.load(open(os.path.join(CONFIRM_IN, f'{cid}_{L}', 'manifest.json')))
            ref_ends = list(ref_man['ends'])
            fates_log[cid] = {'seed0_reference_ends': ref_ends, 'by_seed': {}}
            for s in seeds:
                dst = snap_dir(cid, s)
                man_p = os.path.join(dst, 'manifest.json')
                if not os.path.exists(man_p):
                    if s == 0:
                        INP.SNAP.limit_keep = orig_limit_keep
                    else:
                        INP.SNAP.limit_keep = (
                            lambda sc_mask, lim, seed=0, _s=s, _orig=orig_limit_keep: _orig(sc_mask, lim, seed=_s))
                    shutil.rmtree(dst, ignore_errors=True)
                    INP.build(ds, L, dst)
                    obs = pd.read_csv(os.path.join(dst, 'obs.csv'), keep_default_na=False)
                    sc_b = obs['scored'].astype(str).isin(['True', 'true']).to_numpy()
                    as_b = obs['set_aside'].astype(str).isin(['True', 'true']).to_numpy()
                    assert not (sc_b & as_b).any(), f'{cid} s{s}: RESERVED CLONE BREACH'
                    man = json.load(open(man_p))
                    man['redraw_seed'] = int(s)
                    with open(man_p, 'w') as fh:
                        json.dump(man, fh, indent=1)
                man = json.load(open(man_p))
                ends = list(man['ends'])
                fates_log[cid]['by_seed'][str(s)] = dict(
                    ends=ends,
                    gained=[e for e in ends if e not in ref_ends],
                    lost=[e for e in ref_ends if e not in ends],
                    end_cells=man.get('end_cells'),
                    scored_cells=man.get('scored_cells'),
                )
                print(f'build {cid} s{s}: ends={len(ends)} gained={fates_log[cid]["by_seed"][str(s)]["gained"]} '
                      f'lost={fates_log[cid]["by_seed"][str(s)]["lost"]}', flush=True)
    finally:
        INP.SNAP.limit_keep = orig_limit_keep
    with open(os.path.join(OUT, 'fates_by_seed.json'), 'w') as fh:
        json.dump(fates_log, fh, indent=1)
    return 0


# ----------------------------------------------------------------------------------------------------- check-seed0
def _parse_tolerances():
    tols = {}
    with open(os.path.join(BENCH, 'box', 'tolerances.tsv')) as fh:
        head = next(fh).rstrip('\n').split('\t')
        for ln in fh:
            if not ln.strip():
                continue
            parts = ln.rstrip('\n').split('\t')
            row = dict(zip(head, parts))
            tols[row['tool']] = row
    return tols


def _compare_seed0_snapshots(cohorts):
    man_keys = ('cells', 'cells_full', 'limit', 'ends', 'not_fates', 'end_cells', 'end_counts_as_drawn',
                'scored_cells', 'cap_per_clone', 'set_aside_clones', 'analysed_clones_kept')
    obs_cols = ('cell', 'full_cell', 'scored', 'set_aside', 'end')
    snap_res = {}
    all_ok = True
    for cid in cohorts:
        box_d = snap_dir(cid, 0)
        ref_d = os.path.join(CONFIRM_IN, f'{cid}_{L}')
        m_box = json.load(open(os.path.join(box_d, 'manifest.json')))
        m_ref = json.load(open(os.path.join(ref_d, 'manifest.json')))
        man_diffs = {k: (m_box.get(k), m_ref.get(k)) for k in man_keys if m_box.get(k) != m_ref.get(k)}
        o_box = pd.read_csv(os.path.join(box_d, 'obs.csv'), keep_default_na=False)
        o_ref = pd.read_csv(os.path.join(ref_d, 'obs.csv'), keep_default_na=False)
        obs_diffs = {}
        for col in obs_cols:
            if not np.array_equal(o_box[col].to_numpy().astype(str), o_ref[col].to_numpy().astype(str)):
                obs_diffs[col] = 'mismatch'
        ok = (len(man_diffs) == 0) and (len(obs_diffs) == 0)
        all_ok &= ok
        snap_res[cid] = dict(passed=ok, manifest_diffs=man_diffs, obs_diffs=obs_diffs)
    return all_ok, snap_res


def check_seed0(cohorts):
    snaps_ok, snap_res = _compare_seed0_snapshots(cohorts)
    tols = _parse_tolerances()
    shares_res = {}
    shares_ok = True
    for cid in cohorts:
        shares_res[cid] = {}
        box_runs = run_dir(cid, 0)
        ref_runs = os.path.join(TIMED_RUNS, cid)
        for t in entrants_for(cid):
            bt = os.path.join(box_runs, t)
            rt = os.path.join(ref_runs, t)
            if not os.path.isdir(rt):
                continue
            bst_p = os.path.join(bt, 'run_status.json')
            rst_p = os.path.join(rt, 'run_status.json')
            bst = json.load(open(bst_p)) if os.path.exists(bst_p) else {}
            rst = json.load(open(rst_p)) if os.path.exists(rst_p) else {}
            b_v, r_v = bst.get('verdict'), rst.get('verdict')
            # Remedy skipped cleanly ("not made: needed ...") or failed identically matches
            if not os.path.exists(bst_p) and not os.path.exists(rst_p):
                continue
            if b_v != 'finished' and r_v != 'finished':
                ok_v = (b_v == r_v) or ('failed' in str(b_v) and 'failed' in str(r_v))
                shares_res[cid][t] = dict(passed=ok_v, verdict='BOTH-NONFINISHED', box_verdict=b_v, ref_verdict=r_v)
                shares_ok &= ok_v
                continue
            if b_v != 'finished' or r_v != 'finished':
                shares_res[cid][t] = dict(passed=False, verdict='VERDICT-MISMATCH', box_verdict=b_v, ref_verdict=r_v)
                shares_ok = False
                continue
            base_tool = t.replace('_remedy_direct', '').replace('_fallback', '')
            row = tols[base_tool]
            # Compare shares directly via crosscheck_compare.stats
            fa = XCHK.shares_file(rt)
            fb = XCHK.shares_file(bt)
            if not (fa and fb):
                verdict, why, stats = 'FAIL-MISSING', 'missing shares file', {}
            else:
                stats = XCHK.stats(fa, fb)
                n_cells = max(stats.get('cells', 1), 1)
                if not stats.get('comparable'):
                    verdict, why = 'FAIL-NUMERIC', 'shape or fates differ'
                elif stats.get('bit_identical'):
                    verdict, why = 'PASS-EXACT', ''
                elif stats.get('same_nan_pattern') and stats.get('max_abs_diff', float('inf')) <= float(row['tol_max']):
                    verdict, why = 'PASS-TOL', ''
                elif row['mode'] == 'stochastic' and (
                    stats.get('mean_abs_diff', float('inf')) <= float(row['tol_mean'])
                    and stats.get('median_abs_diff', float('inf')) <= float(row['tol_median'])
                    and stats.get('estimate_in_one_only', 0) / n_cells <= float(row['tol_one_only_frac'])
                ):
                    verdict, why = 'PASS-STOCHASTIC', ''
                else:
                    verdict = 'FAIL-NUMERIC'
                    why = (f"max {stats.get('max_abs_diff', float('nan')):.3g}, "
                           f"mean {stats.get('mean_abs_diff', float('nan')):.3g}, "
                           f"one-only {stats.get('estimate_in_one_only')}")
            pass_tol = verdict in ('PASS-EXACT', 'PASS-TOL', 'PASS-STOCHASTIC')
            shares_ok &= pass_tol
            shares_res[cid][t] = dict(passed=pass_tol, verdict=verdict, why=why,
                                      max_abs_diff=stats.get('max_abs_diff'),
                                      mean_abs_diff=stats.get('mean_abs_diff'))
            print(f'seed0 {cid} {t:24s}: {verdict} (max={stats.get("max_abs_diff")})', flush=True)

    passed = bool(snaps_ok and shares_ok)
    rec = dict(made=time.strftime('%Y-%m-%d %H:%M:%S'), passed=passed,
               snapshots_ok=snaps_ok, shares_ok=shares_ok,
               snapshots=snap_res, shares=shares_res)
    with open(os.path.join(OUT, 'seed0_check.json'), 'w') as fh:
        json.dump(rec, fh, indent=1)
    print(f'check-seed0 passed={passed} (snaps={snaps_ok}, shares={shares_ok})', flush=True)
    return 0 if passed else 1


# ------------------------------------------------------------------------------------------------------------- run
def _parse_cores(spec):
    out = []
    for part in str(spec).split(','):
        if '-' in part:
            a, b = part.split('-', 1)
            out.extend(range(int(a), int(b) + 1))
        elif part.strip():
            out.append(int(part))
    return out


def run(cohorts, seeds, cores_spec, max_gib, gpu_id='0', allow_documented_deviation=False):
    if any(s != 0 for s in seeds):
        sc_p = os.path.join(OUT, 'seed0_check.json')
        sc_obj = json.load(open(sc_p)) if os.path.exists(sc_p) else {}
        if not sc_obj.get('passed'):
            dev_p = os.path.join(OUT, 'DEVIATIONS.md')
            if allow_documented_deviation and sc_obj.get('snapshots_ok') and os.path.exists(dev_p):
                print('NOTE: proceeding to seeds 1-4 under documented deviation in DEVIATIONS.md (snapshots_ok=True).', flush=True)
            else:
                raise SystemExit('STOP: check-seed0 missing or failed; refusing seeds 1-4 before seed 0 gate passes!')

    cores = _parse_cores(cores_spec)
    slots = [cores[i:i + 8] for i in range(0, len(cores), 8) if len(cores[i:i + 8]) >= 8]
    if not slots:
        slots = [cores]
    r_ratio = _read_r_ratio()
    time_lim = int(round(1800 * r_ratio))

    setting_rec = dict(
        made=time.strftime('%Y-%m-%d %H:%M:%S'),
        cpu_cores=cores,
        slots=len(slots),
        max_gib=max_gib,
        time_limit_s=time_lim,
        r_ratio=r_ratio,
        gpu_prescient=gpu_id,
    )
    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, 'setting.json'), 'w') as fh:
        json.dump(setting_rec, fh, indent=1)

    os.makedirs(os.path.join(OUT, 'slots'), exist_ok=True)
    os.makedirs(os.path.join(OUT, 'logs'), exist_ok=True)

    # Separate CPU jobs vs serialized GPU prescient jobs cleanly
    cpu_tasks = []
    gpu_tasks = []
    for s in seeds:
        for cid in cohorts:
            ents = entrants_for(cid)
            # Pair default + remedy sequentially in one unit item where applicable
            seq_cpu = []
            for t in ents:
                if t == 'prescient':
                    gpu_tasks.append((cid, s, ['prescient']))
                elif t in ('cellrank_remedy_direct', 'palantir_fallback'):
                    continue
                elif t == 'cellrank':
                    seq_cpu.append(['cellrank', 'cellrank_remedy_direct'])
                elif t == 'palantir':
                    seq_cpu.append(['palantir', 'palantir_fallback'])
                else:
                    seq_cpu.append([t])
            for grp in seq_cpu:
                cpu_tasks.append((cid, s, grp))

    box_env_p = os.path.join(ROOT, 'results', 'benchmark', 'l20-local', 'box_env_l20.sh')
    q_slots = queue.Queue()
    for idx, sl in enumerate(slots):
        sdir = os.path.join(OUT, 'slots', f'slot_{idx}')
        os.makedirs(sdir, exist_ok=True)
        q_slots.put((idx, sl[0], sdir))

    gpu_lock = threading.Lock()
    tsv_rows = ['cohort\tseed\ttool\trc\tverdict\telapsed\tmax_rss_kb\thardware\n']
    tsv_lock = threading.Lock()

    def exec_item(cid, s, tools_grp, is_gpu=False):
        inp = snap_dir(cid, s)
        runs = run_dir(cid, s)
        slot_idx, cbase, sdir = q_slots.get()
        try:
            for t in tools_grp:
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
                    CUDA_VISIBLE_DEVICES=(gpu_id if is_gpu else ''),
                ))
                logf = os.path.join(OUT, 'logs', f'{cid}_s{s}_{t}.log')
                cmd = f'. "{box_env_p}" 2>/dev/null || true; bash "{BENCH}/staged/run_real.sh" "{cid}" "{inp}" "{runs}" "{t}"'
                if is_gpu:
                    with gpu_lock:
                        with open(logf, 'w') as fh:
                            rc = subprocess.run(['bash', '-c', cmd], cwd=ROOT, env=env, stdout=fh, stderr=subprocess.STDOUT).returncode
                else:
                    with open(logf, 'w') as fh:
                        rc = subprocess.run(['bash', '-c', cmd], cwd=ROOT, env=env, stdout=fh, stderr=subprocess.STDOUT).returncode
                st = json.load(open(st_f)) if os.path.exists(st_f) else {}
                with tsv_lock:
                    tsv_rows.append(
                        f"{cid}\t{s}\t{t}\t{rc}\t{st.get('verdict')}\t{st.get('elapsed')}\t"
                        f"{st.get('max_rss_kb')}\t{'gpu:' + gpu_id if is_gpu else f'cpu:{cbase}-{cbase+7}'}\n")
                print(f'run {cid} s{s} {t:24s}: rc={rc} verdict={st.get("verdict")} elapsed={st.get("elapsed")}', flush=True)
        finally:
            q_slots.put((slot_idx, cbase, sdir))

    with concurrent.futures.ThreadPoolExecutor(max_workers=len(slots)) as ex:
        futs = [ex.submit(exec_item, cid, s, grp, False) for cid, s, grp in cpu_tasks]
        futs += [ex.submit(exec_item, cid, s, grp, True) for cid, s, grp in gpu_tasks]
        for fut in futs:
            fut.result()

    with open(os.path.join(OUT, 'RUNS.tsv'), 'w') as fh:
        fh.writelines(tsv_rows)
    return 0


# ----------------------------------------------------------------------------------------------------------- score
def _cohort_panel_medians(acc_boot_scores, boot_idx):
    """Median across available entrants on each bootstrap draw -> point and 95% percentile CI."""
    ents = sorted(acc_boot_scores)
    if not ents:
        return None, None
    # Point skill per entrant
    pt_vals = np.array([acc_boot_scores[e][0] for e in ents], float)
    point_med = float(np.median(pt_vals))
    # Paired bootstrap matrix: (n_ents, REPS)
    M = np.stack([acc_boot_scores[e][1] for e in ents], axis=0)
    meds = np.median(M, axis=0)
    lo, hi = S.percentile_interval(meds, 0.95, 'void')
    return point_med, [None if not np.isfinite(lo) else float(lo), None if not np.isfinite(hi) else float(hi)]


def _plot_strip(rows_df):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    plt.rcParams['font.family'] = 'sans-serif'
    plt.rcParams['font.sans-serif'] = ['Arial', 'DejaVu Sans']

    cohorts = list(COHORTS)
    fig, axes = plt.subplots(1, len(cohorts), figsize=(17.0, 5.0), sharey=False, constrained_layout=True)
    entrants = list(SC.ENTRANTS)
    y_pos = np.arange(len(entrants))
    prov = ['cohort\tentrant\tseed\tskill\tis_seed0\trun_used']

    for ci, cid in enumerate(cohorts):
        ax = axes[ci]
        ax.axvline(0.0, color='#333333', linestyle='--', linewidth=1.0, zorder=1)
        sub_c = rows_df[rows_df['cohort'] == cid]
        for yi, ent in enumerate(entrants):
            sub_e = sub_c[sub_c['entrant'] == ent]
            for _, rr in sub_e.iterrows():
                val = rr['skill']
                if not np.isfinite(val):
                    continue
                is0 = int(rr['seed']) == 0
                ax.scatter(val, yi + (0.0 if is0 else (int(rr['seed']) - 2.5) * 0.06),
                           color=('#d73027' if is0 else '#4575b4'),
                           marker=('D' if is0 else 'o'),
                           s=(34 if is0 else 22), alpha=(0.95 if is0 else 0.78), zorder=(4 if is0 else 3),
                           label=('Seed 0 (frozen)' if (ci == 0 and yi == 0 and is0) else ('Seeds 1-4 (redraws)' if (ci == 0 and yi == 0 and int(rr['seed']) == 1) else None)))
                prov.append(f"{cid}\t{ent}\t{int(rr['seed'])}\t{val:.6g}\t{is0}\t{rr['run']}")
        ax.set_yticks(y_pos)
        ax.set_yticklabels(entrants if ci == 0 else [], fontsize=8)
        ax.invert_yaxis()
        ax.set_title(f"{cid} ({COHORTS[cid]})", fontsize=10, fontweight='bold')
        ax.set_xlabel('Noise-corrected Brier skill', fontsize=9)
        ax.grid(axis='x', linestyle=':', alpha=0.4)
        if ci == 0:
            ax.legend(loc='lower left', fontsize=7.5, frameon=True)

    fig.suptitle('A2: 12,000-Cell Background Snapshot Redraws (Seeds 0–4) vs Terminal Abundance Floor (0.0)',
                 fontsize=11, fontweight='bold')
    for ext in ('svg', 'png'):
        fig.savefig(os.path.join(OUT, f'redraws_skill_strip.{ext}'), dpi=300)
    plt.close(fig)
    with open(os.path.join(OUT, 'redraws_skill_strip.provenance.tsv'), 'w') as fh:
        fh.write('\n'.join(prov) + '\n')


def score(cohorts, seeds):
    SC.confirmation_guard('redraws.score')
    per_cohort = {}
    flat_rows = []
    flagged = []

    for cid in cohorts:
        ds = COHORTS[cid]
        per_seed = {}
        ent_skills = {e: {} for e in SC.ENTRANTS}
        ent_boot_se = {e: {} for e in SC.ENTRANTS}
        ent_boot_ci_se = {e: {} for e in SC.ENTRANTS}
        for s in seeds:
            inp = snap_dir(cid, s)
            runs = run_dir(cid, s)
            obs = SC.read_obs(inp)
            # Hard F5 reserved-clone exclusion check
            assert not (obs['scored'].to_numpy() & obs['set_aside'].to_numpy()).any(), f'{cid} s{s}: RESERVED CLONE BREACH'
            t = SC.truth(cid, SC.PRIMARY, inputs=inp)
            snap = SC.Snapshot(inp)
            mhat = SC.reference(t, snap, t['rows'])
            acc = SC.Accuracy(t, snap, mhat, neu_mono=(SC.NEU_MONO[ds] if ds in SC.NEU_MONO else None))

            boot_pairs = {}
            ent_rec = {}
            for ent in SC.ENTRANTS:
                ch = SC.shares_at(inp, runs, ent, t['rows'], t['ends'])
                P = ch['P']
                row = acc.score(P) if P is not None else None
                if row is None or not np.isfinite(row['skill']):
                    ent_rec[ent] = dict(run=ch['run'], verdict=ch['verdict'], skill=None)
                    flat_rows.append(dict(cohort=cid, seed=s, entrant=ent, skill=np.nan, run=ch['run']))
                    continue
                # Direct 2,000 clone-bootstrap skill draws (seed=0 via acc.boot)
                _, mf = S.by_clone(acc.sf, acc.clone)
                den = mf[acc.boot].mean(1)
                num = row['_per_clone_score'][acc.boot].mean(1)
                draws_sk = np.where(den > 0, 1.0 - num / np.where(den > 0, den, 1.0), np.nan)
                fin_b = draws_sk[np.isfinite(draws_sk)]
                sd_b = float(np.std(fin_b, ddof=1)) if len(fin_b) > 1 else float('nan')
                ci = row['skill_ci95']
                ci_se = float((ci[1] - ci[0]) / 3.92) if (ci[0] is not None and ci[1] is not None and np.isfinite(ci[0]) and np.isfinite(ci[1])) else float('nan')
                sk = float(row['skill'])
                ent_skills[ent][s] = sk
                ent_boot_se[ent][s] = sd_b
                ent_boot_ci_se[ent][s] = ci_se
                boot_pairs[ent] = (sk, draws_sk)
                ent_rec[ent] = dict(
                    run=ch['run'], verdict=ch['verdict'], skill=sk,
                    skill_ci95=ci, se_boot_ddof1=sd_b, se_boot_ci_width=ci_se,
                    coverage=row['coverage'],
                )
                flat_rows.append(dict(cohort=cid, seed=s, entrant=ent, skill=sk, run=ch['run']))

            med_all, ci_all = _cohort_panel_medians(boot_pairs, acc.boot)
            c8_pairs = {e: v for e, v in boot_pairs.items() if e in COMMON8}
            med_c8, ci_c8 = _cohort_panel_medians(c8_pairs, acc.boot)
            per_seed[str(s)] = dict(
                all_available=dict(n_entrants=len(boot_pairs), median=med_all, ci95=ci_all,
                                   below_zero=bool(med_all is not None and med_all < 0)),
                common8=dict(n_entrants=len(c8_pairs), median=med_c8, ci95=ci_c8,
                             below_zero=bool(med_c8 is not None and med_c8 < 0)),
                entrants=ent_rec,
            )

        # Method-level SD_draw vs SE_boot,0
        per_method = {}
        for ent in SC.ENTRANTS:
            vals = [ent_skills[ent][s] for s in seeds if s in ent_skills[ent]]
            if len(vals) >= 2:
                rng = float(max(vals) - min(vals))
                sd_draw = float(np.std(vals, ddof=1))
            else:
                rng, sd_draw = None, None
            se0 = ent_boot_se[ent].get(0)
            se_mean = float(np.sqrt(np.nanmean([v ** 2 for v in ent_boot_se[ent].values()]))) if ent_boot_se[ent] else None
            if sd_draw is not None and se0 is not None and np.isfinite(se0) and (sd_draw ** 2 + se0 ** 2) > 0:
                share0 = float(sd_draw ** 2 / (sd_draw ** 2 + se0 ** 2))
                flag = bool(sd_draw > se0)
            else:
                share0, flag = None, False
            if sd_draw is not None and se_mean is not None and np.isfinite(se_mean) and (sd_draw ** 2 + se_mean ** 2) > 0:
                share_m = float(sd_draw ** 2 / (sd_draw ** 2 + se_mean ** 2))
            else:
                share_m = None
            if flag:
                flagged.append(dict(cohort=cid, entrant=ent, sd_draw=sd_draw, se_boot0=se0, share_draw=share0))
            per_method[ent] = dict(
                skills_by_seed={str(k): v for k, v in ent_skills[ent].items()},
                range=rng, sd_draw=sd_draw, se_boot0=se0,
                se_boot0_ci_width=ent_boot_ci_se[ent].get(0),
                se_boot_rms_all=se_mean, share_draw=share0, share_draw_rms=share_m,
                draw_sensitive=flag,
            )

        n_all_lt0 = sum(1 for s in seeds if per_seed[str(s)]['all_available']['below_zero'])
        n_c8_lt0 = sum(1 for s in seeds if per_seed[str(s)]['common8']['below_zero'])
        per_cohort[cid] = dict(
            dataset=ds,
            by_seed=per_seed,
            by_method=per_method,
            summary=dict(
                all_available_below_zero_count=n_all_lt0,
                all_available_draw_stable=bool(n_all_lt0 == len(seeds)),
                common8_below_zero_count=n_c8_lt0,
                common8_draw_stable=bool(n_c8_lt0 == len(seeds)),
            ),
        )

    df_flat = pd.DataFrame(flat_rows)
    _plot_strip(df_flat)
    out = dict(made=time.strftime('%Y-%m-%d %H:%M:%S'), cohorts=per_cohort, draw_sensitive_pairs=flagged)
    with open(os.path.join(OUT, 'scores.json'), 'w') as fh:
        json.dump(out, fh, indent=1)

    lines = ['# A2 Report: 12,000-Cell Background Snapshot Redraws (Seeds 0–4)', '',
             f"Generated: {out['made']} | Exploratory sensitivity analysis beside the frozen verdicts.", '',
             '## Cohort Medians Across Seeds 0–4', '',
             '| cohort | panel | seed 0 | seed 1 | seed 2 | seed 3 | seed 4 | seeds < 0 | draw-stable (5/5)? |',
             '|---|---|---|---|---|---|---|---|---|']
    for cid in cohorts:
        c = per_cohort[cid]
        for pk, pl in (('all_available', 'all'), ('common8', 'common-8')):
            vals = [f"{c['by_seed'][str(s)][pk]['median']:+.3f}" if c['by_seed'][str(s)][pk]['median'] is not None else '—'
                    for s in seeds]
            cnt = c['summary'][f'{pk}_below_zero_count']
            stb = c['summary'][f'{pk}_draw_stable']
            lines.append(f"| {cid} ({COHORTS[cid]}) | {pl} | " + ' | '.join(vals) + f" | {cnt}/{len(seeds)} | **{stb}** |")

    lines += ['', '## Flagged Draw-Sensitive Pairs (`SD_draw > SE_boot,0`)', '',
              '| cohort | entrant | SD_draw | SE_boot,0 | Share_draw |', '|---|---|---|---|---|']
    if flagged:
        for f_ in flagged:
            lines.append(f"| {f_['cohort']} | {f_['entrant']} | {f_['sd_draw']:.4f} | {f_['se_boot0']:.4f} | {100*f_['share_draw']:.1f}% |")
    else:
        lines.append('| none | — | — | — | — |')
    lines.append('')
    with open(os.path.join(OUT, 'REPORT.md'), 'w') as fh:
        fh.write('\n'.join(lines))
    print(open(os.path.join(OUT, 'REPORT.md')).read(), flush=True)
    return 0


def main(argv):
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest='act', required=True)
    for act in ('build', 'check-seed0', 'score'):
        p = sub.add_parser(act)
        p.add_argument('--cohorts', default=','.join(COHORTS))
        if act != 'check-seed0':
            p.add_argument('--seeds', default='0,1,2,3,4')
    p_ru = sub.add_parser('run')
    p_ru.add_argument('--cohorts', default=','.join(COHORTS))
    p_ru.add_argument('--seeds', default='0')
    p_ru.add_argument('--cores', default='0-47')
    p_ru.add_argument('--max-gib', type=int, default=200)
    p_ru.add_argument('--gpu', default='0')
    p_ru.add_argument('--allow-documented-deviation', action='store_true')
    a = ap.parse_args(argv)
    cohorts = [x for x in a.cohorts.split(',') if x]
    if a.act == 'build':
        return build(cohorts, [int(x) for x in a.seeds.split(',') if x])
    if a.act == 'check-seed0':
        return check_seed0(cohorts)
    if a.act == 'run':
        return run(
            cohorts, [int(x) for x in a.seeds.split(',') if x],
            a.cores, a.max_gib, gpu_id=a.gpu,
            allow_documented_deviation=a.allow_documented_deviation,
        )
    if a.act == 'score':
        return score(cohorts, [int(x) for x in a.seeds.split(',') if x])
    return 2


if __name__ == '__main__':
    raise SystemExit(main(sys.argv[1:]))
