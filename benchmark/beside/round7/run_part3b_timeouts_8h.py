#!/usr/bin/env python3
"""A5 Part 3b: Runs stopped at 30 minutes, rerun with an 8-hour (28,800 s) limit and 32 GiB cap.

Strict order (non-Slingshot FIRST, Slingshot LAST):
  1. B6_12000_stemnet     (12,000 cells, tier 1b)
  2. C3_49116_stemnet     (49,116 cells, larger snapshot)
  3. C5_s2_cellrank       (CREST redraw draw 2, cellrank + rule 1 remedy)
  4. C5_12000_slingshot   (12,000 cells — GATE for CREST redraw Slingshot draws 1-4)
  5. B6_12000_slingshot   (12,000 cells, tier 1b)
  6. C5_47893_slingshot   (47,893 cells, larger snapshot)
  7. C3_49116_slingshot   (49,116 cells, larger snapshot)
  8. C2_49116_slingshot   (49,116 cells, larger snapshot)
  9. C2_65075_slingshot   (65,075 cells, true size)
 10-13. C5_s{1,2,3,4}_slingshot (ONLY if C5_12000_slingshot finishes within 8h)

Scores strictly on open clones via benchmark/confirm/score.py and benchmark/beside/sizes.py.
Never touches frozen files or existing result folders. Resumable.

Usage:
  env/matrix/bin/python -I benchmark/beside/round7/run_part3b_timeouts_8h.py --dry-run
  env/matrix/bin/python -I benchmark/beside/round7/run_part3b_timeouts_8h.py --phase all --cores 0-7
  env/matrix/bin/python -I benchmark/beside/round7/run_part3b_timeouts_8h.py --phase run --cores 77-84 --skip-slingshot
  env/matrix/bin/python -I benchmark/beside/round7/run_part3b_timeouts_8h.py --phase score
"""
import argparse
import json
import os
import shutil
import subprocess
import sys
import time

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..', '..'))
BENCH = os.path.join(ROOT, 'benchmark')
OUT = os.path.join(ROOT, 'results', 'benchmark', 'beside', 'round7', 'fills', 'timeouts_8h')
CONFIRM_IN = os.path.join(ROOT, 'results', 'benchmark', 'confirm', 'inputs')
TRUESIZE_IN = os.path.join(ROOT, 'results', 'benchmark', 'beside', 'truesize', 'inputs')
SHIM_DIR = os.path.join(BENCH, 'box', 'shim')
L = 12000

sys.path.insert(0, os.path.join(BENCH, 'confirm'))
sys.path.insert(0, os.path.join(BENCH, 'beside'))
import common as C  # noqa: E402
import inputs as INP  # noqa: E402
import score as SC  # noqa: E402
import sizes as SZ  # noqa: E402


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


def redraw_input_dir(seed):
    return os.path.join(OUT, 'inputs', f'C5_{L}_s{seed}')


def build_crest_redraw(seed):
    """Build C5_12000_s<seed> using redraws.py's exact limit_keep seed override (never touching frozen redraws/)."""
    dst = redraw_input_dir(seed)
    man_p = os.path.join(dst, 'manifest.json')
    if os.path.exists(man_p):
        obs = pd.read_csv(os.path.join(dst, 'obs.csv'), keep_default_na=False)
        sc_b = obs['scored'].astype(str).isin(['True', 'true']).to_numpy()
        as_b = obs['set_aside'].astype(str).isin(['True', 'true']).to_numpy()
        assert not (sc_b & as_b).any(), f'C5 s{seed}: RESERVED CLONE BREACH'
        return dst

    os.makedirs(os.path.dirname(dst), exist_ok=True)
    orig_limit_keep = INP.SNAP.limit_keep
    try:
        INP.SNAP.limit_keep = (
            lambda sc_mask, lim, seed=0, _s=seed, _orig=orig_limit_keep: _orig(sc_mask, lim, seed=_s)
        )
        shutil.rmtree(dst, ignore_errors=True)
        INP.build('crest', L, dst)
        obs = pd.read_csv(os.path.join(dst, 'obs.csv'), keep_default_na=False)
        sc_b = obs['scored'].astype(str).isin(['True', 'true']).to_numpy()
        as_b = obs['set_aside'].astype(str).isin(['True', 'true']).to_numpy()
        assert not (sc_b & as_b).any(), f'C5 s{seed}: RESERVED CLONE BREACH'
        man = json.load(open(man_p))
        man['redraw_seed'] = int(seed)
        with open(man_p, 'w') as fh:
            json.dump(man, fh, indent=1)
    finally:
        INP.SNAP.limit_keep = orig_limit_keep
    print(f'[build] Built C5 redraw seed={seed} -> {os.path.relpath(dst, ROOT)}', flush=True)
    return dst


def build_queue():
    """Exact pre-registered queue: non-Slingshot FIRST, Slingshot LAST."""
    return [
        # Non-Slingshot FIRST
        dict(key='B6_12000_stemnet', ds='B6', kind='12k', tool='stemnet', tools=['stemnet'],
             inp=os.path.join(CONFIRM_IN, 'B6_12000'), slingshot=False, redraw_seed=None, gated_on=None),
        dict(key='C3_49116_stemnet', ds='C3', kind='larger', tool='stemnet', tools=['stemnet'],
             inp=os.path.join(CONFIRM_IN, 'C3_49116'), slingshot=False, redraw_seed=None, gated_on=None),
        dict(key='C5_s2_cellrank', ds='C5', kind='redraw', tool='cellrank',
             tools=['cellrank', 'cellrank_remedy_direct'],
             inp=redraw_input_dir(2), slingshot=False, redraw_seed=2, gated_on=None),
        # Slingshot LAST (gate C5_12000 first)
        dict(key='C5_12000_slingshot', ds='C5', kind='12k', tool='slingshot', tools=['slingshot'],
             inp=os.path.join(CONFIRM_IN, 'C5_12000'), slingshot=True, redraw_seed=None, gated_on=None),
        dict(key='B6_12000_slingshot', ds='B6', kind='12k', tool='slingshot', tools=['slingshot'],
             inp=os.path.join(CONFIRM_IN, 'B6_12000'), slingshot=True, redraw_seed=None, gated_on=None),
        dict(key='C5_47893_slingshot', ds='C5', kind='larger', tool='slingshot', tools=['slingshot'],
             inp=os.path.join(CONFIRM_IN, 'C5_49116'), slingshot=True, redraw_seed=None, gated_on=None),
        dict(key='C3_49116_slingshot', ds='C3', kind='larger', tool='slingshot', tools=['slingshot'],
             inp=os.path.join(CONFIRM_IN, 'C3_49116'), slingshot=True, redraw_seed=None, gated_on=None),
        dict(key='C2_49116_slingshot', ds='C2', kind='larger', tool='slingshot', tools=['slingshot'],
             inp=os.path.join(CONFIRM_IN, 'C2_49116'), slingshot=True, redraw_seed=None, gated_on=None),
        dict(key='C2_65075_slingshot', ds='C2', kind='larger', tool='slingshot', tools=['slingshot'],
             inp=os.path.join(TRUESIZE_IN, 'C2_65075'), slingshot=True, redraw_seed=None, gated_on=None),
        # Gated CREST redraw Slingshot draws 1-4
        *[dict(key=f'C5_s{s}_slingshot', ds='C5', kind='redraw', tool='slingshot', tools=['slingshot'],
               inp=redraw_input_dir(s), slingshot=True, redraw_seed=s, gated_on='C5_12000_slingshot')
          for s in (1, 2, 3, 4)],
    ]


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


def write_not_run(run_dir, tool, why):
    d = os.path.join(run_dir, tool)
    os.makedirs(d, exist_ok=True)
    rec = dict(tool=tool, exit_code=None, verdict=f'not run: {why}', elapsed='0:00',
               max_rss_kb=None, recorded=time.strftime('%Y-%m-%d %H:%M:%S'))
    with open(os.path.join(d, 'run_status.json'), 'w') as fh:
        json.dump(rec, fh, indent=1)


def run_queue(cores, time_limit, cap_gib, only=None, skip_slingshot=False, max_wall_hours=None, dry_run=False):
    if len(cores) < 8:
        raise SystemExit(f'Need at least 8 booked cores for run_capped.sh (THREADS=8); got {len(cores)}: {cores}')
    slot = cores[:8]
    cstr = cpus_str(slot)
    q = build_queue()
    if only:
        q = [it for it in q if it['key'] in only]
    if skip_slingshot:
        q = [it for it in q if not it['slingshot']]

    print(f'[part3b] {len(q)} queued items on 8-core slot {cstr} (limit={time_limit}s, cap={cap_gib} GiB)', flush=True)
    if dry_run:
        ok = True
        for i, it in enumerate(q, 1):
            exists = os.path.exists(os.path.join(it['inp'], 'manifest.json'))
            status = 'EXISTS' if exists else ('WILL_BUILD_REDRAW' if it['redraw_seed'] is not None else 'MISSING!')
            if status == 'MISSING!':
                ok = False
            gate = f" [gated on {it['gated_on']}]" if it['gated_on'] else ''
            print(f"  {i:2d}. {it['key']:22s} tools={it['tools']} inp={os.path.relpath(it['inp'], ROOT)} ({status}){gate}")
        return 0 if ok else 1

    slot_tag = cstr.replace(',', '_')
    os.makedirs(OUT, exist_ok=True)
    os.makedirs(os.path.join(OUT, 'runs'), exist_ok=True)
    os.makedirs(os.path.join(OUT, 'logs'), exist_ok=True)
    os.makedirs(os.path.join(OUT, 'slots', f'slot_{slot_tag}'), exist_ok=True)
    os.makedirs(os.path.join(OUT, 'shim-journal'), exist_ok=True)

    setting = dict(
        made=time.strftime('%Y-%m-%d %H:%M:%S'),
        item='3b_timeouts_8h',
        post_hoc=True,
        cores=cstr,
        threads=8,
        time_limit_s=int(time_limit),
        cap_gib=int(cap_gib),
        host=os.uname().nodename,
        order=[it['key'] for it in q],
    )
    with open(os.path.join(OUT, 'setting.json'), 'w') as fh:
        json.dump(setting, fh, indent=1)

    tsv_path = os.path.join(OUT, 'RUNS.tsv')
    if not os.path.exists(tsv_path):
        with open(tsv_path, 'w') as fh:
            fh.write('started\tkey\tdataset\ttool\tcores\trc\tverdict\telapsed\tmax_rss_kb\tscope_peak\n')

    t_start_all = time.time()
    for it in q:
        key = it['key']
        rdir = os.path.join(OUT, 'runs', key)
        os.makedirs(rdir, exist_ok=True)

        if max_wall_hours is not None and (time.time() - t_start_all) >= max_wall_hours * 3600.0:
            print(f'[part3b] Budget {max_wall_hours}h reached; stopping before {key} (marked PENDING in REPORT.md)',
                  flush=True)
            break

        if it['gated_on']:
            gate_st = run_status_of(os.path.join(OUT, 'runs', it['gated_on']), 'slingshot')
            if not gate_st or gate_st.get('verdict') != 'finished':
                why = f"gated on {it['gated_on']} (verdict: {gate_st.get('verdict') if gate_st else 'not run'})"
                write_not_run(rdir, it['tool'], why)
                print(f'[part3b] {key}: SKIPPED ({why})', flush=True)
                continue

        if it['redraw_seed'] is not None:
            build_crest_redraw(it['redraw_seed'])

        for t in it['tools']:
            prev = run_status_of(rdir, t)
            if is_final(prev):
                print(f'[part3b] {key}/{t}: already final ({prev.get("verdict")})', flush=True)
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
                BENCH_CAP_GIB=str(cap_gib),
                BENCH_TIME_LIMIT=str(time_limit),
                CUDA_VISIBLE_DEVICES='',
            ))
            logf = os.path.join(OUT, 'logs', f'{key}_{t}.log')
            started = time.strftime('%Y-%m-%d %H:%M:%S')
            print(f'[part3b] Starting {key}/{t} on cores {cstr} (cap={cap_gib}G, limit={time_limit}s)...', flush=True)
            with open(logf, 'w') as fh:
                rc = subprocess.run(
                    ['bash', os.path.join(BENCH, 'staged', 'run_real.sh'), it['ds'], it['inp'], rdir, t],
                    cwd=ROOT, env=env, stdout=fh, stderr=subprocess.STDOUT,
                ).returncode
            st = run_status_of(rdir, t) or {}
            verdict = st.get('verdict') or ('remedy_not_needed' if t.endswith('_remedy_direct') else 'unknown')
            with open(tsv_path, 'a') as fh:
                fh.write(f"{started}\t{key}\t{it['ds']}\t{t}\t{cstr}\t{rc}\t{verdict}\t"
                         f"{st.get('elapsed')}\t{st.get('max_rss_kb')}\t{st.get('scope_memory_peak')}\n")
            print(f'[part3b] Done {key}/{t}: rc={rc} verdict={verdict} elapsed={st.get("elapsed")} '
                  f'peak={st.get("scope_memory_peak")}', flush=True)
    return 0


def score_all():
    SC.confirmation_guard('part3b.score')
    os.makedirs(os.path.join(OUT, 'scores'), exist_ok=True)
    q = build_queue()
    results = {}
    ctx_cache = {}

    def get_ctx(ds):
        if ds not in ctx_cache:
            ctx_cache[ds] = C.setup(ds)
        return ctx_cache[ds]

    for it in q:
        key, ds, tool, inp = it['key'], it['ds'], it['tool'], it['inp']
        rdir = os.path.join(OUT, 'runs', key)
        st_base = run_status_of(rdir, tool)
        if st_base is None:
            results[key] = dict(key=key, dataset=ds, tool=tool, kind=it['kind'], status='PENDING',
                                verdict='not started')
            continue

        # Hard reserved-clone exclusion check
        obs = SC.read_obs(inp)
        assert not (obs['scored'].to_numpy() & obs['set_aside'].to_numpy()).any(), f'{key}: RESERVED CLONE BREACH'

        rec = dict(key=key, dataset=ds, tool=tool, kind=it['kind'],
                   elapsed=st_base.get('elapsed'), scope_memory_peak=st_base.get('scope_memory_peak'),
                   max_rss_kb=st_base.get('max_rss_kb'))
        try:
            if it['kind'] == '12k':
                ctx = get_ctx(ds)
                acc, t = ctx['acc'], ctx['t']
                ch = SC.shares_at(inp, rdir, tool, t['rows'], acc.ends)
                rec.update(run=ch['run'], verdict=ch['verdict'])
                if ch['P'] is not None:
                    row = acc.score(ch['P'])
                    if row is not None:
                        row.pop('_per_clone_score', None)
                        rec.update(status='filled', skill=row['skill'], skill_ci95=row['skill_ci95'],
                                   coverage=row['coverage'], calibration_slope=row['calibration_slope'])
                    else:
                        rec['status'] = 'still empty (no estimate for any scored cell)'
                else:
                    rec['status'] = f'still empty ({ch["verdict"]})'

            elif it['kind'] == 'larger':
                ctx = get_ctx(ds)
                acc, t = ctx['acc'], ctx['t']
                man_b = SC.read_manifest(inp)
                ends_b = list(man_b['ends'])
                a = SC.shares_at(ctx['inputs'], ctx['timed'], tool, t['rows'], acc.ends)
                b = SC.shares_at(inp, rdir, tool, t['rows'], ends_b)
                rec.update(cells_larger=int(man_b['cells']), run_L=a['run'], run_larger=b['run'],
                           verdict=b['verdict'])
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
                    rec['status'] = f'still empty ({b["verdict"]})'

            elif it['kind'] == 'redraw':
                t = SC.truth(ds, SC.PRIMARY, inputs=inp)
                snap = SC.Snapshot(inp)
                mhat = SC.reference(t, snap, t['rows'])
                acc = SC.Accuracy(t, snap, mhat)
                ch = SC.shares_at(inp, rdir, tool, t['rows'], t['ends'])
                rec.update(redraw_seed=it['redraw_seed'], run=ch['run'], verdict=ch['verdict'])
                if ch['P'] is not None:
                    row = acc.score(ch['P'])
                    if row is not None:
                        row.pop('_per_clone_score', None)
                        rec.update(status='filled', skill=row['skill'], skill_ci95=row['skill_ci95'],
                                   coverage=row['coverage'])
                    else:
                        rec['status'] = 'still empty (no estimate for any scored cell)'
                else:
                    rec['status'] = f'still empty ({ch["verdict"]})'
        except SC.ScorerError as exc:
            rec.update(status='still empty (scorer refused)', verdict=str(exc))

        results[key] = rec
        with open(os.path.join(OUT, 'scores', f'{key}.json'), 'w') as fh:
            json.dump(SC.jsonable(rec), fh, indent=1)

    analysis = dict(made=time.strftime('%Y-%m-%d %H:%M:%S'), item='3b_timeouts_8h', runs=results)
    with open(os.path.join(OUT, 'analysis.json'), 'w') as fh:
        json.dump(SC.jsonable(analysis), fh, indent=1)

    md = [
        '# Report: A5 Part 3b — 30-Minute Timeouts Rerun with 8-Hour Limit (Post Hoc)',
        '',
        f"Generated: {analysis['made']}. Scored strictly on open clones via `benchmark/confirm/score.py` and `benchmark/beside/sizes.py`.",
        '',
        '| key | dataset | tool | kind | status | skill [95% CI] | coverage | elapsed | peak mem | verdict |',
        '|---|---|---|---|---|---|---:|---|---|---|',
    ]
    for it in q:
        r = results[it['key']]
        sk = r.get('skill_larger') if it['kind'] == 'larger' else r.get('skill')
        ci = r.get('skill_larger_ci95') if it['kind'] == 'larger' else r.get('skill_ci95')
        cov = r.get('coverage_larger') if it['kind'] == 'larger' else r.get('coverage')
        sk_s = f"{C.fmt(sk)} [{C.fmt_ci(ci)}]" if sk is not None else '—'
        cov_s = f"{cov:.1%}" if cov is not None else '—'
        md.append(f"| {it['key']} | {it['ds']} | {it['tool']} | {it['kind']} | {r.get('status')} | {sk_s} | "
                  f"{cov_s} | {r.get('elapsed') or '—'} | {r.get('scope_memory_peak') or '—'} | {r.get('verdict')} |")
    md.append('')
    with open(os.path.join(OUT, 'REPORT.md'), 'w') as fh:
        fh.write('\n'.join(md))
    print(f'[part3b] Wrote analysis.json and REPORT.md in {os.path.relpath(OUT, ROOT)}', flush=True)
    return 0


def main(argv):
    ap = argparse.ArgumentParser(description='A5 Part 3b: 8-hour reruns of 30-min timeouts')
    ap.add_argument('--phase', choices=('all', 'run', 'score'), default='all')
    ap.add_argument('--cores', default='0-7', help='8-core slot for run_capped.sh')
    ap.add_argument('--time-limit', type=int, default=28800, help='Time limit in seconds (default 28800 = 8h)')
    ap.add_argument('--cap-gib', type=int, default=32, help='Memory cap GiB (default 32)')
    ap.add_argument('--only', default='', help='Comma-separated subset of keys to run')
    ap.add_argument('--skip-slingshot', action='store_true', help='Run only non-Slingshot items')
    ap.add_argument('--max-wall-hours', type=float, default=None, help='Optional total wall-clock cutoff (hours)')
    ap.add_argument('--dry-run', action='store_true')
    a = ap.parse_args(argv)

    only = {x.strip() for x in a.only.split(',') if x.strip()} or None
    if a.phase in ('all', 'run'):
        rc = run_queue(parse_cores(a.cores), a.time_limit, a.cap_gib, only=only,
                       skip_slingshot=a.skip_slingshot, max_wall_hours=a.max_wall_hours, dry_run=a.dry_run)
        if rc != 0:
            return rc
    if a.phase in ('all', 'score') and not a.dry_run:
        return score_all()
    return 0


if __name__ == '__main__':
    raise SystemExit(main(sys.argv[1:]))
