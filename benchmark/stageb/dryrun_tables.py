"""Stage B, gate 2: the dry-run tables, from the run statuses (run_capped.sh), the scores (score_dryrun.py,
score_perturbed.py) and the power figure (power.py). Writes results/benchmark/stageb/dryrun/TABLES.md.

Per dataset, one row per entrant (its run at the defaults, then its remedied run where rule 1 applied), the floors and
the references: the verdict, time and peak memory of the run, and its scores. Then the perturbed runs, every run that
did not finish with its cause as the wrapper recorded it and whether it is a result or a fault, and the runs held for
the machine (plan, section 20).
A time is marked (†) when a memory kill was in the journal while the run ran: systemd-oomd acting on the session, or
the kernel killing another scope (a run's own kill at its cap is its result, not a mark). The events are read from the
journal and kept in pressure_events.json, which a later run of this script reads when the journal has rotated. No
dry-run time is a result (section 20): the matrix measures time again.
Usage  env/matrix/bin/python -I benchmark/stageb/dryrun_tables.py
"""
import datetime
import json
import os
import re
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, HERE)
from score_dryrun import read_status  # noqa: E402

DRY = os.path.join(ROOT, 'results', 'benchmark', 'stageb', 'dryrun')
SNAPSHOT = ('cellrank', 'palantir', 'pba', 'fatecompass', 'statot', 'stemnet', 'slingshot', 'scrl')
TIME_TIER = ('moscot', 'wot', 'prescient')
REMEDIED = {'cellrank': 'cellrank_remedy_direct', 'palantir': 'palantir_fallback'}
NAMES = {'cellrank': 'CellRank', 'palantir': 'Palantir', 'pba': 'PBA', 'fatecompass': 'FateCompass',
         'statot': 'StationaryOT', 'stemnet': 'STEMNET', 'slingshot': 'Slingshot', 'scrl': 'scRL 2.0.0',
         'moscot': 'moscot', 'wot': 'Waddington-OT', 'prescient': 'PRESCIENT',
         'cellrank_remedy_direct': 'CellRank, remedied (direct solver)',
         'palantir_fallback': 'Palantir, remedied (fallback seed 0)',
         'floor_abundance': 'floor: abundance', 'floor_centroid': 'floor: nearest centroid',
         'floor_absorption': 'floor: undirected absorption',
         'reference_trained_on_clones': 'reference trained on clones',
         'lineageot (reference; held-out clones)': 'LineageOT (held-out clones)',
         'reference_trained_on_clones (held-out clones)': 'reference trained on clones (held-out clones)'}


HELD = [  # plan, section 20: heavy runs held for a window the author names
    ('celltag', 'keep_0.9_0', 'pba', 'about 25 GB (CellTag full data: 25.2 GB)'),
    ('celltag', 'deplete_Failed_0.5_0', 'pba', 'about 25 GB'),
    ('larry', 'keep_0.9_0', 'wot', 'about 25 GB (LARRY full data: 25.3 GB); its first run was killed by systemd-oomd '
                                   'at 19.1 GB, a fault of the machine, to be repeated'),
    ('larry', 'deplete_Monocyte_0.5_0', 'wot', 'about 25 GB'),
]
# Runs kept under <tool>_run<k>_<reason>: what each was (section 18: a fault of our runner is not an attempt).
EARLIER = {
    'scrl_run1_partition_changed': 'finished; superseded when the shared partition changed (not a failure)',
    'palantir_run1_failed': "fault of our runner: KeyError on an end without a terminal state",
    'palantir_run2_zero_for_missing_ends': 'finished; our runner wrote 0 for the two unestimated ends; superseded',
    'moscot_run1_failed': 'fault of our runner: it assumed two ends',
    'slingshot_run1_failed': "fault of our runner: one-cell partition groups made Slingshot's distance singular",
    'cellrank_remedy_direct_run1_gmres_substituted': "fault of our runner: without use_petsc=False CellRank ran gmres",
    'cellrank_remedy_direct_run2_openblas_deadlock_after_fork':
        'fault of the environment: OpenBLAS deadlocked after the progress bar forked; stopped by hand after 16 min',
}


def pressure_events():
    """Memory kills in the journal since the stage-B runs began: systemd-oomd's and the kernel's (the wrapper's own
    tests left out)."""
    path = os.path.join(DRY, 'pressure_events.json')
    ev = []
    try:
        out = subprocess.run(['journalctl', '-u', 'systemd-oomd', '--since', '2026-11-24 00:00', '--no-pager',
                              '-o', 'short-iso'], capture_output=True, text=True, timeout=60).stdout
        for line in out.splitlines():
            m = re.match(r'(\S+) .*Killed (\S+) due to memory pressure', line)
            if m:
                ev.append(dict(time=m.group(1)[:19].replace('T', ' '), kind='systemd-oomd', cgroup=m.group(2)))
        out = subprocess.run(['journalctl', '-k', '--since', '2026-11-24 00:00', '--no-pager', '-o', 'short-iso'],
                             capture_output=True, text=True, timeout=60).stdout
        for line in out.splitlines():
            m = re.match(r'(\S+) .*oom-kill:constraint=(\w+).*oom_memcg=([^,]*)', line)
            if m:
                ev.append(dict(time=m.group(1)[:19].replace('T', ' '), kind=f'kernel ({m.group(2)})', cgroup=m.group(3)))
    except (OSError, subprocess.SubprocessError):
        ev = []
    # the wrapper's own tests stop their runs at small caps on purpose (benchmark/tests/test_run_capped*.sh): not runs
    ev = [e for e in ev if 'wrapper_test' not in e['cgroup']]
    if ev:
        with open(path, 'w') as fh:
            json.dump(ev, fh, indent=1)
    elif os.path.exists(path):
        with open(path) as fh:
            ev = json.load(fh)
    return ev


EVENTS = None


def marked(st):
    """True when a memory kill other than the run's own was in the journal while the run ran."""
    global EVENTS
    if EVENTS is None:
        EVENTS = pressure_events()
    if not st.get('started') or not st.get('finished'):
        return False
    a, b = st['started'], st['finished']
    own = st.get('scope', '')
    return any(a <= e['time'] <= b and not e['cgroup'].endswith('/' + own) for e in EVENTS)


def fmt(v, d=3):
    return '-' if v is None or (isinstance(v, float) and v != v) else f'{v:.{d}f}'


def run_cells(ds, folder):
    path = os.path.join(DRY, ds, folder, 'run_status.json')
    if not os.path.exists(path):
        return 'not run', '-', '-'
    st = full_status(path)
    rss = st.get('max_rss_kb')
    peak = st.get('scope_memory_peak')
    mem = f'{rss / 1048576:.1f} GiB' if rss else '-'
    if peak and peak != 'unknown':
        mem += f' (scope {peak})'
    return st['verdict'], st['elapsed'] + (' †' if marked(st) else ''), mem


def full_status(path):
    """The run status with started, finished and scope even where an old file needs the pattern reader."""
    st = read_status(path)
    if 'finished' not in st:
        with open(path) as fh:
            text = fh.read()
        for k in ('finished', 'scope'):
            m = re.search(rf'"{k}": "([^"]*)"', text)
            st[k] = m.group(1) if m else None
    return st


def not_finished_table():
    """Every dry-run run that did not finish, or finished without an estimate, with its cause and its standing."""
    rows = []
    for dirpath, _, files in sorted(os.walk(DRY)):
        if 'run_status.json' not in files or os.path.basename(dirpath).startswith('wrapper_test'):
            continue
        st = full_status(os.path.join(dirpath, 'run_status.json'))
        rel = os.path.relpath(dirpath, DRY)
        name = os.path.basename(dirpath)
        v = st['verdict']
        summ = os.path.join(dirpath, 'summary.json')
        no_est = False
        if v == 'finished' and os.path.exists(summ):
            with open(summ) as fh:
                no_est = json.load(fh).get('cells_with_estimate') == 0
        if v == 'finished' and not no_est and name not in EARLIER:
            continue
        if name in EARLIER:
            standing = EARLIER[name]
        elif no_est:
            v = 'finished, no estimate for any cell'
            standing = 'counts as not finished (5.7); the remedy of rule 1 followed (5.8)'
        elif 'at the cap' in v or ('memory limit' in v and name in ('statot', 'lineageot')):
            standing = ('result: the 32 GB cap (the kernel killed it inside its own scope at the cap)' +
                        ('; a reference, not an entrant' if name == 'lineageot' else ''))
        elif 'below the cap' in v:
            standing = 'fault of the machine (systemd-oomd, session pressure): repeated in a window, not an attempt'
        elif 'exceeded' in v:
            standing = 'result: the 30-minute cap'
        elif name == 'cellrank' and 'failed' in v:
            standing = "result: CellRank's own check (negative values); its named remedy followed (rule 1)"
        else:
            standing = 'to be classified'
        rows.append(f"| {rel} | {v} | {st['elapsed']}{' †' if marked(st) else ''} | {standing} |")
    return (['### Runs that did not finish, or finished without an estimate', '',
             '| Run | Verdict, as the wrapper recorded it | Time | Result or fault |', '|---|---|---|---|'] + rows +
            ['', '### Held for the machine (plan, section 20)', '',
             '| Dataset | Perturbation | Entrant | Peak expected |', '|---|---|---|---|'] +
            [f'| {d} | {p} | {NAMES.get(t, t)} | {why} |' for d, p, t, why in HELD] + [''])


def c2_text(r):
    """C2's reading in the earliest third, with the 50% coverage line applied to the cells it uses (section 21)."""
    c2 = r.get('c2_early_third')
    if not c2:
        return '-'
    txt = f"{fmt(c2['c_ref'], 2)} ({fmt(c2['c_ref_ci95'][0], 2)} to {fmt(c2['c_ref_ci95'][1], 2)}), {c2['reading']}"
    cov = r.get('coverage_early_third')
    return txt + (f' (coverage {cov:.0%}: below the 50% line)' if cov is not None and cov < 0.5 else '')


def skill_text(r):
    ci = r.get('skill_ci95') if r else None
    return f"{fmt(r.get('skill'))} ({fmt(ci[0])} to {fmt(ci[1])})" if ci else '-'


def dataset_table(ds):
    with open(os.path.join(DRY, ds, 'scores.json')) as fh:
        sc = json.load(fh)
    by = {r['tool']: r for r in sc['results']}
    by2, sc2 = {}, None
    if os.path.exists(os.path.join(DRY, ds, 'scores_min2.json')):
        with open(os.path.join(DRY, ds, 'scores_min2.json')) as fh:
            sc2 = json.load(fh)
        by2 = {r['tool']: r for r in sc2['results']}
    head = f'### {ds}: {sc["scored_cells"]} scored cells in {sc["scored_clones"]} clones at 5 or more later end-state cells'
    if sc2:
        head += f', {sc2["scored_cells"]} in {sc2["scored_clones"]} at 2 or more (the primary minimum)'
    lines = [head + f'; ends: {", ".join(sc["ends"])}', '',
             '| Run | Verdict | Time | Peak memory | Coverage | Skill, 2+ later cells (95% CI) | Skill, 5+ (95% CI) | '
             'Slope (5+) | c_ref (5+) | C2, earliest third, 2+: c_ref (95% CI), reading | C2, 5+ |',
             '|---|---|---|---|---|---|---|---|---|---|---|']
    order = []
    for t in SNAPSHOT + TIME_TIER:
        order.append(t)
        if t in REMEDIED and os.path.isdir(os.path.join(DRY, ds, REMEDIED[t])):
            order.append(REMEDIED[t])
    order += ['floor_abundance', 'floor_centroid', 'floor_absorption']
    for t in order:
        folder = 'floors' if t.startswith('floor_') else t
        verdict, el, mem = run_cells(ds, folder)
        r = by.get(t, {})
        r2 = by2.get(t, {})
        if str(r.get('verdict', '')).startswith('finished, no estimate'):
            verdict = r['verdict']                  # the scorer's reading of a run without estimates (5.7)
        lines.append(f"| {NAMES.get(t, t)} | {verdict} | {el} | {mem} | {fmt(r.get('coverage'), 2)} | "
                     f"{skill_text(r2)} | {skill_text(r)} | {fmt(r.get('calibration_slope'), 2)} | "
                     f"{fmt(r.get('c_ref'), 2)} | {c2_text(r2)} | {c2_text(r)} |")
    for t in ('reference_trained_on_clones', 'lineageot (reference; held-out clones)',
              'reference_trained_on_clones (held-out clones)'):
        r = by.get(t)
        if not r:
            continue
        lines.append(f"| {NAMES.get(t, t)} | {r.get('verdict', '')} | - | - | {fmt(r.get('coverage'), 2)} | "
                     f"{skill_text(by2.get(t))} | {skill_text(r)} | "
                     f"{fmt(r.get('calibration_slope'), 2)} | {fmt(r.get('c_ref'), 2)} | - | - |")
    lines += ['', f"Floor score (mean over clones, corrected): {sc['floor_score_mean']:.4f}. Rows with a one-cell "
              f"stratum: {sc['rows_with_a_single_cell_stratum']}. Earliest third: {sc['early_third']['cells']} cells in "
              f"{sc['early_third']['clones']} clones."]
    return lines


def perturbed_times(ds):
    """Time and peak memory of every perturbed run (stage B, step 3), marked like the full-data runs."""
    base = os.path.join(DRY, ds, 'perturbed')
    if not os.path.isdir(base):
        return []
    lines = [f'### {ds}: perturbed runs, time and peak memory', '',
             '| Perturbation | Run | Verdict | Time | Peak memory |', '|---|---|---|---|---|']
    for tag in sorted(os.listdir(base)):
        if not os.path.isdir(os.path.join(base, tag)) or '@' in tag:   # stage C's repeated draws: stagec/counts.py
            continue
        for tool in sorted(os.listdir(os.path.join(base, tag))):
            st_path = os.path.join(base, tag, tool, 'run_status.json')
            if not os.path.exists(st_path):
                continue
            st = full_status(st_path)
            rss = st.get('max_rss_kb')
            peak = st.get('scope_memory_peak')
            mem = (f'{rss / 1048576:.1f} GiB' if rss else '-') + (f' (scope {peak})' if peak and peak != 'unknown' else '')
            lines.append(f"| {tag} | {NAMES.get(tool, tool)} | {st['verdict']} | {st['elapsed']}"
                         f"{' †' if marked(st) else ''} | {mem} |")
    return lines + ['']


def perturbed_table(ds):
    path = os.path.join(DRY, ds, 'perturbed', 'scores.json')
    if not os.path.exists(path):
        return []
    with open(path) as fh:
        rows = json.load(fh)
    lines = [f'### {ds}: perturbed runs', '',
             '| Perturbation | Entrant | Runs (full / perturbed) | Covered in both | Mean TV change | Scale-free change | '
             'Response index | Depleted end\'s mean share: before, after, abundance reference |',
             '|---|---|---|---|---|---|---|---|']
    for r in rows:
        runs = f"{r['run_full']} ({r['verdict_full']}) / {r['run_perturbed']} ({r['verdict_perturbed']})"
        shares = (f"{fmt(r.get('mean_share_before'))}, {fmt(r.get('mean_share_after'))}, "
                  f"{fmt(r.get('mean_share_abundance_reference'))}") if 'response_index' in r else '-'
        lines.append(f"| {r['perturbation']} | {NAMES.get(r['tool'], r['tool'])} | {runs} | "
                     f"{fmt(r.get('covered_in_both'), 2)} | {fmt(r.get('mean_tv_change'))} | "
                     f"{fmt(r.get('scale_free_change'), 2)} | {fmt(r.get('response_index'), 2)} | {shares} |")
    return lines + ['']


def main():
    out = ['# Gate 2 dry-run tables (generated by benchmark/stageb/dryrun_tables.py)', '']
    for ds in ('larry', 'celltag'):
        if os.path.exists(os.path.join(DRY, ds, 'scores.json')):
            out += dataset_table(ds) + [''] + perturbed_table(ds) + perturbed_times(ds)
    out += not_finished_table()
    ev = EVENTS if EVENTS is not None else pressure_events()
    out += ['### Memory kills in the journal (for the marks †)', '', '| Time | By | Cgroup killed |', '|---|---|---|']
    out += [f"| {e['time']} | {e['kind']} | {e['cgroup'].rsplit('/', 1)[-1]} |" for e in ev] + ['']
    with open(os.path.join(DRY, 'TABLES.md'), 'w') as fh:
        fh.write('\n'.join(out) + '\n')
    print('\n'.join(out))


if __name__ == '__main__':
    main()
