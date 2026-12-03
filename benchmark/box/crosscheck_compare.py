"""Cross-machine check: compare an entrant's CellTag dry-run shares from the box with the laptop's, within a tolerance
calibrated on the laptop from two laptop runs of the same tool.

    env/matrix/bin/python -I benchmark/box/crosscheck_compare.py calibrate [--write]
        (laptop) the spread between two laptop runs of each tool, from the records; --write writes
        benchmark/box/tolerances.tsv and benchmark/box/calibration.json
    env/matrix/bin/python -I benchmark/box/crosscheck_compare.py compare --ref DIR --box DIR --out FILE.json
        [--tools a,b] [--setup out/setup/status.json] [--time-flag 1.25]
        (box) DIR/<tool>/shares.{npz,csv} and run_status.json: the laptop's frozen copy and the box's new run
    env/matrix/bin/python -I benchmark/box/crosscheck_compare.py pair A B      (any two shares files)

Shares: an .npz with 'shares' (cells x fates) and 'fates', or a CSV with a "cell" column and one column per fate
("NA" where a tool gives no estimate). Statistics over the entries finite in both runs: the largest, mean and median
absolute difference, the cells above 1e-6, and the cells that have an estimate in one run only.
Verdicts (tolerances.tsv):
- PASS-EXACT: bit for bit the same (NaN where NaN);
- PASS-TOL: the same cells without an estimate, and every difference at most tol_max (1e-6, a deterministic tool);
- PASS-STOCHASTIC (stochastic tools only): mean and median differences and the share of cells estimated in one run
  only no larger than between two laptop runs of the tool;
- FAIL-NUMERIC: anything else; FAIL-RUN: the box run gave no shares (its record's verdict is quoted);
- ENV-FAULT: the tool's environment did not build on the box (a fault of the machine, not a verdict on the tool);
- NOT-RUN-GPU: PRESCIENT when PRESCIENT_ON_BOX=0 (its runs then stay on the laptop's GPU).
Also, from the runs' records (each run alone on the box, at the protocol's 8 threads):
- r (plan, section 24): the median, over the entrants whose laptop run took at least a minute and whose box run
  finished, of box time over laptop time. crosscheck.sh writes it once to out/xcheck/R-FIXED.json; it is never changed.
- memory: each entrant's box peak (the shim's scope peak, else the largest process's RSS) against the laptop's scope
  peak (scope_memory_peak, else max_rss_kb), with their ratio (out/xcheck/memory.tsv). PBA's must be within 10%.
"""
import argparse
import csv
import hashlib
import json
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
R = os.path.join(ROOT, 'results', 'benchmark')
ENTRANTS = ['cellrank', 'palantir', 'scrl', 'statot', 'moscot', 'slingshot', 'stemnet', 'pba', 'wot', 'fatecompass',
            'lineageot', 'prescient']
ENV = {'cellrank': 'main', 'palantir': 'main', 'scrl': 'main', 'statot': 'statot', 'moscot': 'moscot',
       'slingshot': 'r-include', 'stemnet': 'r-stemnet', 'pba': 'pba', 'wot': 'wot', 'fatecompass': 'fatecompass',
       'lineageot': 'lineageot', 'prescient': 'prescient'}
# two laptop runs of each tool on the CellTag inputs (the second is the reference the box must reproduce)
PAIRS = {
    'cellrank': ('stageb/include/cellrank', 'stageb/dryrun/celltag/cellrank', 'deterministic'),
    'palantir': ('stageb/include/palantir', 'stageb/dryrun/celltag/palantir', 'deterministic'),
    'scrl': ('stageb/include/scrl', 'stageb/dryrun/celltag/scrl', 'deterministic'),
    'statot': ('stageb/include/statot', 'stageb/dryrun/celltag/statot', 'deterministic'),
    'moscot': ('stageb/include/moscot', 'stageb/dryrun/celltag/moscot', 'deterministic'),
    'slingshot': ('stageb/include/slingshot', 'stageb/dryrun/celltag/slingshot', 'deterministic'),
    'lineageot': ('stageb/include/lineageot', 'stageb/dryrun/celltag/lineageot', 'deterministic'),
    'stemnet': ('stageb/port_check/stemnet', 'stageb/dryrun/celltag/stemnet', 'deterministic'),
    'pba': ('stageb/port_check/pba', 'stageb/dryrun/celltag/pba', 'deterministic'),
    'wot': ('stageb/port_check/wot', 'stageb/dryrun/celltag/wot', 'deterministic'),
    # FateCompass's walks: two unseeded laptop runs (gate 1b and the port), same end-node rule (first 50 by index);
    # the current configuration (end nodes drawn from the whole populations, walks seeded 0) has one laptop run only
    'fatecompass': ('gate1b/fatecompass', 'stageb/port_check/fatecompass', 'stochastic'),
    'fatecompass_seeded': ('stageb/port_check/ab/gate1b_code/fatecompass', 'stageb/port_check/ab/port_code/fatecompass',
                           'deterministic'),
    # PRESCIENT: two laptop GPU runs (gate 1b and the port)
    'prescient': ('gate1b/prescient', 'stageb/port_check/prescient', 'stochastic'),
}


def sha256(p):
    h = hashlib.sha256()
    with open(p, 'rb') as fh:
        for b in iter(lambda: fh.read(1 << 20), b''):
            h.update(b)
    return h.hexdigest()


def shares_file(d):
    for n in ('shares.npz', 'shares.csv'):
        if os.path.exists(os.path.join(d, n)):
            return os.path.join(d, n)
    return None


def load(path, n=None):
    """(cells x fates array with NaN where no estimate, fates). Gate 1b's files keep only the estimated cells with a
    'cells' index: they are laid out on n rows (the other run's row count, or their 'raw' block's)."""
    if path.endswith('.npz'):
        z = np.load(path, allow_pickle=False)
        a = np.asarray(z['shares'], dtype=float)
        if 'cells' in z.files:
            rows = n or (z['raw'].shape[0] if 'raw' in z.files else int(z['cells'].max()) + 1)
            full = np.full((rows, a.shape[1]), np.nan)
            full[np.asarray(z['cells'])] = a
            a = full
        return a, [str(f) for f in z['fates']]
    with open(path, newline='') as fh:
        rd = csv.reader(fh)
        head = next(rd)
        rows = [r for r in rd]
    cells = np.array([int(r[0]) for r in rows])
    vals = np.array([[float('nan') if v in ('NA', '', 'nan', 'NaN') else float(v) for v in r[1:]] for r in rows])
    out = np.full((cells.max() + 1, vals.shape[1]), np.nan)
    out[cells] = vals
    return out, head[1:]


def stats(a_path, b_path):
    a, fa = load(a_path)
    b, fb = load(b_path, n=a.shape[0])
    if b.shape[0] != a.shape[0]:
        a, fa = load(a_path, n=b.shape[0])
    s = dict(a=a_path, b=b_path, shape_a=list(a.shape), shape_b=list(b.shape), fates_a=fa, fates_b=fb,
             file_identical=sha256(a_path) == sha256(b_path))
    if a.shape != b.shape or fa != fb:
        s.update(comparable=False)
        return s
    na, nb = np.isnan(a), np.isnan(b)
    est_a, est_b = ~na.all(1), ~nb.all(1)
    both = ~na & ~nb
    d = np.abs(a[both] - b[both])
    s.update(comparable=True, bit_identical=bool(np.array_equal(a, b, equal_nan=True)),
             same_nan_pattern=bool(np.array_equal(na, nb)), cells=int(a.shape[0]),
             estimate_a=int(est_a.sum()), estimate_b=int(est_b.sum()),
             estimate_in_one_only=int((est_a ^ est_b).sum()),
             max_abs_diff=float(d.max()) if d.size else 0.0, mean_abs_diff=float(d.mean()) if d.size else 0.0,
             median_abs_diff=float(np.median(d)) if d.size else 0.0,
             cells_diff_above_1e6=int((np.abs(np.where(both, a - b, 0)) > 1e-6).any(1).sum()))
    return s


def elapsed_s(run_dir):
    try:
        e = json.load(open(os.path.join(run_dir, 'run_status.json'))).get('elapsed') or ''
        return sum(float(x) * 60 ** i for i, x in enumerate(reversed(e.split(':'))))
    except (OSError, ValueError):
        return None


UNITS = {'K': 2 ** 10, 'M': 2 ** 20, 'G': 2 ** 30, 'T': 2 ** 40}


def peak_bytes(run_dir):
    """The scope's memory peak (the laptop's cgroup, or the box's shim), else the largest process's RSS."""
    try:
        d = json.load(open(os.path.join(run_dir, 'run_status.json')))
    except (OSError, ValueError):
        return None, None
    p = d.get('scope_memory_peak') or ''
    if p and p[-1] in UNITS:
        try:
            return float(p[:-1]) * UNITS[p[-1]], 'scope_memory_peak'
        except ValueError:
            pass
    if d.get('max_rss_kb'):
        return float(d['max_rss_kb']) * 1024, 'max_rss_kb'
    return None, None


def calibrate(write):
    cal = {}
    for tool, (a, b, mode) in PAIRS.items():
        pa, pb = shares_file(os.path.join(R, a)), shares_file(os.path.join(R, b))
        if not (pa and pb):
            cal[tool] = dict(mode=mode, note='a run of the pair is missing', a=a, b=b)
            continue
        s = stats(pa, pb)
        s.update(mode=mode, a=f'results/benchmark/{a}', b=f'results/benchmark/{b}')
        s.pop('fates_a', None), s.pop('fates_b', None)
        cal[tool] = s
        print(f"{tool:20s} {mode:13s} bit-identical={s.get('bit_identical')} max={s.get('max_abs_diff', float('nan')):.3g} "
              f"mean={s.get('mean_abs_diff', float('nan')):.3g} median={s.get('median_abs_diff', float('nan')):.3g} "
              f"one-only={s.get('estimate_in_one_only')}")
    rows = []
    for tool in ENTRANTS:
        c = cal.get(tool, {})
        if c.get('mode') == 'stochastic':
            n = max(c['cells'], 1)
            rows.append([tool, ENV[tool], 'stochastic', '1e-6', f"{c['mean_abs_diff']:.6g}", f"{c['median_abs_diff']:.6g}",
                         f"{c['estimate_in_one_only'] / n:.6g}",
                         f"two laptop runs {c['a']} and {c['b']}: mean {c['mean_abs_diff']:.4g}, max {c['max_abs_diff']:.3g}, "
                         f"median {c['median_abs_diff']:.3g}, {c['estimate_in_one_only']} of {c['cells']} cells estimated in one run only"
                         + ('; seeded alike, two runs were bit-identical (' + ('yes' if cal.get('fatecompass_seeded', {}).get('bit_identical') else 'no') +
                            "); the current configuration (end nodes from the whole populations, seed 0) has one laptop run only"
                            if tool == 'fatecompass' else '; GPU runs, kept on the laptop')])
        else:
            rows.append([tool, ENV[tool], 'deterministic', '1e-6', '0', '0', '0',
                         f"two laptop runs {c.get('a')} and {c.get('b')}: bit-identical {c.get('bit_identical')} "
                         f"(files identical {c.get('file_identical')})"])
    if write:
        with open(os.path.join(HERE, 'tolerances.tsv'), 'w') as fh:
            fh.write('tool\tenvironment\tmode\ttol_max\ttol_mean\ttol_median\ttol_one_only_frac\tcalibration\n')
            for r in rows:
                fh.write('\t'.join(r) + '\n')
        with open(os.path.join(HERE, 'calibration.json'), 'w') as fh:
            json.dump(cal, fh, indent=1)
        print('wrote benchmark/box/tolerances.tsv and calibration.json')
    return 0


def compare(a):
    tol = {r['tool']: r for r in csv.DictReader(open(os.path.join(HERE, 'tolerances.tsv')), delimiter='\t')}
    setup = json.load(open(a.setup)) if a.setup and os.path.exists(a.setup) else {'envs': {}}
    tools = a.tools.split(',') if a.tools else [t for t in ENTRANTS]
    res = {}
    for t in tools:
        t_ = tol[t]
        r = dict(tool=t, environment=t_['environment'], mode=t_['mode'])
        ref_dir, box_dir = os.path.join(a.ref, t), os.path.join(a.box, t)
        if t == 'prescient' and os.environ.get('PRESCIENT_ON_BOX', '1') != '1':
            r.update(verdict='NOT-RUN-GPU', why='PRESCIENT_ON_BOX=0: its runs stay on the laptop GPU')
        elif setup['envs'].get(t_['environment'], {}).get('ok') is False:
            r.update(verdict='ENV-FAULT', why=setup['envs'][t_['environment']].get('why'))
        else:
            pb, pr = shares_file(box_dir), shares_file(ref_dir)
            try:
                st = json.load(open(os.path.join(box_dir, 'run_status.json')))
            except (OSError, ValueError):
                st = {}
            r.update(box_verdict=st.get('verdict'), box_elapsed=st.get('elapsed'), box_max_rss_kb=st.get('max_rss_kb'))
            if not pb:
                r.update(verdict='FAIL-RUN', why=f"no shares on the box (verdict: {st.get('verdict')})")
            else:
                s = stats(pr, pb)
                r.update(stats=s)
                n = max(s.get('cells', 1), 1)
                if not s['comparable']:
                    r.update(verdict='FAIL-NUMERIC', why='shape or fates differ')
                elif s['bit_identical']:
                    r.update(verdict='PASS-EXACT')
                elif s['same_nan_pattern'] and s['max_abs_diff'] <= float(t_['tol_max']):
                    r.update(verdict='PASS-TOL')
                elif t_['mode'] == 'stochastic' and s['mean_abs_diff'] <= float(t_['tol_mean']) and \
                        s['median_abs_diff'] <= float(t_['tol_median']) and \
                        s['estimate_in_one_only'] / n <= float(t_['tol_one_only_frac']):
                    r.update(verdict='PASS-STOCHASTIC')
                else:
                    r.update(verdict='FAIL-NUMERIC', why=f"max {s['max_abs_diff']:.3g}, mean {s['mean_abs_diff']:.3g}, "
                                                          f"one-only {s['estimate_in_one_only']}")
            eb, el = elapsed_s(box_dir), elapsed_s(ref_dir)
            r.update(box_elapsed_s=eb, laptop_elapsed_s=el)
            if eb and el:
                r.update(time_ratio=round(eb / el, 3))
            mb, sb = peak_bytes(box_dir)
            ml, sl = peak_bytes(ref_dir)
            r.update(box_peak_gib=None if mb is None else round(mb / 2 ** 30, 2), box_peak_from=sb,
                     laptop_peak_gib=None if ml is None else round(ml / 2 ** 30, 2), laptop_peak_from=sl,
                     memory_ratio=round(mb / ml, 3) if mb and ml else None)
        res[t] = r
        print(f"{t:12s} {r['verdict']:16s} time x{r.get('time_ratio', '?')}  memory box {r.get('box_peak_gib')} GiB / "
              f"laptop {r.get('laptop_peak_gib')} GiB = x{r.get('memory_ratio')} {r.get('why', '')}", flush=True)
    passed = [t for t, r in res.items() if r['verdict'].startswith('PASS')]
    # r (plan, section 24): the median over EVERY entrant whose laptop run took at least a minute, each run alone at 8
    # threads; if one of them has no finished box run, r is not measured (and the cross-check stops the box)
    rule = [t for t, v in res.items() if (v.get('laptop_elapsed_s') or elapsed_s(os.path.join(a.ref, t)) or 0) >= 60
            and v['verdict'] != 'NOT-RUN-GPU']
    ratios = {t: res[t]['time_ratio'] for t in rule if res[t].get('time_ratio') and res[t].get('box_verdict') == 'finished'}
    r_missing = sorted(t for t in rule if t not in ratios)
    r_val = round(float(np.median(list(ratios.values()))), 3) if ratios and not r_missing else None
    pba = res.get('pba', {})
    # PBA's memory within 10% of the laptop's (section 24); a cross-check without PBA (the rehearsal) has no such check
    pba_ok = 'pba' not in res or (pba.get('memory_ratio') is not None and abs(pba['memory_ratio'] - 1) <= 0.10)
    out = dict(tools=res, passed=passed, failed=[t for t, r in res.items() if r['verdict'].startswith('FAIL')],
               r=r_val, r_entrants=sorted(ratios), r_ratios=ratios, r_rule_entrants=sorted(rule), r_missing=r_missing,
               r_ok=r_val is not None and r_val <= 4.0,
               pba_memory_ratio=pba.get('memory_ratio'), pba_memory_ok=pba_ok,
               ok=all(r['verdict'].startswith('PASS') or r['verdict'] in ('NOT-RUN-GPU',) for r in res.values()))
    with open(os.path.join(os.path.dirname(os.path.abspath(a.out)), 'memory.tsv'), 'w') as fh:
        fh.write('tool\tbox_peak_gib\tbox_from\tlaptop_peak_gib\tlaptop_from\tratio\n')
        for t, v in res.items():
            fh.write(f"{t}\t{v.get('box_peak_gib')}\t{v.get('box_peak_from')}\t{v.get('laptop_peak_gib')}\t"
                     f"{v.get('laptop_peak_from')}\t{v.get('memory_ratio')}\n")
    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
    with open(a.out, 'w') as fh:
        json.dump(out, fh, indent=1)
    print('cross-check', 'PASSED' if out['ok'] else 'NOT PASSED', f"| r = {out['r']} over {', '.join(out['r_entrants'])}"
          + (f" (not measured: no finished box run for {', '.join(r_missing)})" if r_missing else ''),
          f"| PBA memory ratio {out['pba_memory_ratio']} ({'within' if pba_ok else 'NOT within'} 10%)")
    return 0 if out['ok'] else 1


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('mode', choices=['calibrate', 'compare', 'pair'])
    ap.add_argument('files', nargs='*')
    ap.add_argument('--write', action='store_true')
    ap.add_argument('--ref')
    ap.add_argument('--box')
    ap.add_argument('--out')
    ap.add_argument('--tools')
    ap.add_argument('--setup')
    a = ap.parse_args()
    if a.mode == 'calibrate':
        return calibrate(a.write)
    if a.mode == 'pair':
        print(json.dumps(stats(*a.files), indent=1))
        return 0
    return compare(a)


if __name__ == '__main__':
    sys.exit(main())
