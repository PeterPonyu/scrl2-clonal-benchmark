"""Plan, section 28: a run whose time is not a result is pinned to as many cores as its tool used in its reference run
(2 where it used at most 1.5 of a core, 4 where at most 4.5, else 8; threads always 8). For each tool given a narrower
width, one run is made at that width (benchmark/stagec/draws_limit.sh's input, CellTag limited to L) and compared with
its reference run at 8 cores; it must agree within the tool's own tolerance between two runs
(benchmark/box/tolerances.tsv: deterministic tools and seeded FateCompass bit-identical, at most 1e-6 apart, with the same
cells estimated; PRESCIENT on the GPU within the spread of two of its runs). A tool that fails keeps 8 cores.
  env/matrix/bin/python -I benchmark/stagec/width_check.py run       (the runs at the narrower widths, one at a time)
  env/matrix/bin/python -I benchmark/stagec/width_check.py compare   (writes results/benchmark/stagec/width_check.json)
"""
import csv
import json
import os
import subprocess
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'benchmark', 'stageb'))
L = 12000
SPEC, TAG = f'limit:{L}:0@pca', f'limit_{L}_0@pca'
REF = os.path.join(ROOT, 'results', 'benchmark', 'stageb', 'dryrun', 'celltag', 'perturbed', TAG)
OUT = os.path.join(ROOT, 'results', 'benchmark', 'stagec', 'width_check')
INP = os.path.join(ROOT, 'results', 'benchmark', 'stageb', 'perturbed', 'celltag', TAG)


def cpu_share(folder):
    import re
    text = open(os.path.join(folder, 'time.txt')).read()
    return int(re.search(r'Percent of CPU this job got: (\d+)%', text).group(1))


def width_of(pct):
    pct = min(pct, 800)
    return 2 if pct <= 150 else (4 if pct <= 450 else 8)


def tools():
    out = {}
    for t in sorted(os.listdir(REF)):
        d = os.path.join(REF, t)
        if os.path.isfile(os.path.join(d, 'time.txt')) and not t.startswith(('floor', 'palantir_fallback', 'cellrank_remedy')):
            w = width_of(cpu_share(d))
            if w < 8:
                out[t] = w
    return out


def seconds(folder):
    r = json.load(open(os.path.join(folder, 'run_status.json')))
    h, m, s = ([0] + [float(x) for x in r['elapsed'].split(':')])[-3:]
    return 3600 * h + 60 * m + s, r['verdict']


def run():
    env = {k: v for k, v in os.environ.items() if k != 'BENCH_WINDOW'}
    for t, w in tools().items():
        e = dict(env, BENCH_CORES=str(w), BENCH_CAP_GIB='4', BENCH_SLOTS_USED='2', BENCH_PERTURBED_OUT=OUT)
        r = subprocess.run(['bash', 'benchmark/stageb/dryrun_perturbed.sh', 'celltag', SPEC, t], cwd=ROOT, env=e,
                           capture_output=True, text=True)
        print(t, w, (r.stdout.strip().splitlines() or ['no output'])[-1], flush=True)


def compare():
    from score_perturbed import read_run
    with open(os.path.join(INP, 'manifest.json')) as fh:
        ends = json.load(fh)['ends']
    with open(os.path.join(INP, 'obs.csv'), newline='') as fh:
        n = sum(1 for _ in csv.DictReader(fh))
    tol = {r['tool']: r for r in csv.DictReader(open(os.path.join(ROOT, 'benchmark', 'box', 'tolerances.tsv')),
                                                 delimiter='\t')}
    res = {}
    for t, w in tools().items():
        P8, v8 = read_run(REF, t, ends, n)
        Pw, vw = read_run(os.path.join(OUT, TAG), t, ends, n)
        s8, _ = seconds(os.path.join(REF, t))
        rec = dict(width=w, verdict_8=v8, verdict_w=vw, seconds_8=s8)
        if Pw is None or P8 is None:
            rec.update(agrees=False, reason='a run did not finish')
            res[t] = rec
            continue
        sw, _ = seconds(os.path.join(OUT, TAG, t))
        f8, fw = np.all(np.isfinite(P8), 1), np.all(np.isfinite(Pw), 1)
        both = f8 & fw
        d = np.abs(P8[both] - Pw[both])
        one_only = float((f8 != fw).mean())
        mode = tol.get(t, {}).get('mode', 'deterministic')
        if mode == 'stochastic' and t != 'fatecompass':          # PRESCIENT: within the spread of two of its runs
            ok = float(d.sum(1).mean() / 2) <= float(tol[t]['tol_mean']) * 1.5 and \
                one_only <= float(tol[t]['tol_one_only_frac']) * 1.5
            rule = f"mean |change| at most 1.5 x {tol[t]['tol_mean']}, cells in one run only at most 1.5 x {tol[t]['tol_one_only_frac']}"
        else:                                                    # deterministic, and FateCompass seeded alike
            ok = bool((f8 == fw).all() and (d.max() if d.size else 0) <= 1e-6)
            rule = 'the same cells estimated and every share within 1e-6'
        rec.update(seconds_w=sw, slowdown=sw / s8 if s8 else None, max_abs=float(d.max()) if d.size else 0.0,
                   mean_tv=float(d.sum(1).mean() / 2) if d.size else 0.0, one_only_frac=one_only, rule=rule,
                   agrees=bool(ok), cores=w if ok else 8)
        res[t] = rec
        print(f"{t}: width {w}: {'agrees' if ok else 'DIFFERS: keeps 8 cores'}; max |d| {rec['max_abs']:.2g}, "
              f"one run only {one_only:.3f}; {s8:.1f} s at 8 cores, {sw:.1f} s at {w}")
    with open(os.path.join(ROOT, 'results', 'benchmark', 'stagec', 'width_check.json'), 'w') as fh:
        json.dump(dict(limit=L, input=os.path.relpath(INP, ROOT), tools=res), fh, indent=1)


if __name__ == '__main__':
    {'run': run, 'compare': compare}[sys.argv[1]]()
