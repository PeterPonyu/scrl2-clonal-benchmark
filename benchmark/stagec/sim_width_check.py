"""Plan, section 31: the core widths were measured at 12,000 real cells, and a simulated member has 4,300 to 6,500. Each
entrant that runs on 8 cores (PBA, FateCompass, StationaryOT, moscot, Waddington-OT) is timed on one simulated member
(Wright-Fisher seed 0, the base member at the calibrated level) at 8 and at 2 cores, one run at a time, and runs the
simulations on 2 cores where that costs at most 1.5 times its time at 8. Its shares at the two widths are compared
beside (the same cells estimated, the largest difference), since a tool whose numbers depend on the core count then
runs every simulated member at the same width.
  env/matrix/bin/python -I benchmark/stagec/sim_width_check.py run       (the runs, one at a time)
  env/matrix/bin/python -I benchmark/stagec/sim_width_check.py compare   (writes results/benchmark/stagec/sim_widths.json)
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
MEMBER = os.path.join(ROOT, 'results', 'benchmark', 'sims', 'wf', 'wf_M100_K3_r0_base_s039')
OUT = os.path.join(ROOT, 'results', 'benchmark', 'stagec', 'sim_width_check')
TOOLS = ('pba', 'fatecompass', 'statot', 'moscot', 'wot')
LIMIT = 1.5


def run():
    env = {k: v for k, v in os.environ.items() if k not in ('BENCH_WINDOW', 'BENCH_CORES')}
    for w in (8, 2):
        for t in TOOLS:
            e = dict(env, BENCH_CORES=str(w), BENCH_SLOTS_USED='3', BENCH_SIMS_OUT=os.path.join(OUT, f'cores{w}'))
            r = subprocess.run(['bash', 'benchmark/stagec/draws_sims.sh', MEMBER, t], cwd=ROOT, env=e,
                               capture_output=True, text=True)
            print(w, t, (r.stdout.strip().splitlines() or ['no output'])[-1], flush=True)


def seconds(folder):
    with open(os.path.join(folder, 'run_status.json')) as fh:
        r = json.load(fh)
    h, m, s = ([0] + [float(x) for x in r['elapsed'].split(':')])[-3:]
    return 3600 * h + 60 * m + s, r['verdict'], r.get('cpus')


def compare():
    from score_perturbed import read_run
    with open(os.path.join(MEMBER, 'manifest.json')) as fh:
        ends = json.load(fh)['ends']
    with open(os.path.join(MEMBER, 'obs.csv'), newline='') as fh:
        n = sum(1 for _ in csv.DictReader(fh))
    name = os.path.basename(MEMBER)
    res = {}
    for t in TOOLS:
        d8, d2 = (os.path.join(OUT, f'cores{w}', name, t) for w in (8, 2))
        (s8, v8, c8), (s2, v2, c2) = seconds(d8), seconds(d2)
        P8, _ = read_run(os.path.join(OUT, 'cores8', name), t, ends, n)
        P2, _ = read_run(os.path.join(OUT, 'cores2', name), t, ends, n)
        rec = dict(seconds_8=s8, seconds_2=s2, cpus_8=c8, cpus_2=c2, verdict_8=v8, verdict_2=v2,
                   ratio=s2 / s8 if s8 else None)
        if P8 is not None and P2 is not None:
            f8, f2 = np.all(np.isfinite(P8), 1), np.all(np.isfinite(P2), 1)
            both = f8 & f2
            rec.update(same_cells=bool((f8 == f2).all()),
                       max_abs=float(np.abs(P8[both] - P2[both]).max()) if both.any() else 0.0)
        rec['simulations_on_2_cores'] = bool(rec['ratio'] is not None and rec['ratio'] <= LIMIT)
        res[t] = rec
        print(f"{t}: {s8:.1f} s at 8 cores, {s2:.1f} s at 2 (ratio {rec['ratio']:.2f}); "
              f"{'2 cores' if rec['simulations_on_2_cores'] else '8 cores'} in the simulations; "
              f"same cells {rec.get('same_cells')}, max |d| {rec.get('max_abs')}")
    with open(os.path.join(ROOT, 'results', 'benchmark', 'stagec', 'sim_widths.json'), 'w') as fh:
        json.dump(dict(member=os.path.relpath(MEMBER, ROOT), limit=LIMIT, tools=res), fh, indent=1)


if __name__ == '__main__':
    {'run': run, 'compare': compare}[sys.argv[1]]()
