"""Stage D's hours against section 8.2's table, for the quarter reports (the coordinating session's request of
2026-11-27: by how much the slower slots raise the hours outside the window). For every run made outside the window
(results/benchmark/staged/runs/ and real/; finished, failed, over time or killed at its cap), its time as recorded
beside the time benchmark/stagec/hours.py's model predicts for it at its width (the size model at its input's cells;
on simulated data the measured median of section 12, with the width's slowdown where a tool runs narrower), grouped by
the cores it ran on: cores 0-7 (slot 0, the machine's performance cores) or cores 8-15 and 16-19 (slots 1 and 2, its
efficiency cores). Only the run records (verdict, elapsed, cpus) and the inputs' manifests (cells) are read.
Usage  env/matrix/bin/python -I benchmark/staged/quarter_hours.py [--json]
"""
import collections
import glob
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'benchmark', 'stagec'))
sys.path.insert(0, os.path.join(ROOT, 'benchmark', 'stageb'))
import cap_for as CF  # noqa: E402
import hours as H  # noqa: E402
import matrix_size as M  # noqa: E402

STAGED = os.path.join(ROOT, 'results', 'benchmark', 'staged')
MADE = ('finished', 'failed', 'exceeded', 'killed by the memory limit')


def seconds(el):
    s = 0.0
    for p in str(el).split(':'):
        s = s * 60 + float(p)
    return s


def cells_of(part, rel):
    """The cells of the input a run read."""
    bits = rel.split('/')
    if part == 'real':
        ds, tag = bits[0], bits[1]
        folder = (os.path.join(ROOT, 'results', 'benchmark', 'confirm', 'inputs', f'{ds}_12000') if tag == 'snapshot'
                  else os.path.join(ROOT, 'results', 'benchmark', 'confirm', 'perturbed', f'{ds}_12000', tag))
    else:
        name = bits[0]
        cands = glob.glob(os.path.join(STAGED, 'sims', '*', name)) + glob.glob(os.path.join(STAGED, 'claim1_inputs', name))
        folder = cands[0] if cands else None
    if not folder or not os.path.exists(os.path.join(folder, 'manifest.json')):
        return None
    with open(os.path.join(folder, 'manifest.json')) as fh:
        return int(json.load(fh)['cells'])


def main(argv):
    models = {t: M.model(t) for t in M.ENTRANTS}
    width, slow = H.widths(models)
    simsec = H.sim_seconds()
    sim2 = H.sim_widths()
    cache = {}
    groups = collections.defaultdict(lambda: dict(runs=0, actual_h=0.0, predicted_h=0.0, unknown=0))
    for part in ('runs', 'real'):
        for st in glob.glob(os.path.join(STAGED, part, '**', 'run_status.json'), recursive=True):
            with open(st) as fh:
                r = json.load(fh)
            v = str(r.get('verdict', ''))
            if not v.startswith(MADE):
                continue
            rel = os.path.relpath(os.path.dirname(st), os.path.join(STAGED, part))
            tool = CF.base_tool(rel.split('/')[-1])
            key = (part, '/'.join(rel.split('/')[:-1]))
            if key not in cache:
                cache[key] = cells_of(part, rel)
            n = cache[key]
            cpus = str(r.get('cpus', ''))
            slot = 'performance cores (0-7)' if cpus.startswith(('0-', '0,')) or cpus == '0' else 'efficiency cores (8-19)'
            g = groups[(('simulations' if part == 'runs' else 'real data'), slot)]
            g['runs'] += 1
            g['actual_h'] += seconds(r.get('elapsed', 0)) / 3600
            if tool not in models or n is None:
                g['unknown'] += 1
                continue
            if part == 'runs' and tool in simsec:
                sec = simsec[tool]['seconds'] * (sim2.get(tool, 1.0) if tool in sim2 else 1.0)
            else:
                sec, verdict, _ = M.predict_full(models[tool], n)
                sec *= slow.get(tool, 1.0)
            g['predicted_h'] += sec / 3600
    out = [dict(part=p, cores=s, runs=g['runs'], actual_hours=round(g['actual_h'], 2),
                predicted_hours=round(g['predicted_h'], 2),
                ratio=round(g['actual_h'] / g['predicted_h'], 2) if g['predicted_h'] else None, unknown=g['unknown'])
           for (p, s), g in sorted(groups.items())]
    if '--json' in argv:
        print(json.dumps(out, indent=1))
    else:
        for o in out:
            print(f"{o['part']:12s} {o['cores']:26s} runs {o['runs']:5d}  actual {o['actual_hours']:7.2f} h  predicted "
                  f"{o['predicted_hours']:7.2f} h  ratio {o['ratio']}  (no prediction: {o['unknown']})")
    return 0


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))
