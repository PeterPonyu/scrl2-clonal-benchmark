"""Stage D's runs so far, for the reports at each quarter of the matrix (plan, section 36; PROTOCOL.md, section 8.2):
the run records (run_status.json) under results/benchmark/staged/'s parts (runs, scale, timed, real; never a superseded
folder), by part and by verdict, the runs that needed a cap above their first, and the hours the runs took against the
table of section 8.2 (benchmark/stagec/hours.py's total, 10,048 runs, less deviation 5's 6: 10,042; 9,886 while the
dentate gyrus is absent). A record of a run not started or recorded as not run is no run made. Only the records'
verdicts, caps and times are read: no share and no score.
Usage  env/matrix/bin/python -I benchmark/staged/count_runs.py [--json]
"""
import collections
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
STAGED = os.path.join(ROOT, 'results', 'benchmark', 'staged')
TOTAL_RUNS = 10042                   # hours.json's 10,048, less deviation 5's 6 runs (the time tier on three tier-2 records)
ABSENT = 156                         # the dentate gyrus's tier-2 runs, while the record is not downloaded (9,886 without it)
PARTS = {'runs': 'simulations', 'scale': 'the window: 49,116 cells', 'timed': 'the window: timed runs',
         'real': 'confirmation data outside the window', 'grid': 'the settings grid (five datasets at L)'}


def seconds(el):
    try:
        parts = [float(x) for x in str(el).split(':')]
    except ValueError:
        return 0.0
    s = 0.0
    for p in parts:
        s = s * 60 + p
    return s


def records():
    for part in sorted(os.listdir(STAGED)) if os.path.isdir(STAGED) else []:
        base = os.path.join(STAGED, part)
        if not os.path.isdir(base) or part not in PARTS:   # the matrix's folders only: never a superseded one
            continue
        for dirpath, _, files in os.walk(base):
            if 'run_status.json' in files:
                try:
                    with open(os.path.join(dirpath, 'run_status.json')) as fh:
                        r = json.load(fh)
                except (OSError, ValueError):
                    r = dict(verdict='unreadable record')
                yield part, os.path.relpath(dirpath, base), r


def main(argv):
    by_part = collections.defaultdict(collections.Counter)
    hours = collections.Counter()
    over = []
    for part, name, r in records():
        v = str(r.get('verdict', ''))
        key = v.split(' (')[0] if not v.startswith('not started') else 'not started'
        by_part[part][key] += 1
        if v == 'finished' or v.startswith(('failed', 'exceeded', 'killed by the memory limit')):
            hours[part] += seconds(r.get('elapsed', 0)) / 3600
        cap = r.get('scheduling_cap_gib')
        if cap is not None and int(cap) > 4 and part == 'runs':
            over.append((name, cap, v))
    # a record of a run not started, or of a run recorded as not run (rules 2 and 3, deviation 5, the two forms of a
    # depletion that coincide), is no run made
    made = sum(n for c in by_part.values() for k, n in c.items() if k != 'not started' and not k.startswith('not run'))
    out = dict(runs_made=made, of=TOTAL_RUNS, share=round(made / TOTAL_RUNS, 4),
               by_part={PARTS.get(p, p): dict(c) for p, c in by_part.items()},
               hours_one_at_a_time={PARTS.get(p, p): round(h, 2) for p, h in hours.items()},
               simulated_runs_above_4_gib=over)
    if '--json' in argv:
        print(json.dumps(out, indent=1))
    else:
        print(f"runs made: {made} of {TOTAL_RUNS} ({100 * made / TOTAL_RUNS:.1f}%; {TOTAL_RUNS - ABSENT} while the "
              f"dentate gyrus is absent)")
        for p, c in out['by_part'].items():
            print(f"  {p}: " + ', '.join(f'{k} {n}' for k, n in sorted(c.items(), key=lambda x: -x[1])))
        for p, h in out['hours_one_at_a_time'].items():
            print(f"  hours, one at a time: {p} {h}")
        print(f"  simulated runs above the 4 GiB cap: {len(over)}")
    return 0


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))
