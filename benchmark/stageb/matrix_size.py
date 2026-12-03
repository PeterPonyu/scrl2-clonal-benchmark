"""Stage B: the size of the full matrix (plan, section 8, stage B step 3), from the time and memory the dry run measured
per run on the two discovery datasets.

Per entrant, the run on CellTag (18,803 cells) and on LARRY (49,116) give two points of time and peak memory against
the number of cells. Each is extended to a confirmation dataset's size as t(n) = t_LARRY (n / 49,116)^a, with a from
the two points and at least 1 (no run is assumed to grow slower than the cells; small runs are dominated by start-up
time, which would otherwise give exponents near 0). Memory likewise, from the run's scope (every process) where the
wrapper recorded it, else the largest process's peak. A run predicted over 32 GB counts as stopped by the memory cap,
one predicted over 30 minutes as stopped by the time cap (charged 30 minutes). A tool stopped by a cap on LARRY is
predicted to be stopped on any larger dataset; a run that failed a check of its own costs its measured time.
CellRank is modelled by its runs at the defaults. Where its solver fails its check, the direct remedy's dense solve
needs two copies of the transient-by-transient matrix, 16 n_t^2 bytes, which passes 32 GB above about 44,700
transient cells (LARRY: 21,526 transient cells, 7.8 GB measured).

The run inventory below is the plan's design with the counts of the registered matrix where it fixed one (ten draws per
subsampling fraction, three per depletion, UMAP seeds 0-4, 10 settings per method, 30 held-out simulated datasets of
6,000 cells per generator); stage C fixes the protocol's counts, and the totals scale with them. Cell counts per dataset
are those of the files (notes/benchmark/GATE1B.md).

Writes results/benchmark/stageb/dryrun/matrix_size.json (with --max-cells N: matrix_size_max<N>.json) and prints the
summary. --max-cells N sizes the matrix as if every dataset's snapshot were limited to N cells (a candidate rule for
stage C: keep the scored cells, draw the rest at random), so its runs are sized at min(cells, N).
Usage  env/matrix/bin/python -I benchmark/stageb/matrix_size.py [--max-cells N]
"""
import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
DRY = os.path.join(ROOT, 'results', 'benchmark', 'stageb', 'dryrun')
# Plan, section 25: CellTag's dry runs used every core (PBA at 2,210% of a core); the laptop's runs again at 8 pinned
# threads, alone (benchmark/stagec/window.sh, part 1), replace them where they exist. The culture's dry runs used at
# most 620% of a core, so they stand.
REF8 = os.path.join(ROOT, 'results', 'benchmark', 'stagec', 'reference8')
# Plan, section 28: the references are every entrant's run on CellTag limited to L (12,000), alone at 8 pinned threads
# (benchmark/stagec/draws_limit.sh), and the model's CellTag point is at L cells; where a tool has no such run, CellTag's
# full-size dry run stands in.
LIMIT_DECISION = os.path.join(ROOT, 'results', 'benchmark', 'stagec', 'limit_decision.json')


def celltag_reference():
    """The folder of the CellTag reference runs and their number of cells."""
    try:
        with open(LIMIT_DECISION) as fh:
            L = json.load(fh).get('limit')
    except (OSError, ValueError):
        L = None
    ref = os.path.join(DRY, 'celltag', 'perturbed', f'limit_{L}_0@pca') if L else None
    return (ref, int(L)) if ref and os.path.isdir(ref) else (os.path.join(REF8, 'celltag'), 18803)
N_CELLTAG, N_LARRY = 18803, 49116
CAP_S, CAP_GB = 1800.0, 32.0                   # 32G as systemd reads it: GiB

SNAPSHOT = ('cellrank', 'palantir', 'pba', 'fatecompass', 'statot', 'stemnet', 'slingshot', 'scrl')
TIME_TIER = ('moscot', 'wot', 'prescient')
ENTRANTS = SNAPSHOT + TIME_TIER
# C1: entrants that take coordinates or a neighbour graph (STEMNET classifies from the expression matrix).
STATE_SPACE = tuple(t for t in ENTRANTS if t != 'stemnet')
# The run that is the entrant's run on a dataset (rule 1: the remedied run where its own check stopped the default).
RUN_FOLDER = {'larry': {'palantir': 'palantir_fallback'}}

TIER1 = {'C1': 182173, 'C2': 65075, 'C3': 61695, 'C4': 226614, 'C5': 47893, 'C8': 24885}
BESIDE = {'C7': 56419}
TIER1B = {'B1': 32196, 'B2': 10802, 'B6': 58492, 'B9': 62388, 'B11': 44275}
SIMULATED = 6000

# (component, datasets, entrants, [(runs per entrant and dataset, fraction of the dataset's cells)])
INVENTORY = [
    ('accuracy: native arm', {**TIER1, **BESIDE}, ENTRANTS, [(1, 1.0)]),
    ('accuracy: matched-input arm, defaults and up to 9 other settings', {**TIER1, **BESIDE}, ENTRANTS, [(10, 1.0)]),
    ('tier 1b accuracy (single-time designs: snapshot entrants)', TIER1B, SNAPSHOT, [(11, 1.0)]),
    ('C1: three state spaces x 10 draws at 90%, the two UMAP full runs, UMAP seeds 1-4',
     {**TIER1, **BESIDE}, STATE_SPACE, [(30, 0.9), (2, 1.0), (8, 1.0)]),
    ('stability: 50% and 20% kept (10 draws each), own seed x4, root x4, pseudotime x1',
     {**TIER1, **BESIDE}, ENTRANTS, [(10, 0.5), (10, 0.2), (9, 1.0)]),
    ('C3 depletion: 2 forms x 3 lineages x 2 levels x 3 draws', {**TIER1, **BESIDE}, SNAPSHOT, [(36, 0.9)]),
    ('C3 mixing ratio: 4 ratios x 3 draws (C1, the sorted populations)', {'C1': TIER1['C1']}, SNAPSHOT, [(12, 0.7)]),
    ('C3 cytokine experiment: 5 conditions (C2)', {'C2': TIER1['C2']}, ENTRANTS, [(5, 0.2)]),
    ('simulations: 2 generators x 30 datasets x (1 + 9 triplet members)', {'sim': SIMULATED}, ENTRANTS, [(600, 1.0)]),
]


def seconds(elapsed):
    s = 0.0
    for part in elapsed.split(':'):
        s = s * 60 + float(part)
    return s


def read_status(path):
    """run_status.json; files written before the wrapper escaped the journal tail may not parse, so the three fields
    needed here are then read by pattern."""
    with open(path) as fh:
        text = fh.read()
    try:
        return json.loads(text)
    except ValueError:
        import re
        get = lambda k, pat: re.search(rf'"{k}": {pat}', text)
        rss = get('max_rss_kb', r'(\d+)')
        return dict(verdict=get('verdict', r'"([^"]*)"').group(1), elapsed=get('elapsed', r'"([^"]*)"').group(1),
                    max_rss_kb=int(rss.group(1)) if rss else 0)


def status(ds, tool):
    folder = RUN_FOLDER.get(ds, {}).get(tool, tool)
    n = N_LARRY if ds == 'larry' else N_CELLTAG
    bases = [(os.path.join(DRY, ds), n)]
    if ds == 'celltag':                                # the include check and the port check ran on CellTag too
        bases = [celltag_reference()] + bases + [(os.path.join(ROOT, 'results', 'benchmark', 'stageb', d), n)
                                                  for d in ('include', 'port_check')]
    for base, cells in bases:
        path = os.path.join(base, folder, 'run_status.json')
        if os.path.exists(path):
            r = read_status(path)
            gb = (r.get('max_rss_kb') or 0) / 1048576
            peak = r.get('scope_memory_peak') or ''
            units = {'K': 2 ** -20, 'M': 2 ** -10, 'G': 1.0, 'T': 1024.0}
            if peak and peak[-1] in units:
                gb = max(gb, float(peak[:-1]) * units[peak[-1]])
            return dict(verdict=r['verdict'], s=seconds(r['elapsed']), gb=gb, n=cells,
                        source=os.path.relpath(os.path.join(base, folder), ROOT))
    return None


# Exponents an entrant's own algorithm fixes, used instead of a fit through a point stopped by a cap: PBA takes the
# pseudo-inverse of a dense n x n Laplacian (benchmark/stageb/entrants/pba/run.py), so time grows as n^3, memory n^2.
KNOWN_EXPONENTS = {'pba': dict(a=3.0, b=2.0)}


def model(tool):
    c, l = status('celltag', tool), status('larry', tool)
    if c is None or l is None:
        return dict(tool=tool, missing='celltag' if c is None else 'larry')
    ratio = math.log(N_LARRY / c['n'])
    finished = not any(w in l['verdict'] for w in ('exceeded', 'memory'))     # stopped by a cap, or not
    a = max(1.0, math.log(max(l['s'], 1e-3) / max(c['s'], 1e-3)) / ratio)
    b = max(1.0, math.log(max(l['gb'], 1e-3) / max(c['gb'], 1e-3)) / ratio)
    if tool in KNOWN_EXPONENTS:
        a, b = KNOWN_EXPONENTS[tool]['a'], KNOWN_EXPONENTS[tool]['b']
    return dict(tool=tool, celltag=c, larry=l, finished_on_larry=finished, a=a, b=b)


def predict(m, n):
    """Seconds charged and the predicted verdict for one run of n cells."""
    return predict_full(m, n)[:2]


def predict_full(m, n):
    """Seconds charged, the predicted verdict, and the predicted peak memory in GiB (a run stopped by the memory cap:
    the cap) for one run of n cells."""
    if not m['finished_on_larry'] and n >= N_LARRY:
        over_memory = 'memory' in m['larry']['verdict']
        return ((m['larry']['s'] * n / N_LARRY if over_memory else CAP_S), 'over a cap',
                CAP_GB if over_memory else m['larry']['gb'])
    if not m['finished_on_larry']:                     # between CellTag (finished) and LARRY (stopped): CellTag scaled
        base, n0 = m['celltag'], m['celltag']['n']
    else:
        base, n0 = m['larry'], N_LARRY
    t = base['s'] * (n / n0) ** m['a']
    gb = base['gb'] * (n / n0) ** m['b']
    if gb > CAP_GB:
        return min(t, CAP_S) * CAP_GB / gb, 'over 32 GB', CAP_GB
    if t > CAP_S:
        return CAP_S, 'over 30 minutes', gb
    return t, 'finishes', gb


HEAVY_GIB = 8e9 / 2 ** 30                              # plan, section 20: a peak above 8 GB (decimal) is heavy


def main(max_cells=None):
    lim = (lambda n: min(n, max_cells)) if max_cells else (lambda n: n)
    models = {t: model(t) for t in ENTRANTS}
    rows, total_s, total_runs, capped, capped_s, heavy_runs, heavy_s = [], 0.0, 0, 0, 0.0, 0, 0.0
    per_tool = {t: dict(seconds=0.0, runs=0, capped=0) for t in ENTRANTS}
    for comp, dsets, tools, parts in INVENTORY:
        s_comp, runs_comp, cap_comp, cap_s_comp, heavy_comp, heavy_s_comp = 0.0, 0, 0, 0.0, 0, 0.0
        for ds, n in dsets.items():
            for t in tools:
                m = models[t]
                if 'missing' in m:
                    continue
                for k, frac in parts:
                    sec, verdict, gb = predict_full(m, lim(n) * frac)
                    if gb > HEAVY_GIB:
                        heavy_comp += k
                        heavy_s_comp += k * sec
                    s_comp += k * sec
                    runs_comp += k
                    per_tool[t]['seconds'] += k * sec
                    per_tool[t]['runs'] += k
                    if verdict != 'finishes':
                        cap_comp += k
                        cap_s_comp += k * sec
                        per_tool[t]['capped'] += k
        rows.append(dict(component=comp, runs=runs_comp, hours=s_comp / 3600, runs_over_a_cap=cap_comp,
                         hours_in_runs_over_a_cap=cap_s_comp / 3600, heavy_runs=heavy_comp,
                         hours_in_heavy_runs=heavy_s_comp / 3600))
        heavy_runs += heavy_comp
        heavy_s += heavy_s_comp
        total_s += s_comp
        total_runs += runs_comp
        capped += cap_comp
        capped_s += cap_s_comp
    by_dataset = {}
    for ds, n in {**TIER1, **BESIDE, **TIER1B}.items():
        by_dataset[ds] = {t: predict(models[t], lim(n))[1] for t in ENTRANTS if 'missing' not in models[t]}
    out = dict(models=models, components=rows, total_runs=total_runs, total_hours=total_s / 3600,
               runs_over_a_cap=capped, hours_in_runs_over_a_cap=capped_s / 3600, heavy_runs=heavy_runs,
               hours_in_heavy_runs=heavy_s / 3600, per_tool={t: dict(v, hours=v['seconds'] / 3600) for t, v in per_tool.items()},
               full_run_verdict_by_dataset=by_dataset,
               missing=[t for t, m in models.items() if 'missing' in m])
    out['max_cells'] = max_cells
    out['snapshot_entrants_finishing'] = {ds: sum(v.get(t) == 'finishes' for t in SNAPSHOT) for ds, v in by_dataset.items()}
    with open(os.path.join(DRY, f'matrix_size{"_max%d" % max_cells if max_cells else ""}.json'), 'w') as fh:
        json.dump(out, fh, indent=1)
    for t, m in models.items():
        if 'missing' in m:
            print(f'{t}: no {m["missing"]} run yet')
        else:
            print(f"{t}: CellTag {m['celltag']['s']:.0f} s / {m['celltag']['gb']:.1f} GB; LARRY {m['larry']['verdict']} "
                  f"{m['larry']['s']:.0f} s / {m['larry']['gb']:.1f} GB; exponents time {m['a']:.2f}, memory {m['b']:.2f}")
    for r in rows:
        print(f"{r['component']}: {r['runs']} runs, {r['hours']:.1f} h, {r['runs_over_a_cap']} over a cap, "
              f"{r['heavy_runs']} heavy ({r['hours_in_heavy_runs']:.1f} h)")
    print(f'total: {total_runs} runs, {total_s / 3600:.0f} h one at a time ({total_s / 86400:.1f} days), '
          f'{capped} runs predicted over a cap, taking {capped_s / 3600:.0f} h of it; heavy (peak above 8 GB, '
          f'section 20): {heavy_runs} runs, {heavy_s / 3600:.0f} h')
    for ds, v in by_dataset.items():
        print(ds, f"snapshot entrants predicted to finish: {out['snapshot_entrants_finishing'][ds]} of {len(SNAPSHOT)};",
              {t: x for t, x in v.items() if x != 'finishes'})


if __name__ == '__main__':
    a = sys.argv[1:]
    main(int(a[a.index('--max-cells') + 1]) if '--max-cells' in a else None)
