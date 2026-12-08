"""Round 8 X3: split the draw-0 rerun pairs that moved by more than 0.01 by cause (records only). See PLAN.md."""
import json
import os
from collections import Counter

ROOT = '.'
OUT = os.path.join(ROOT, 'results/benchmark/beside/round8/draw0_split')
A6 = json.load(open(os.path.join(ROOT, 'manuscript_benchmark/reviews/round6_2026_12_06/a6_redraws.json')))
RED = json.load(open(os.path.join(ROOT, 'results/benchmark/beside/redraws/scores.json')))
CHK = json.load(open(os.path.join(ROOT, 'results/benchmark/beside/redraws/seed0_check.json')))
PANEL = json.load(open(os.path.join(ROOT, A6['panel'])))
# every entrant reads the shared PCA, neighbour graph or pseudotime (PRESCIENT trains on the PCA)
GRAPH = {'prescient', 'cellrank', 'palantir', 'pba', 'statot', 'scrl', 'moscot', 'via', 'fatecompass', 'stemnet', 'slingshot', 'wot'}


def verdict(ds, m):
    sh = CHK['shares'][ds]
    cands = [k for k in sh if k == m or k.startswith(m + '_')]
    return {k: sh[k]['verdict'] for k in cands}


def main():
    pairs = []
    for ds in A6['cohorts']:
        frozen = PANEL['datasets'][ds]['points']
        server0 = RED['cohorts'][ds]['by_seed']['0']['entrants']
        for m in sorted(frozen):
            b = server0.get(m, {}).get('skill')
            if b is None:
                continue
            pairs.append(dict(dataset=ds, method=m, change=b - frozen[m], server_run=server0[m].get('run'),
                              verdicts=verdict(ds, m)))
    assert len(pairs) == A6['rerun_of_draw0']['compared'] == 51
    moved = [p for p in pairs if abs(p['change']) > 0.01]
    assert len(pairs) - len(moved) == A6['rerun_of_draw0']['within_0_01'] == 38
    for p in moved:
        v = set(p['verdicts'].values())
        if 'PASS-STOCHASTIC' in v:
            p['cause'] = 'stochastic method'
        elif 'FAIL-NUMERIC' in v and p['method'] in GRAPH:
            p['cause'] = 'PCA or graph inputs'
        elif v and v <= {'PASS-EXACT', 'PASS-TOL'}:
            raise SystemExit(f'scoring discrepancy: {p}')
        else:
            p['cause'] = 'other'
    out = dict(rule='PLAN.md', compared=len(pairs), moved=len(moved),
               by_cause=dict(Counter(p['cause'] for p in moved)),
               by_method=dict(Counter(p['method'] for p in moved)), moved_pairs=moved,
               within_pairs_verdicts=dict(Counter(v for p in pairs if abs(p['change']) <= 0.01 for v in p['verdicts'].values())))
    with open(os.path.join(OUT, 'split.json'), 'w') as fh:
        json.dump(out, fh, indent=1)
    lines = ['# X3: draw-0 rerun pairs that moved by more than 0.01, by cause', '',
             f"{len(moved)} of {len(pairs)} pairs moved. By cause: {out['by_cause']}. By method: {out['by_method']}.", '',
             '| cohort | method | change | share verdicts | cause |', '|---|---|---|---|---|']
    for p in sorted(moved, key=lambda p: -abs(p['change'])):
        lines.append(f"| {p['dataset']} | {p['method']} | {p['change']:+.3f} | "
                     f"{', '.join(f'{k}: {v}' for k, v in p['verdicts'].items())} | {p['cause']} |")
    lines += ['', 'PRESCIENT also draws at random, so where its shares failed the stochastic tolerance (verdict FAIL-NUMERIC) '
              'the input change and its own randomness cannot be told apart; those pairs are counted under inputs by the '
              'rule fixed in PLAN.md.']
    lines += ['', f"Share verdicts among the 38 pairs within 0.01: {out['within_pairs_verdicts']}."]
    open(os.path.join(OUT, 'REPORT.md'), 'w').write('\n'.join(lines) + '\n')
    print('\n'.join(lines))


if __name__ == '__main__':
    main()
