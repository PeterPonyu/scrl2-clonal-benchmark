"""Claim 3's check at the hidden level (notes/benchmark/PROTOCOL.md, section 9.3), computed by the decision code
(benchmark/decide.py, claim3_check) from the triplets' scores (benchmark/stagec/score_triplet.py): Wright-Fisher at
s = 0 on its seeds (1001-1045), each of the seven claim entrants evaluated on a seed where it finished in all three
members and covered at least half of the progenitors there (R_P and R_B defined); a seed without a score is not
evaluated. Beside it, conditioning nothing: the diffusion at v = 0 on its seeds (1001-1010), each entrant's mean of
R_P - R_B over its evaluated seeds with the 90% t interval. The table is committed before any triplet at the calibrated
level is scored.
Usage  env/matrix/bin/python -I benchmark/staged/check_hidden.py --scores DIR --wf-seeds A-B [--diff-seeds A-B]
         [--out DIR]
Writes <out>/check_hidden.{json,md} (out: results/benchmark/staged by default) and prints the table.
"""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'benchmark'))
import decide as D  # noqa: E402


def seeds_of(spec):
    a, b = (int(x) for x in spec.split('-')) if '-' in spec else (int(spec), int(spec))
    return list(range(a, b + 1))


def records(folder, prefix, suffix, seeds):
    """{entrant: dict(R_B, R_P, evaluated)} over the given seeds, in their order, from the scores of the triplets whose
    base member is <prefix><seed>_base_<suffix>."""
    recs = {e: dict(R_B=[], R_P=[], evaluated=[]) for e in D.CLAIM23}
    for s in seeds:
        path = os.path.join(folder, f'{prefix}{s}_base_{suffix}.json')
        rows = {}
        if os.path.exists(path):
            with open(path) as fh:
                rows = {r['tool']: r for r in json.load(fh)['entrants']}
        for e in D.CLAIM23:
            r = rows.get(e, {})
            ok = r.get('R_P') is not None and r.get('R_B') is not None and \
                r.get('coverage_all', min(r.get('coverage_members') or [0])) >= 0.5
            recs[e]['R_B'].append(r.get('R_B'))
            recs[e]['R_P'].append(r.get('R_P'))
            recs[e]['evaluated'].append(bool(ok))
    return recs


def main(argv):
    scores = argv[argv.index('--scores') + 1]
    wf = seeds_of(argv[argv.index('--wf-seeds') + 1])
    diff = seeds_of(argv[argv.index('--diff-seeds') + 1]) if '--diff-seeds' in argv else []
    out = argv[argv.index('--out') + 1] if '--out' in argv else os.path.join(ROOT, 'results', 'benchmark', 'staged')
    os.makedirs(out, exist_ok=True)
    hidden = records(scores, 'wf_M100_K3_r', 's000', wf)
    chk = D.claim3_check(hidden, len(wf))
    beside = {}
    if diff:
        dr = records(scores, 'diff_K2_r', 'v000', diff)
        k = sum(D.at_least_two_thirds(sum(r['evaluated']), len(diff)) for r in dr.values())
        for e, r in dr.items():
            ev = np.asarray(r['evaluated'], bool)
            if D.at_least_two_thirds(int(ev.sum()), len(diff)):
                d = (np.array(r['R_P'], float) - np.array(r['R_B'], float))[ev]
                beside[e] = D.check_state(d, k)
            else:
                beside[e] = dict(n=int(ev.sum()), state='not evaluable')
    res = dict(rule='PROTOCOL.md, section 9.3: bounded if the 90% t interval of the mean of R_P - R_B lies within +-0.1; '
                    'departs if |d| - t SE is above 0.1, t two-sided at 0.05 over the number of entrants the check '
                    'covers; passes with at least one bounded and none departing',
               wright_fisher_seeds=[wf[0], wf[-1]], seeds=len(wf), check=chk, records=hidden,
               diffusion_seeds=[diff[0], diff[-1]] if diff else None, diffusion_beside=beside)
    with open(os.path.join(out, 'check_hidden.json'), 'w') as fh:
        json.dump(res, fh, indent=1, default=float)
    md = ['# Claim 3\'s check at the hidden level', '',
          f'Wright-Fisher at s = 0, seeds {wf[0]}-{wf[-1]} ({len(wf)}); the decision code\'s check '
          '(`benchmark/decide.py`, claim3_check; PROTOCOL.md, section 9.3).', '',
          '| Entrant | Seeds evaluated | Mean of R_P - R_B | SE | 90% interval | State |', '|---|---|---|---|---|---|']
    for e in D.CLAIM23:
        s = chk['states'].get(e)
        n = sum(hidden[e]['evaluated'])
        md.append(f'| {e} | {n} of {len(wf)} | ' + (f"{s['mean']:+.3f} | {s['se']:.3f} | "
                                                     f"[{s['ci90'][0]:+.3f}, {s['ci90'][1]:+.3f}] | {s['state']} |"
                                                     if s else '- | - | - | not evaluable |'))
    md += ['', f"The check covers {chk['k']} entrants (t two-sided at 0.05/{chk['k']}). Bounded: "
               f"{', '.join(chk['bounded']) or 'none'}. Departing: {', '.join(chk['departs']) or 'none'}. "
               f"The check {'passes' if chk['passes'] else 'does not pass'}."]
    if diff:
        md += ['', f'Beside it, conditioning nothing: the diffusion at v = 0, seeds {diff[0]}-{diff[-1]}.', '',
               '| Entrant | Seeds evaluated | Mean of R_P - R_B | 90% interval |', '|---|---|---|---|']
        for e in D.CLAIM23:
            s = beside[e]
            md.append(f"| {e} | {s['n']} of {len(diff)} | " + (f"{s['mean']:+.3f} | [{s['ci90'][0]:+.3f}, "
                                                                 f"{s['ci90'][1]:+.3f}] |" if 'mean' in s else
                                                                 '- | not evaluable |'))
    with open(os.path.join(out, 'check_hidden.md'), 'w') as fh:
        fh.write('\n'.join(md) + '\n')
    print('\n'.join(md))


if __name__ == '__main__':
    main(sys.argv[1:])
