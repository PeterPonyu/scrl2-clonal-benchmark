"""The decision code (benchmark/decide.py, `decide`: every claim's inputs to the three verdicts with their labels) run
on what it may see before the protocol is fixed (plan, sections 33 and 34): claims 1 and 2 on the two discovery datasets
(CellTag and the culture), claim 3 on the development triplets. Two datasets give estimates and no verdict; the point
is that the code runs end to end on real inputs, and what it gives on them. Sources: CellTag Jindal et al., the
culture Weinreb et al.

Inputs:
- claim 1: the paired ratios per draw at L = 12,000 cells, results/benchmark/stagec/claim1_dev/L.json
  (benchmark/stagec/claim1_dev.py; three draws of 90%, seeds 0-2, each entrant's runs by rule 1), with each entrant's
  runs on all cells in both spaces and their spreads, from which the decision code gives it a value or not; the labels
  from the simulations' development seeds, results/benchmark/stagec/claim1_dev/sims.json (L per seed, Wright-Fisher 0-5
  and LineageSim 0 and 3-5 at the calibrated level);
- claim 2: the dry run at L, results/benchmark/stagec/limit_dryrun_L12000.json (benchmark/stagec/score_limit.py; the
  primary minimum of 2 later cells), c_ref and the spread ratio over the earliest third, an entrant having a value
  where its coverage there is at least half; each entrant's run by rule 1 (its remedy where the default did not
  finish or gave no estimate); the reference condition from the reference trained on clones (the 95% interval of
  Cov(m, y) above 0);
- claim 2's simulations: none passed here (every seed undefined, over claim 2's families, correction C13); the
  development values computed since (simulations.claim2) define 1 of 6 Wright-Fisher and 2 of 4 diffusion seeds,
  so the condition is not met either way;
- claim 3: the development triplets' scores (results/benchmark/stagec/dev_triplets/scores/ and extension/scores/):
  the calibrated level in Wright-Fisher and LineageSim for the families, the hidden level in Wright-Fisher (seeds
  0-17) for the check.
Writes results/benchmark/stagec/decision_dryrun.{json,md}.
Usage  env/matrix/bin/python -I benchmark/stagec/decide_dryrun.py
"""
import glob
import json
import os
import re
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'benchmark'))
import decide as D  # noqa: E402

ST = os.path.join(ROOT, 'results', 'benchmark', 'stagec')
REMEDY = {'cellrank': 'cellrank_remedy_direct', 'palantir': 'palantir_fallback'}
DATASETS = {'celltag': 'CellTag', 'larry': 'the culture'}
SOURCES = {'celltag': 'Jindal', 'larry': 'Weinreb'}


def claim1_inputs():
    with open(os.path.join(ST, 'claim1_dev', 'L.json')) as fh:
        res = json.load(fh)
    out = {}
    for ds in DATASETS:
        ent = res[ds]['entrants']
        ratios = {t: [np.nan if v is None else v for v in d['ratio_per_draw']] for t, d in ent.items()}
        runs = {t: dict(pca=d['all_cells']['pca'] is not None, umap=d['all_cells']['umap2'] is not None,
                        spread_pca=d['spread']['pca'], spread_umap=d['spread']['umap2']) for t, d in ent.items()}
        out[ds] = (ratios, runs, [0, 1, 2])
    return out


def claim1_simulations():
    with open(os.path.join(ST, 'claim1_dev', 'sims.json')) as fh:
        res = json.load(fh)
    return {g: [np.nan if v['L'] is None else v['L'] for v in seeds.values()] for g, seeds in res['per_seed'].items()}


def claim2_inputs():
    with open(os.path.join(ST, 'limit_dryrun_L12000.json')) as fh:
        lim = json.load(fh)
    out = {}
    for ds in DATASETS:
        res = lim[f'{ds}_min2']['at_limit']['rows']
        cond = res['reference trained on clones']['c2_early_third']['cov_my_ci95'][0] > 0

        def usable(r):
            return r is not None and str(r.get('verdict', '')).startswith('finished') and \
                'no estimate' not in r['verdict'] and r.get('c2_early_third')
        c_ref, spread, used = {}, {}, {}
        for t in D.CLAIM23:
            r, name = res.get(t), t
            if not usable(r) and t in REMEDY:
                r, name = res.get(REMEDY[t]), REMEDY[t]
            if not usable(r):
                continue
            used[t] = name
            if (r.get('coverage_early_third') or 0) < 0.5:
                continue
            c_ref[t] = r['c2_early_third'].get('c_ref')
            spread[t] = r['c2_early_third'].get('sd_ratio')
        out[ds] = (c_ref, spread, cond, used)
    return out


def claim3_inputs():
    base = os.path.join(ST, 'dev_triplets')
    fam = {}
    for sub in ('scores', os.path.join('extension', 'scores')):
        for f in sorted(glob.glob(os.path.join(base, sub, '*.json'))):
            with open(f) as fh:
                d = json.load(fh)
            g = 'wf' if d['base'].startswith('wf_') else 'lineagesim' if d['base'].startswith('ls_') else 'diffusion'
            lv = 'hidden' if re.search(r'_[svb]000$', d['base']) else 'calibrated'
            for r in d['entrants']:
                if r['tool'] not in D.CLAIM23:
                    continue
                ok = (r.get('R_P') is not None and r.get('R_B') is not None and
                      r.get('coverage_all', min(r.get('coverage_members') or [0])) >= 0.5)
                rec = fam.setdefault((g, lv), {}).setdefault(r['tool'], dict(seed=[], R_B=[], R_P=[], evaluated=[]))
                rec['seed'].append(int(d['seed']))
                rec['R_B'].append(r['R_B'] if r.get('R_B') is not None else np.nan)
                rec['R_P'].append(r['R_P'] if r.get('R_P') is not None else np.nan)
                rec['evaluated'].append(bool(ok))
    return fam


def main():
    c1, c2, fam = claim1_inputs(), claim2_inputs(), claim3_inputs()
    R = ('R_B', 'R_P', 'evaluated')
    sims1 = claim1_simulations()
    cal = {f: {e: {k: r[k] for k in R} for e, r in fam.get((f, 'calibrated'), {}).items()} for f in D.FAMILIES}
    hid = {e: {k: r[k] for k in R} for e, r in fam.get(('wf', 'hidden'), {}).items()}
    n_cal = {f: len(next(iter(cal[f].values()))['R_B']) for f in D.FAMILIES}
    # claim 2's families (section 2.8: Wright-Fisher and the diffusion), their calibrated development triplets
    n2 = {f: len(next(iter(fam[(f, 'calibrated')].values()))['R_B']) if fam.get((f, 'calibrated')) else 0
          for f in D.CLAIM2_FAMILIES}
    inputs = dict(
        claim1=dict(datasets={ds: dict(source=SOURCES[ds], ratios=r, runs=rn, native=D.NOT_RUN)
                              for ds, (r, rn, _) in c1.items()},
                    simulations=sims1, seeds={f: len(v) for f, v in sims1.items()}),
        # claim 2 has no simulated values on the development seeds: every seed undefined, so its condition is not met
        claim2=dict(datasets={ds: dict(source=SOURCES[ds], c_ref=c, spread=sp, condition=bool(cond), native=D.NOT_RUN,
                                       larger=D.NOT_RUN) for ds, (c, sp, cond, _) in c2.items()},
                    simulations={f: dict(D=[None] * n2[f], E=[None] * n2[f]) for f in D.CLAIM2_FAMILIES},
                    seeds=n2),
        claim3=dict(families=cal, hidden=hid, seeds=dict(n_cal, hidden=len(next(iter(hid.values()))['R_B']))))
    res = D.decide(**inputs)
    out = dict(res, draw_seeds=[0, 1, 2], runs_used_claim2={ds: v[3] for ds, v in c2.items()},
               note='on development data only: claims 1 and 2 have two datasets and enter with p = 1; claim 2 has no '
                    'simulations on the development seeds')
    md = ['# The decision code on the discovery data and the development triplets', '',
          'All of it from `decide.decide`, which takes every claim\'s inputs and returns the three verdicts with their '
          'labels.', '']
    fmt = (lambda v: '-' if v is None else f'{v:+.3f}')
    # claim 1
    md += ['## Claim 1 (L per dataset at L = 12,000 cells; two datasets: estimates, no verdict)', '',
           '| Dataset | Median\'s entrants | No value | Draws defined | L | s_d | Eligible |',
           '|---|---|---|---|---|---|---|']
    for ds, r in res['claim1']['datasets'].items():
        sd = '-' if r['s_d'] is None else f"{r['s_d']:.3f}"
        nv = '; '.join(f'{t}: {why}' for t, why in r['no_value'].items()) or '-'
        md.append(f"| {DATASETS[ds]} | {', '.join(r['entrants']) or '-'} | {nv} | {r['defined']} of {r['draws']} | "
                  f"{fmt(r['L'])} | {sd} | {'yes' if r['eligible'] else 'no: ' + r['why_not']} |")
    sims1 = res['claim1']['simulations']
    md += ['', 'The simulations (development seeds at the calibrated level; a seed has an L with three entrants with '
           'a value): ' + '; '.join(
               (f"{D.FAMILY_NAMES[f]}: mean {v['mean']:+.3f} over the {v['n']} of {v['seeds']} seeds with an L, "
                f"one-sided p {v['p']:.2g}" if v.get('p') is not None else
                f"{D.FAMILY_NAMES[f]}: {v['n']} of {v['seeds']} seeds with an L, {v['why']}")
               for f, v in sims1.items()) + '.']
    # claim 2
    md += ['', '## Claim 2 (D and E per dataset at L, the primary minimum; two datasets: estimates, no verdict)', '',
           '| Dataset | Reference condition | Entrants with c_ref / with the spread ratio / with both | D | E | '
           'Eligible |', '|---|---|---|---|---|---|']
    for ds, r in res['claim2']['datasets'].items():
        md.append(f"| {DATASETS[ds]} | {'holds' if r['condition'] else 'fails'} | {len(r['entrants_D'])} / "
                  f"{len(r['entrants_E'])} / {len(r['entrants_both'])} | {fmt(r['D'])} | {fmt(r['E'])} | "
                  f"{'yes' if r['eligible'] else 'no: ' + r['why_not']} |")
    # claim 3
    chk, v3 = res['claim3']['check'], res['claim3']['verdict']
    md += ['', '## Claim 3 on the development triplets (Wright-Fisher seeds 0-5 and LineageSim 0 and 3-5 at the '
           'calibrated level; the check on Wright-Fisher seeds 0-17 at the hidden level)', '',
           '| Entrant | Check: d (SE), state | Wright-Fisher: p_out (by), p_in | LineageSim: p_out (by), p_in |',
           '|---|---|---|---|']
    for e in D.CLAIM23:
        s = chk['states'].get(e)
        cells = [f"{s['mean']:+.3f} ({s['se']:.3f}), {s['state']}" if s else 'not evaluable']
        for f in D.FAMILIES:
            p = v3['per_family'][f].get(e, {})
            cells.append(f"{p['p_out']:.2g} ({p['outside_by']}), {p['p_in']:.2g}" if p.get('evaluable')
                         else 'not evaluable')
        md.append(f'| {e} | ' + ' | '.join(cells) + ' |')
    md += ['', f"The check covers {chk['k']} entrants and passes: {chk['passes']} (bounded: "
               f"{', '.join(chk['bounded']) or 'none'}; departing: {', '.join(chk['departs']) or 'none'}). "
               f"E: {', '.join(v3['E'])} ({len(v3['E'])} entrants). "
               + (f"p for \"supported\": {v3['p_supported']:.2g} (Wright-Fisher {v3['family_p']['wf']:.2g}, "
                  f"LineageSim {v3['family_p']['lineagesim']:.2g}); p for \"contradicted\": "
                  f"{v3['p_contradicted']:.2g}; marked by R_P: {v3['marked_by_R_P'] or 'none'}."
                  if v3['why'] is None else v3['why'])]
    md += ['', 'Verdicts by the code (development data only; a claim without a verdict enters Holm\'s procedure with '
               'p = 1):']
    for i, (v, why, lab) in enumerate(zip(res['verdicts'], res['reasons'], res['labels'])):
        md.append(f"- Claim {i + 1}: {v}" + (f" ({why})" if why else '') + (f"; labels: {', '.join(lab)}" if lab else ''))
    notes = [('claim 1', res['claim1']['pipeline']['note']), ('claim 2', res['claim2']['pipeline']['note']),
             ('claim 2', res['claim2']['snapshot_size']['note'])]
    md += [''] + [f"{c[0].upper() + c[1:]}: {n}." for c, n in notes if n]

    def clean(o):
        if isinstance(o, dict):
            return {str(k): clean(v) for k, v in o.items()}
        if isinstance(o, (list, tuple)):
            return [clean(v) for v in o]
        if isinstance(o, np.ndarray):
            return clean(o.tolist())
        if isinstance(o, (np.floating, float)):
            return None if not np.isfinite(o) else float(o)
        if isinstance(o, (np.integer,)):
            return int(o)
        if isinstance(o, np.bool_):
            return bool(o)
        return o
    with open(os.path.join(ST, 'decision_dryrun.json'), 'w') as fh:
        json.dump(clean(out), fh, indent=1)
    with open(os.path.join(ST, 'decision_dryrun.md'), 'w') as fh:
        fh.write('\n'.join(md) + '\n')
    print('\n'.join(md))


if __name__ == '__main__':
    main()
