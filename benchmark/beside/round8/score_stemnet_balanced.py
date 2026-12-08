"""Round 8, beside claim 3 (post hoc; results/benchmark/beside/round8/stemnet_balanced/PLAN.md): STEMNET with balanced
classes on claim 3's calibrated triplets, against the frozen default.

Each triplet is read with benchmark/stagec/score_triplet.py's own definitions (its Member class: the progenitors, the
true probability x of fate 0) and the confirmation scorer's rule-1 reading (score.shares_at), as score_triplet reads an
entrant. Over the progenitors covered in all three members:
  R_P = mean(p_changed - p_base) / mean(x_changed - x_base),  R_B = mean(p_thinned - p_base) / mean(x_changed - x_base)
A seed is evaluated where R_P and R_B are defined and those cells are at least half of the progenitors
(simulations.claim3's rule), and decide.claim3_entrant summarises each variant over the 45 seeds of a generator.

Checks first (a difference stops it):
- the default STEMNET's R_P, R_B and coverage, recomputed here from the frozen runs (results/benchmark/staged/runs/
  <member>/stemnet/), equal the frozen triplet scores (results/benchmark/staged/scores/calibrated/<base>.json) to 1e-9,
  and its family summaries equal the decision's (claim3/verdict/per_family/<generator>/stemnet) to 1e-9;
- the runner without weights (stemnet_none, seeds 1001-1010 of both generators, 60 members) gives the frozen
  shares.csv to 1e-9.

  env/matrix/bin/python -I benchmark/beside/round8/score_stemnet_balanced.py
Writes results/benchmark/beside/round8/stemnet_balanced/{analysis.json, per_seed.tsv, REPORT.md}.
"""
import csv
import json
import os
import sys
import time

import numpy as np
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'benchmark', 'stagec'))
import score_triplet as ST  # noqa: E402  (puts benchmark/, stageb/ and confirm/ on the path)
import decide as DEC  # noqa: E402
SC = ST.SC

SIMS = os.path.join(ROOT, 'results', 'benchmark', 'staged', 'sims')
FROZEN_RUNS = os.path.join(ROOT, 'results', 'benchmark', 'staged', 'runs')
FROZEN_SCORES = os.path.join(ROOT, 'results', 'benchmark', 'staged', 'scores', 'calibrated')
DECISION = os.path.join(ROOT, 'results', 'benchmark', 'confirm', 'decision.json')
OUT = os.path.join(ROOT, 'results', 'benchmark', 'beside', 'round8', 'stemnet_balanced')
SEEDS = range(1001, 1046)
CHECK_SEEDS = range(1001, 1011)
TOL = 1e-9
GENERATORS = dict(wf=('wf', 'wf_M100_K3_r{seed}_{m}_s039'), lineagesim=('lineagesim', 'ls_r{seed}_{m}_b040'))
VARIANTS = dict(default=(FROZEN_RUNS, 'stemnet'), balanced=(os.path.join(OUT, 'runs'), 'stemnet_balanced'),
                none=(os.path.join(OUT, 'runs'), 'stemnet_none'))


class Mismatch(RuntimeError):
    pass


def member_shares(M, root, name, rows):
    """score_triplet.Member.shares with the runs' folder given: rule 1 (score.shares_at) at the member's rows."""
    runs = os.path.join(root, M.name)
    if not os.path.isdir(os.path.join(runs, name)):
        return None, 'no run'
    rows = np.asarray(rows, int)
    ch = SC.shares_at(M.folder, runs, name, SC.Snapshot(M.folder).full_cell[rows], M.ends)
    if ch['P'] is None:
        return None, ch['verdict']
    P = np.full((M.n, len(M.ends)), np.nan)
    P[rows] = ch['P']
    return P, ch['run']


def triplet(members, root, name):
    """score_triplet.main's entrant record for one variant."""
    B, C, H = members
    keys = [k for k in B.early if k in C.key and k in H.key]
    rb, rc, rt = (np.array([M.key[k] for k in keys]) for M in (B, C, H))
    x_b, x_c = B.z['p_true'][rb, ST.FATE], C.z['p_true'][rc, ST.FATE]
    (Pb, nb), (Pc, nc), (Pt, nt) = (member_shares(M, root, name, r) for M, r in ((B, rb), (C, rc), (H, rt)))
    rec = dict(runs=[nb, nc, nt], progenitors=len(keys))
    if Pb is None or Pc is None or Pt is None:
        return rec
    pb, pc, pt = Pb[rb, ST.FATE], Pc[rc, ST.FATE], Pt[rt, ST.FATE]
    fb = np.all(np.isfinite(Pb[rb]), 1)
    if fb.sum() > 2:
        rec['base_corr_truth'] = float(np.corrcoef(pb[fb], x_b[fb])[0, 1]) if np.std(pb[fb]) > 0 else None
        rec['base_mean_share'] = [float(v) for v in Pb[rb][fb].mean(0)]
        rec['base_mean_truth'] = [float(v) for v in B.z['p_true'][rb][fb].mean(0)]
    cov = np.isfinite(pb) & np.isfinite(pc) & np.isfinite(pt)
    den = float((x_c[cov] - x_b[cov]).mean()) if cov.any() else 0.0
    ok = cov.any() and den != 0.0
    rec.update(coverage_all=float(cov.mean()), true_change_covered=den if cov.any() else None,
               R_P=float((pc[cov] - pb[cov]).mean() / den) if ok else None,
               R_B=float((pt[cov] - pb[cov]).mean() / den) if ok else None,
               mean_share_change_thinned=float((pt[cov] - pb[cov]).mean()) if cov.any() else None,
               mean_share_change_changed=float((pc[cov] - pb[cov]).mean()) if cov.any() else None)
    rec['evaluated'] = bool(rec['R_P'] is not None and rec['R_B'] is not None and rec['coverage_all'] >= 0.5)
    return rec


def lambdas(root, name, member):
    path = os.path.join(root, member, name, 'summary.json')
    if not os.path.exists(path):
        return None
    with open(path) as fh:
        s = json.load(fh)
    return dict(lambda_1se=s.get('lambda_1se'), lambda_min=s.get('lambda_min'), end_cells=s.get('end_cells'))


def read_csv_shares(path):
    with open(path, newline='') as fh:
        rows = list(csv.DictReader(fh))
    cols = [c for c in rows[0] if c != 'cell']
    return [int(r['cell']) for r in rows], cols, np.array([[float(r[c]) for c in cols] for r in rows])


def t_ci(d):
    d = np.asarray(d, float)
    if len(d) < 2:
        return None
    h = stats.t.ppf(0.975, len(d) - 1) * d.std(ddof=1) / np.sqrt(len(d))
    return [float(d.mean() - h), float(d.mean() + h)]


def run_records():
    """Every run's record: verdicts by variant, and the wall times."""
    out = {}
    for member in sorted(os.listdir(os.path.join(OUT, 'runs'))):
        for name in ('stemnet_balanced', 'stemnet_none'):
            path = os.path.join(OUT, 'runs', member, name, 'run_status.json')
            if os.path.exists(path):
                with open(path) as fh:
                    st = json.load(fh)
                rec = out.setdefault(name, dict(runs=0, verdicts={}))
                rec['runs'] += 1
                rec['verdicts'][st['verdict']] = rec['verdicts'].get(st['verdict'], 0) + 1
    return out


def report(res):
    G = dict(wf='Wright-Fisher', lineagesim='LineageSim')
    md = ['# Round 8: STEMNET with balanced classes on claim 3\'s triplets (post hoc; concern 10)', '',
          f'Generated {res["generated"]} by `benchmark/beside/round8/score_stemnet_balanced.py` from the runs under '
          '`runs/`; record in `analysis.json`, per seed in `per_seed.tsv`; plan in `PLAN.md`; driver log in '
          '`driver.log`. Post hoc, beside claim 3, simulated data only: claim 3, its runs and the decision are '
          'unchanged.', '',
          '## What ran', '',
          '- `benchmark/beside/round8/run_stemnet_balanced.R`: runSTEMNET\'s calls (glmnet and cv.glmnet, multinomial, '
          'alpha 0.1, type.measure "class", prediction at lambda.1se) after the entrant runner\'s set.seed(1234), on '
          'the entrant runner\'s inputs, with glmnet\'s observation weights w_i = n_end / (K n_class(i)) in both calls '
          '(each end\'s weights sum to n_end / K); `BENCH_WEIGHTS=none` makes the same calls without weights. Laptop '
          'cores 14-15, one R process per core.',
          '- Runs: ' + '; '.join(f"{k}: {v['runs']} ({', '.join(f'{n} {x}' for x, n in v['verdicts'].items())})"
                                 for k, v in res['runs'].items()) + '.', '',
          '## Checks', '']
    for k, v in res['checks'].items():
        md.append(f'- {k}: {v}')
    md += ['', '## Claim 3\'s summaries, default against balanced', '',
           'decide.claim3_entrant over the 45 seeds of each generator at the calibrated level (seeds 1001-1045). '
           'Steady: mean |R_B| at most 0.2; responsive: mean R_P at least 0.5. p_out, p_in: the claim\'s one-sided '
           'tests as decide computes them (p_in is 1 unless every evaluated seed has abs(R_B) <= 0.2); a post hoc '
           'variant enters no Holm family, so no verdict is read from them. Level: the base member\'s correlation '
           'with the true probability of fate 0 and its mean share per fate over the progenitors (truth beside).', '',
           '| Generator | Variant | Seeds evaluated | Mean abs(R_B) | Mean R_P | Every seed abs(R_B) <= 0.2 | p_out (outside '
           'by) | p_in | Corr. with truth | Mean share per fate (truth) |', '|---|---|---|---|---|---|---|---|---|---|']
    for g, r in res['generators'].items():
        for v in ('default', 'balanced', 'none'):
            s = r['variants'].get(v)
            if not s:
                continue
            sh = ', '.join(f'{a:.3f}' for a in s.get('base_mean_share', []))
            tr = ', '.join(f'{a:.3f}' for a in s.get('base_mean_truth', []))
            md.append(f"| {G[g]} | {v}{' (seeds 1001-1010)' if v == 'none' else ''} | {s.get('evaluated')} of "
                      f"{s.get('seeds')} | {s.get('mean_abs_R_B', float('nan')):.3f} | "
                      f"{s.get('mean_R_P', float('nan')):.3f} | {'yes' if s.get('every_seed_steady') else 'no'} | "
                      f"{s.get('p_out', float('nan')):.2g} ({str(s.get('outside_by', '—')).replace('|R_B|', 'abs(R_B)')}) | "
                      f"{s.get('p_in', float('nan')):.2g} | "
                      f"{s.get('base_corr_truth_mean', float('nan')):.4f} | {sh} ({tr}) |")
    md += ['', '## Paired, seed by seed (balanced minus default; seeds evaluated in both)', '',
           '| Generator | Seeds | abs(R_B), difference (95% CI) | Seeds with abs(R_B) lower | R_P, difference (95% CI) | '
           'lambda.1se, balanced (median, range) |', '|---|---|---|---|---|---|']
    for g, r in res['generators'].items():
        d, lam = r['paired_balanced_minus_default'], r['lambda_1se']
        ci_b = d['abs_R_B_ci95'] or [float('nan')] * 2
        ci_p = d['R_P_ci95'] or [float('nan')] * 2
        rng = lam['balanced_range'] or [float('nan')] * 2
        md.append(f"| {G[g]} | {d['seeds']} | {d['abs_R_B']:+.3f} ({ci_b[0]:+.3f} to {ci_b[1]:+.3f}) | "
                  f"{d['seeds_abs_R_B_lower']} of {d['seeds']} | {d['R_P']:+.3f} ({ci_p[0]:+.3f} to {ci_p[1]:+.3f}) | "
                  f"{lam['balanced_median']:.3g} ({rng[0]:.3g} to {rng[1]:.3g}) |")
    md += ['', '## Reading (descriptive, in the plan\'s terms)', '']
    for g, r in res['generators'].items():
        b = r['variants']['balanced']
        steady, resp = r['balanced_steady'], r['balanced_responsive']
        if steady and resp:
            what = 'steady and responsive: class priors carried the thinning response here'
        elif not steady and b['mean_abs_R_B'] < r['variants']['default']['mean_abs_R_B']:
            what = 'mean abs(R_B) lower than the default\'s but above 0.2: weighting the classes does not remove the response'
        elif not steady:
            what = 'mean abs(R_B) not lower than the default\'s: weighting the classes does not remove the response'
        else:
            what = 'steady but not responsive: the response to thinning fell with the response to the change'
        md.append(f"- {G[g]}: balanced STEMNET mean abs(R_B) {b['mean_abs_R_B']:.3f}, mean R_P {b['mean_R_P']:.3f} "
                  f"({'steady' if steady else 'not steady'}, {'responsive' if resp else 'not responsive'}); {what}.")
    md.append('- By the claim\'s own test, which needs abs(R_B) <= 0.2 on every evaluated seed to place an entrant inside, '
              'balanced STEMNET would be inside in neither generator: abs(R_B) exceeded 0.2 on ' + ' and '.join(
                  f"{r['variants']['balanced']['seeds_abs_R_B_above_0_2']} of {r['variants']['balanced']['evaluated']} "
                  f"seeds in {G[g]}" for g, r in res['generators'].items()) + '.')
    md.append('- No verdict changes.')
    return '\n'.join(md) + '\n'


def main():
    with open(DECISION) as fh:
        frozen_family = json.load(fh)['without_watermelon']['claim3']['verdict']['per_family']
    res = dict(generated=time.strftime('%Y-%m-%d %H:%M:%S'), post_hoc=True,
               note='simulated data only; claim 3, its runs and the decision unchanged', checks={}, generators={})
    rows_out = []
    for g, (sub, pattern) in GENERATORS.items():
        per = {v: dict(seed=[], R_B=[], R_P=[], evaluated=[]) for v in VARIANTS}
        level = {v: dict(corr=[], share=[], truth=[]) for v in VARIANTS}
        lam = dict(balanced=[], none=[])
        repro = []
        for seed in SEEDS:
            names = [pattern.format(seed=seed, m=m) for m in ('base', 'changed', 'thinned')]
            members = [ST.Member(os.path.join(SIMS, sub, n)) for n in names]
            recs = {}
            for v, (root, name) in VARIANTS.items():
                if v == 'none' and seed not in CHECK_SEEDS:
                    continue
                recs[v] = r = triplet(members, root, name)
                per[v]['seed'].append(seed)
                per[v]['R_B'].append(r['R_B'] if r.get('R_B') is not None else np.nan)
                per[v]['R_P'].append(r['R_P'] if r.get('R_P') is not None else np.nan)
                per[v]['evaluated'].append(bool(r.get('evaluated')))
                if 'base_corr_truth' in r:
                    level[v]['corr'].append(r['base_corr_truth'])
                    level[v]['share'].append(r['base_mean_share'])
                    level[v]['truth'].append(r['base_mean_truth'])
            # check 1: the default against the frozen triplet score
            with open(os.path.join(FROZEN_SCORES, f'{names[0]}.json')) as fh:
                fz = next(e for e in json.load(fh)['entrants'] if e['tool'] == 'stemnet')
            for k in ('R_P', 'R_B', 'coverage_all'):
                a, b = recs['default'].get(k), fz.get(k)
                if (a is None) != (b is None) or (a is not None and abs(a - b) > TOL):
                    raise Mismatch(f'{names[0]} default STEMNET {k}: rebuilt {a!r}, frozen {b!r}')
            # check 2: the runner without weights against the frozen shares
            if seed in CHECK_SEEDS:
                for n in names:
                    c1, f1, A = read_csv_shares(os.path.join(OUT, 'runs', n, 'stemnet_none', 'shares.csv'))
                    c2, f2, Bf = read_csv_shares(os.path.join(FROZEN_RUNS, n, 'stemnet', 'shares.csv'))
                    if c1 != c2 or f1 != f2 or A.shape != Bf.shape:
                        raise Mismatch(f'{n}: the runner without weights wrote other cells or fates than the frozen')
                    d = float(np.max(np.abs(A - Bf)))
                    if d > TOL:
                        raise Mismatch(f'{n}: the runner without weights differs from the frozen shares by {d}')
                    repro.append(d)
                    lv = lambdas(os.path.join(OUT, 'runs'), 'stemnet_none', n)
                    if lv:
                        lam['none'].append(lv['lambda_1se'])
            for n in names:
                lv = lambdas(os.path.join(OUT, 'runs'), 'stemnet_balanced', n)
                if lv:
                    lam['balanced'].append(lv['lambda_1se'])
            for v, r in recs.items():
                rows_out.append(dict(generator=g, seed=seed, variant=v, evaluated=r.get('evaluated'),
                                     coverage_all=r.get('coverage_all'), R_P=r.get('R_P'), R_B=r.get('R_B'),
                                     base_corr_truth=r.get('base_corr_truth'), runs='|'.join(map(str, r['runs']))))
        summ = {}
        for v in VARIANTS:
            n_seeds = len(per[v]['seed'])
            if not n_seeds:
                continue
            summ[v] = DEC.claim3_entrant(per[v]['R_B'], per[v]['R_P'], per[v]['evaluated'], n_seeds)
            summ[v]['seeds_scored'] = per[v]['seed'][0], per[v]['seed'][-1]
            ev = np.array(per[v]['evaluated'], bool)
            rb, rp = np.abs(np.array(per[v]['R_B'], float))[ev], np.array(per[v]['R_P'], float)[ev]
            summ[v].update(seeds_abs_R_B_above_0_2=int(np.sum(rb > DEC.B_MAX)), seeds_R_P_below_0_5=int(np.sum(rp < DEC.P_MIN)),
                           median_abs_R_B=float(np.median(rb)) if ev.any() else None,
                           median_R_P=float(np.median(rp)) if ev.any() else None)
            if level[v]['corr']:
                summ[v]['base_corr_truth_mean'] = float(np.mean(level[v]['corr']))
                summ[v]['base_mean_share'] = [float(x) for x in np.mean(level[v]['share'], 0)]
                summ[v]['base_mean_truth'] = [float(x) for x in np.mean(level[v]['truth'], 0)]
        # check 1, its family summary against the decision
        fz = frozen_family[g]['stemnet']
        for k in ('mean_abs_R_B', 'mean_R_P'):
            if abs(summ['default'][k] - fz[k]) > TOL:
                raise Mismatch(f'{g}: the default STEMNET {k} rebuilt {summ["default"][k]!r}, decision {fz[k]!r}')
        # paired: balanced against default, seed by seed, where both are evaluated
        d = per['default']
        b = per['balanced']
        both = [i for i in range(len(SEEDS)) if d['evaluated'][i] and b['evaluated'][i]]
        dRB = [abs(b['R_B'][i]) - abs(d['R_B'][i]) for i in both]
        dRP = [b['R_P'][i] - d['R_P'][i] for i in both]
        res['generators'][g] = dict(
            variants=summ,
            paired_balanced_minus_default=dict(seeds=len(both), abs_R_B=float(np.mean(dRB)), abs_R_B_ci95=t_ci(dRB),
                                               R_P=float(np.mean(dRP)), R_P_ci95=t_ci(dRP),
                                               seeds_abs_R_B_lower=int(np.sum(np.array(dRB) < 0))),
            balanced_steady=bool(summ['balanced'].get('mean_abs_R_B', np.inf) <= DEC.B_MAX),
            balanced_responsive=bool(summ['balanced'].get('mean_R_P', -np.inf) >= DEC.P_MIN),
            lambda_1se=dict(balanced_median=float(np.median(lam['balanced'])) if lam['balanced'] else None,
                            balanced_range=[float(min(lam['balanced'])), float(max(lam['balanced']))]
                            if lam['balanced'] else None,
                            none_median=float(np.median(lam['none'])) if lam['none'] else None))
        res['checks'][f'{g}_default_against_frozen_triplets'] = f'{len(SEEDS)} seeds equal to {TOL:g}'
        res['checks'][f'{g}_default_family_against_decision'] = {k: summ['default'][k]
                                                                 for k in ('mean_abs_R_B', 'mean_R_P')}
        res['checks'][f'{g}_none_reproduces_frozen_shares'] = dict(members=len(repro),
                                                                   max_abs_difference=max(repro) if repro else None)
    with open(os.path.join(OUT, 'per_seed.tsv'), 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows_out[0]), delimiter='\t')
        w.writeheader()
        w.writerows(rows_out)
    res['runs'] = run_records()
    with open(os.path.join(OUT, 'analysis.json'), 'w') as fh:
        json.dump(res, fh, indent=1, default=lambda x: x.item() if hasattr(x, 'item') else str(x))
    with open(os.path.join(OUT, 'REPORT.md'), 'w') as fh:
        fh.write(report(res))
    for g, r in res['generators'].items():
        for v, s in r['variants'].items():
            print(f"{g:10s} {v:9s} evaluated {s.get('evaluated')}/{s.get('seeds')}  mean|R_B| "
                  f"{s.get('mean_abs_R_B', float('nan')):.4f}  mean R_P {s.get('mean_R_P', float('nan')):.4f}  "
                  f"corr {s.get('base_corr_truth_mean', float('nan')):.3f}")
        print(f"{g:10s} paired balanced - default: {r['paired_balanced_minus_default']}")
        print(f"{g:10s} lambda: {r['lambda_1se']}")


if __name__ == '__main__':
    main()
