"""Round 8, beside the panels (post hoc; results/benchmark/beside/round8/cospar_state/PLAN.md): CoSpar's state-only
fate map on the five eligible cohorts.

Per cohort, through the confirmation scorer (benchmark/beside/common.py): score.shares_at reads the run (rule 1,
deviation 7, the F1 guard) at the truth's rows (the scored cells at the primary minimum, open clones only; no scored
cell set aside, asserted); Accuracy.score gives the noise-corrected Brier skill against the terminal-abundance floor
with its 95% clone-bootstrap interval (2,000 draws, seed 0; rows without an estimate filled with the floor, as for
every entrant). Beside it: the 'norm-sum' read-out renormalised over the ends; the paired difference against the
reference trained on clones (common.paired_difference, the same clone draws); the frozen common-eight and
all-available medians with their intervals (manuscript_benchmark/reviews/round3_2026_12_02/median_sensitivity.json),
the best entrant and the rank CoSpar would take among the entrants; VIA (results/benchmark/beside/round7/via/).

Checks first (a difference stops it): the scRL entrant's skill rebuilt from its frozen run and the reference's skill
rebuilt equal the frozen scores (results/benchmark/confirm/scores/<id>.json) to 1e-9; each entrant's point in the
median record equals its frozen skill to 1e-9, and the medians recomputed from them equal the record's.

  env/matrix/bin/python -I benchmark/beside/round8/score_cospar_state.py
Writes results/benchmark/beside/round8/cospar_state/{analysis.json, REPORT.md} and prints a table.
"""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..'))
import common as C  # noqa: E402

SC = C.SC
ROOT = C.ROOT
OUT = os.path.join(C.OUT, 'round8', 'cospar_state')
COHORTS = ('C2', 'C3', 'C4', 'C5', 'C8')
NAME = 'cospar_state'
REF = 'reference trained on clones'
MEDIANS = os.path.join(ROOT, 'manuscript_benchmark', 'reviews', 'round3_2026_12_02', 'median_sensitivity.json')
VIA = os.path.join(C.OUT, 'round7', 'via', 'analysis.json')


def at_rows(ctx, M, fates):
    """Shares stored by snapshot position (fates in the stored order), renormalised over the ends and taken at the
    truth's rows as score.shares_at takes them; NaN where the input does not keep the row or the row has no mass."""
    t = ctx['t']
    M = np.clip(np.asarray(M, float)[:, [fates.index(e) for e in t['ends']]], 0, None)
    tot = M.sum(1, keepdims=True)
    with np.errstate(invalid='ignore', divide='ignore'):
        M = np.where(tot > 0, M / tot, np.nan)
    pos = ctx['snap'].pos(t['rows'])
    kept = pos >= 0
    Q = np.full((len(t['rows']), len(t['ends'])), np.nan)
    Q[kept] = M[pos[kept]]
    return Q


def brief(r):
    return None if r is None else dict(skill=float(r['skill']), skill_ci95=[float(x) for x in r['skill_ci95']],
                                       coverage=float(r['coverage']),
                                       above_zero=bool(np.isfinite(r['skill_ci95'][0]) and r['skill_ci95'][0] > 0),
                                       below_zero=bool(np.isfinite(r['skill_ci95'][1]) and r['skill_ci95'][1] < 0))


def ci_s(ci):
    return '—' if not ci or ci[0] is None else f'{ci[0]:+.3f} to {ci[1]:+.3f}'


def sk(x):
    return '—' if x is None else f'{x:+.3f}'


def report(res):
    co = res['cohorts']
    rows = [c for c in COHORTS if co[c].get('cospar')]
    above = [c for c in rows if co[c]['cospar']['above_zero']]
    below = [c for c in rows if co[c]['cospar']['below_zero']]
    under_ref = [c for c in rows if co[c]['cospar']['minus_reference']['below_zero']]
    over_c8 = [c for c in rows if co[c]['cospar']['skill'] > co[c]['beside']['common_eight_median']]
    md = ['# Round 8: CoSpar without clonal labels, beside the panels (post hoc; concern 4.3)', '',
          f'Generated {res["generated"]} by `benchmark/beside/round8/score_cospar_state.py` from the fits under '
          '`runs/`; record in `analysis.json`; plan in `PLAN.md`; driver log in `driver.log`. Post hoc and outside the '
          'protocol: CoSpar did not enter the panels (it was screened as a reference trained on clones); like VIA, it '
          'is reported beside them, never inside them. No frozen file, input, truth or protocol value changed; no clone '
          'label was read by the fits, and reserved clones were never read.', '',
          '## What ran', '',
          '- CoSpar 0.6.0 (`env/bench-cospar`, unchanged) in its state-only mode, `infer_Tmap_from_state_info_alone` '
          'with every day but the last as initial time points and the last day as the later time point, every other '
          'argument at its default; `fate_map(method=\'sum\')` renormalised over the ends gives the shares, the default '
          '`\'norm-sum\'` read-out is scored beside. Runner `benchmark/beside/round8/run_cospar_state.py`, slots '
          '`benchmark/beside/round8/cospar_state_slot.sh` (three cores and three BLAS threads each, MemoryMax 10 GiB, '
          'the post hoc 8-hour limit).',
          '- A first attempt on C4 and C8 was stopped by hand: the runner had raised CoSpar\'s verbosity, whose '
          'convergence plot calls `plt.show()` and waited on a window. The runner was fixed (default verbosity, Agg '
          'backend), the partial outputs removed, and every fit below was made from the start (`driver.log`).', '',
          '| Cohort | Verdict | Wall time | Peak RSS (GB) | Cells before the last day | Cells with no mass on an end |',
          '|---|---|---|---|---|---|']
    for c in COHORTS:
        r = co[c]
        run, fit = r.get('run', {}), r.get('fit') or {}
        rss = run.get('max_rss_kb')
        md.append(f"| {c} | {run.get('verdict', r['verdict'])} | {run.get('elapsed', '—')} | "
                  f"{'—' if rss is None else f'{rss / 1e6:.1f}'} | {fit.get('cells_before_last_day', '—')} | "
                  f"{fit.get('cells_with_no_mass_on_any_end', '—')} |")
    md += ['', '## Checks', '',
           '- The scRL entrant\'s skill rebuilt from its frozen run and the reference trained on clones rebuilt equal '
           'the frozen scores to 1e-9 in every cohort; every entrant\'s point in the median record equals its frozen '
           'skill to 1e-9, and the common-eight and all-available medians recomputed from them equal the record\'s.',
           '- The stored shares are the renormalised \'sum\' read-out (checked to 1e-12).', '',
           '## Skill against the terminal-abundance floor', '',
           'Accuracy.score at the primary minimum, open clones only; 95% clone-bootstrap intervals (2,000 draws, seed '
           '0). Beside: the frozen panel medians (`manuscript_benchmark/reviews/round3_2026_12_02/'
           'median_sensitivity.json`), the reference trained on clones, VIA (`round7/via/`), and the rank CoSpar would '
           'take among the cohort\'s entrants.', '',
           '| Cohort | CoSpar state-only (95% CI) | \'norm-sum\' (95% CI) | Common-eight median | All-available median '
           '| Best entrant | Reference trained on clones | VIA | CoSpar − reference (95% CI) | Rank |',
           '|---|---|---|---|---|---|---|---|---|---|']
    for c in COHORTS:
        r, b = co[c], co[c]['beside']
        cp, ns = r.get('cospar'), r.get('norm_sum')
        if cp is None:
            md.append(f"| {c} | no estimate ({r['verdict']}) | | | | | | | | |")
            continue
        d = cp['minus_reference']
        md.append(f"| {c} | {sk(cp['skill'])} ({ci_s(cp['skill_ci95'])}) | {sk(ns['skill'])} "
                  f"({ci_s(ns['skill_ci95'])}) | {sk(b['common_eight_median'])} | {sk(b['all_available_median'])} | "
                  f"{b['best_entrant']} {sk(b['best_skill'])} | {sk(b['reference']['skill'])} | "
                  f"{sk(b['via']['skill'])} | {sk(d['difference'])} ({ci_s(d['ci95'])}) | "
                  f"{cp['rank_among_entrants']['rank']} of {cp['rank_among_entrants']['of']} |")
    md += ['', '## Level: mean share and truth per end (each clone once)', '']
    for c in rows:
        lv = co[c]['cospar']['levels']
        md.append(f'- {c}: ' + '; '.join(f"{e} {v['share']:.3f} vs {v['truth']:.3f}" for e, v in lv.items()))
    md += ['', '## Reading (descriptive, in the plan\'s terms)', '',
           f'- Above the floor (interval above zero): {len(above)} of {len(rows)} cohorts ({", ".join(above) or "none"}); '
           f'below it (interval below zero): {len(below)} ({", ".join(below) or "none"}); the rest include zero.',
           f'- Above the frozen common-eight median: {len(over_c8)} of {len(rows)} ({", ".join(over_c8) or "none"}).',
           f'- Below the reference trained on clones, with the paired interval below zero: {len(under_ref)} of '
           f'{len(rows)}.',
           '- No verdict changes; CoSpar stays beside the panels.']
    return '\n'.join(md) + '\n'


def main():
    with open(MEDIANS) as fh:
        med = json.load(fh)
    with open(VIA) as fh:
        via = json.load(fh)
    common8 = list(med['common_methods'])
    res = dict(generated=C.stamp(), post_hoc=True, outside_protocol=True,
               placement='beside the panels, never inside them', reserved_clones_read=False, commit=C.commit(),
               checks={}, cohorts={})
    for cid in COHORTS:
        ctx = C.setup(cid, SC.PRIMARY)
        obs = SC.read_obs(ctx['inputs'])
        assert not (obs['scored'].to_numpy() & obs['set_aside'].to_numpy()).any()
        t, acc = ctx['t'], ctx['acc']
        fz = C.frozen(cid)['min2']
        # checks: the scoring path, the reference and the median record against the frozen scores
        F = SC.shares_at(ctx['inputs'], SC.defaults_folder(cid, ctx['man']['tier']), 'scrl', t['rows'], t['ends'])
        C.check_skill(f'{cid} scrl', float(acc.score(F['P'])['skill']), fz['entrants']['scrl']['row']['skill'])
        rref = acc.score(acc.mhat)
        C.check_skill(f'{cid} {REF}', float(rref['skill']), fz['rows'][REF]['skill'])
        row = med['datasets'][cid]
        pts = row['points']
        for e, v in pts.items():
            C.check_skill(f'{cid} {e} (median record)', float(v), fz['entrants'][e]['row']['skill'])
        c8 = float(np.median([pts[m] for m in common8]))
        aa = float(np.median(list(pts.values())))
        if abs(c8 - row['common_method_median']) > 1e-12 or abs(aa - row['matched_median']) > 1e-12:
            raise C.Mismatch(f'{cid}: medians recomputed {c8}, {aa}; record {row["common_method_median"]}, '
                             f'{row["matched_median"]}')
        res['checks'][cid] = dict(scrl_rebuilt=True, reference_rebuilt=True, median_points=len(pts))
        best = max(pts, key=pts.get)
        v = via['cohorts'][cid]['variants']['via']
        rec = dict(scored_cells=int(len(t['rows'])), scored_clones=int(len(np.unique(acc.clone))),
                   beside=dict(common_eight_median=row['common_method_median'],
                               common_eight_ci95=row['common_method_clone_ci95'],
                               all_available_median=row['matched_median'], all_available_ci95=row['median_clone_ci95'],
                               entrants=row['n_methods'], best_entrant=best, best_skill=pts[best],
                               reference=brief(rref),
                               via=dict(skill=v.get('skill'), skill_ci95=v.get('skill_ci95'),
                                        coverage=v.get('coverage'))))
        runs = os.path.join(OUT, 'runs', cid)
        status = os.path.join(runs, NAME, 'run_status.json')
        if os.path.exists(status):
            with open(status) as fh:
                st = json.load(fh)
            rec['run'] = {k: st.get(k) for k in ('verdict', 'elapsed', 'max_rss_kb', 'cpus', 'threads')}
        A = SC.shares_at(ctx['inputs'], runs, NAME, t['rows'], t['ends'])
        rec['verdict'] = A['verdict']
        if A['P'] is not None:
            r = acc.score(A['P'])
            rec['cospar'] = brief(r)
            sk = rec['cospar']['skill']
            rec['cospar'].update(
                minus_reference=C.paired_difference(acc, A['P'], acc.mhat),
                minus_common_eight_median=sk - row['common_method_median'],
                minus_all_available_median=sk - row['matched_median'],
                rank_among_entrants=dict(rank=1 + sum(x > sk for x in pts.values()), of=len(pts) + 1),
                levels=C.levels(acc, A['P']))
            z = np.load(os.path.join(runs, NAME, 'shares.npz'), allow_pickle=False)
            fates = [str(f) for f in z['fates']]
            rec['norm_sum'] = brief(acc.score(at_rows(ctx, z['norm_sum'], fates)))
            same = at_rows(ctx, z['sum'], fates)
            fin = np.isfinite(A['P']) & np.isfinite(same)
            if not np.array_equal(np.isfinite(A['P']), np.isfinite(same)) or \
                    (fin.any() and np.max(np.abs(A['P'][fin] - same[fin])) > 1e-12):
                raise C.Mismatch(f'{cid}: the stored shares are not the renormalised sum read-out')
            with open(os.path.join(runs, NAME, 'summary.json')) as fh:
                sm = json.load(fh)
            rec['fit'] = {k: sm['settings'].get(k) for k in ('time_ordering', 'cells_before_last_day',
                                                             'cells_with_no_mass_on_any_end', 'cache_files_bytes')}
        res['cohorts'][cid] = rec
    C.write_json(os.path.join(OUT, 'analysis.json'), res)
    with open(os.path.join(OUT, 'REPORT.md'), 'w') as fh:
        fh.write(report(res))
    print(f"{'':4s} {'CoSpar state-only (95% CI)':34s} {'cov':>5s} {'norm-sum':>9s} {'common-8':>9s} {'all':>7s} "
          f"{'reference':>9s} {'VIA':>7s}  CoSpar - reference (95% CI)   rank")
    for cid, r in res['cohorts'].items():
        cp, b = r.get('cospar'), r['beside']
        if cp is None:
            print(f'{cid:4s} no estimate: {r["verdict"]}')
            continue
        d = cp['minus_reference']
        print(f"{cid:4s} {C.fmt(cp['skill'])} ({C.fmt_ci(cp['skill_ci95'])}) {cp['coverage']:5.2f} "
              f"{C.fmt(r['norm_sum']['skill']):>9s} {C.fmt(b['common_eight_median']):>9s} "
              f"{C.fmt(b['all_available_median']):>7s} {C.fmt(b['reference']['skill']):>9s} "
              f"{C.fmt(b['via']['skill']):>7s}  {C.fmt(d['difference'])} ({C.fmt_ci(d['ci95'])})  "
              f"{cp['rank_among_entrants']['rank']}/{cp['rank_among_entrants']['of']}")


if __name__ == '__main__':
    main()
