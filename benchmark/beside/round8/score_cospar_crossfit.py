"""Round 8 (post hoc; results/benchmark/beside/round8/cospar_crossfit/PLAN.md): CoSpar trained on clones, cross-fitted
by clone in the reference's five folds, against the reference trained on clones.

Per cohort with all five folds finished: each fold's run (results/benchmark/beside/round8/cospar_crossfit/runs/<id>/
cospar_crossfit_f<k>/) is read through score.shares_at at the truth's rows (the scored cells at the primary minimum,
open clones only; no scored cell set aside, asserted), and its estimates must lie on that fold's held-out scored cells
(folds/<id>.json) only. The five folds together give one share per scored cell; Accuracy.score gives the skill
against the terminal-abundance floor with its 95% clone-bootstrap interval, and common.paired_difference the
difference from the reference trained on clones over the same clone draws. A cohort with a fold not finished is
reported as such and not scored.

Checks first (a difference stops it): the folds' held-out rows are the reference's folds (common.folds_of on the
truth's clones) and the reference's skill rebuilt equals the frozen score (1e-9).

  env/matrix/bin/python -I benchmark/beside/round8/score_cospar_crossfit.py
Writes results/benchmark/beside/round8/cospar_crossfit/{analysis.json, REPORT.md} and prints a table.
"""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..'))
import common as C  # noqa: E402

SC = C.SC
OUT = os.path.join(C.OUT, 'round8', 'cospar_crossfit')
COHORTS = ('C4', 'C8', 'C2', 'C3', 'C5')
REF = 'reference trained on clones'
FOLDS = 5


def brief(r):
    return None if r is None else dict(skill=float(r['skill']), skill_ci95=[float(x) for x in r['skill_ci95']],
                                       coverage=float(r['coverage']),
                                       above_zero=bool(np.isfinite(r['skill_ci95'][0]) and r['skill_ci95'][0] > 0),
                                       below_zero=bool(np.isfinite(r['skill_ci95'][1]) and r['skill_ci95'][1] < 0))


def ci_s(ci):
    return '—' if not ci or ci[0] is None else f'{ci[0]:+.3f} to {ci[1]:+.3f}'


def report(res):
    co = res['cohorts']
    done = [c for c in COHORTS if co[c]['cospar']]
    md = ['# Round 8: CoSpar as a second reference trained on clones, cross-fitted (post hoc)', '',
          f'Generated {res["generated"]} by `benchmark/beside/round8/score_cospar_crossfit.py` from the fits under '
          '`runs/`; record in `analysis.json`; plan and its amendment in `PLAN.md`; folds in `folds/`; driver log in '
          '`driver.log`. Post hoc, beside the reference trained on clones; CoSpar stays outside the panels (it reads '
          'clonal labels). Only the scored clones of the other four folds labelled cells in each fit; reserved clones '
          'were never read.', '',
          '## What ran', '',
          '- CoSpar 0.6.0 (`env/bench-cospar`, unchanged), `infer_Tmap_from_multitime_clones` with the days on which '
          'the training clones have cells as clonal time points and the last day as the later time point, every other '
          'argument at its default; `fate_map(method=\'sum\')` renormalised over the ends, kept on the held-out fold\'s '
          'scored cells only. Runner `benchmark/beside/round8/run_cospar_crossfit.py`, slots '
          '`benchmark/beside/round8/cospar_crossfit_slot.sh` (three cores, three BLAS threads, MemoryMax 10 GiB, the '
          'post hoc 8-hour limit), 25 fits.', '',
          '| Cohort | Fold | Verdict | Wall time | Peak RSS (GB) | Held-out scored cells | With an estimate |',
          '|---|---|---|---|---|---|---|']
    for c in COHORTS:
        for k, f in co[c]['folds'].items():
            rss = f.get('max_rss_kb')
            md.append(f"| {c} | {k} | {f['verdict']} | {f.get('elapsed') or '—'} | "
                      f"{'—' if rss is None else f'{rss / 1e6:.1f}'} | {f['held_out_rows']} | "
                      f"{f.get('held_out_with_estimate', '—')} |")
    md += ['', '## Checks', '',
           '- Each fold\'s held-out rows are the reference\'s fold (common.folds_of on the truth\'s clones), and each '
           'fit\'s estimates lie on its held-out rows only.',
           '- The reference trained on clones, rebuilt, equals the frozen score to 1e-9 in every cohort.', '',
           '## Skill against the terminal-abundance floor, beside the reference', '',
           'Accuracy.score at the primary minimum, open clones only; 95% clone-bootstrap intervals (2,000 draws, seed '
           '0); the difference over the same clone draws (common.paired_difference).', '',
           '| Cohort | CoSpar trained on clones (95% CI) | Coverage | Reference trained on clones (95% CI) | '
           'CoSpar − reference (95% CI) |', '|---|---|---|---|---|']
    for c in COHORTS:
        r = co[c]
        cp, ref = r['cospar'], r['reference']
        if cp is None:
            md.append(f"| {c} | not scored: {r.get('note')} | | {ref['skill']:+.3f} ({ci_s(ref['skill_ci95'])}) | |")
            continue
        d = cp['minus_reference']
        md.append(f"| {c} | {cp['skill']:+.3f} ({ci_s(cp['skill_ci95'])}) | {cp['coverage']:.3f} | "
                  f"{ref['skill']:+.3f} ({ci_s(ref['skill_ci95'])}) | {d['difference']:+.3f} ({ci_s(d['ci95'])}) |")
    above = [c for c in done if co[c]['cospar']['minus_reference']['above_zero']]
    below = [c for c in done if co[c]['cospar']['minus_reference']['below_zero']]
    md += ['', '## Reading (descriptive, in the plan\'s terms)', '',
           f'- Cohorts scored: {len(done)} of {len(COHORTS)}. CoSpar above the reference with the paired interval '
           f'above zero: {len(above)} ({", ".join(above) or "none"}); below it with the interval below zero: '
           f'{len(below)} ({", ".join(below) or "none"}); the rest include zero.',
           '- The plan\'s reading: where CoSpar exceeds the reference with an interval above zero, the reference '
           'understates what clones carry; otherwise the reference stands as the bound. No verdict changes.']
    return '\n'.join(md) + '\n'


def main():
    res = dict(generated=C.stamp(), post_hoc=True, reference_beside=True, reserved_clones_read=False,
               commit=C.commit(), cohorts={})
    for cid in COHORTS:
        with open(os.path.join(OUT, 'folds', f'{cid}.json')) as fh:
            tab = json.load(fh)
        assert tab['reserved_clones_read'] is False
        ctx = C.setup(cid, SC.PRIMARY)
        obs = SC.read_obs(ctx['inputs'])
        assert not (obs['scored'].to_numpy() & obs['set_aside'].to_numpy()).any()
        t, acc = ctx['t'], ctx['acc']
        fz = C.frozen(cid)['min2']
        rref = acc.score(acc.mhat)
        C.check_skill(f'{cid} {REF}', float(rref['skill']), fz['rows'][REF]['skill'])
        fold = C.folds_of(t['clone_of_row'])
        rec = dict(scored_cells=int(len(t['rows'])), reference=brief(rref), folds={})
        P = np.full((len(t['rows']), len(t['ends'])), np.nan)
        done = True
        for k in range(FOLDS):
            fd = tab['folds'][k]
            test = np.flatnonzero(fold == k)            # positions among the truth's rows
            if not np.array_equal(np.sort(np.asarray(fd['test_rows'], int)), np.sort(np.asarray(t['rows'])[test])):
                raise C.Mismatch(f'{cid} fold {k}: the held-out rows are not the reference\'s fold')
            name = f'cospar_crossfit_f{k}'
            status = os.path.join(OUT, 'runs', cid, name, 'run_status.json')
            st = json.load(open(status)) if os.path.exists(status) else {}
            try:
                A = SC.shares_at(ctx['inputs'], os.path.join(OUT, 'runs', cid), name, t['rows'], t['ends'])
            except SC.NotAResultYet as e:               # a fit still going (finding F1): the cohort waits
                A = dict(P=None, verdict=f'not a result yet ({e})')
            f = dict(verdict=A['verdict'], elapsed=st.get('elapsed'), max_rss_kb=st.get('max_rss_kb'),
                     held_out_rows=int(len(test)))
            if A['P'] is None:
                done = False
            else:
                est = np.flatnonzero(np.all(np.isfinite(A['P']), 1))
                if not np.isin(est, test).all():
                    raise C.Mismatch(f'{cid} fold {k}: estimates outside the held-out fold')
                f['held_out_with_estimate'] = int(len(est))
                P[est] = A['P'][est]
            rec['folds'][k] = f
        if done:
            rec['cospar'] = brief(acc.score(P))
            rec['cospar']['minus_reference'] = C.paired_difference(acc, P, acc.mhat)
            rec['cospar']['levels'] = C.levels(acc, P)
        else:
            rec['cospar'] = None
            rec['note'] = 'a fold without a finished run: not scored'
        res['cohorts'][cid] = rec
    C.write_json(os.path.join(OUT, 'analysis.json'), res)
    with open(os.path.join(OUT, 'REPORT.md'), 'w') as fh:
        fh.write(report(res))
    for cid, r in res['cohorts'].items():
        cp = r['cospar']
        if cp is None:
            print(cid, 'not scored:', {k: f['verdict'] for k, f in r['folds'].items()})
            continue
        d = cp['minus_reference']
        print(f"{cid}: CoSpar trained on clones {C.fmt(cp['skill'])} ({C.fmt_ci(cp['skill_ci95'])}), coverage "
              f"{cp['coverage']:.2f}; reference {C.fmt(r['reference']['skill'])} "
              f"({C.fmt_ci(r['reference']['skill_ci95'])}); difference {C.fmt(d['difference'])} "
              f"({C.fmt_ci(d['ci95'])})")


if __name__ == '__main__':
    main()
