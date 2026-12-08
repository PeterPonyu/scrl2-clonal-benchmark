"""Round 8: run CellRank's documented CytoTRACE path on the five eligible cohorts (12,000-cell inputs), then score.

Post hoc, outside the protocol; plan in results/benchmark/beside/round8/cytotrace_doc/PLAN.md. Caps as in round 7
(30 minutes, 32 GiB, eight cores per run). Scoring reuses round7/score_part1.py's helpers on open clones only.
"""
import json
import os
import sys
import time

import numpy as np

ROOT = '.'
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(ROOT, 'benchmark', 'beside', 'round7'))
import exec_helper as EX  # noqa: E402

OUT = os.path.join(ROOT, 'results', 'benchmark', 'beside', 'round8', 'cytotrace_doc')
RUNS_DIR = os.path.join(OUT, 'runs')
RUNS_TSV = os.path.join(OUT, 'RUNS.tsv')
PY = os.path.join(ROOT, 'env', 'bench-cellrank-ctk', 'bin', 'python')
VARIANT = 'cellrank_cytotrace_cellmapper'
COHORTS = (('C2', 'cytokine', 'mouse'), ('C3', 'ctm_lsk', 'mouse'), ('C4', 'ctm_iep', 'mouse'),
           ('C5', 'crest', 'mouse'), ('C8', 'cordblood', 'human'))


def run(cores):
    for cid, name, _ in COHORTS:
        inp = os.path.join(ROOT, 'results', 'benchmark', 'confirm', 'inputs', f'{cid}_12000')
        env = os.environ.copy()
        for k in ('BENCH_SEED', 'BENCH_SETTING'):
            env.pop(k, None)
        env.update(BENCH_DATASET=name, BENCH_INPUTS_DIR=inp, BENCH_OUT=os.path.join(RUNS_DIR, cid))
        cmd = [PY, '-I', os.path.join(HERE, 'run_cytotrace_cellmapper.py'), '--cohort', cid, '--variant', VARIANT]
        EX.run_pinned(cmd, os.path.join(RUNS_DIR, cid, VARIANT), RUNS_TSV, cid, VARIANT, cwd=ROOT, env=env,
                      cores=cores, threads=8, time_limit_s=1800, mem_cap_gib=32, cuda_visible_devices='')


def _ci(c):
    return None if c is None else [float(x) if x is not None and np.isfinite(x) else None for x in c]


def score():
    sys.path.insert(0, os.path.join(ROOT, 'benchmark', 'confirm'))
    sys.path.insert(0, os.path.join(ROOT, 'benchmark', 'beside'))
    import common as C
    import score as SC
    import score_part1 as P1
    SC.confirmation_guard('round8.cytotrace_doc')
    proxies = json.load(open(os.path.join(ROOT, 'results/benchmark/beside/round7/growth/analysis.json')))['cohorts']
    out = dict(generated=time.strftime('%Y-%m-%d %H:%M:%S'), post_hoc_outside_protocol=True, variant=VARIANT,
               reading_rule=('Rescue iff the 95% clone-bootstrap interval lies above 0 where the stored CellRank '
                             'default did not; reported beside the panels.'),
               cohorts={})
    for cid, name, _ in COHORTS:
        ctx = C.setup(cid, SC.PRIMARY)
        obs = SC.read_obs(ctx['inputs'])
        assert not (obs['scored'].to_numpy() & obs['set_aside'].to_numpy()).any(), f'{cid}: RESERVED CLONE BREACH'
        acc, snap, t = ctx['acc'], ctx['snap'], ctx['t']
        froz = C.frozen(cid)['min2']
        pairs, P_def = {}, {}
        for ent in SC.ENTRANTS:
            ch = SC.shares_at(ctx['inputs'], ctx['timed'], ent, t['rows'], t['ends'])
            row = acc.score(ch['P']) if ch['P'] is not None else None
            C.check_skill(f'{cid}/{ent}', None if row is None else float(row['skill']),
                          (froz['entrants'][ent].get('row') or {}).get('skill'))
            if row is not None and np.isfinite(row['skill']):
                pairs[ent] = (float(row['skill']), P1.boot_skill_draws(acc, row))
                P_def[ent] = (ch['P'], row)
        base_med, base_ci = P1.panel_median(pairs)
        vdir = os.path.join(RUNS_DIR, cid, VARIANT)
        st = json.load(open(os.path.join(vdir, 'run_status.json')))
        sm = json.load(open(os.path.join(vdir, 'summary.json'))) if os.path.exists(os.path.join(vdir, 'summary.json')) else {}
        rec = dict(dataset=name, verdict=st.get('verdict'), elapsed=st.get('elapsed'), max_rss_kb=st.get('max_rss_kb'),
                   all_available_default=dict(n_entrants=len(pairs), median=base_med, ci95=base_ci),
                   default=dict(skill=P_def['cellrank'][1]['skill'] if 'cellrank' in P_def else None,
                                ci95=None if 'cellrank' not in P_def else _ci(P_def['cellrank'][1]['skill_ci95'])),
                   proxies={k: dict(skill=proxies[cid]['variants'][k]['skill'], ci95=proxies[cid]['variants'][k]['skill_ci95'])
                            for k in ('cellrank_cytotrace_knn15', 'cellrank_cytotrace_X')},
                   settings=sm.get('settings'))
        Pv = P1.load_shares_at_rows(os.path.join(vdir, 'shares.npz'), snap, t['rows'], t['ends']) if st.get('verdict') == 'finished' else None
        row = acc.score(Pv) if Pv is not None else None
        if row is None or not np.isfinite(row['skill']):
            rec.update(skill=None, ci95=None, rescues=False, coverage=None if row is None else float(row['coverage']))
        else:
            ci = _ci(row['skill_ci95'])
            d_ci = rec['default']['ci95']
            rp = dict(pairs)
            rp['cellrank'] = (float(row['skill']), P1.boot_skill_draws(acc, row))
            m, mci = P1.panel_median(rp)
            rec.update(skill=float(row['skill']), ci95=ci, coverage=float(row['coverage']),
                       rescues=bool(P1.ci_above_zero(ci) and not P1.ci_above_zero(d_ci)),
                       delta_vs_default=C.paired_difference(acc, Pv, P_def['cellrank'][0]) if 'cellrank' in P_def else None,
                       panel_median_if_replaced=dict(median=m, ci95=mci))
        out['cohorts'][cid] = rec
    C.write_json(os.path.join(OUT, 'analysis.json'), out)
    for cid, r in out['cohorts'].items():
        print(cid, r['verdict'], 'skill', r['skill'], r['ci95'], 'rescues', r['rescues'], 'default', r['default']['skill'],
              'median->', (r.get('panel_median_if_replaced') or {}).get('median'), 'base', r['all_available_default']['median'])


if __name__ == '__main__':
    if 'score' not in sys.argv:
        run(sys.argv[1] if len(sys.argv) > 1 else '0-7')
    score()
