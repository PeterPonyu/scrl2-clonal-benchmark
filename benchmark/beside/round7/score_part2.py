"""Score A5 Part 2 (VIA 0.2.4 in env/bench-via-scipy112) on open clones only via confirm/score.py.

Reports VIA strictly BESIDE (never inside) the frozen benchmark panels.
Produces:
  - results/benchmark/beside/round7/via/analysis.json
  - results/benchmark/beside/round7/via/REPORT.md
"""
import json
import os
import sys
import time

import numpy as np

ROOT = '.'
sys.path.insert(0, os.path.join(ROOT, 'benchmark', 'confirm'))
sys.path.insert(0, os.path.join(ROOT, 'benchmark', 'beside'))
import common as C  # noqa: E402
import score as SC  # noqa: E402
import scores as S  # noqa: E402

OUT = os.path.join(ROOT, 'results', 'benchmark', 'beside', 'round7', 'via')
RUNS_DIR = os.path.join(OUT, 'runs')

COHORTS = (
    ('C2', 'cytokine'),
    ('C3', 'ctm_lsk'),
    ('C4', 'ctm_iep'),
    ('C5', 'crest'),
    ('C8', 'cordblood'),
)
VARIANTS = (
    ('via', 'VIA 0.2.4 (knn=15, matched graph size)', True),
    ('via_knn30', 'VIA 0.2.4 (knn=30, VIA default)', False),
)


def load_shares_at_rows(shares_npz_path, snap, rows, ends, key='shares'):
    if not os.path.exists(shares_npz_path):
        return None
    z = np.load(shares_npz_path, allow_pickle=True)
    if key not in z:
        return None
    fates = [str(x) for x in z['fates']]
    assert fates == list(ends), (shares_npz_path, fates, ends)
    P_all = np.asarray(z[key], dtype=float)
    pos = snap.pos(rows)
    kept = pos >= 0
    Q = np.full((len(rows), len(ends)), np.nan)
    Q[kept] = P_all[pos[kept]]
    return Q


def ci_above_zero(ci):
    return bool(ci and ci[0] is not None and np.isfinite(ci[0]) and ci[0] > 0)


def main():
    SC.confirmation_guard('round7.score_part2')
    setting = json.load(open(os.path.join(OUT, 'setting.json')))
    analysis = dict(
        generated=time.strftime('%Y-%m-%d %H:%M:%S'),
        post_hoc_outside_protocol=True,
        panel_placement='BESIDE the panels, NEVER inside them (VIA did not pass the protocol inclusion screen).',
        environment=setting.get('environment_path'),
        core_packages=setting.get('core_packages'),
        cohorts={},
    )

    for cid, name in COHORTS:
        ctx = C.setup(cid, SC.PRIMARY)
        obs = SC.read_obs(ctx['inputs'])
        assert not (obs['scored'].to_numpy() & obs['set_aside'].to_numpy()).any(), f'{cid}: RESERVED CLONE BREACH'
        acc = ctx['acc']
        snap = ctx['snap']
        t = ctx['t']
        froz = C.frozen(cid)['min2']

        # Frozen all-available panel median (unchanged; VIA is NEVER placed inside it)
        panel_skills = {}
        for ent in SC.ENTRANTS:
            fr_row = (froz['entrants'][ent].get('row') or {})
            sk = fr_row.get('skill')
            if sk is not None and np.isfinite(sk):
                panel_skills[ent] = float(sk)
        panel_med = float(np.median(list(panel_skills.values()))) if panel_skills else None
        panel_best_ent = max(panel_skills, key=panel_skills.get) if panel_skills else None
        panel_best_sk = panel_skills[panel_best_ent] if panel_best_ent else None

        crec = dict(
            dataset=name,
            scored_cells=int(len(t['rows'])),
            scored_clones=int(len(acc.ucl)),
            ends=list(t['ends']),
            frozen_panel_beside=dict(
                n_entrants=len(panel_skills),
                median=panel_med,
                best_entrant=panel_best_ent,
                best_skill=panel_best_sk,
            ),
            variants={},
        )

        for vname, label, is_primary in VARIANTS:
            # Prefer Pass 1 unless Pass 1 exceeded 30 min and Pass 2 finished
            vdir = os.path.join(RUNS_DIR, cid, vname)
            st = json.load(open(os.path.join(vdir, 'run_status.json'))) if os.path.exists(os.path.join(vdir, 'run_status.json')) else {}
            used_pass = 'pass1_30m'
            vdir4 = os.path.join(RUNS_DIR, f'{cid}_4h', vname)
            if str(st.get('verdict', '')).startswith('exceeded') and os.path.exists(os.path.join(vdir4, 'run_status.json')):
                vdir = vdir4
                st = json.load(open(os.path.join(vdir, 'run_status.json')))
                used_pass = 'pass2_4h'

            sum_p = os.path.join(vdir, 'summary.json')
            sh_p = os.path.join(vdir, 'shares.npz')
            sm = json.load(open(sum_p)) if os.path.exists(sum_p) else {}
            verdict = st.get('verdict', 'missing')
            P = load_shares_at_rows(sh_p, snap, t['rows'], t['ends'], key='shares') if verdict == 'finished' else None
            row = acc.score(P) if P is not None else None

            P_maj = load_shares_at_rows(sh_p, snap, t['rows'], t['ends'], key='shares_majority_mapping') if verdict == 'finished' else None
            row_maj = acc.score(P_maj) if P_maj is not None else None

            if row is None or not np.isfinite(row['skill']):
                vrec = dict(
                    label=label,
                    primary=is_primary,
                    pass_used=used_pass,
                    verdict=verdict,
                    skill=None,
                    skill_ci95=None,
                    above_zero=False,
                    coverage=0.0 if P is not None else None,
                    elapsed=st.get('elapsed'),
                    elapsed_s=st.get('elapsed_s'),
                    max_rss_kb=st.get('max_rss_kb'),
                    majority_mapping_skill=(None if (row_maj is None or not np.isfinite(row_maj['skill'])) else float(row_maj['skill'])),
                    majority_mapping_ci95=(None if (row_maj is None or not np.isfinite(row_maj['skill'])) else [float(x) for x in row_maj['skill_ci95']]),
                    settings=sm.get('settings'),
                )
            else:
                sk = float(row['skill'])
                ci = [float(x) if x is not None and np.isfinite(x) else None for x in row['skill_ci95']]
                vrec = dict(
                    label=label,
                    primary=is_primary,
                    pass_used=used_pass,
                    verdict=verdict,
                    skill=sk,
                    skill_ci95=ci,
                    above_zero=ci_above_zero(ci),
                    coverage=float(row['coverage']),
                    delta_vs_frozen_panel_median=(None if panel_med is None else float(sk - panel_med)),
                    elapsed=st.get('elapsed'),
                    elapsed_s=st.get('elapsed_s'),
                    max_rss_kb=st.get('max_rss_kb'),
                    majority_mapping_skill=(None if (row_maj is None or not np.isfinite(row_maj['skill'])) else float(row_maj['skill'])),
                    majority_mapping_ci95=(None if (row_maj is None or not np.isfinite(row_maj['skill'])) else [float(x) for x in row_maj['skill_ci95']]),
                    settings=sm.get('settings'),
                )
            crec['variants'][vname] = vrec
        analysis['cohorts'][cid] = crec

    C.write_json(os.path.join(OUT, 'analysis.json'), analysis)

    cp = setting.get('core_packages', {})
    lines = [
        '# A5 Part 2 Report: VIA 0.2.4 in Dedicated `scipy < 1.13` Environment (12,000-cell Frozen Inputs)',
        '',
        f"Generated: {analysis['generated']}. **Post hoc and outside the protocol.**",
        '**Panel placement:** VIA is reported **beside** the registered benchmark panels, **never inside** them. '
        'The screen environment `env/bench-via` (`scipy==1.15.3`) remains untouched.',
        '',
        '## Environment (`env/bench-via-scipy112`)',
        '',
        f"- Python: `{setting.get('python_version')}`",
        f"- Key pins: `pyVIA=={cp.get('pyVIA')}`, `scipy=={cp.get('scipy')}`, `numpy=={cp.get('numpy')}`, "
        f"`s_gd2=={cp.get('s_gd2')}`, `dask=={setting.get('all_pip_pins', {}).get('dask')}`, "
        f"`hnswlib=={cp.get('hnswlib')}`, `igraph=={cp.get('igraph')}`, `leidenalg=={cp.get('leidenalg')}`",
        '- Note on `dask`: initial install of `pyVIA==0.2.4` pulled `datashader==0.19.1`, whose `hammer_bundle` (called '
        'by `pyVIA.utils_via.make_edgebundle_viagraph` at the end of `run_VIA()`) requires `dask`. Installing `dask` '
        'with `scipy==1.12.0` and `numpy==1.26.4` locked resolved the `ImportError` with `pip check` passing.',
        f"- PyPI index used: `{setting.get('pip_index_used')}`",
        '- Full pin lock: `results/benchmark/beside/round7/via/setting.json`, `pip-freeze.txt`, `conda-explicit.txt`.',
        '',
        '## Results Beside the Frozen All-Available Panels (Open Clones, `min2`)',
        '',
        'Source files: `results/benchmark/beside/round7/via/analysis.json`, '
        '`results/benchmark/beside/round7/via/runs/<cid>/<variant>/{shares.npz,summary.json,run_status.json}`, '
        'and `results/benchmark/confirm/scores/<cid>.json`.',
        '',
        '| Cohort | Variant | Pass | Verdict | VIA skill (95% CI) | >0? | Coverage | Frozen panel median (beside) | Frozen best (beside) | Wall time | Peak RSS | Terminal mapping note |',
        '|---|---|---|---|---|---|---|---|---|---|---|---|',
    ]
    for cid, name in COHORTS:
        c = analysis['cohorts'][cid]
        fp = c['frozen_panel_beside']
        for vname, label, is_primary in VARIANTS:
            v = c['variants'][vname]
            sk_str = '—' if v['skill'] is None else f"{C.fmt(v['skill'])} ({C.fmt_ci(v['skill_ci95'])})"
            cov_str = '—' if v['coverage'] is None else f"{v['coverage']:.3f}"
            rss_str = '—' if not v['max_rss_kb'] else f"{v['max_rss_kb']/1024:.0f} MiB"
            st_s = v.get('settings') or {}
            miss = st_s.get('fates_missing_or_collided') or []
            col = st_s.get('fate_cluster_collisions') or {}
            if miss:
                mnote = f"incomplete: missing/collided={miss}; collisions={col}"
            else:
                mnote = f"all {len(c['ends'])} ends mapped ({st_s.get('n_via_clusters')} VIA clusters)"
            lines.append(
                f"| {cid} (`{name}`) | `{vname}` | {v['pass_used']} | {v['verdict']} | {sk_str} | "
                f"{'YES' if v['above_zero'] else 'no'} | {cov_str} | {C.fmt(fp['median'])} (n={fp['n_entrants']}) | "
                f"{fp['best_entrant']} ({C.fmt(fp['best_skill'])}) | {v['elapsed'] or '—'} | {rss_str} | {mnote} |"
            )

    lines += [
        '',
        '## Commands and Provenance',
        '',
        '- Environment build: `taskset -c 0-5 bash benchmark/beside/round7/build_via_env.sh` '
        '(`results/benchmark/beside/round7/via/install_bench_via_scipy112.log`).',
        '- VIA runs: `taskset -c 0-11 env/bench-main/bin/python -u benchmark/beside/round7/run_part2.py --slots 0-5,6-11` '
        '(exact PIDs, start/finish times, cores, wall times, and peak RSS in `results/benchmark/beside/round7/via/RUNS.tsv`).',
        '- Scorer: `taskset -c 0-11 env/bench-main/bin/python -I benchmark/beside/round7/score_part2.py`.',
        '',
    ]
    with open(os.path.join(OUT, 'REPORT.md'), 'w') as fh:
        fh.write('\n'.join(lines))
    print(f'Wrote {os.path.join(OUT, "analysis.json")} and {os.path.join(OUT, "REPORT.md")}', flush=True)


if __name__ == '__main__':
    main()
