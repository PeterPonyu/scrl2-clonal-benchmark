"""Score A5 Part 1 variants on open clones only via benchmark/confirm/score.py.

Produces:
  - results/benchmark/beside/round7/growth/analysis.json
  - results/benchmark/beside/round7/growth/REPORT.md

Strict reserved-clone safety:
  - Calls SC.confirmation_guard('round7.score_part1')
  - Asserts not (obs['scored'] & obs['set_aside']).any() on every cohort
  - Rebuilds every stored default entrant via common.setup(cid) and verifies exact agreement
    with results/benchmark/confirm/scores/<cid>.json (atol=1e-9 via common.check_skill).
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

OUT = os.path.join(ROOT, 'results', 'benchmark', 'beside', 'round7', 'growth')
RUNS_DIR = os.path.join(OUT, 'runs')
TIMED_DIR = os.path.join(ROOT, 'results', 'benchmark', 'staged', 'timed')

COHORTS = (
    ('C2', 'cytokine', 'mouse'),
    ('C3', 'ctm_lsk', 'mouse'),
    ('C4', 'ctm_iep', 'mouse'),
    ('C5', 'crest', 'mouse'),
    ('C8', 'cordblood', 'human'),
)

# (variant_name, base_method_in_panel, label, is_primary)
VARIANTS = (
    ('moscot_growth', 'moscot', 'moscot + growth (eps=1e-3, tau=1.0)', True),
    ('moscot_growth_unbalanced', 'moscot', 'moscot + growth unbalanced (eps=1e-3, tau=0.95)', False),
    ('wot_growth', 'wot', 'WOT + growth (growth_iters=1)', True),
    ('wot_growth_gi3', 'wot', 'WOT + growth (growth_iters=3)', False),
    ('prescient_growth', 'prescient', 'PRESCIENT + growth (GPU 0)', True),
    ('cellrank_rtk_balanced', 'cellrank', 'CellRank RealTimeKernel (balanced moscot)', True),
    ('cellrank_rtk_growth', 'cellrank', 'CellRank RealTimeKernel (growth moscot)', True),
    ('cellrank_rtk_growth_unbalanced', 'cellrank', 'CellRank RealTimeKernel (growth unbalanced moscot)', False),
    ('cellrank_cytotrace_knn15', 'cellrank', 'CellRank CytoTRACE proxy (15-NN smoothed, not CellMapper)', False),
    ('cellrank_cytotrace_X', 'cellrank', 'CellRank CytoTRACE proxy (layer=X unimputed, not CellMapper)', False),
)


def boot_skill_draws(acc, row):
    _, mf = S.by_clone(acc.sf, acc.clone)
    den = mf[acc.boot].mean(1)
    num = row['_per_clone_score'][acc.boot].mean(1)
    return np.where(den > 0, 1.0 - num / np.where(den > 0, den, 1.0), np.nan)


def panel_median(boot_pairs):
    ents = sorted(boot_pairs)
    if not ents:
        return None, None
    pt = float(np.median([boot_pairs[e][0] for e in ents]))
    M = np.stack([boot_pairs[e][1] for e in ents], axis=0)
    meds = np.median(M, axis=0)
    lo, hi = S.percentile_interval(meds, 0.95, 'void')
    return pt, [None if not np.isfinite(lo) else float(lo), None if not np.isfinite(hi) else float(hi)]


def load_shares_at_rows(shares_npz_path, snap, rows, ends):
    if not os.path.exists(shares_npz_path):
        return None
    z = np.load(shares_npz_path, allow_pickle=True)
    fates = [str(x) for x in z['fates']]
    assert fates == list(ends), (shares_npz_path, fates, ends)
    P_all = np.asarray(z['shares'], dtype=float)
    pos = snap.pos(rows)
    kept = pos >= 0
    Q = np.full((len(rows), len(ends)), np.nan)
    Q[kept] = P_all[pos[kept]]
    return Q


def ci_above_zero(ci):
    return bool(ci and ci[0] is not None and np.isfinite(ci[0]) and ci[0] > 0)


def main():
    SC.confirmation_guard('round7.score_part1')
    growth_sum = json.load(open(os.path.join(OUT, 'growth_scores', 'summary.json')))

    analysis = dict(
        generated=time.strftime('%Y-%m-%d %H:%M:%S'),
        post_hoc_outside_protocol=True,
        reading_rule='Variant rescues method on cohort iff 95% clone-bootstrap CI lies strictly above 0 (ci95[0] > 0) where stored default did not.',
        pending_items=[
            dict(
                item='cellrank_cytotrace_cellmapper',
                status='PENDING',
                reason=(
                    'CellRank 2.4.0 documented CytoTRACEKernel path builds adata.layers["imputed"] via '
                    'cellmapper.CellMapper (earlier CellRank 2.x used scvelo.pp.moments). Although the frozen '
                    '12,000-cell snapshots store full expressed genes (X_expressed_stored.npz: 19,153-23,391 genes) '
                    'and knn15_connectivities.npz, neither cellmapper nor scvelo is installed in frozen env/bench-main '
                    'or env/bench-moscot, and installing unauthorized packages into frozen environments is forbidden.'
                ),
            ),
        ],
        not_run_items=[
            dict(
                item='cellrank_velocity_kernel',
                status='NOT_RUN',
                reason='No clonal confirmation dataset stores spliced and unspliced counts.',
            ),
        ],
        cohorts={},
        rescue_summary=[],
    )

    for cid, name, org in COHORTS:
        ctx = C.setup(cid, SC.PRIMARY)
        obs = SC.read_obs(ctx['inputs'])
        assert not (obs['scored'].to_numpy() & obs['set_aside'].to_numpy()).any(), f'{cid}: RESERVED CLONE BREACH'
        acc = ctx['acc']
        snap = ctx['snap']
        t = ctx['t']
        froz = C.frozen(cid)['min2']

        # Rebuild & cross-check all stored defaults in the all-available panel
        default_boot_pairs = {}
        default_P = {}
        default_meta = {}
        for ent in SC.ENTRANTS:
            ch = SC.shares_at(ctx['inputs'], ctx['timed'], ent, t['rows'], t['ends'])
            P_def = ch['P']
            row_def = acc.score(P_def) if P_def is not None else None
            fr_row = (froz['entrants'][ent].get('row') or {})
            fr_sk = fr_row.get('skill')
            rb_sk = None if row_def is None else float(row_def['skill'])
            C.check_skill(f'{cid}/{ent}', rb_sk, fr_sk)
            if row_def is not None and np.isfinite(row_def['skill']):
                default_boot_pairs[ent] = (float(row_def['skill']), boot_skill_draws(acc, row_def))
                default_P[ent] = P_def
                st_path = os.path.join(TIMED_DIR, cid, ch['run'], 'run_status.json')
                st = json.load(open(st_path)) if os.path.exists(st_path) else {}
                default_meta[ent] = dict(
                    run=ch['run'],
                    skill=float(row_def['skill']),
                    skill_ci95=[float(x) if x is not None and np.isfinite(x) else None for x in row_def['skill_ci95']],
                    above_zero=ci_above_zero(row_def['skill_ci95']),
                    coverage=float(row_def['coverage']),
                    elapsed=st.get('elapsed'),
                    max_rss_kb=st.get('max_rss_kb'),
                )

        base_med, base_med_ci = panel_median(default_boot_pairs)
        cohort_rec = dict(
            dataset=name,
            organism=org,
            scored_cells=int(len(t['rows'])),
            scored_clones=int(len(acc.ucl)),
            ends=list(t['ends']),
            growth_markers=dict(
                prolif=f"{growth_sum['cohorts'][cid]['prolif_markers_in_expressed']}/{growth_sum['cohorts'][cid]['prolif_markers_total']}",
                apop=f"{growth_sum['cohorts'][cid]['apop_markers_in_expressed']}/{growth_sum['cohorts'][cid]['apop_markers_total']}",
            ),
            all_available_default=dict(
                n_entrants=len(default_boot_pairs),
                median=base_med,
                ci95=base_med_ci,
            ),
            defaults={k: default_meta[k] for k in ('moscot', 'wot', 'prescient', 'cellrank') if k in default_meta},
            variants={},
        )

        for vname, base_ent, label, is_primary in VARIANTS:
            vdir = os.path.join(RUNS_DIR, cid, vname)
            st_p = os.path.join(vdir, 'run_status.json')
            sum_p = os.path.join(vdir, 'summary.json')
            sh_p = os.path.join(vdir, 'shares.npz')
            st = json.load(open(st_p)) if os.path.exists(st_p) else {}
            sm = json.load(open(sum_p)) if os.path.exists(sum_p) else {}
            verdict = st.get('verdict', 'missing')
            P_var = load_shares_at_rows(sh_p, snap, t['rows'], t['ends']) if verdict == 'finished' else None
            row_var = acc.score(P_var) if P_var is not None else None

            dmeta = default_meta.get(base_ent)
            if row_var is None or not np.isfinite(row_var['skill']):
                vrec = dict(
                    base_method=base_ent,
                    label=label,
                    primary=is_primary,
                    verdict=verdict,
                    skill=None,
                    skill_ci95=None,
                    above_zero=False,
                    rescues=False,
                    coverage=0.0 if P_var is not None else None,
                    elapsed=st.get('elapsed'),
                    elapsed_s=st.get('elapsed_s'),
                    max_rss_kb=st.get('max_rss_kb'),
                    default=dmeta,
                    delta_vs_default=None,
                    panel_median_if_replaced=None,
                    settings=sm.get('settings'),
                )
            else:
                sk = float(row_var['skill'])
                ci = [float(x) if x is not None and np.isfinite(x) else None for x in row_var['skill_ci95']]
                v_above = ci_above_zero(ci)
                d_above = bool(dmeta['above_zero']) if dmeta else False
                rescues = bool(v_above and not d_above)

                pdiff = C.paired_difference(acc, P_var, default_P[base_ent]) if base_ent in default_P else None
                repl_pairs = dict(default_boot_pairs)
                repl_pairs[base_ent] = (sk, boot_skill_draws(acc, row_var))
                repl_med, repl_ci = panel_median(repl_pairs)

                vrec = dict(
                    base_method=base_ent,
                    label=label,
                    primary=is_primary,
                    verdict=verdict,
                    skill=sk,
                    skill_ci95=ci,
                    above_zero=v_above,
                    rescues=rescues,
                    coverage=float(row_var['coverage']),
                    elapsed=st.get('elapsed'),
                    elapsed_s=st.get('elapsed_s'),
                    max_rss_kb=st.get('max_rss_kb'),
                    default=dmeta,
                    delta_vs_default=pdiff,
                    panel_median_if_replaced=dict(
                        median=repl_med,
                        ci95=repl_ci,
                        delta_median=(None if (repl_med is None or base_med is None) else float(repl_med - base_med)),
                    ),
                    settings=sm.get('settings'),
                )
                if rescues:
                    analysis['rescue_summary'].append(dict(
                        cohort=cid, dataset=name, variant=vname, base_method=base_ent,
                        primary=is_primary, default_skill=dmeta['skill'], default_ci95=dmeta['skill_ci95'],
                        variant_skill=sk, variant_ci95=ci,
                    ))
            cohort_rec['variants'][vname] = vrec
        analysis['cohorts'][cid] = cohort_rec

    C.write_json(os.path.join(OUT, 'analysis.json'), analysis)

    # Render plain-sentence REPORT.md
    lines = [
        '# A5 Part 1 Report: Growth Rates and CellRank Kernels (12,000-cell Frozen Inputs)',
        '',
        f"Generated: {analysis['generated']}. **Post hoc and outside the protocol.**",
        'All scores are noise-corrected Brier skill against the terminal abundance floor on open clones at `min2` '
        '(`benchmark/confirm/score.py`), verified to match `results/benchmark/confirm/scores/<cid>.json` within `1e-9` for every stored default. '
        'Reserved clones were never read or scored.',
        '',
        '## Reading Rule and Rescue Summary',
        '',
        'Pre-specified rule (`PLAN.md`): a variant **rescues** a method on a cohort if its 95% clone-bootstrap interval '
        'lies strictly above zero (`ci95[0] > 0`) where the stored default run\'s interval did not.',
        '',
    ]
    if analysis['rescue_summary']:
        lines += [
            '| Cohort | Variant | Base method | Primary? | Default skill (95% CI) | Variant skill (95% CI) |',
            '|---|---|---|---|---|---|',
        ]
        for r in analysis['rescue_summary']:
            lines.append(
                f"| {r['cohort']} ({r['dataset']}) | `{r['variant']}` | {r['base_method']} | {r['primary']} | "
                f"{C.fmt(r['default_skill'])} ({C.fmt_ci(r['default_ci95'])}) | "
                f"{C.fmt(r['variant_skill'])} ({C.fmt_ci(r['variant_ci95'])}) |"
            )
    else:
        lines.append('**No variant rescued any method on any cohort under the pre-specified reading rule.**')

    lines += [
        '',
        '## Full Results by Cohort (Variant vs Stored Default)',
        '',
        'Source files: `results/benchmark/beside/round7/growth/analysis.json`, '
        '`results/benchmark/beside/round7/growth/runs/<cid>/<variant>/{shares.npz,summary.json,run_status.json}`, '
        'and `results/benchmark/confirm/scores/<cid>.json`.',
        '',
    ]

    for cid, name, org in COHORTS:
        c = analysis['cohorts'][cid]
        bm = c['all_available_default']
        lines += [
            f"### {cid} (`{name}`, {org}; {c['scored_cells']} scored cells, {c['scored_clones']} open clones; "
            f"all-available panel median = `{C.fmt(bm['median'])}`, n={bm['n_entrants']})",
            '',
            '| Variant | Base | Verdict | Cov | Variant skill (95% CI) | Default skill (95% CI) | Delta (95% CI) | Rescues? | Panel median if replaced | Wall time | Peak RSS |',
            '|---|---|---|---|---|---|---|---|---|---|---|',
        ]
        for vname, base_ent, label, is_primary in VARIANTS:
            v = c['variants'][vname]
            d = v['default'] or {}
            cov_str = '—' if v['coverage'] is None else f"{v['coverage']:.3f}"
            v_str = '—' if v['skill'] is None else f"{C.fmt(v['skill'])} ({C.fmt_ci(v['skill_ci95'])})"
            d_str = '—' if d.get('skill') is None else f"{C.fmt(d['skill'])} ({C.fmt_ci(d['skill_ci95'])})"
            dl = v['delta_vs_default']
            dl_str = '—' if not dl else f"{C.fmt(dl['difference'])} ({C.fmt_ci(dl['ci95'])})"
            pm = v['panel_median_if_replaced']
            pm_str = '—' if not pm or pm['median'] is None else f"{C.fmt(pm['median'])} ({C.fmt(pm['delta_median'])})"
            rss_str = '—' if not v['max_rss_kb'] else f"{v['max_rss_kb']/1024:.0f} MiB"
            el_str = v['elapsed'] or '—'
            tag = 'YES' if v['rescues'] else 'no'
            lines.append(
                f"| `{vname}` | {base_ent} | {v['verdict']} | {cov_str} | {v_str} | {d_str} | {dl_str} | **{tag}** | {pm_str} | {el_str} | {rss_str} |"
            )
        lines.append('')

    lines += [
        '## Status of CytoTRACEKernel and VelocityKernel',
        '',
        '- **`cellrank_cytotrace_cellmapper` (CellRank 2.4.0 documented path): PENDING.** '
        + analysis['pending_items'][0]['reason'],
        '- **`cellrank_cytotrace_knn15` and `cellrank_cytotrace_X` (snapshot-only proxies):** '
        'Ran in frozen `env/bench-main` on `X_expressed_stored.npz` (19,153–23,391 expressed genes) with row-normalised '
        '`(I + knn15_connectivities) @ X_log1p` and unimputed `layer="X"` respectively; reported above as non-CellMapper proxies.',
        '- **`VelocityKernel`: NOT RUN.** No clonal confirmation dataset stores spliced and unspliced counts.',
        '',
        '## Commands, Hardware, and Provenance',
        '',
        '- Growth gene scoring: `env/bench-moscot/bin/python -I benchmark/beside/round7/score_growth_genes.py` '
        '(`results/benchmark/beside/round7/growth/growth_scores/summary.json`).',
        '- Orchestrator: `taskset -c 0-11 env/bench-main/bin/python -u benchmark/beside/round7/run_part1.py --slots 0-5,6-11` '
        '(exact PIDs, start/finish times, cores, wall times, and peak RSS in `results/benchmark/beside/round7/growth/RUNS.tsv`).',
        '- Scorer: `taskset -c 0-11 env/bench-main/bin/python -I benchmark/beside/round7/score_part1.py`.',
        '- Settings record: `results/benchmark/beside/round7/growth/setting.json`.',
        '',
    ]

    with open(os.path.join(OUT, 'REPORT.md'), 'w') as fh:
        fh.write('\n'.join(lines))
    print(f'Wrote {os.path.join(OUT, "analysis.json")} and {os.path.join(OUT, "REPORT.md")}', flush=True)
    print(f"Rescues count: {len(analysis['rescue_summary'])}", flush=True)


if __name__ == '__main__':
    main()
