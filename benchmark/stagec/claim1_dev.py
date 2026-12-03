"""Claim 1's development numbers (plan, sections 34 and 35): the paired ratio of each of claim 1's four entrants
(notes/benchmark/PROTOCOL.md, section 9.1) and the dataset-level effect L by the decision code (benchmark/decide.py,
claim1_dataset and claim1_seed), with rule 1's remedies (the default run, or the remedied run where the default
stopped). Each entrant's runs on all cells are read in both spaces, with the spread of its shares there over the scored
cells (the scale-free change's denominator, scores.spread over the covered scored cells); the decision code gives each
entrant its value (the floor of 0.01 included) or its reason for having none.

  L      the discovery data at L = 12,000 cells (benchmark/stagec/claim1_dev.sh): per dataset, per draw of 90% (seeds
         0-2), the scale-free change from the run on all cells at L to the draw's run, on the 2-D UMAP over on the 50
         principal components, over the scored cells covered in both runs of each space; a draw has a ratio where that
         coverage is at least half in both spaces (the smaller of the two) and its runs finished;
  sims   the development seeds at the calibrated level (benchmark/stagec/claim1_dev_sims.sh): per seed, L from the
         one draw of 90% (seed 0), the scored cells being the base member's cells scored by its clones (truth.npz),
         mapped to the draw through full_cell.npy; a seed has an L only with three entrants with a value
         (decide.claim1_seed); per generator the seeds with an L, their mean and standard deviation, the label
         (decide.claim1_simulation_labels), and the power of the one-sided t-test of mean L > 0 at 0.05 at 10, 20 and
         30 seeds (a normal model of L with the development mean and standard deviation).
Changes are cell means (section 5's list). Writes results/benchmark/stagec/claim1_dev/{L,sims}.json and prints tables.
Usage  env/matrix/bin/python -I benchmark/stagec/claim1_dev.py L|sims
"""
import json
import os
import sys

import numpy as np
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'benchmark'))
sys.path.insert(0, os.path.join(ROOT, 'benchmark', 'stageb'))
sys.path.insert(0, HERE)
import decide as D  # noqa: E402
import scores as SC  # noqa: E402
import truth as T  # noqa: E402
from counts import Entrant, coverage, weighted_change  # noqa: E402
from score_perturbed import entrant_run  # noqa: E402

OUT = os.path.join(ROOT, 'results', 'benchmark', 'stagec', 'claim1_dev')
LIMIT = 12000
SEEDS = (0, 1, 2)


def spread_of(P):
    """The spread of a run's shares on all cells over the scored cells it covers (the scale-free change's
    denominator); None for no run."""
    if P is None:
        return None
    cov = np.all(np.isfinite(P), 1)
    return SC.spread(P[cov]) if cov.any() else None


def at_L():
    out = {}
    for ds in ('celltag', 'larry'):
        t = T.load(ds, T.PRIMARY_MIN_LATER)
        n_full = int(T.manifest(ds)['cells'])
        ones = np.ones(len(t['rows']))
        ratios, runs, detail = {}, {}, {}
        for tool in D.CLAIM1:
            E = Entrant(ds, tool, t, n_full)
            Fp, Fu = E.shares(f'limit_{LIMIT}_0@pca'), E.shares(f'limit_{LIMIT}_0@umap2')
            runs[tool] = dict(pca=Fp is not None, umap=Fu is not None, spread_pca=spread_of(Fp['P'] if Fp else None),
                              spread_umap=spread_of(Fu['P'] if Fu else None))
            r, cov, drawn = [], [], {}
            for s in SEEDS:
                a = E.shares(f'limit_{LIMIT}_0+keep_0.9_{s}@pca')
                b = E.shares(f'limit_{LIMIT}_0+keep_0.9_{s}@umap2')
                if Fp is None or Fu is None or a is None or b is None:
                    r.append(np.nan)
                    cov.append(0.0)
                    continue
                cp, cu = weighted_change(Fp['P'], a['P'], ones), weighted_change(Fu['P'], b['P'], ones)
                c = min(coverage(Fp, a), coverage(Fu, b))
                cov.append(c)
                r.append(cu / cp if np.isfinite(cp) and np.isfinite(cu) and cp > 0 and c >= 0.5 else np.nan)
                drawn[s] = dict(pca=a['run'], umap2=b['run'])
            ratios[tool] = r
            detail[tool] = dict(ratio_per_draw=[None if not np.isfinite(x) else float(x) for x in r],
                                coverage_per_draw=[float(c) for c in cov],
                                all_cells=dict(pca=Fp['run'] if Fp else None, umap2=Fu['run'] if Fu else None),
                                spread=dict(pca=runs[tool]['spread_pca'], umap2=runs[tool]['spread_umap']),
                                draws=drawn)
        res = D.claim1_dataset(ratios, runs)
        for tool in D.CLAIM1:
            detail[tool]['has_value'] = tool in res['entrants']
            detail[tool]['why_no_value'] = res['no_value'].get(tool)
        out[ds] = dict(entrants=detail, claim1=res)
    return out


def member_runs(folder_runs, name, ends, n, rows):
    """The entrant's shares on a simulated input (rule 1), at the rows given in that input's numbering."""
    return entrant_run(folder_runs, name, ends, n, rows)


def at_sims():
    base_runs = os.path.join(ROOT, 'results', 'benchmark', 'stagec', 'dev_triplets', 'runs')
    sims_runs = os.path.join(OUT, 'sims_runs')
    sims_in = os.path.join(OUT, 'sims_inputs')
    members = ([('wf', f'results/benchmark/sims/wf/wf_M100_K3_r{s}_base_s039') for s in range(6)] +
               [('lineagesim', f'results/benchmark/sims/lineagesim/ls_r{s}_base_b040') for s in (0, 3, 4, 5)])
    out = {}
    for g, folder in members:
        folder = os.path.join(ROOT, folder)
        name = os.path.basename(folder)
        with open(os.path.join(folder, 'manifest.json')) as fh:
            man = json.load(fh)
        ends, n = list(man['ends']), int(man['cells'])
        z = np.load(os.path.join(folder, 'truth.npz'), allow_pickle=False)
        scored = np.asarray(z['scored'], int)                        # the base member's scored cells
        ones = np.ones(len(scored))

        def shares(runs_dir, tag, inputs_dir=None):
            """Shares at the scored rows (NaN where not kept or no estimate) and the run used, for the input `tag`."""
            if inputs_dir is None:                                    # the member itself: every cell, its numbering
                fc, nn = np.arange(n), n
            else:
                fc = np.load(os.path.join(inputs_dir, 'full_cell.npy'))
                nn = len(fc)
            pos = np.full(n, -1)
            pos[fc] = np.arange(len(fc))
            kept = pos[scored] >= 0
            rows = pos[scored][kept]
            res = {}
            for tool in D.CLAIM1:
                used, P, verdict = member_runs(os.path.join(runs_dir, tag), tool, ends, nn, rows)
                if P is None:
                    res[tool] = None
                    continue
                Q = np.full((len(scored), len(ends)), np.nan)
                Q[kept] = P[rows]
                res[tool] = dict(P=Q, run=used, verdict=verdict, kept=kept)
            return res
        Fp = shares(base_runs, name)
        Fu = shares(sims_runs, f'{name}@umap2', os.path.join(sims_in, f'{name}@umap2'))
        Dp = shares(sims_runs, f'{name}+keep_0.9_0@pca', os.path.join(sims_in, f'{name}+keep_0.9_0@pca'))
        Du = shares(sims_runs, f'{name}+keep_0.9_0@umap2', os.path.join(sims_in, f'{name}+keep_0.9_0@umap2'))
        ratios, runs, detail = {}, {}, {}
        for tool in D.CLAIM1:
            runs[tool] = dict(pca=Fp[tool] is not None, umap=Fu[tool] is not None,
                              spread_pca=spread_of(Fp[tool]['P'] if Fp[tool] else None),
                              spread_umap=spread_of(Fu[tool]['P'] if Fu[tool] else None))
            used = {k: (x[tool] or {}).get('run') for k, x in (('pca', Fp), ('umap2', Fu), ('draw_pca', Dp),
                                                                 ('draw_umap2', Du))}
            if not all(x[tool] is not None for x in (Fp, Fu, Dp, Du)):
                ratios[tool] = [np.nan]
                detail[tool] = dict(ratio=None, runs=used)
                continue
            cp = weighted_change(Fp[tool]['P'], Dp[tool]['P'], ones)
            cu = weighted_change(Fu[tool]['P'], Du[tool]['P'], ones)
            c = min(coverage(Fp[tool], Dp[tool]), coverage(Fu[tool], Du[tool]))
            r = cu / cp if np.isfinite(cp) and np.isfinite(cu) and cp > 0 and c >= 0.5 else np.nan
            ratios[tool] = [r]
            detail[tool] = dict(ratio=None if not np.isfinite(r) else float(r), coverage=float(c), runs=used)
        L_seed, res = D.claim1_seed(ratios, runs)
        for tool in D.CLAIM1:
            detail[tool].update(spread=dict(pca=runs[tool]['spread_pca'], umap2=runs[tool]['spread_umap']),
                                has_value=tool in res['entrants'], why_no_value=res['no_value'].get(tool))
        out.setdefault(g, {})[name] = dict(seed=int(man['seed']), entrants=detail, L=L_seed,
                                           median_entrants=res['entrants'], fails_on_umap=res['fails_on_umap'])
    summary = {}
    rng = np.random.default_rng(0)
    labels, fam = D.claim1_simulation_labels({g: [v['L'] for v in seeds.values()] for g, seeds in out.items()},
                                             {g: len(seeds) for g, seeds in out.items()})   # the development seeds
    for g, seeds in out.items():
        Ls = np.array([v['L'] for v in seeds.values() if v['L'] is not None], float)
        n = len(Ls)
        if n < 2:
            summary[g] = dict(n=n, seeds=len(seeds), L_per_seed={v['seed']: v['L'] for v in seeds.values()})
            continue
        mu, sd = float(Ls.mean()), float(Ls.std(ddof=1))
        t = mu / (sd / np.sqrt(n))
        power = {}
        for k in (10, 20, 30):
            y = mu + sd * rng.standard_normal((20000, k))
            tt = y.mean(1) / (y.std(1, ddof=1) / np.sqrt(k))
            power[k] = float((stats.t.sf(tt, k - 1) < 0.05).mean())
        summary[g] = dict(n=n, seeds=len(seeds), mean=mu, sd=sd, p_one_sided=float(stats.t.sf(t, n - 1)),
                          power_at_0_05=power, L_per_seed={v['seed']: v['L'] for v in seeds.values()})
    return dict(per_seed=out, summary=summary, labels=labels, families=fam)


def clean(o):
    if isinstance(o, dict):
        return {str(k): clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [clean(v) for v in o]
    if isinstance(o, np.ndarray):
        return clean(o.tolist())
    if isinstance(o, (float, np.floating)):
        return None if not np.isfinite(o) else float(o)
    if isinstance(o, np.integer):
        return int(o)
    if isinstance(o, np.bool_):
        return bool(o)
    return o


def main(mode):
    os.makedirs(OUT, exist_ok=True)
    res = at_L() if mode == 'L' else at_sims()
    with open(os.path.join(OUT, f'{mode}.json'), 'w') as fh:
        json.dump(clean(res), fh, indent=1)
    if mode == 'L':
        for ds, r in res.items():
            c = r['claim1']
            print(f"{ds}: median's entrants {c['entrants']}; draws defined {c['defined']} of {c['draws']}; "
                  f"L {c['L']}; s_d {c['s_d']}; eligible {c['eligible']} ({c['why_not']}); no value "
                  f"{c['no_value']}")
            print('   per-draw log median ratio:', [None if v is None or not np.isfinite(v) else round(v, 3)
                                                   for v in c['per_draw']])
            for tool, d in r['entrants'].items():
                print(f"   {tool:12s} value {d['has_value']}  ratios {d['ratio_per_draw']}  coverage "
                      f"{[round(x, 2) for x in d['coverage_per_draw']]}  spread {d['spread']}  all cells "
                      f"{d['all_cells']}")
    else:
        for g, s in res['summary'].items():
            print(g, json.dumps(clean(s)))
        print('labels:', res['labels'])
        for g, seeds in res['per_seed'].items():
            for name, v in seeds.items():
                print(f"  {name}: L {v['L']}; median of {v['median_entrants']}; ratios "
                      f"{ {t: d.get('ratio') for t, d in v['entrants'].items()} }; spreads "
                      f"{ {t: tuple(None if x is None else round(x, 4) for x in d['spread'].values()) for t, d in v['entrants'].items()} }")


if __name__ == '__main__':
    main(sys.argv[1])
