"""The dry run at the snapshot limit L (plan, section 28): every entrant's run on a discovery dataset limited to L cells
(benchmark/stagec/draws_limit.sh), scored as the full-size dry run is (benchmark/stageb/score_dryrun.py), at both
minima of later end-state cells (2, the primary, and 5), beside the full-size dry run's skills (scores_min2.json,
scores.json).

At L every scored cell is kept, so the scored cells, their clones and their truth (from the full data) are those of the
full-size dry run; what changes is the snapshot each entrant reads. The abundance floor is the snapshot's own (its end
populations' relative sizes, PROTOCOL.md section 3.3); the reference trained on clones is trained on the snapshot's
principal components. Claim 2's quantities over the earliest third (the scored cells at or below the first tertile of
the snapshot's own diffusion pseudotime) are computed as the full-size dry run computes them (score_dryrun.c2_block),
with the reference's own block for its condition. Each entrant's run is its run at the defaults, or its remedied run where its own check stopped the
defaults (rule 1), and Palantir's fallback where its helper left an end without a terminal cell (rule 3) is its own row.
LineageOT is scored over the held-out clones' cells only, as in the full-size dry run.
Writes results/benchmark/stagec/limit_dryrun_L<L>.{json,md}.
Usage  env/matrix/bin/python -I benchmark/stagec/score_limit.py [--limit L]
"""
import csv
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'benchmark'))
sys.path.insert(0, os.path.join(ROOT, 'benchmark', 'stageb'))
import scores as S  # noqa: E402
import truth as T  # noqa: E402
from score_dryrun import c2_block, clone_skill, DEV_CLONES, DEV_CLONES_EXTENDED  # noqa: E402
from score_perturbed import read_run  # noqa: E402

REPS = 2000
ROWS = ('cellrank', 'cellrank_remedy_direct', 'palantir', 'palantir_fallback', 'pba', 'fatecompass', 'statot',
        'stemnet', 'slingshot', 'scrl', 'moscot', 'wot', 'prescient', 'lineageot', 'floor_absorption', 'floor_centroid')


def score(ds, L, min_later):
    t = T.load(ds, min_later)
    ends, rows, counts, clone = t['ends'], t['rows'], t['counts'], t['clone_of_row']
    inp = os.path.join(ROOT, 'results', 'benchmark', 'stageb', 'perturbed', ds, f'limit_{L}_0@pca')
    base = os.path.join(ROOT, 'results', 'benchmark', 'stageb', 'dryrun', ds, 'perturbed', f'limit_{L}_0@pca')
    with open(os.path.join(inp, 'obs.csv'), newline='') as fh:
        full_cell = np.array([int(r['full_cell']) for r in csv.DictReader(fh)])
    with open(os.path.join(inp, 'manifest.json')) as fh:
        man = json.load(fh)
    n_full = int(T.manifest(ds)['cells'])
    pos = np.full(n_full, -1)
    pos[full_cell] = np.arange(len(full_cell))
    assert (pos[rows] >= 0).all(), 'every scored cell is kept at the limit'
    r_snap = pos[rows]
    y = counts / counts.sum(1, keepdims=True)
    floor_row = np.array([man['end_cells'][e] for e in ends], float)
    floor_row = floor_row / floor_row.sum()                 # the snapshot's own abundance floor
    plug = S.correction_strata_plugin(t['strata_counts'])
    sf = ((floor_row[None, :] - y) ** 2).sum(1) - plug
    ucl = np.unique(clone)
    boot = np.random.default_rng(0).integers(0, len(ucl), (REPS, len(ucl)))

    def skill_of(P, sel=None):
        sel = np.arange(len(rows)) if sel is None else sel
        Pf, cov = T.fill_missing(P[sel], floor_row)
        sm = ((Pf - y[sel]) ** 2).sum(1) - plug[sel]
        out = dict(coverage=float(cov.mean()), skill=float(clone_skill(sm, sf[sel], clone[sel])))
        if len(sel) == len(rows):
            _, mm = S.by_clone(sm, clone)
            _, mf = S.by_clone(sf, clone)
            b = 1 - mm[boot].mean(1) / mf[boot].mean(1)
            out['skill_ci95'] = [float(np.quantile(b, 0.025)), float(np.quantile(b, 0.975))]
        if cov.any():
            keep = np.isin(clone[sel], np.unique(clone[sel][cov])) & cov
            out['skill_covered'] = float(clone_skill(sm[keep], sf[sel][keep], clone[sel][keep]))
        return out

    # The reference trained on clones, on the snapshot's principal components (cross-fitted by clone, seed 0), and the
    # earliest third on the snapshot's own pseudotime (claim 2)
    X = np.load(os.path.join(inp, 'pca50.npy')).astype(float)[r_snap]
    mhat = T.clone_reference(X, y, clone)
    dpt = np.load(os.path.join(inp, 'dpt.npy')).astype(float)[r_snap]
    early = dpt <= np.quantile(dpt, 1 / 3)

    def c2_of(P):
        cov = np.all(np.isfinite(P), 1)
        return dict(coverage_early_third=float(cov[early].mean()), c2_early_third=c2_block(P, y, mhat, clone,
                                                                                          cov & early))
    res = {}
    for tool in ROWS:
        P, verdict = read_run(base, tool, ends, len(full_cell))
        if P is None:
            res[tool] = dict(verdict=verdict)
            continue
        Pr = P[r_snap]
        if not np.all(np.isfinite(Pr), 1).any():       # rule 2: no estimate for any scored cell, not a score of 0
            res[tool] = dict(verdict=f'{verdict}; no estimate for any scored cell')
            continue
        if tool == 'lineageot':
            dev_file = DEV_CLONES_EXTENDED[ds] if ds in DEV_CLONES_EXTENDED and min_later < 5 else DEV_CLONES[ds]
            with open(dev_file) as fh:
                dev = set(int(c) for c in json.load(fh)['development'])
            held = np.flatnonzero(~np.isin(T.read_obs(ds)['clone'][rows], list(dev)))
            res[tool] = dict(verdict=verdict, held_out_cells=int(len(held)), **skill_of(Pr, held))
        else:
            res[tool] = dict(verdict=verdict, **skill_of(Pr), **c2_of(Pr))
    res['reference trained on clones'] = dict(verdict='computed', **skill_of(mhat), **c2_of(mhat))
    return dict(scored_cells=int(len(rows)), scored_clones=int(len(ucl)), snapshot_cells=int(len(full_cell)),
                snapshot_end_cells=man['end_cells'], rows=res)


def full_size(ds, min_later):
    f = 'scores_min2.json' if min_later == 2 else 'scores.json'
    with open(os.path.join(ROOT, 'results', 'benchmark', 'stageb', 'dryrun', ds, f)) as fh:
        d = json.load(fh)
    names = {'reference_trained_on_clones': 'reference trained on clones',
             'lineageot (reference; held-out clones)': 'lineageot'}
    return {names.get(r['tool'], r['tool']): r for r in d['results']}


def main(L):
    out, md = dict(limit=L), []
    for ds in ('celltag', 'larry'):
        for ml in (2, 5):
            at = score(ds, L, ml)
            full = full_size(ds, ml)
            out[f'{ds}_min{ml}'] = dict(at_limit=at, full_size={k: {kk: v.get(kk) for kk in ('skill', 'skill_ci95',
                                                                                       'coverage', 'verdict')}
                                                                for k, v in full.items()})
            md += ['', f"**{ds}, minimum {ml} later end-state cells** ({at['scored_cells']:,} scored cells in "
                   f"{at['scored_clones']:,} clones; the snapshot at L: {at['snapshot_cells']:,} cells)", '',
                   '| Entrant | Skill at L (95% interval) | Coverage at L | Skill at full size | Coverage at full size |',
                   '|---|---|---|---|---|']
            for tool, r in at['rows'].items():
                f = full.get(tool, {})
                sk = (f"{r['skill']:.3f} ({r['skill_ci95'][0]:.3f} to {r['skill_ci95'][1]:.3f})"
                      if 'skill_ci95' in r else (f"{r['skill']:.3f}" if 'skill' in r else
                                                 ('no estimate' if 'no estimate' in r['verdict'] else r['verdict'])))
                fv = f.get('verdict') or '-'
                fs = (f"{f['skill']:.3f}" if f.get('skill') is not None else
                      ('no estimate' if 'no estimate' in fv else fv))
                md.append(f"| {tool} | {sk} | {r.get('coverage', '-') if 'coverage' not in r else round(r['coverage'], 3)}"
                          f" | {fs} | {round(f['coverage'], 3) if f.get('coverage') is not None else '-'} |")
    base = os.path.join(ROOT, 'results', 'benchmark', 'stagec', f'limit_dryrun_L{L}')
    with open(base + '.json', 'w') as fh:
        json.dump(out, fh, indent=1)
    with open(base + '.md', 'w') as fh:
        fh.write('\n'.join(md).lstrip() + '\n')
    print('\n'.join(md))


if __name__ == '__main__':
    a = sys.argv[1:]
    main(int(a[a.index('--limit') + 1]) if '--limit' in a else 12000)
