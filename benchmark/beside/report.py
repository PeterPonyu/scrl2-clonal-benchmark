"""Beside the frozen verdicts: the report's additions (notes/benchmark/BESIDE_2026-12-01.md; DEVIATIONS A14), by the
coordinating session's request of 2026-12-01.

They change no frozen figure or table: each is a file of its own in results/benchmark/beside/report/, read from the
frozen scores and the beside analyses' outputs. Every mark and cell is a value of those files; each figure's
provenance TSV names every mark's file and place, as benchmark/confirm/plots.py's do.

- **F1b.** The frozen F1, drawn by benchmark/confirm/plots.py's own f1 from the same files, with the added references
  that the beside analyses add drawn after its references, styled apart (the palette's third colour, a marker each):
  - the clone-mean constant cross-fitted on the reference's folds (item 1);
  - the nearest end-population centroid and undirected absorption (item 2's floors);
  - LineageOT and a kNN fit with the same training clones (round 2) on their shared test cells.

  F1's y-axes are kept as F1 draws them. A mark beyond its panel's axis is drawn at the panel's edge with its value
  written beside it, and its provenance row says so.
- **T2-beside.** Per dataset with clones, at the primary minimum:
  - each entrant's skill as the frozen scores hold it, with its difference from the constant (paired over the scorer's
    draws);
  - the references as frozen;
  - the additional references with their interval, coverage and source record.

  The frozen tables already have a T2b (the per-fate calibration), so this one is named apart.
- **S-flags.** Item 2's two flags (references/flags.json).
- **F2b.** Claim 1 beside the verdict (item 4): the 2-D PCA's L against the 2-D UMAP's, each against the 50 principal
  components, and the 2-D UMAP's L over twenty draws where ten gave few values.
- **S-sizes and FS-sizes.** Item 3's runs at L against the larger runs:
  - the matrix's runs at 49,116 cells (sizes/<id>.json);
  - once they are scored, item 3's true-size runs (truesize/scores/<id>.json), each row with its run's machine.
- **F4b.** Claim 3 beside the verdict (round 2, item 3; notes/benchmark/BESIDE_ROUND2_2026-12-01.md): the frozen F4,
  drawn by plots.f4 from the same decision, with the three state-only references that the triplets' score files hold
  beside the entrants drawn in each family's panel, styled apart (round2/state_only/state_only.json): the reader of the
  truth (the positive control), the state-only transfer reference, and the reference trained on each member's own
  clones (reported, not checked). A family's axes widen only where a reference lies beyond F4's, and F4's region is
  then drawn to the new top.

  env/matrix/bin/python -I benchmark/beside/report.py [--out results/benchmark/beside/report]
"""
import argparse
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'benchmark', 'confirm'))
sys.path.insert(0, HERE)
import plots as FG  # noqa: E402  (the figures' house style: its palette, rcParams, record and helpers)
import tables as TB  # noqa: E402

plt = FG.plt
plt.rcParams.update({'font.family': 'sans-serif', 'font.sans-serif': ['Arial', 'Liberation Sans', 'DejaVu Sans']})
CONFIRM = os.path.join(ROOT, 'results', 'benchmark', 'confirm')
BESIDE = os.path.join(ROOT, 'results', 'benchmark', 'beside')
OUT = os.path.join(BESIDE, 'report')
WITH_CLONES = ('C1', 'C2', 'C3', 'C4', 'C5', 'C8', 'C7', 'B1', 'B2', 'B6', 'B9', 'B11')
# the references beside the verdicts: key, label, marker (F1b draws them in this order after F1's references)
BESIDE_REFS = (('constant', 'clone-mean constant', 'D'), ('centroid', 'nearest centroid', 'h'),
               ('absorption', 'undirected absorption', '^'), ('lineageot', 'LineageOT', 'P'),
               ('equal_knn', 'equal-training kNN', '*'))
COLOUR = FG.S3


def load(path):
    with open(path) as fh:
        return json.load(fh)


def rel(path):
    return os.path.relpath(path, ROOT)


def const_file(ds):
    return os.path.join(BESIDE, 'constant', f'{ds}_min2.json')


def refs_file(ds):
    return os.path.join(BESIDE, 'references', f'{ds}.json')


def fair_file(ds):
    return os.path.join(BESIDE, 'round2', 'lineageot_fair', f'{ds}.json')


def beside_values(ds):
    """Reference estimates and their locations in the source records for this dataset."""
    c, cf = load(const_file(ds)), rel(const_file(ds))
    r, rf = load(refs_file(ds)), rel(refs_file(ds))
    out = dict(constant=dict(value=c['constant']['scores']['skill'], ci=c['constant']['scores']['skill_ci95'], file=cf,
                             place=('constant', 'scores', 'skill'), ci_place=('constant', 'scores', 'skill_ci95'),
                             note=''))
    for key, name in (('centroid', 'floor_centroid'), ('absorption', 'floor_absorption')):
        f = r['floors'][name]
        out[key] = dict(value=f.get('skill'), ci=f.get('skill_ci95'), file=rf, place=('floors', name, 'skill'),
                        ci_place=('floors', name, 'skill_ci95'), note='' if 'skill' in f else f.get('verdict', ''))
    lo = r['lineageot']
    if 'not_applicable' in lo:
        out['lineageot'] = dict(value=None, ci=None, file=rf, place=('lineageot', 'not_applicable'), ci_place=None,
                                note='not applicable: ' + lo['not_applicable'])
    else:
        run = lo['run']
        out['lineageot'] = dict(value=run.get('skill'), ci=run.get('skill_ci95'), file=rf,
                                place=('lineageot', 'run', 'skill'), ci_place=('lineageot', 'run', 'skill_ci95'),
                                note=('over its held-out clones only' if 'skill' in run else run.get('verdict', '')))
    if os.path.isfile(fair_file(ds)):
        ref = load(fair_file(ds))['fair_reference']
        out['equal_knn'] = dict(value=ref['skill'], ci=ref['skill_ci95'], file=rel(fair_file(ds)),
                                place=('fair_reference', 'skill'), ci_place=('fair_reference', 'skill_ci95'),
                                note="trained on LineageOT's development half of analysed clones")
    return out


# ------------------------------------------------------------------------------------------------------------ F1b
def f1b(src, decision, scores):
    """F1 as frozen, then the references beside the verdicts in each panel of a dataset with clones."""
    F = FG.f1(src, decision, scores)
    F.key = 'F1b'
    F.title = ('Accuracy, with the references beside the verdicts: F1 as frozen (its marks and axes), and beside its '
               'references the clone-mean constant, nearest centroid, undirected absorption, LineageOT and equal-training kNN')
    F.notes += [
        'Beside the verdicts (DEVIATIONS A14; notes/benchmark/BESIDE_2026-12-01.md), in green, a marker each:',
        'the clone-mean constant, cross-fitted on the reference\'s own five folds: in each fold the mean composition '
        'of the other folds\' clones, each clone once (it reads no expression);',
        'the nearest end-population centroid in the shared principal components (one-hot shares);',
        'undirected absorption on the shared 15-neighbour graph;',
        'A quarter of clones was reserved before scoring. The first square scores cross-fitted kNN on all analysed '
        'clones. The second square scores those same predictions on the analysed clones outside the LineageOT '
        'development half. LineageOT and the starred kNN fit both trained on that half and used the same test cells. '
        'LineageOT requires two sampling times.',
        'None of these is an entrant, and no verdict rests on them.',
        'F1\'s y-axes are kept as F1 draws them: a mark beyond its panel\'s axis is drawn at the panel\'s edge, its '
        'value written beside it (the nearest centroid\'s one-hot shares score far below 0).']
    for ds, ax in F.axes.items():
        ax.set_ylim(ax.get_ylim())                      # F1's own range (shared within each group, A13), frozen
    for ds, ax in F.axes.items():
        if ds not in WITH_CLONES or not os.path.exists(const_file(ds)):
            continue
        labels = [{'reference (clones)': 'kNN (all analysed)', 'reference (held-out)': 'kNN (test subset)'}
                  .get(t.get_text(), t.get_text()) for t in ax.get_xticklabels()]
        n = len(labels)
        lo, hi = ax.get_ylim()
        ax.axvline(n - 0.5, color=FG.AXIS, linewidth=0.6, linestyle=':', zorder=1, gid='divider|beside')
        vals = beside_values(ds)
        refs = [ref for ref in BESIDE_REFS if ref[0] in vals]
        for j, (key, label, marker) in enumerate(refs):
            v, x = vals[key], n + j
            if v['value'] is None:
                F.point(ds, 'beside', key, x, v['file'], v['place'], None, COLOUR, note=v['note'][:120])
                continue
            if lo <= v['value'] <= hi:
                F.interval(ds, 'beside', key, x, v['file'], v['ci_place'], v['ci'], COLOUR)
                F.point(ds, 'beside', key, x, v['file'], v['place'], v['value'], COLOUR, marker=marker,
                        note=v['note'])
                continue
            below = v['value'] < lo
            y = lo + 0.05 * (hi - lo) if below else hi - 0.05 * (hi - lo)
            ax.scatter([x], [y], s=22, marker=marker, color=COLOUR, edgecolors=COLOUR, linewidths=1.0, zorder=4,
                       gid=f'offscale|beside|{key}')
            ax.annotate(f"{'↓' if below else '↑'} {v['value']:.3g}", (x, y), xytext=(4, 0), textcoords='offset points',
                        ha='left', va='center', fontsize=6.5, color=FG.INK2, gid=f'offscale_label|beside|{key}')
            F.record(ds, 'beside', key, 'off-scale point', x, v['value'], v['file'], v['place'],
                     note=f"drawn at the panel's {'foot' if below else 'top'}: beyond F1's y-axis")
            if v['ci']:
                F.record(ds, 'beside', key, 'off-scale interval', x, None, v['file'], v['ci_place'],
                         note=f"{v['ci'][0]:.3g} to {v['ci'][1]:.3g}, not drawn")
        FG.finish_axes(ax, labels + [lab if k != 'constant' else 'constant' for k, lab, _ in refs])
    for leg in list(F.fig.legends):
        leg.remove()
    FG.legend_below(F.fig, [FG.handle('entrant', FG.S1), FG.handle('reference', FG.S2, 's'),
                            FG.handle('abundance floor (skill 0)', FG.MUTED, line=True),
                            FG.handle('no estimate', FG.MUTED, 'x')]
                    + [FG.handle(f'{lab} (beside)', COLOUR, m) for _, lab, m in BESIDE_REFS], ncol=4)
    F.fig.tight_layout(rect=(0, 0.085, 1, 1))
    return F


# ------------------------------------------------------------------------------------------------------- FS-sizes
def size_files():
    """[(id, label, path)] of the size comparisons written so far: the runs at 49,116 cells, then true size."""
    out = []
    for ds in ('C2', 'C3', 'C5'):
        p = os.path.join(BESIDE, 'sizes', f'{ds}.json')
        if os.path.exists(p):
            out.append((ds, '49,116 cells', p))
    for ds in ('C8', 'C2'):
        p = os.path.join(BESIDE, 'truesize', 'scores', f'{ds}.json')
        if os.path.exists(p):
            out.append((ds, 'true size', p))
    return out


def fs_sizes():
    files = size_files()
    F = FG.Figure('FS-sizes', 'Skill at L against skill at a larger size, over the same cells, truth, clones and fates '
                              '(item 3 beside the verdicts)',
                  ['Open: the run at L (12,000 cells); filled: the larger run, its shares taken over L\'s fates and '
                   'divided by their sum (both sides alike). Both are scored with L\'s floor, correction and draws.',
                   'A larger run that did not finish, or whose record is no result, is a cross on the panel\'s foot, '
                   'its verdict in the provenance. A ring marks a run covering under half of the scored cells.',
                   'The larger runs: the matrix\'s at 49,116 cells (section 2.7; CREST\'s 47,893 is its true size) '
                   'and, '
                   'once scored, item 3\'s true-size runs. The machine of each larger run (the laptop, or the rented '
                   'box for option B) is in the provenance.'])
    if not files:
        return None
    rows_, cols = FG.grid_of(len(files), min(3, len(files)))
    F.fig, axs = plt.subplots(rows_, cols, figsize=(cols * 4.2, rows_ * 3.3 + 0.5), squeeze=False)
    for k in range(len(files), rows_ * cols):
        axs[k // cols][k % cols].set_visible(False)
    for k, (ds, label, path) in enumerate(files):
        rec = load(path)
        panel = f'{ds} {label}'
        ax = axs[k // cols][k % cols]
        F.axes[panel] = ax
        names = list(rec['entrants'])
        for i, e in enumerate(names):
            r = rec['entrants'][e]
            base = ('entrants', e)
            if r.get('skill_L') is None:
                F.point(panel, 'L', e, i, rel(path), base + ('skill_L',), None, FG.S1,
                        note=str(r.get('verdict_L'))[:120])
                continue
            F.point(panel, 'L', e, i, rel(path), base + ('skill_L',), r['skill_L'], FG.S1, filled=False)
            if r.get('skill_larger') is None:
                F.point(panel, 'larger', e, i, rel(path), base + ('skill_larger',), None, FG.S2,
                        note=str(r.get('verdict_larger'))[:120])
                continue
            ax.plot([i, i], [r['skill_L'], r['skill_larger']], color=FG.MUTED, linewidth=0.8, zorder=2,
                    gid=f'link|{e}')
            F.point(panel, 'larger', e, i, rel(path), base + ('skill_larger',), r['skill_larger'], FG.S2,
                    note=f"machine: {r.get('machine_larger', 'laptop')}")
            for side, cov in (('L', r.get('coverage_L')), ('larger', r.get('coverage_larger'))):
                if cov is not None and cov < 0.5:
                    y = r['skill_L'] if side == 'L' else r['skill_larger']
                    ax.scatter([i], [y], s=70, facecolors='none', edgecolors=FG.MUTED, linewidths=0.8, zorder=3,
                               gid=f'lowcov|{side}|{e}')
        F.line(panel, 0, 'abundance floor: skill 0 (section 5.3)')
        FG.finish_axes(ax, [FG.short(n) for n in names])
        true = ' (its true size)' if rec['cells_larger'] == rec['cells_full'] else ''
        ax.set_title(f"{FG.dlabel(ds)}\nL {rec['cells_L']:,} cells; larger {rec['cells_larger']:,} of "
                     f"{rec['cells_full']:,}{true}", loc='left')
        if k % cols == 0:
            ax.set_ylabel('skill')
    FG.legend_below(F.fig, [FG.handle('at L', FG.S1, filled=False), FG.handle('larger', FG.S2),
                            FG.handle('covering under half', FG.MUTED, 'o', filled=False),
                            FG.handle('no value', FG.MUTED, 'x')], ncol=4)
    F.fig.tight_layout(rect=(0, 0.05 if rows_ > 1 else 0.07, 1, 1))
    return F


# ------------------------------------------------------------------------------------------------------------ F2b
CLAIM1_SCORES = os.path.join(BESIDE, 'claim1', 'scores')
PCA2_IDS = ('C2', 'C3', 'C4', 'C8', 'T1', 'T4', 'T5')
MORE_IDS = ('C4', 'T4', 'T5')


def draws_and_l(F, panel, series, item, x, path, place_draws, place_l, colour, marker):
    """One dataset's per-draw values (small points, spread a little sideways) and its L (a large point), each the
    file's at its place; an undefined draw is recorded and not drawn."""
    rec = load(path)
    pd_ = FG.value_at(rec, place_draws) or []
    ax = F.axes[panel]
    for k, v in enumerate(pd_):
        if v is None:
            F.record(panel, series, f'{item} draw {k}', 'undefined draw', x, None, rel(path), list(place_draws) + [k])
            continue
        xx = x + (k - (len(pd_) - 1) / 2) * 0.012
        ax.scatter([xx], [v], s=7, marker='o', color=colour, alpha=0.45, linewidths=0, zorder=3,
                   gid=f'draw|{series}|{item}|{k}')
        F.record(panel, series, f'{item} draw {k}', 'draw point', xx, v, rel(path), list(place_draws) + [k])
    F.point(panel, series, item, x, rel(path), place_l, FG.number(FG.value_at(rec, place_l)), colour, marker=marker,
            size=34)


def f2b():
    """Claim 1 beside the verdict: (a) the 2-D PCA's L against the 2-D UMAP's, each against the 50 principal
    components, on the seven datasets that carry the claim; (b) the 2-D UMAP's L over the ten draws as frozen and over
    twenty, where ten gave few values."""
    pca2 = [ds for ds in PCA2_IDS if os.path.exists(os.path.join(CLAIM1_SCORES, f'pca2_{ds}.json'))]
    more = [ds for ds in MORE_IDS if os.path.exists(os.path.join(CLAIM1_SCORES, f'more_{ds}.json'))]
    if not pca2 and not more:
        return None
    F = FG.Figure('F2b', 'Claim 1 beside the verdict: the 2-D PCA against the 2-D UMAP, each against the 50 principal '
                         'components, and twenty draws where ten gave few values',
                  ['Each large point is a dataset\'s L (decide.claim1_dataset): the mean, over its defined draws of '
                   '90% of the cells, of the log of the median over its entrants of the scale-free change in a space '
                   'over that '
                   'on the 50 principal components (section 9.1); the small points are the draws\' values. L = 0: no '
                   'more change than on the 50 principal components.',
                   '(a) The 2-D UMAP\'s L as frozen (results/benchmark/confirm/scores/<id>.json) and, beside it, the '
                   '2-D '
                   'PCA\'s: the first two principal components of the same cells, the neighbour graph, pseudotime and '
                   'partition recomputed on them as on an embedding, on the same draws (DEVIATIONS A14; '
                   'results/benchmark/beside/claim1/scores/pca2_<id>.json). It separates the number of dimensions from '
                   'the UMAP itself.',
                   '(b) The 2-D UMAP\'s L over the ten draws as frozen and over twenty: the frozen ten and draws '
                   '10-19, '
                   'seeds the matrix never used (more_<id>.json), on the datasets where ten draws gave few values.',
                   'No verdict rests on these: claim 1\'s verdict is the frozen one.'])
    F.fig, axs = plt.subplots(1, 2, figsize=(11.0, 3.9), gridspec_kw=dict(width_ratios=(len(pca2) or 1, 2.2)),
                              squeeze=False)
    ax, bx = axs[0]
    F.axes['a'], F.axes['b'] = ax, bx
    for i, ds in enumerate(pca2):
        draws_and_l(F, 'a', '2-D UMAP (frozen)', ds, i - 0.18, os.path.join(CONFIRM, 'scores', f'{ds}.json'),
                    ('claim1', 'decision', 'per_draw'), ('claim1', 'decision', 'L'), FG.S1, 'o')
        draws_and_l(F, 'a', '2-D PCA (beside)', ds, i + 0.18, os.path.join(CLAIM1_SCORES, f'pca2_{ds}.json'),
                    ('pca2', 'decision', 'per_draw'), ('pca2', 'decision', 'L'), COLOUR, 'D')
    F.line('a', 0, 'L = 0: no more change than on the 50 principal components')
    FG.finish_axes(ax, [FG.dlabel(ds, sep='\n') for ds in pca2], rotate=0)
    ax.set_ylabel('L (mean log ratio of change)')
    ax.set_title('(a) 2-D UMAP and 2-D PCA, each against the 50 PCs', loc='left')
    for i, ds in enumerate(more):
        path = os.path.join(CLAIM1_SCORES, f'more_{ds}.json')
        draws_and_l(F, 'b', '2-D UMAP, ten draws (frozen)', ds, i - 0.18, os.path.join(CONFIRM, 'scores', f'{ds}.json'),
                    ('claim1', 'decision', 'per_draw'), ('claim1', 'decision', 'L'), FG.S1, 'o')
        draws_and_l(F, 'b', '2-D UMAP, twenty draws (beside)', ds, i + 0.18, path, ('umap2', 'decision', 'per_draw'),
                    ('umap2', 'decision', 'L'), FG.S2, 's')
    F.line('b', 0, 'L = 0: no more change than on the 50 principal components')
    FG.finish_axes(bx, [FG.dlabel(ds, sep='\n') for ds in more], rotate=0)
    bx.set_title('(b) ten draws and twenty', loc='left')
    for a_ in (ax, bx):
        for t in a_.get_xticklabels():
            t.set_fontsize(6.5)
    FG.legend_below(F.fig, [FG.handle('2-D UMAP, L as frozen', FG.S1), FG.handle('2-D PCA, L (beside)', COLOUR, 'D'),
                            FG.handle('2-D UMAP over twenty draws, L (beside)', FG.S2, 's'),
                            FG.handle('a draw\'s value', FG.MUTED, 'o'),
                            FG.handle('L = 0', FG.MUTED, line=True)], ncol=5)
    F.fig.tight_layout(rect=(0, 0.08, 1, 1))
    return F


# ------------------------------------------------------------------------------------------------------------ F4b
STATE_ONLY = os.path.join(BESIDE, 'round2', 'state_only', 'state_only.json')
# claim 3's state-only references (state_only.py): the triplet files' name, the label drawn, marker, size, and the
# label's offset in points (left of the point where the offset is negative); F4's entrants hold o, X and D
F4B_REFS = (('reader of the truth (ridge on the base progenitors)', 'reader of the truth', '*', 70, (5, -9)),
            ('state-only transfer reference', 'transfer reference', 's', 26, (5, -9)),
            ("reference trained on each member's own clones", 'own clones', '^', 30, (-5, 4)))
# F4's entrant labels that F4b moves, by the coordinating session's reading: CellRank's ran into StationaryOT's in
# LineageSim (as in F4), and StationaryOT's covered the own-clones triangle in Wright-Fisher. (panel, entrant): the
# label's offset in points and its alignment; only the label moves, never its point
F4B_MOVED = {('lineagesim', 'cellrank'): ((-3, 3), 'right'), ('wf', 'statot'): ((3, -9), 'left')}


def hold(ax, pts, pad=0.06):
    """Widen a family's panel where a point lies beyond F4's axes or within pad of their range from an edge (the left
    edge, |R_B| = 0, kept); F4's region is then drawn to the new top."""
    (x0, x1), (y0, y1) = ax.get_xlim(), ax.get_ylim()
    xs, ys = [p[0] for p in pts], [p[1] for p in pts]
    nx1 = max(x1, max(xs) + pad * (x1 - x0))
    ny0, ny1 = min(y0, min(ys) - pad * (y1 - y0)), max(y1, max(ys) + pad * (y1 - y0))
    ax.set_xlim(x0, nx1)
    ax.set_ylim(ny0, ny1)
    for p in ax.patches:
        if p.get_gid() == 'definition|region':
            p.set_height(max(ny1, 0.5) - p.get_y())
    return (x0, x1, y0, y1) != (x0, nx1, ny0, ny1)


def f4b(src, decision):
    """F4 as frozen, then claim 3's three state-only references, each at its mean |R_B| and mean R_P, in each family's
    panel."""
    if not os.path.exists(STATE_ONLY):
        return None
    so, sf = load(STATE_ONLY), rel(STATE_ONLY)
    F = FG.f4(src, decision)
    F.key = 'F4b'
    F.title = ('Claim 3, with the state-only references beside the verdict: F4 as frozen, and in each family the '
               'reader of the truth (the positive control), the state-only transfer reference and the reference '
               'trained on each member\'s own clones')
    F.notes += [
        'Beside the verdict (round 2, item 3; notes/benchmark/BESIDE_ROUND2_2026-12-01.md), in green, a marker each: '
        'the three references that the triplets\' frozen score files hold beside the entrants '
        '(results/benchmark/staged/scores/calibrated/), each at its mean |R_B| and mean R_P over the seeds where both '
        'are defined, by decide.claim3_entrant\'s rule (results/benchmark/beside/round2/state_only/state_only.json):',
        'the reader of the truth (section 9.3), a ridge regression of the base member\'s progenitors\' true '
        'probability on their expression, applied to every member\'s progenitors. Its R_B is 0 by construction, and '
        'its R_P marks what the progenitors\' states carry of the change: the positive control;',
        'the state-only transfer reference (section 6.4), k-nearest neighbours trained on the base member\'s clones; '
        'it understates what state carries in the simulations\' noisy dimensions (section 9.3);',
        'the reference trained on each member\'s own clones: reported, not checked (section 9.3).',
        'None of these is an entrant, and no verdict rests on them. A family\'s axes widen only where a reference lies '
        'beyond F4\'s, and F4\'s region is drawn to the new top; the references at |R_B| = 0 sit on the left edge.']
    widened = []
    for fam in [k for k in F.axes if k != 'real']:     # F4's family panels
        ax = F.axes[fam]
        pts = []
        for name, label, marker, size, off in F4B_REFS:
            place = ('families', fam, 'references', name)
            rec = FG.value_at(so, place) or {}
            x, y = FG.number(rec.get('mean_abs_R_B')), FG.number(rec.get('mean_R_P'))
            if x is None or y is None:
                F.record(fam, 'beside', label, 'no value', None, None, sf, place + ('mean_R_P',),
                         note=f"evaluated on {rec.get('evaluated')} of {rec.get('seeds')} seeds")
                continue
            ax.scatter([x], [y], s=size, marker=marker, color=COLOUR, edgecolors=COLOUR, linewidths=1.0, zorder=5,
                       clip_on=False, gid=f'point|beside|{label}')
            ax.annotate(label, (x, y), xytext=off, textcoords='offset points', fontsize=7, color=FG.INK2,
                        ha='left' if off[0] >= 0 else 'right', gid=f'label|beside|{label}')
            F.record(fam, 'beside', label, 'point x', x, x, sf, place + ('mean_abs_R_B',))
            F.record(fam, 'beside', label, 'point', x, y, sf, place + ('mean_R_P',), note=rec.get('note', ''))
            pts.append((x, y))
        if pts and hold(ax, pts):
            widened.append(fam)
    moved = []
    for (fam, e), (off, ha) in F4B_MOVED.items():
        hits = [t for t in F.axes[fam].texts if t.get_text() == FG.short(e)]
        if len(hits) != 1:
            raise ValueError(f'F4b: F4\'s label for {e} in {fam} found {len(hits)} times, not once')
        hits[0].xyann = off
        hits[0].set_ha(ha)
        where = ('upper ' if off[1] > 0 else 'lower ') + ('left' if off[0] < 0 else 'right')
        moved.append(f"{FG.short(e)}'s in {fam} (to the {where} of its point)")
    if widened:
        F.notes.append(f"Widened beyond F4's axes: {', '.join(widened)}.")
    F.notes.append(f"Moved, so that no label covers a mark or another label (the points as F4 draws them): "
                   f"{', '.join(moved)}.")
    old = F.fig.legends[0]                             # F4's legend, its entries kept and the references' added
    handles, labels = list(old.legend_handles), [t.get_text() for t in old.get_texts()]
    old.remove()
    new = [FG.handle(f'{lab} (beside)', COLOUR, m) for _, lab, m, _, _ in F4B_REFS]
    F.fig.legend(handles=handles + new, labels=labels + [h.get_label() for h in new], loc='lower center', ncol=5,
                 bbox_to_anchor=(0.5, 0.0))
    F.fig.set_size_inches(12, 4.8)
    F.fig.tight_layout(rect=(0, 0.12, 1, 1))
    return F


# ------------------------------------------------------------------------------------------------------- the tables
def ci_text(ci):
    return '' if not ci or ci[0] is None else f'{ci[0]:.3g} to {ci[1]:.3g}'


def t2_beside(scores):
    """Rows of T2-beside: (dataset, row, kind, run, coverage, skill, CI, minus constant, its CI, minus the reference
    over the same cells, its CI, note, file)."""
    rows = []
    for ds in WITH_CLONES:
        if not os.path.exists(const_file(ds)):
            continue
        c = load(const_file(ds))
        cf = rel(const_file(ds))
        for e, r in c['runs']['matched'].items():
            d = r.get('minus_constant') or {}
            rows.append((ds, e, 'entrant (matched arm, frozen)', r.get('run'), r.get('coverage'), r.get('skill'),
                         r.get('skill_ci95'), d.get('difference'), d.get('ci95'), None, None,
                         '' if 'skill' in r else str(r.get('verdict', ''))[:120], cf))
        ref = c['reference']
        rows.append((ds, 'reference trained on clones', 'reference (frozen)', '-', ref.get('coverage'), ref['skill'],
                     ref['skill_ci95'], ref['minus_constant']['difference'], ref['minus_constant']['ci95'], None, None,
                     '', cf))
        k = c['constant']['scores']
        rows.append((ds, 'clone-mean constant', 'reference beside', '-', k.get('coverage'), k['skill'],
                     k['skill_ci95'], None, None, None, None,
                     f"cross-fitted on the reference's folds; in-sample {c['constant_in_sample']['skill']:.3g}", cf))
        r = load(refs_file(ds))
        rf = rel(refs_file(ds))
        for name, label in (('floor_centroid', 'nearest centroid'), ('floor_absorption', 'undirected absorption')):
            f = r['floors'][name]
            m = f.get('minus_reference') or {}
            rows.append((ds, label, 'reference beside', name, f.get('coverage'), f.get('skill'), f.get('skill_ci95'),
                         None, None, m.get('difference'), m.get('ci95'), '' if 'skill' in f else f.get('verdict', ''),
                         rf))
        lo = r['lineageot']
        if 'not_applicable' in lo:
            rows.append((ds, 'LineageOT (held-out clones)', 'reference beside', '-', None, None, None, None, None,
                         None, None, 'not applicable: ' + lo['not_applicable'], rf))
        else:
            run, m = lo['run'], lo.get('minus_reference') or {}
            rows.append((ds, 'LineageOT (held-out clones)', 'reference beside', 'lineageot', run.get('coverage'),
                         run.get('skill'), run.get('skill_ci95'), None, None, m.get('difference'), m.get('ci95'),
                         (f"over {lo['held_out_clones']} held-out clones ({lo['held_out_cells']} cells); the reference "
                          f"there {lo['reference_same_cells']['skill']:.3g}") if 'skill' in run
                         else str(run.get('verdict', ''))[:160], rf))
        if os.path.isfile(fair_file(ds)):
            fair = load(fair_file(ds))
            ref, diff = fair['fair_reference'], fair['fair_minus_cross_fitted']
            rows.append((ds, 'equal-training kNN', 'reference beside', 'knn', ref['coverage'], ref['skill'],
                         ref['skill_ci95'], None, None, diff['difference'], diff['ci95'],
                         "Same training and test clones as LineageOT. Difference relative to cross-fitted kNN "
                         "on these test cells.", rel(fair_file(ds))))
    return rows


T2B_COLS = ('dataset', 'row', 'kind', 'run', 'coverage', 'skill', 'skill_ci95', 'minus_constant',
            'minus_constant_ci95', 'minus_reference_same_cells', 'minus_reference_ci95', 'note', 'file')


def fmt(v):
    if v is None:
        return ''
    if isinstance(v, float):
        return f'{v:.3g}' if np.isfinite(v) else ''
    if isinstance(v, list):
        return ci_text(v)
    return str(v)


def write_tsv(path, cols, rows):
    with open(path, 'w') as fh:
        fh.write('\t'.join(cols) + '\n')
        for r in rows:
            fh.write('\t'.join(fmt(v).replace('\t', ' ').replace('\n', ' ') for v in r) + '\n')


def flags_rows():
    fl = load(os.path.join(BESIDE, 'references', 'flags.json'))
    np_rows = [(ds, f['where'], f['run'], f['rows_sum_off_1'], f['rows_with_estimate'], f['sum_range_of_off_rows'],
                f['rows_with_value_below_0'], f['rows_with_value_above_1'],
                '; '.join(f['used_by_the_scorer']) if f['used_by_the_scorer'] else 'no', f.get('skill_as_scored'),
                f.get('skill_rows_divided_by_their_sum'))
               for ds, lst in fl['not_probabilities'].items() for f in lst]
    cov_rows = [(ds, f['arm'], f['entrant'], f['run'] or '-', f['coverage'], f['skill'], f['skill_covered'],
                 f.get('note', '')) for ds, lst in fl['low_coverage'].items() for f in lst]
    return np_rows, cov_rows


FLAG_COLS = ('dataset', 'where', 'run', 'rows_sum_off_1', 'rows_with_estimate', 'sum_range_of_off_rows',
             'rows_with_value_below_0', 'rows_with_value_above_1', 'used_by_the_scorer', 'skill_as_scored',
             'skill_rows_divided_by_their_sum')
COV_COLS = ('dataset', 'arm', 'entrant', 'run', 'coverage', 'skill_filled', 'skill_over_covered_cells', 'note')
SIZE_COLS = ('dataset', 'larger', 'entrant', 'skill_L', 'coverage_L', 'skill_larger', 'coverage_larger',
             'larger_minus_L', 'larger_minus_L_ci95', 'mean_tv_distance', 'cells_covered_in_both',
             'share_on_added_fates', 'verdict_larger', 'machine', 'file')


def size_rows():
    rows = []
    for ds, label, path in size_files():
        rec = load(path)
        for e, r in rec['entrants'].items():
            d = r.get('larger_minus_L') or {}
            rows.append((ds, f"{label} ({rec['cells_larger']:,} cells)", e, r.get('skill_L'), r.get('coverage_L'),
                         r.get('skill_larger'), r.get('coverage_larger'), d.get('difference'), d.get('ci95'),
                         r.get('mean_tv_distance'), r.get('cells_covered_in_both'), r.get('share_on_added_fates'),
                         'finished' if r.get('skill_larger') is not None else r.get('verdict_larger'),
                         r.get('machine_larger', 'laptop'), rel(path)))
    return rows


def md_table(cols, rows, keep=None):
    keep = keep or list(range(len(cols)))
    out = ['| ' + ' | '.join(cols[i] for i in keep) + ' |', '|' + '---|' * len(keep)]
    out += ['| ' + ' | '.join(fmt(r[i]) for i in keep) + ' |' for r in rows]
    return out


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument('--out', default=OUT)
    a = ap.parse_args(argv)
    os.makedirs(a.out, exist_ok=True)
    decision = load(os.path.join(CONFIRM, 'decision.json'))
    scores = TB.read_scores(os.path.join(CONFIRM, 'scores'))
    src = {ds: f'scores/{ds}.json' for ds in scores}
    src['decision'] = 'decision.json'
    figs = [f1b(src, decision, scores)]
    for extra in (fs_sizes(), f2b(), f4b(src, decision)):
        if extra is not None:
            figs.append(extra)
    meta = [dict(label=lab, path=rel(p), bytes=os.path.getsize(p), sha256=TB.sha256(p)) for lab, p in
            [('decision.json', os.path.join(CONFIRM, 'decision.json'))]
            + [(f'scores/{ds}.json', os.path.join(CONFIRM, 'scores', f'{ds}.json')) for ds in scores]
            + [(rel(const_file(ds)), const_file(ds)) for ds in WITH_CLONES]
            + [(rel(refs_file(ds)), refs_file(ds)) for ds in WITH_CLONES]
            + [(rel(fair_file(ds)), fair_file(ds)) for ds in WITH_CLONES if os.path.isfile(fair_file(ds))]
            + [(rel(p), p) for _, _, p in size_files()]
            + [(rel(os.path.join(CLAIM1_SCORES, f'{k}_{ds}.json')), os.path.join(CLAIM1_SCORES, f'{k}_{ds}.json'))
               for k, ids in (('pca2', PCA2_IDS), ('more', MORE_IDS)) for ds in ids
               if os.path.exists(os.path.join(CLAIM1_SCORES, f'{k}_{ds}.json'))]
            + ([(rel(STATE_ONLY), STATE_ONLY)] if os.path.exists(STATE_ONLY) else [])]
    FG.save(figs, a.out, meta)
    t2 = t2_beside(scores)
    write_tsv(os.path.join(a.out, 'T2-beside.tsv'), T2B_COLS, t2)
    npr, cov = flags_rows()
    write_tsv(os.path.join(a.out, 'S-flags-not-probabilities.tsv'), FLAG_COLS, npr)
    write_tsv(os.path.join(a.out, 'S-flags-coverage.tsv'), COV_COLS, cov)
    sz = size_rows()
    write_tsv(os.path.join(a.out, 'S-sizes.tsv'), SIZE_COLS, sz)
    md = ['# Tables beside the frozen verdicts', '',
          'Written by benchmark/beside/report.py from the frozen scores and the beside analyses\' outputs '
          '(results/benchmark/beside/); no verdict, rule or frozen table changes. The figures are in figures.md.', '',
          '## T2-beside: accuracy with the references beside the verdicts (the primary minimum)', '',
          'Each entrant\'s skill as frozen (the matched arm) with its difference from the clone-mean constant, paired '
          'over the scorer\'s draws of clones, followed by the frozen and additional references. '
          'LineageOT and equal-training kNN use the same development clones and test cells. The frozen second square '
          'restricts the existing cross-fitted predictions to those test cells. The reserved quarter is excluded. '
          'All values: T2-beside.tsv.', '']
    for ds in WITH_CLONES:
        sub = [r for r in t2 if r[0] == ds]
        if sub:
            md += [f'### {FG.dlabel(ds)}', ''] + md_table(T2B_COLS, sub, [1, 2, 5, 6, 7, 8, 4, 11]) + ['']
    md += ['## S-flags: rows that are not probabilities, and coverage under half', '',
           'From results/benchmark/beside/references/flags.json (summary.md there says how each is read).', '']
    md += md_table(FLAG_COLS, npr) + ['', ''] + md_table(COV_COLS, cov) + ['']
    md += ['## S-sizes: the runs at L against larger runs', '',
           'From results/benchmark/beside/sizes/ (the matrix\'s runs at 49,116 cells) and, once scored, '
           'results/benchmark/beside/truesize/scores/ (item 3\'s true-size runs, with each run\'s machine). '
           'FS-sizes draws them.', '']
    md += md_table(SIZE_COLS, sz, [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 12, 13]) + ['']
    with open(os.path.join(a.out, 'tables.md'), 'w') as fh:
        fh.write('\n'.join(md) + '\n')
    with open(os.path.join(a.out, 'record.md'), 'w') as fh:
        fh.write('# Record: the report\'s additions beside the frozen verdicts\n\n'
                 f'- Code: benchmark/beside/report.py at {commit()}.\n'
                 '- Read: decision.json and scores/<id>.json (the frozen scores), and the beside analyses\' outputs '
                 'under results/benchmark/beside/ (constant/, references/, sizes/, truesize/scores/, claim1/scores/, '
                 'round2/lineageot_fair/ and round2/state_only/). The manifest lists the source hashes.\n'
                 f"- Written: {', '.join(F.key for F in figs)} (PDF, PNG, provenance), figures.md, manifest.json, "
                 'T2-beside.tsv, S-flags-not-probabilities.tsv, S-flags-coverage.tsv, S-sizes.tsv, tables.md.\n')
    return figs


def commit():
    import subprocess
    try:
        head = subprocess.run(['git', '-C', ROOT, 'rev-parse', 'HEAD'], capture_output=True, text=True,
                              check=True).stdout.strip()
        dirty = subprocess.run(['git', '-C', ROOT, 'status', '--porcelain', '--', 'benchmark'], capture_output=True,
                               text=True, check=True).stdout.strip()
        return head + (' (benchmark/ has uncommitted changes)' if dirty else '')
    except (OSError, subprocess.CalledProcessError):
        return 'unknown'


if __name__ == '__main__':
    main()
