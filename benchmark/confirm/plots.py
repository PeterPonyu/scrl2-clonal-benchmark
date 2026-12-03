"""The report's figures (section 10), plotted from the scoring's result files alone (A12, written after the first
reading of the confirmation results, 2026-11-30 20:20:07; no rule changes): decision.json (its form without Watermelon,
Watermelon beside from its other form), scores/<id>.json, simulations.json and the run records with their snapshots'
manifests (the tables' cost, T13). It computes no new number: every plotted value is a value of those files, copied,
and each figure's provenance (F<n>.provenance.tsv beside it) names every mark's file and place. Two conversions, named
in F6's provenance: a run's elapsed wall-clock time, which its record writes as text (m:ss.ss or h:mm:ss.ss), is
plotted in seconds; and (A13) the scope's memory peak, which it writes as systemd's text with a binary unit (579.8M,
32G), in KiB, the unit of max_rss_kb. For the reader (A13) the entrants are named (CellRank, StationaryOT, ...) and each
dataset is its id with the protocol's short name and first author ('C2 cytokine (Weinreb)'); the provenance keeps the
ids.

The rules, as the tables' (benchmark/confirm/tables.py):
- No figure selects by value. Each figure's scope is every entry of its files in the fixed order (the protocol's
  dataset order, the entrants in score.ENTRANTS' order, decide's CLAIM1 and CLAIM23 for the claims); an entry without a
  value is drawn as 'no value' (a cross on the panel's foot) and named so in the provenance.
- The reference lines are the protocol's definitions, not data: skill 0 (the abundance floor, section 5.3), L 0 and a
  ratio of 1 (claim 1, section 9.1), D and E 0 (section 9.2), claim 3's region |R_B| <= 0.2 and R_P >= 0.5 (section
  9.3); each is named in the provenance as a definition.
- Colour: the first three slots of the validated categorical palette (they pass every check all-pairs: worst CVD
  Delta E 9.2, normal vision 24.0; the third, below 3:1 on the surface, is relieved by the legend, a marker shape of its
  own and the provenance table), the sequential blue ramp for F5's heatmaps; identity by position, facet or label.
- No fitted line and no smoothing. Plain matplotlib, a PDF and a PNG of each figure.

The figures:
  F1  accuracy: each entrant's skill with its 95% interval per dataset (the matched-input arm, the primary minimum),
      the references beside, the floor's line; the datasets in the verdicts, Watermelon beside, those the decision
      lists outside every verdict, then tier 1b (A13: by the scores' tier; section 2.3's point 4 named where not met;
      a y-axis shared within each group alone)
  F2  claim 1: L per dataset with its draws (eligible filled) and its interval where the scores hold one (the clones'
      bootstrap, draws held fixed: ruling R9's form, copied), the 3-D UMAP's L beside; each entrant's paired ratio per
      draw (A13: on a log axis, open where no verdict rests on the dataset, a flat spread named); the simulations' L
      per seed (Wright-Fisher, LineageSim)
  F3  claim 2: D and E per dataset with their percentile intervals, the native arm and 49,116 cells beside (A13: open
      where no verdict rests on the dataset, the decision's reason in the note); the simulations' D and E per seed
      (Wright-Fisher, the diffusion)
  F4  claim 3: each entrant's mean |R_B| against its mean R_P per family, the region drawn and the check's states
      marked; the real-data R_B per entrant and dataset with its mean
  F5  stability: the scale-free change per source of instability, entrant and dataset (heatmaps, each cell's value
      printed by the tables' rounding; A13: the colour on a log scale, each panel over the datasets the matrix names
      for its kind, the others named)
  F6  cost: each run's time and peak memory against its snapshot's cells, per entrant, the unfinished runs marked
      (A13: the scope's own peak, max_rss_kb only where the record has none; a facet without a run says so)

Usage  env/matrix/bin/python -I -W ignore benchmark/confirm/plots.py
    plots the confirmation results into results/benchmark/confirm/figures/ (F<n>.pdf, .png, .provenance.tsv,
    figures.md, manifest.json), only once the development outputs (benchmark/confirm/plots_dev.py,
    results/benchmark/confirm/figures_dev) are committed and named in the ledger at their commit
"""
import json
import os
import re
import subprocess
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.colors import ListedColormap, LogNorm  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Rectangle  # noqa: E402
from matplotlib.ticker import LogFormatter, NullFormatter  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
for _p in (os.path.join(ROOT, 'benchmark'), os.path.join(ROOT, 'benchmark', 'stageb'), HERE):
    if _p not in sys.path:
        sys.path.insert(0, _p)
import decide as DEC  # noqa: E402
import score as SC  # noqa: E402
import tables as TB  # noqa: E402

CONFIRM = os.path.join(ROOT, 'results', 'benchmark', 'confirm')
SIMULATIONS = os.path.join(CONFIRM, 'simulations.json')
OUT = os.path.join(CONFIRM, 'figures')
DEV = os.path.join(CONFIRM, 'figures_dev')
ENTRANTS, CLAIM1, CLAIM23 = SC.ENTRANTS, DEC.CLAIM1, DEC.CLAIM23
REFERENCES = TB.REFERENCES

# the validated palette's first three categorical slots (all-pairs), the ink and chrome, the sequential blue ramp
S1, S2, S3 = '#2a78d6', '#eb6834', '#1baf7a'
INK, INK2, MUTED, GRID, AXIS, SURFACE = '#0b0b0b', '#52514e', '#898781', '#e1e0d9', '#c3c2b7', '#fcfcfb'
APART = '#f0efec'                       # the neutral grey behind a panel shown apart (outside every verdict, beside)
SEQ = ['#cde2fb', '#b7d3f6', '#9ec5f4', '#86b6ef', '#6da7ec', '#5598e7', '#3987e5', '#2a78d6', '#256abf', '#1c5cab',
       '#184f95', '#104281', '#0d366b']
SHORT = {'reference trained on clones': 'reference (clones)',
         'reference trained on clones (held-out clones)': 'reference (held-out)', 'lineageot': 'LineageOT'}
# A13: the entrants by their names, for the reader (the coordinating session's list of 2026-12-01); the provenance
# keeps the ids
NAMES = dict(cellrank='CellRank', palantir='Palantir', pba='PBA', fatecompass='FateCompass', statot='StationaryOT',
             stemnet='STEMNET', slingshot='Slingshot', scrl='scRL', moscot='moscot', wot='Waddington-OT',
             prescient='PRESCIENT')
SECTION_NAMES = {d: n for d, n, _, _ in TB.SECTION_2_4}
DEFINITION = 'definition'               # a provenance row's file for a reference line the protocol defines
plt.rcParams.update({'figure.facecolor': SURFACE, 'axes.facecolor': SURFACE, 'savefig.facecolor': SURFACE,
                     'axes.edgecolor': AXIS, 'axes.labelcolor': INK2, 'xtick.color': INK2, 'ytick.color': INK2,
                     'text.color': INK, 'axes.titlecolor': INK, 'axes.grid': True, 'grid.color': GRID,
                     'grid.linewidth': 0.5, 'axes.axisbelow': True, 'font.size': 8, 'axes.titlesize': 8.5,
                     'legend.fontsize': 7.5, 'legend.frameon': False, 'lines.linewidth': 1.4,
                     'svg.hashsalt': 'scrl2', 'pdf.compression': 6})


# ------------------------------------------------------------------------------------------------- the record
class Figure:
    """One figure: its matplotlib figure, and every mark it draws with its value and its file and place."""

    def __init__(self, key, title, notes=()):
        self.key, self.title, self.notes = key, title, list(notes)
        self.rows = []                                   # provenance: dict per mark
        self.axes = {}                                   # panel name -> axes
        self.fig = None

    def record(self, panel, series, item, kind, x, y, src, place, note=''):
        self.rows.append(dict(panel=panel, series=series, item=str(item), kind=kind, x=x, y=y, file=src,
                              place=json.dumps(list(place)) if place is not None else '', note=note))

    def point(self, panel, series, item, x, src, place, value, colour, marker='o', filled=True, size=22, note=''):
        """A point at (x, value), value the file's at place; no value: a cross on the panel's foot."""
        ax = self.axes[panel]
        if value is None:
            ax.scatter([x], [0], marker='x', s=18, color=MUTED, transform=ax.get_xaxis_transform(), clip_on=False,
                       zorder=3, gid=f'novalue|{series}|{item}')
            self.record(panel, series, item, 'no value', x, None, src, place, note)
            return
        ax.scatter([x], [value], s=size, marker=marker, color=colour if filled else SURFACE, edgecolors=colour,
                   linewidths=1.0, zorder=4, gid=f'point|{series}|{item}')
        self.record(panel, series, item, 'point', x, value, src, place, note)

    def interval(self, panel, series, item, x, src, place, pair, colour):
        """A vertical interval [lo, hi] at x, the pair the file's list at place; drawn only where both ends exist."""
        if not isinstance(pair, list) or len(pair) != 2 or pair[0] is None or pair[1] is None:
            if pair is not None:
                self.record(panel, series, item, 'no interval', x, None, src, place)
            return
        self.axes[panel].vlines([x], [pair[0]], [pair[1]], colors=colour, linewidth=1.2, zorder=3,
                                gid=f'interval|{series}|{item}')
        self.record(panel, series, item, 'interval low', x, pair[0], src, list(place) + [0])
        self.record(panel, series, item, 'interval high', x, pair[1], src, list(place) + [1])

    def line(self, panel, value, note, orientation='h'):
        """A reference line the protocol defines (not data)."""
        ax = self.axes[panel]
        (ax.axhline if orientation == 'h' else ax.axvline)(value, color=MUTED, linewidth=0.9, linestyle='--',
                                                           zorder=2, gid=f'definition|{note}')
        self.record(panel, 'definition', note, 'reference line', None, value, DEFINITION, None, note)


def value_at(obj, place):
    for k in place:
        if obj is None:
            return None
        if isinstance(obj, list):
            obj = obj[k] if isinstance(k, int) and k < len(obj) else None
        elif isinstance(obj, dict):
            obj = obj.get(k)
        else:
            return None
    return obj


def number(v):
    """A plotted number: a file's int or float (never a truth value or a text); anything else is no value."""
    return v if isinstance(v, (int, float)) and not isinstance(v, bool) else None


def seconds(text):
    """F6's one conversion: a record's elapsed wall-clock time as written (m:ss.ss or h:mm:ss.ss) in seconds."""
    if not isinstance(text, str) or not re.fullmatch(r'\d+(:\d{2}){1,2}(\.\d+)?', text.strip()):
        return None
    parts = text.strip().split(':')
    total = 0.0
    for p in parts:
        total = total * 60 + float(p)
    return total


def kib(text):
    """F6's second conversion (A13): the scope's memory peak as its record writes it (the run wrapper reads systemd's
    'memory peak' line: a number with a binary unit, 579.8M, 1.4G, 32G) in KiB, the unit of max_rss_kb (GNU time's
    kilobytes of 1,024 bytes); anything else ('unknown', absent) is no value."""
    m = re.fullmatch(r'(\d+(?:\.\d+)?)([KMGT])', text.strip()) if isinstance(text, str) else None
    return float(m.group(1)) * 1024 ** 'KMGT'.index(m.group(2)) if m else None


def peak(rec):
    """F6's peak memory for a run (A13): the scope's own peak (scope_memory_peak, the cgroup's) in KiB where its record
    has it, else max_rss_kb as written; (place, value, note)."""
    v = kib(rec.get('scope_memory_peak'))
    if v is not None:
        return ('scope_memory_peak',), v, 'KiB from the scope\'s text (scope_memory_peak)'
    return ('max_rss_kb',), number(rec.get('max_rss_kb')), 'max_rss_kb as written: the record has no scope peak'


def short(name):
    """An entrant's or a reference's name for the reader."""
    return SHORT.get(name) or NAMES.get(name, name)


def dlabel(ds, sep=' '):
    """A dataset for the reader (A13): its id, the protocol's short name (score.NAME_OF) and the first author section
    2.4's table names, or where it names none the words in its brackets ('C2 cytokine (Weinreb)'), joined by sep; the
    provenance keeps the id."""
    name, code = SECTION_NAMES.get(ds), SC.NAME_OF.get(ds)
    if not name or not code:
        return ds
    m = re.search(r'([A-Z][\w-]+)(?:, [A-Z][\w-]+)* et al\.', name) or re.search(r'\(([^)]*)\)', name)
    return sep.join([ds, code] + ([f'({m.group(1)})'] if m else []))


def claim_labels(decision, claim, datasets, sep='\n'):
    """Each dataset's label in a claim's figure, with the words of claim_status where no verdict rests on it."""
    return [dlabel(d, sep) + (f'\n{w}' if w else '') for d, (_, w) in
            ((d, claim_status(decision, claim, d)) for d in datasets)]


def claim_status(decision, claim, ds):
    """(filled, words) for a dataset in a claim's figure (A13): filled where a verdict of the claim rests on it, open
    where none does, with the decision's reason in words: beside (Watermelon), outside every verdict, not eligible."""
    first, _ = forms_of(decision)
    if ds in TB_BESIDE:
        return False, 'beside: Watermelon'
    rec = value_at(first, (claim, 'datasets', ds))
    if not isinstance(rec, dict):
        outside = (((first or {}).get('datasets') or {}).get('outside_every_verdict')) or {}
        return False, 'outside every verdict' if ds in outside else 'not in the claim'
    return (True, '') if rec.get('eligible') is not False else (False, 'not eligible')


def why_open(decision, claim, datasets):
    """The figure's note on its open marks: each dataset on which no verdict of the claim rests, with the decision's
    reason (why_not, copied) where it gives one."""
    first, with_w = forms_of(decision)
    parts = []
    for ds in datasets:
        filled, words = claim_status(decision, claim, ds)
        if filled:
            continue
        form = with_w if ds in TB_BESIDE else first
        why = value_at(form, (claim, 'datasets', ds, 'why_not'))
        parts.append(f'{ds}, {words}' + (f" (the decision: '{why}')" if words == 'not eligible' and why else ''))
    return ('Open marks: a dataset on which no verdict of this claim rests: ' + '; '.join(parts) + '.') if parts else ''


def grid_of(n, cols):
    rows = -(-n // cols) if n else 1
    return rows, cols


def finish_axes(ax, labels, rotate=90):
    ax.set_xticks(range(len(labels)))
    ax.set_xticklabels(labels, rotation=rotate, fontsize=7)
    ax.set_xlim(-0.6, len(labels) - 0.4)
    ax.tick_params(length=2)


class PlainLog(LogFormatter):
    """A log axis's tick labels as plain numbers (matplotlib's choice of the ticks it labels kept)."""

    def _num_to_string(self, x, vmin, vmax):
        return f'{x:g}'


def plain_log(axis):
    """A log axis labelled in plain numbers: the decades, and below two decades some of the ticks between them."""
    axis.set_major_formatter(PlainLog())
    axis.set_minor_formatter(PlainLog(labelOnlyBase=False, minor_thresholds=(2, 0.5)))


def legend_below(fig, handles, ncol=None):
    fig.legend(handles=handles, loc='lower center', ncol=ncol or len(handles), bbox_to_anchor=(0.5, 0.0))


def handle(label, colour, marker='o', filled=True, line=False):
    if line:
        return Line2D([], [], color=colour, linestyle='--', linewidth=0.9, label=label)
    return Line2D([], [], color=colour, marker=marker, linestyle='', markerfacecolor=colour if filled else SURFACE,
                      markeredgecolor=colour, label=label)


# -------------------------------------------------------------------------------------------------- the groups
def forms_of(decision):
    """(the decision's form without Watermelon, its form with Watermelon beside or None); stage C's dry run: itself."""
    if decision is None:
        return None, None
    if 'without_watermelon' in decision:
        return decision['without_watermelon'], decision.get('with_watermelon_beside')
    return decision, None


IN_THE_VERDICTS, BESIDE, OUTSIDE = 'in the verdicts', 'beside tier 1: Watermelon', 'outside every verdict'


def groups(datasets, first, scores=None):
    """The datasets in the verdicts, Watermelon beside, those the decision lists outside every verdict, then each other
    tier by its scores' tier (tier 1b: analysed apart, no claim's verdict resting on it, section 2.2), each in the fixed
    order: a partition by the decision's lists and the scores' tier (a text), never by a value. (A13: the decision
    lists tier 1's datasets outside every verdict alone, so tier 1b was grouped with the verdicts before.)"""
    outside = set((((first or {}).get('datasets') or {}).get('outside_every_verdict')) or {})
    order = TB.dataset_order(datasets)

    def group(d):
        tier = ((scores or {}).get(d) or {}).get('tier')
        if d in TB_BESIDE:
            return BESIDE
        if d in outside:
            return OUTSIDE
        return IN_THE_VERDICTS if tier in (None, '1') else f'tier {tier}'
    named = [IN_THE_VERDICTS, BESIDE, OUTSIDE]
    named += [g for g in dict.fromkeys(group(d) for d in order) if g not in named]
    return [(g, d) for g in named for d in order if group(d) == g]


def panel_title(ds, group, record):
    """F1's panel title: the dataset, its group unless in the verdicts, and section 2.3's point 4 where its scores
    record it as not met (inclusion.condition_met false), copied."""
    extras = ([] if group == IN_THE_VERDICTS else [group]) + \
        (['point 4 not met'] if value_at(record, ('inclusion', 'condition_met')) is False else [])
    return dlabel(ds) + (f"\n({'; '.join(extras)})" if extras else '')


TB_BESIDE = ('C7',)


def form_root(decision, ds):
    """The decision's form and its root for a dataset: Watermelon from the form with it beside."""
    if decision is not None and 'without_watermelon' in decision and ds in TB_BESIDE:
        return 'with_watermelon_beside'
    return 'without_watermelon' if decision is not None and 'without_watermelon' in decision else None


def dplace(decision, ds, *rest):
    root = form_root(decision, ds)
    return ((root,) if root else ()) + tuple(rest)


# ---------------------------------------------------------------------------------------------------- figures
def f1(src, decision, scores):
    """F1, accuracy at the primary minimum, the matched-input arm."""
    first, _ = forms_of(decision)
    scope = [(g, ds) for g, ds in groups([d for d in scores if isinstance(scores[d].get('min2'), dict)
                                          and 'entrants' in scores[d]['min2']], first, scores)]
    F = Figure('F1', 'Accuracy: each entrant\'s skill with its 95% interval per dataset (the matched-input arm, the '
                     'primary minimum), the references beside; the abundance floor is skill 0 by definition',
               [TB.NOTE_TEXT['rule1'], TB.NOTE_TEXT['watermelon'],
                'The panels\' groups: the datasets the verdicts rest on; Watermelon beside tier 1 (section 2.4); '
                'those the decision lists outside every verdict (outside_every_verdict); then tier 1b, by each '
                'dataset\'s scores (tier), analysed apart: no claim\'s verdict rests on it (section 2.2). A grey panel '
                'is one outside the verdicts. \'point 4 not met\': section 2.3\'s point 4 as the dataset\'s scores '
                'record it (inclusion.condition_met false); a dataset that does not meet it is reported outside every '
                'verdict (section 2.3), and the decision lists tier 1\'s.',
                'Each group\'s panels share a y-axis, set by their own values with the line of skill 0 in each (A13): '
                'the groups are not on one scale.'])
    rows, cols = grid_of(len(scope), 4)
    F.fig, axs = plt.subplots(rows, cols, figsize=(cols * 3.0, rows * 2.9 + 0.6), squeeze=False)
    first_of = {}                                           # A13: a y-axis shared within each group alone
    for k, (group, ds) in enumerate(scope):
        ax = axs[k // cols][k % cols]
        F.axes[ds] = ax
        if group in first_of:
            ax.sharey(first_of[group])
        else:
            first_of[group] = ax
        if k % cols == 0:
            ax.set_ylabel('skill')
        blk = scores[ds]['min2']
        ents = TB.ordered(blk['entrants'], ENTRANTS)
        refs = TB.ordered([r for r in blk['rows'] if r in REFERENCES], REFERENCES)
        names = ents + refs
        for i, e in enumerate(names):
            if e in ents:
                rec = blk['entrants'][e]
                base = ('min2', 'entrants', e, 'row')
                row = rec.get('row') if isinstance(rec, dict) else None
                colour, series = S1, 'entrant'
            else:
                base = ('min2', 'rows', e)
                row, rec = blk['rows'][e], None
                colour, series = S2, 'reference'
            F.interval(ds, series, e, i, src[ds], base + ('skill_ci95',), (row or {}).get('skill_ci95'), colour)
            F.point(ds, series, e, i, src[ds], base + ('skill',), number((row or {}).get('skill')), colour,
                    marker='o' if series == 'entrant' else 's',
                    note='' if row else f"no row: {(rec or {}).get('verdict', 'no run')}"[:120])
        F.line(ds, 0, 'abundance floor: skill 0 (section 5.3)')
        finish_axes(ax, [short(n) for n in names])
        ax.set_title(panel_title(ds, group, scores[ds]), loc='left')
        if group != IN_THE_VERDICTS:
            ax.set_facecolor(APART)
    for k in range(len(scope), rows * cols):
        axs[k // cols][k % cols].set_visible(False)
    legend_below(F.fig, [handle('entrant', S1), handle('reference', S2, 's'),
                         handle('abundance floor (skill 0)', MUTED, line=True),
                         handle('no estimate', MUTED, 'x')])
    F.fig.tight_layout(rect=(0, 0.05, 1, 1))
    return F


def f2(src, decision, scores, sims):
    """F2, claim 1."""
    first, with_w = forms_of(decision)
    dsrc = src.get('decision')
    c1 = (first or {}).get('claim1') or {}
    c1w = (with_w or {}).get('claim1') or {}
    datasets = TB.dataset_order(list((c1.get('datasets') or {})) + [d for d in (c1w.get('datasets') or {})
                                                                    if d in TB_BESIDE])
    ent_scope = [d for d in TB.dataset_order(scores) if isinstance(scores[d].get('claim1'), dict)
                 and isinstance(scores[d]['claim1'].get('inputs'), dict)]
    fams = list(((sims or {}).get('claim1') or {}).get('simulations') or {})
    flats = []                                              # A13: the runs whose spread is flat in a space or both
    for ds in ent_scope:
        for e in CLAIM1:
            run = value_at(scores[ds], ('claim1', 'inputs', 'runs', e)) or {}
            sp = {s: number(run.get(f'spread_{s}')) for s in ('pca', 'umap')}
            if any(v is not None and v < DEC.FLAT for v in sp.values()):
                flats.append((ds, e, sp))
    F = Figure('F2', 'Claim 1: L per dataset with its draws (filled: a verdict rests on it) and its interval where the '
                     'scores hold one (the clones\' bootstrap, draws held fixed), the 3-D UMAP\'s L beside; each '
                     'entrant\'s paired ratio per draw; the simulations\' L per seed',
               [TB.NOTE_TEXT['watermelon'], TB.NOTE_TEXT['not_in_matrix'],
                'L is the mean over the draws of the log of the median entrant\'s paired ratio (section 9.1): 0 is no '
                'difference between the spaces; a paired ratio of 1 likewise.',
                'The top panel: L\'s interval is the clones\' bootstrap with the draws held fixed (ruling R9: the '
                'percentile interval over the clones\' bootstrap, the perturbation draws held fixed, which leaves out '
                'the draws\' spread s_d^2 / n), copied from each dataset\'s scores '
                '(claim1.variance.ci95_clones_draws_held_fixed) where it is there. Tier 2 has no clones, so no '
                'interval: its variance is the draws\' alone (s_d^2 / n), and its draws stand alone. No normal '
                'interval is computed.',
                why_open(decision, 'claim1', TB.dataset_order(set(datasets) | set(ent_scope))),
                'The paired ratios are drawn on a log axis, as section 9.1 takes their log; a panel holding a ratio at '
                'or below 0 would be drawn on a linear axis and say so in its title.'] +
               (['\'flat spread\' under a dataset in an entrant\'s ratio panel: that entrant\'s spread on all cells is '
                 'below 0.01 (the flatness of claim 2 and of ruling R15) in the PCA run or the UMAP run or both, as '
                 'the dataset\'s scores give it (claim1.inputs.runs), so its paired ratios there are set by that flat '
                 'spread: ' + '; '.join(f"{short(e)} on {ds} (PCA {TB.fmt(sp['pca'])}, UMAP {TB.fmt(sp['umap'])})"
                                         for ds, e, sp in flats) + '.'] if flats else []))
    F.notes = [n for n in F.notes if n]
    F.fig = plt.figure(figsize=(12, 11.4))
    gs = F.fig.add_gridspec(3, 4, height_ratios=(1.25, 1, 1))
    F.axes['L'] = F.fig.add_subplot(gs[0, :])
    for j, e in enumerate(CLAIM1):
        F.axes[f'ratio {e}'] = F.fig.add_subplot(gs[1, j])
    for j, fam in enumerate(fams[:4]):
        F.axes[f'simulations {fam}'] = F.fig.add_subplot(gs[2, j * 2:(j + 1) * 2] if len(fams) <= 2 else gs[2, j])
    ax = F.axes['L']
    for i, ds in enumerate(datasets):
        root = dplace(decision, ds, 'claim1', 'datasets', ds)
        rec = value_at(decision, root) or {}
        for k, v in enumerate(rec.get('per_draw') or []):
            F.point('L', 'draw', f'{ds} #{k + 1}', i - 0.25 + 0.5 * k / max(1, len(rec['per_draw']) - 1), dsrc,
                    root + ('per_draw', k), number(v), MUTED, size=8)
        F.point('L', 'L', ds, i, dsrc, root + ('L',), number(rec.get('L')), S1,
                filled=claim_status(decision, 'claim1', ds)[0], size=30)
        u3 = dplace(decision, ds, 'beside', 'claim1_umap3', 'L', ds)
        if value_at(decision, u3[:-1]) is not None and ds in (value_at(decision, u3[:-1]) or {}):
            F.point('L', '3-D UMAP', ds, i + 0.3, dsrc, u3, number(value_at(decision, u3)), S2, marker='D', size=20)
        held = ('claim1', 'variance', 'ci95_clones_draws_held_fixed')     # R9's interval, where the scores hold it
        if ds in scores and value_at(scores[ds], held[:-1]) is not None:
            F.interval('L', 'L', ds, i, src[ds], held, value_at(scores[ds], held), S1)
    F.line('L', 0, 'L 0: no difference between the spaces (section 9.1)')
    finish_axes(ax, claim_labels(decision, 'claim1', datasets), rotate=0)
    ax.set_ylabel('L')
    ax.set_title('L per dataset, its draws and the 3-D UMAP\'s L', loc='left')
    for e in CLAIM1:
        p = f'ratio {e}'
        a = F.axes[p]
        drawn = []
        for i, ds in enumerate(ent_scope):
            ratios = scores[ds]['claim1']['inputs'].get('ratios', {}).get(e)
            filled = claim_status(decision, 'claim1', ds)[0]    # A13: open as the top panel's, with its words below
            if ratios is None:
                F.point(p, 'ratio', f'{ds}', i, src[ds], ('claim1', 'inputs', 'ratios', e), None, S1)
                continue
            for k, v in enumerate(ratios):
                F.point(p, 'ratio', f'{ds} #{k + 1}', i - 0.3 + 0.6 * k / max(1, len(ratios) - 1), src[ds],
                        ('claim1', 'inputs', 'ratios', e, k), number(v), S1, filled=filled, size=9)
                drawn += [number(v)] if number(v) is not None else []
        F.line(p, 1, 'a paired ratio of 1: the same change in both spaces (section 9.1)')
        flat_here = {ds for ds, e2, _ in flats if e2 == e}  # A13: 'flat spread' under a dataset whose spread is
        finish_axes(a, [lab + ('\nflat spread' if ds in flat_here else '') for ds, lab in
                        zip(ent_scope, claim_labels(decision, 'claim1', ent_scope, sep=' '))])
        log = bool(drawn) and min(drawn) > 0               # A13: a log axis, as section 9.1 takes the ratios' log;
        if log:                                             # a ratio at or below 0 would vanish there, so its panel
            a.set_yscale('log')                             # stays linear and says so
            plain_log(a.yaxis)
        a.set_title(f'{short(e)}: paired ratio per draw' + ('' if log or not drawn else
                                                            ' (a linear axis: a ratio at or below 0)'), loc='left')
    for fam in fams[:4]:
        p = f'simulations {fam}'
        a = F.axes[p]
        vals = sims['claim1']['simulations'][fam]
        for k, v in enumerate(vals):
            F.point(p, 'seed', f'#{k + 1}', k, 'simulations.json', ('claim1', 'simulations', fam, k), number(v),
                    S3, marker='^', size=14)
        F.line(p, 0, 'L 0: no difference between the spaces (section 9.1)')
        a.set_xlim(-1, len(vals))
        a.set_xlabel('seed (in the file\'s order)')
        cond = value_at(first, ('claim1', 'simulations', fam)) or {}
        a.set_title(f"simulations, {fam}: L per seed (the condition met: "
                    f"{TB.fmt(cond.get('met'))}, {TB.fmt(cond.get('n'))} of {TB.fmt(cond.get('seeds'))} seeds)",
                    loc='left')
    legend_below(F.fig, [handle('L; its interval: clones\' bootstrap, draws held fixed', S1),
                         handle('open: no verdict rests on the dataset (its words below it)', S1, filled=False),
                         handle('L, a draw', MUTED), handle('the 3-D UMAP\'s L', S2, 'D'),
                         handle('a seed\'s L', S3, '^'), handle('no value', MUTED, 'x'),
                         handle('the null (L 0; ratio 1)', MUTED, line=True)], ncol=4)
    F.fig.tight_layout(rect=(0, 0.05, 1, 1))
    return F



def f3(src, decision, scores, sims):
    """F3, claim 2."""
    first, with_w = forms_of(decision)
    dsrc = src.get('decision')
    c2 = (first or {}).get('claim2') or {}
    c2w = (with_w or {}).get('claim2') or {}
    datasets = TB.dataset_order(list((c2.get('datasets') or {})) + [d for d in (c2w.get('datasets') or {})
                                                                    if d in TB_BESIDE])
    fams = list(((sims or {}).get('claim2') or {}).get('simulations') or {})
    F = Figure('F3', 'Claim 2: D and E per dataset with their percentile intervals (the matched-input arm), the '
                     'native arm and 49,116 cells beside (open: no verdict rests on the dataset); the simulations\' D '
                     'and E per seed',
               [TB.NOTE_TEXT['watermelon'], why_open(decision, 'claim2', datasets), TB.NOTE_TEXT['flat'],
                TB.NOTE_TEXT['at_49116'], TB.NOTE_TEXT['native']])
    F.notes = [n for n in F.notes if n]
    F.fig = plt.figure(figsize=(12, 8.2))
    gs = F.fig.add_gridspec(2, 4, height_ratios=(1.3, 1))
    for j, eff in enumerate(('D', 'E')):
        F.axes[eff] = F.fig.add_subplot(gs[0, j * 2:(j + 1) * 2])
    for j, (fam, eff) in enumerate([(f, e) for f in fams[:2] for e in ('D', 'E')]):
        F.axes[f'simulations {fam} {eff}'] = F.fig.add_subplot(gs[1, j])
    for eff in ('D', 'E'):
        for i, ds in enumerate(datasets):
            root = dplace(decision, ds, 'claim2', 'datasets', ds)
            filled = claim_status(decision, 'claim2', ds)[0]      # A13: C8 (not eligible) and C7 (beside) open
            F.interval(eff, 'matched', ds, i - 0.18, f'scores/{ds}.json' if ds in scores else None,
                       ('claim2', 'variance', f'ci95_{eff}'),
                       value_at(scores.get(ds), ('claim2', 'variance', f'ci95_{eff}')) if ds in scores else None, S1)
            F.point(eff, 'matched', ds, i - 0.18, dsrc, root + (eff,), number(value_at(decision, root + (eff,))), S1,
                    filled=filled)
            if ds in scores:
                nb = ('claim2', 'native_beside', eff)
                F.point(eff, 'native', ds, i, f'scores/{ds}.json', nb, number(value_at(scores[ds], nb)), S2,
                        marker='s', filled=filled)
            big = dplace(decision, ds, 'claim2', 'snapshot_size', 'effects', eff, 'flat_beside', 'datasets', ds,
                         'at_49116')
            if value_at(decision, big[:-1]) is not None:
                F.point(eff, 'at 49,116 cells', ds, i + 0.18, dsrc, big, number(value_at(decision, big)), S3,
                        marker='^', filled=filled)
        F.line(eff, 0, f'{eff} 0: no effect (section 9.2)')
        finish_axes(F.axes[eff], claim_labels(decision, 'claim2', datasets), rotate=0)
        F.axes[eff].set_title(f'{eff} per dataset', loc='left')
        F.axes[eff].set_ylabel(eff)
    for fam in fams[:2]:
        for eff in ('D', 'E'):
            p = f'simulations {fam} {eff}'
            vals = sims['claim2']['simulations'][fam][eff]
            for k, v in enumerate(vals):
                F.point(p, 'seed', f'#{k + 1}', k, 'simulations.json', ('claim2', 'simulations', fam, eff, k),
                        number(v), S1, size=10)
            F.line(p, 0, f'{eff} 0: no effect (section 9.2)')
            F.axes[p].set_xlim(-1, len(vals))
            F.axes[p].set_xlabel('seed (in the file\'s order)')
            F.axes[p].set_title(f'simulations, {fam}: {eff} per seed', loc='left')
    legend_below(F.fig, [handle('matched-input arm, with its interval', S1), handle('native arm', S2, 's'),
                         handle('at 49,116 cells (over the entrants with a value at both sizes)', S3, '^'),
                         handle('open: no verdict rests on the dataset (its words below it)', S1, filled=False),
                         handle('no value', MUTED, 'x'), handle('the null (0)', MUTED, line=True)], ncol=3)
    F.fig.tight_layout(rect=(0, 0.06, 1, 1))
    return F


STATE_MARKER = {'neither': 'o', 'departs': 'X', 'bounded': 'D'}      # decide's check states (its line 552)


def f4(src, decision):
    """F4, claim 3."""
    first, _ = forms_of(decision)
    dsrc = src.get('decision')
    root = dplace(decision, None, 'claim3')
    fams = list((value_at(decision, root + ('verdict', 'per_family')) or {}))
    states = value_at(decision, root + ('check', 'states')) or {}
    real = value_at(decision, dplace(decision, None, 'claim3_real', 'entrants')) or {}
    F = Figure('F4', 'Claim 3: each entrant\'s mean |R_B| against its mean R_P per family, the region |R_B| <= 0.2 and '
                     'R_P >= 0.5 drawn, the check\'s state marked by shape; the real-data R_B per entrant and dataset',
               [TB.NOTE_TEXT['sources']])
    F.fig = plt.figure(figsize=(12, 4.4))
    gs = F.fig.add_gridspec(1, 3)
    for j, fam in enumerate(fams[:2]):
        F.axes[fam] = F.fig.add_subplot(gs[0, j])
    F.axes['real'] = F.fig.add_subplot(gs[0, 2])
    for fam in fams[:2]:
        a = F.axes[fam]
        F.line(fam, 0.2, '|R_B| 0.2 (section 9.3)', orientation='v')
        F.line(fam, 0.5, 'R_P 0.5 (section 9.3)')
        missing = []
        for e in TB.ordered(value_at(decision, root + ('verdict', 'per_family', fam)) or {}, CLAIM23):
            pf = root + ('verdict', 'per_family', fam, e)
            rec = value_at(decision, pf) or {}
            x, y = number(rec.get('mean_abs_R_B')), number(rec.get('mean_R_P'))
            state = (states.get(e) or {}).get('state')
            if x is None or y is None:                      # named below the points, a cross beside its name
                missing.append((e, rec.get('evaluable')))
                F.record(fam, 'entrant', e, 'no value', None, None, dsrc, pf + ('mean_R_P',))
                continue
            a.scatter([x], [y], s=26, marker=STATE_MARKER.get(state, 'o'), color=S1, edgecolors=S1, zorder=4,
                      gid=f'point|entrant|{e}')
            a.annotate(short(e), (x, y), xytext=(3, 3), textcoords='offset points', fontsize=7, color=INK)
            F.record(fam, 'entrant', e, 'point x', x, x, dsrc, pf + ('mean_abs_R_B',))
            F.record(fam, 'entrant', e, 'point', x, y, dsrc, pf + ('mean_R_P',),
                     note=f'check state: {state}' if state else '')
        a.set_xlim(left=0)
        if missing:                                         # a band below the points for the entrants without one
            lo, hi = a.get_ylim()
            a.set_ylim(lo - 0.12 * (hi - lo) * len(missing), hi)
            for k, (e, ev) in enumerate(missing):
                pos = (0.97, 0.04 + 0.08 * k)
                a.scatter([pos[0]], [pos[1]], marker='x', s=18, color=MUTED, transform=a.transAxes, zorder=5,
                          clip_on=False, gid=f'novalue|entrant|{e}')
                a.annotate(f'{short(e)}: no value (evaluable: {TB.fmt(ev)})', pos, xytext=(-6, 0),
                           textcoords='offset points', xycoords='axes fraction', ha='right', va='center',
                           fontsize=7, color=INK2)
        lo, hi = a.get_ylim()                              # the region, once the points have set the limits
        a.add_patch(Rectangle((0, 0.5), 0.2, max(hi, 0.5) - 0.5, color=APART, zorder=1, gid='definition|region'))
        a.set_ylim(lo, max(hi, 0.5))
        F.record(fam, 'definition', 'the region', 'region', 0.2, 0.5, DEFINITION, None,
                 'claim 3\'s region: |R_B| <= 0.2 and R_P >= 0.5 (section 9.3)')
        a.set_xlabel('mean |R_B|')
        a.set_ylabel('mean R_P')
        a.set_title(f'{fam}: each entrant\'s means over its seeds', loc='left')
    a = F.axes['real']
    ents = TB.ordered(real, CLAIM23)
    for i, e in enumerate(ents):
        rb = (real[e] or {}).get('R_B') or {}
        dss = TB.dataset_order(rb)
        for k, ds in enumerate(dss):
            F.point('real', 'R_B', f'{e} {ds}', i - 0.25 + 0.5 * k / max(1, len(dss) - 1), dsrc,
                    dplace(decision, None, 'claim3_real', 'entrants', e, 'R_B', ds), number(rb[ds]), MUTED, size=9)
        F.point('real', 'mean', e, i, dsrc, dplace(decision, None, 'claim3_real', 'entrants', e, 'mean'),
                number((real[e] or {}).get('mean')), S1, marker='_', size=120)
    F.line('real', 0, 'R_B 0: no response to abundance (section 9.3)')
    finish_axes(a, [short(e) for e in ents])
    a.set_title('real data: R_B per dataset and its mean', loc='left')
    legend_below(F.fig, [handle(f'check: {s}', S1, m) for s, m in STATE_MARKER.items()] +
                 [handle('a dataset\'s R_B', MUTED), handle('its mean', S1, '_'),
                  handle('the region and the nulls (definitions)', MUTED, line=True)])
    F.fig.tight_layout(rect=(0, 0.08, 1, 1))
    return F


def f5(src, scores):
    """F5, stability: heatmaps of the scale-free change, each panel over the datasets the matrix names for its kind."""
    order = [d for d in TB.dataset_order(scores) if isinstance(scores[d].get('stability'), dict)]
    kinds = []
    for ds in order:
        for k, v in scores[ds]['stability'].items():
            if isinstance(v, dict) and isinstance(v.get('entrants'), dict) and k not in kinds:
                kinds.append(k)
    F = Figure('F5', 'Stability: the scale-free change per source of instability, entrant and dataset (each cell\'s '
                     'value printed by the tables\' rounding; grey: no value)',
               [TB.NOTE_TEXT['flat_stability'],
                'Each panel holds the datasets the matrix names for its kind (A13): those whose scores hold that kind, '
                'as the scorer writes it from the runs the matrix names (H1; tier 1 has seven kinds, tier 2 two, '
                'tier 1b none). The others are named over the panel as not in the matrix for this kind, and in the '
                'provenance; a grey cell is an entrant without a value on a dataset the matrix names.',
                'The colour is on a log scale in each panel, from its smallest value above 0 to its largest; a cell of '
                '0 takes the lowest colour, and each cell\'s value is printed. A panel holding a value below 0, or '
                'fewer than two values above 0, is coloured on a linear scale.'])
    scope = {k: [d for d in order if k in scores[d]['stability']] for k in kinds}      # A13: the matrix's datasets
    most = max([len(v) for v in scope.values()] or [1])
    rows, cols = grid_of(len(kinds), 2)
    F.fig, axs = plt.subplots(rows, cols, figsize=(cols * 6.4, rows * (0.34 * most + 1.9) + 0.4), squeeze=False)
    cmap = ListedColormap(SEQ)
    cmap.set_bad(GRID)
    for k, kind in enumerate(kinds):
        ax = axs[k // cols][k % cols]
        F.axes[kind] = ax
        here = scope[kind]
        ents = []
        for ds in here:
            for e in (scores[ds]['stability'].get(kind) or {}).get('entrants') or {}:
                if e not in ents:
                    ents.append(e)
        ents = TB.ordered(ents, ENTRANTS)
        grid = []
        for r, ds in enumerate(here):
            line = []
            for c, e in enumerate(ents):
                place = ('stability', kind, 'entrants', e, 'value')
                v = number(value_at(scores[ds], place))
                line.append(float('nan') if v is None else v)
                F.record(kind, 'cell', f'{ds} {e}', 'cell' if v is not None else 'no value', (r, c), v,
                         src[ds], place)
                if v is not None:
                    ax.text(c, r, TB.fmt(v, place), ha='center', va='center', fontsize=6, color=INK)
            grid.append(line)
        left = [d for d in order if d not in here]
        for ds in left:
            F.record(kind, 'dataset', ds, 'not in the matrix for this kind', None, None, src[ds], ('stability',),
                     note=f'scores/{ds}.json holds no stability block for {kind}')
        vals = [v for line in grid for v in line if v == v]
        pos = [v for v in vals if v > 0]                   # A13: colour on a log scale from the panel's smallest value
        norm = LogNorm(vmin=min(pos), vmax=max(pos), clip=True) \
            if pos and min(vals) >= 0 and min(pos) < max(pos) else None     # above 0 (a 0 takes the lowest colour)
        im = ax.imshow(grid if grid else [[float('nan')]], cmap=cmap, norm=norm, aspect='auto',
                       interpolation='nearest', gid=f'heatmap|{kind}')
        ax.set_xticks(range(len(ents)))
        ax.set_xticklabels([short(e) for e in ents], rotation=90, fontsize=7)
        ax.set_yticks(range(len(here)))
        ax.set_yticklabels([dlabel(d) for d in here], fontsize=7)
        ax.grid(False)
        ax.set_title(kind, loc='left', pad=13)
        if left:
            ax.text(0, 1.01, 'not in the matrix for this kind: ' + ', '.join(left), transform=ax.transAxes,
                    ha='left', va='bottom', fontsize=6.5, color=INK2)
        cb = F.fig.colorbar(im, ax=ax, fraction=0.04, pad=0.02,
                            label='scale-free change' + (' (log scale)' if norm is not None else ''))
        if norm is not None:
            plain_log(cb.ax.yaxis)
    for k in range(len(kinds), rows * cols):
        axs[k // cols][k % cols].set_visible(False)
    F.fig.tight_layout()
    return F


CELL_TICKS = (5000, 10000, 20000, 50000)


def f6(cost, files):
    """F6, cost: time and peak memory against cells, per entrant."""
    facets = list(ENTRANTS) + ['other runs']
    F = Figure('F6', 'Cost: each run\'s elapsed time (its record\'s text, in seconds) and peak memory (the scope\'s '
                     'peak in KiB; max_rss_kb where the record has none) against its snapshot\'s cells, per entrant; '
                     'a cross: a run that did not finish',
               [TB.NOTE_TEXT['cost'], TB.NOTE_TEXT['alone'], TB.NOTE_TEXT['culture_set_aside'],
                'Peak memory (A13): the scope\'s own peak (scope_memory_peak, the cgroup\'s, which the run wrapper '
                'reads from systemd\'s \'memory peak\' line as a number with a binary unit) plotted in KiB, where the '
                'record has it; max_rss_kb (GNU time\'s peak resident memory of the largest process, in KiB) only '
                'where it has none. Each point\'s field is named in the provenance. For a run killed at its cap, '
                'max_rss_kb is the wrapper\'s view of one process, not the run\'s peak.'])
    F.fig, axs = plt.subplots(2, len(facets), figsize=(len(facets) * 1.55, 5.2), sharex=True, sharey='row',
                              squeeze=False)
    for j, f in enumerate(facets):
        for r, what in enumerate(('time', 'memory')):
            F.axes[f'{what} {f}'] = axs[r][j]
    used = set()
    for item in cost or ():
        cells = number((files.get(item['manifest']) or {}).get('cells')) if item.get('manifest') else None
        for run, label in item['runs']:
            rec = files.get(label) or {}
            tool = SC.tool_of(run)
            f = tool if tool in ENTRANTS else 'other runs'
            used.add(f)
            done = rec.get('verdict') == 'finished'
            colour = S1 if str(rec.get('alone')) == '1' else S2
            item_id = f"{item['dataset']} {item['part']} {run}"
            for what, place, v, how in (('time', ('elapsed',), seconds(rec.get('elapsed')),
                                         'seconds from the elapsed text'), ('memory',) + peak(rec)):
                p = f'{what} {f}'
                if v is None or cells is None:
                    F.record(p, 'run', item_id, 'no value, not drawn', cells, None, label, place)
                    continue
                F.axes[p].scatter([cells], [v], s=14 if done else 22, marker='o' if done else 'x', color=colour,
                                  linewidths=1.0, zorder=4, gid=f'point|run|{item_id}')
                F.record(p, 'run', item_id, 'point', cells, v, label, place,
                         note=how + ('' if done else f"; not finished: {rec.get('verdict')}"))
                F.record(p, 'run', item_id, 'point x', cells, cells, item['manifest'], ('cells',))
    for j, f in enumerate(facets):
        for r, what in enumerate(('time', 'memory')):
            a = axs[r][j]
            a.set_xscale('log')
            a.set_yscale('log')
            a.set_xticks(CELL_TICKS)                        # fixed ticks: the axis, not a value
            a.set_xticklabels([f'{t // 1000}k' for t in CELL_TICKS])
            a.xaxis.set_minor_formatter(NullFormatter())
            a.tick_params(labelsize=6)
            if f not in used:                               # A13: a facet without a run says so
                a.text(0.5, 0.5, 'no run', transform=a.transAxes, ha='center', va='center', fontsize=7, color=MUTED)
            if r == 0:
                a.set_title(short(f), fontsize=7.5, loc='left')
            if r == 1:
                a.set_xlabel('cells', fontsize=7)
    axs[0][0].set_ylabel('elapsed (s)')
    axs[1][0].set_ylabel('peak memory (KiB)')
    legend_below(F.fig, [handle('made alone', S1), handle('not alone (shared slots)', S2),
                         handle('not finished', INK2, 'x')])
    F.fig.tight_layout(rect=(0, 0.06, 1, 1))
    return F


# ------------------------------------------------------------------------------------------------------ output
def save(figs, out, sources_meta):
    os.makedirs(out, exist_ok=True)
    md = ['# The report\'s figures', '',
          'Plotted by benchmark/confirm/plots.py from the files listed in manifest.json; every plotted value is a '
          'value of those files (F6\'s elapsed text plotted in seconds), and each figure\'s provenance TSV names every '
          'mark\'s file and place.', '']
    manifest = dict(sources=sources_meta, figures=[])
    for F in figs:
        F.fig.savefig(os.path.join(out, f'{F.key}.pdf'), metadata={'CreationDate': None, 'ModDate': None,
                                                                   'Producer': None, 'Creator': None})
        F.fig.savefig(os.path.join(out, f'{F.key}.png'), dpi=150, metadata={'Software': None})
        cols = ('panel', 'series', 'item', 'kind', 'x', 'y', 'file', 'place', 'note')
        with open(os.path.join(out, f'{F.key}.provenance.tsv'), 'w') as fh:
            fh.write('\t'.join(cols) + '\n')
            for r in F.rows:
                fh.write('\t'.join('' if r[c] is None else (repr(r[c]) if isinstance(r[c], float) else
                                                             re.sub(r'[\t\r\n]+', ' ', str(r[c]))) for c in cols) + '\n')
        marks = sum(1 for r in F.rows if r['kind'] in ('point', 'cell', 'interval low', 'interval high'))
        manifest['figures'].append(dict(key=F.key, title=F.title, notes=F.notes, files=[f'{F.key}.pdf', f'{F.key}.png',
                                        f'{F.key}.provenance.tsv'], provenance_rows=len(F.rows), marks=marks,
                                        no_value=sum(1 for r in F.rows if r['kind'].startswith('no value'))))
        md += [f'## {F.key}. {F.title}', '', f'![{F.key}]({F.key}.png)', '', f'PDF: {F.key}.pdf; provenance: '
               f'{F.key}.provenance.tsv ({len(F.rows)} rows, {marks} marks).', '']
        md += [f'- {n}' for n in F.notes] + ['']
        plt.close(F.fig)
    with open(os.path.join(out, 'figures.md'), 'w') as fh:
        fh.write('\n'.join(md) + '\n')
    with open(os.path.join(out, 'manifest.json'), 'w') as fh:
        json.dump(manifest, fh, indent=1)


def build(decision, scores, sims, cost, files, dsrc='decision.json'):
    """The six figures from the files' contents (cost and files: tables.read_cost's)."""
    src = {ds: f'scores/{ds}.json' for ds in scores}
    src['decision'] = dsrc
    figs = []
    if scores:
        figs.append(f1(src, decision, scores))
    if decision is not None:
        figs.append(f2(src, decision, scores, sims))
        figs.append(f3(src, decision, scores, sims))
        figs.append(f4(src, decision))
    if scores:
        figs.append(f5(src, scores))
    if cost:
        figs.append(f6(cost, files))
    return figs


def render(decision_path, scores_dir, sims_path, out, datasets=None, cost_spec=None):
    """Plot the files into the folder out; as tables.render, with simulations.json beside."""
    decision = None
    if decision_path is not None:
        with open(decision_path) as fh:
            decision = json.load(fh)
    dry = decision is not None and 'without_watermelon' not in decision
    scores = TB.read_scores(scores_dir, datasets) if scores_dir else {}
    sims = None
    if sims_path is not None:
        with open(sims_path) as fh:
            sims = json.load(fh)
    cost, files, cost_paths = TB.read_cost(cost_spec) if cost_spec else (None, {}, {})
    figs = build(decision, scores, sims, cost, files, 'decision_dryrun.json' if dry else 'decision.json')
    meta = []
    for label, path in ([('decision_dryrun.json' if dry else 'decision.json', decision_path)] if decision_path else []) \
            + [(f'scores/{ds}.json', os.path.join(scores_dir, f'{ds}.json')) for ds in scores] \
            + ([('simulations.json', sims_path)] if sims_path else []) + sorted(cost_paths.items()):
        meta.append(dict(label=label, path=os.path.relpath(path, ROOT), bytes=os.path.getsize(path),
                         sha256=TB.sha256(path)))
    save(figs, out, meta)
    return figs


def dev_record_ready():
    """The development outputs (plots_dev.py's) committed unchanged and named in the committed ledger at their commit
    before the first plot of the confirmation data (as the tables', A2 (b))."""
    rel = os.path.relpath(DEV, ROOT)

    def git(*a):
        return subprocess.run(['git', '-C', ROOT, *a], capture_output=True, text=True)
    if not os.path.isdir(DEV) or git('ls-files', '--error-unmatch', os.path.join(rel, 'on_the_toys',
                                                                                 'manifest.json')).returncode:
        return f'{rel}: the development outputs are not committed'
    if git('status', '--porcelain', '--', rel).stdout.strip():
        return f'{rel}: the development outputs differ from the commit'
    ledger = git('show', 'HEAD:notes/benchmark/LEDGER.md').stdout
    last = git('log', '-1', '--format=%h', '--', rel).stdout.strip()
    if 'figures_dev' not in ledger or not last or last not in ledger:
        return f'the committed ledger does not name the development outputs (figures_dev) at their commit ({last})'
    return None


def main():
    why = dev_record_ready()
    if why:
        sys.exit(f'not plotted: {why}')
    render(TB.DECISION, TB.SCORES, SIMULATIONS, OUT, cost_spec=TB.confirmation_cost(TB.read_scores(TB.SCORES)))
    print(f'written: {os.path.relpath(OUT, ROOT)}')
    return 0


if __name__ == '__main__':
    sys.exit(main())
