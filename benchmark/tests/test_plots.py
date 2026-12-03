"""The report's figures (benchmark/confirm/plots.py, A12), on the development data that plots_dev.py writes and commits
(results/benchmark/confirm/figures_dev; the tables' development inputs, test_decision's synthetic simulations, stage
B's run records, stage C's decision_dryrun.json):

- each plotted value is its file's value at the place its provenance names (F6's elapsed text in seconds, parsed here
  again), and each mark drawn is the one its provenance names: the points, the intervals and the heatmaps' cells are
  read back from the figure's own artists;
- every entrant and dataset of each figure's scope is there, in the fixed order;
- no figure selects by value (every value moved, the same marks);
- the palette is the validated three slots and the chrome;
- the committed development outputs are the plotter's, byte for byte; its run on the confirmation data waits for
  that record. Planted faults show each check failing.
"""
import json
import math
import os
import re
import sys

import numpy as np
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
for p in (os.path.join(ROOT, 'benchmark'), os.path.join(ROOT, 'benchmark', 'stageb'),
          os.path.join(ROOT, 'benchmark', 'confirm')):
    if p not in sys.path:
        sys.path.insert(0, p)
import plots as FG  # noqa: E402
import plots_dev as PDV  # noqa: E402
import tables as TB  # noqa: E402
import tables_dev as TDV  # noqa: E402

DEV = os.path.join(ROOT, 'results', 'benchmark', 'confirm', 'figures_dev')
TABLES_DEV = os.path.join(ROOT, 'results', 'benchmark', 'confirm', 'tables_dev')
PROTOCOL_ORDER = ('C1', 'C2', 'C3', 'C4', 'C5', 'C8', 'C7', 'B1', 'B2', 'B6', 'B9', 'B11', 'T1', 'T2', 'T4', 'T5')
ENTRANTS = ('cellrank', 'palantir', 'pba', 'fatecompass', 'statot', 'stemnet', 'slingshot', 'scrl', 'moscot', 'wot',
            'prescient')
REFS = ('reference trained on clones', 'reference trained on clones (held-out clones)', 'lineageot')
CLAIM23 = ('cellrank', 'palantir', 'pba', 'fatecompass', 'statot', 'stemnet', 'scrl')


# -------------------------------------------------------------------------------------- written again, here
def value_at(obj, place):
    for k in place:
        if isinstance(obj, list) and isinstance(k, int) and 0 <= k < len(obj):
            obj = obj[k]
        elif isinstance(obj, dict) and k in obj:
            obj = obj[k]
        else:
            return None
    return obj


def seconds_ref(text):
    """A record's elapsed text (m:ss.ss or h:mm:ss.ss) in seconds, parsed again."""
    m = re.fullmatch(r'(?:(\d+):)?(\d+):(\d+(?:\.\d+)?)', text.strip()) if isinstance(text, str) else None
    if not m:
        return None
    return int(m.group(1) or 0) * 3600 + int(m.group(2)) * 60 + float(m.group(3))


def kib_ref(text):
    """A record's scope_memory_peak (systemd's number with a binary unit) in KiB, parsed again."""
    m = re.fullmatch(r'(\d+(?:\.\d+)?)([KMGT])', text.strip()) if isinstance(text, str) else None
    return float(m.group(1)) * {'K': 1, 'M': 1024, 'G': 1024 ** 2, 'T': 1024 ** 3}[m.group(2)] if m else None


def is_number(v):
    return isinstance(v, (int, float)) and not isinstance(v, bool) and math.isfinite(v)


def protocol_order(names):
    return [d for d in PROTOCOL_ORDER if d in names] + sorted(d for d in names if d not in PROTOCOL_ORDER)


# ----------------------------------------------------------------------------------------------- the inputs
def toy_inputs():
    with open(os.path.join(TABLES_DEV, 'decision_toy.json')) as fh:
        decision = json.load(fh)
    scores = TB.read_scores(os.path.join(TABLES_DEV, 'scores'), TDV.names())
    with open(os.path.join(DEV, 'simulations_toy.json')) as fh:
        sims = json.load(fh)
    cost, files, _ = TB.read_cost(TDV.dev_cost())
    return decision, scores, sims, cost, files


def sources(decision, scores, sims, files, dlabel='decision.json'):
    out = {dlabel: decision, 'simulations.json': sims}
    out.update({f'scores/{ds}.json': r for ds, r in scores.items()})
    out.update(files)
    return out


@pytest.fixture(scope='module')
def built():
    """The figures in memory on the committed development inputs, with their sources: (toys, dry run)."""
    if not os.path.isdir(DEV):
        pytest.fail(f'{DEV}: the development outputs are not there (benchmark/confirm/plots_dev.py)')
    decision, scores, sims, cost, files = toy_inputs()
    toys = FG.build(decision, scores, sims, cost, files)
    with open(TDV.DRYRUN) as fh:
        dry_d = json.load(fh)
    dry = FG.build(dry_d, {}, None, None, {}, 'decision_dryrun.json')
    yield ((toys, sources(decision, scores, sims, files)), (dry, {'decision_dryrun.json': dry_d}),
           (decision, scores, sims, cost, files))
    for F in toys + dry:
        FG.plt.close(F.fig)


# ------------------------------------------------------------------------------------------------- the checks
def check_values(figs, srcs):
    """Each plotted value is its file's value at its place (the elapsed text in seconds); each 'no value' has none."""
    bad = []
    for F in figs:
        for r in F.rows:
            if r['file'] == FG.DEFINITION:
                continue
            place = json.loads(r['place'])
            v = value_at(srcs[r['file']], place)
            if place and place[-1] == 'elapsed':
                v = seconds_ref(v)
            if place and place[-1] == 'scope_memory_peak':
                v = kib_ref(v)
            if r['kind'] == 'not in the matrix for this kind':        # F5: the dataset's scores hold no such block
                if r['panel'] in (v or {}):
                    bad.append((F.key, r['panel'], r['item'], r['kind']))
                continue
            if r['kind'] in ('point', 'interval low', 'interval high', 'cell'):
                if not is_number(v) or v != r['y']:
                    bad.append((F.key, r['panel'], r['item'], r['kind'], r['y'], v))
            elif r['kind'] == 'point x':
                if not is_number(v) or v != r['x']:
                    bad.append((F.key, r['panel'], r['item'], r['kind'], r['x'], v))
            elif r['kind'].startswith('no value'):
                if is_number(v):
                    bad.append((F.key, r['panel'], r['item'], r['kind'], None, v))
    return bad


def check_marks(figs):
    """Each mark drawn is its provenance's: the points' (x, y), the intervals' (x, low, high), the heatmaps' cells and
    the crosses of 'no value', read back from each panel's artists."""
    bad = []
    for F in figs:
        for panel, ax in F.axes.items():
            rows = [r for r in F.rows if r['panel'] == panel]
            drawn = sorted((float(o[0]), float(o[1])) for c in ax.collections if (c.get_gid() or '').startswith('point|')
                           for o in c.get_offsets())
            want = sorted((float(r['x']), float(r['y'])) for r in rows if r['kind'] == 'point')
            if drawn != want:
                bad.append((F.key, panel, 'points', len(drawn), len(want)))
            segs = sorted((float(s[0][0]), float(s[0][1]), float(s[1][1])) for c in ax.collections
                          if (c.get_gid() or '').startswith('interval|') for s in c.get_segments())
            lows = {(r['item'], r['series'], r['x']): r['y'] for r in rows if r['kind'] == 'interval low'}
            highs = {(r['item'], r['series'], r['x']): r['y'] for r in rows if r['kind'] == 'interval high'}
            want_i = sorted((float(k[2]), float(lows[k]), float(highs[k])) for k in lows)
            if segs != want_i:
                bad.append((F.key, panel, 'intervals', len(segs), len(want_i)))
            crosses = sum(len(c.get_offsets()) for c in ax.collections if (c.get_gid() or '').startswith('novalue|'))
            if crosses != sum(1 for r in rows if r['kind'] == 'no value' and not isinstance(r['x'], tuple)):
                bad.append((F.key, panel, 'no value', crosses))
            for im in ax.images:
                arr = im.get_array()
                for r in rows:
                    if r['kind'] in ('cell', 'no value') and isinstance(r['x'], tuple):
                        i, j = r['x']
                        cell = arr[i][j]
                        # the mask read whole: numpy keeps a single False where no cell is masked (A13: a panel
                        # of F5 over the matrix's datasets alone can hold no grey cell)
                        got = None if bool(np.ma.getmaskarray(arr)[i][j]) or math.isnan(float(cell)) else float(cell)
                        if got != (r['y'] if r['kind'] == 'cell' else None):
                            bad.append((F.key, panel, 'cell', r['item'], got, r['y']))
    return bad


def by(figs, key):
    return next((F for F in figs if F.key == key), None)


def check_scope(figs, decision, scores, sims, cost):
    """Every entrant and dataset of each figure's scope, from the files alone."""
    want = []
    first = decision.get('without_watermelon', decision) if decision else {}
    with_w = decision.get('with_watermelon_beside') if decision else None
    for ds, r in (scores or {}).items():
        blk = r.get('min2')
        if isinstance(blk, dict) and 'entrants' in blk:
            want += [('F1', ds, e) for e in blk['entrants']] + [('F1', ds, e) for e in blk['rows'] if e in REFS]
        for kind, v in (r.get('stability') or {}).items():
            for e in ((v or {}).get('entrants') or {}) if isinstance(v, dict) else ():
                want.append(('F5', kind, f'{ds} {e}'))
    c1 = list(((first or {}).get('claim1') or {}).get('datasets') or {})
    c1 += [d for d in (((with_w or {}).get('claim1') or {}).get('datasets') or {}) if d == 'C7']
    want += [('F2', 'L', ds) for ds in c1]
    c2 = list(((first or {}).get('claim2') or {}).get('datasets') or {})
    c2 += [d for d in (((with_w or {}).get('claim2') or {}).get('datasets') or {}) if d == 'C7']
    want += [('F3', eff, ds) for ds in c2 for eff in ('D', 'E')]
    for fam, ents in (((first or {}).get('claim3') or {}).get('verdict') or {}).get('per_family', {}).items():
        want += [('F4', fam, e) for e in ents]
    for e in ((first or {}).get('claim3_real') or {}).get('entrants') or {}:
        want.append(('F4', 'real', e))
    for item in cost or ():                                   # F6: every run, in one of its two panels or both
        for run, _ in item['runs']:
            want.append(('F6', None, f"{item['dataset']} {item['part']} {run}"))
    have = {(F.key, r['panel'], r['item'].split(' #')[0] if F.key in ('F2',) else r['item']) for F in figs
            for r in F.rows}
    have_any_panel = {(k, i) for k, _, i in have}
    return [w for w in want if (w if w[1] is not None else None) not in have and
            not (w[1] is None and (w[0], w[2]) in have_any_panel)]


def check_order(figs):
    """F1: each panel's entrants in ENTRANTS' order, then the references; F2, F3: the datasets in the protocol's
    order, Watermelon among them as the protocol places it."""
    bad = []
    F1 = by(figs, 'F1')
    for panel in (F1.axes if F1 else {}):
        xs = {}
        for r in F1.rows:
            if r['panel'] == panel and r['series'] in ('entrant', 'reference') and r['kind'] in ('point', 'no value'):
                xs[r['item']] = r['x']
        names = sorted(xs, key=lambda n: xs[n])
        if names != [e for e in ENTRANTS if e in names] + [e for e in REFS if e in names]:
            bad.append(('F1', panel, names))
    for key, panel, series in (('F2', 'L', 'L'), ('F3', 'D', 'matched'), ('F3', 'E', 'matched')):
        F = by(figs, key)
        if F is None:
            continue
        xs = {r['item']: r['x'] for r in F.rows if r['panel'] == panel and r['series'] == series and
              r['kind'] in ('point', 'no value')}
        names = sorted(xs, key=lambda n: xs[n])
        if names != protocol_order(names):
            bad.append((key, panel, names))
    return bad


# --------------------------------------------------------------------------------------------------- the tests
def test_each_plotted_value_is_its_files(built):
    for figs, srcs in built[:2]:
        assert check_values(figs, srcs) == []


def test_each_mark_drawn_is_its_provenances(built):
    for figs, _ in built[:2]:
        assert check_marks(figs) == []


def test_every_entrant_and_dataset_of_each_scope_is_there(built):
    (toys, _), (dry, _), (decision, scores, sims, cost, files) = built
    assert check_scope(toys, decision, scores, sims, cost) == []
    with open(TDV.DRYRUN) as fh:
        assert check_scope(dry, json.load(fh), {}, None, None) == []
    assert [F.key for F in toys] == ['F1', 'F2', 'F3', 'F4', 'F5', 'F6'] and [F.key for F in dry] == ['F2', 'F3', 'F4']


def test_the_fixed_order(built):
    for figs, _ in built[:2]:
        assert check_order(figs) == []


def moved(obj):
    if isinstance(obj, dict):
        return {k: moved(v) for k, v in obj.items()}
    if isinstance(obj, list):
        return [moved(v) for v in obj]
    if isinstance(obj, bool):
        return not obj
    if isinstance(obj, int):
        return obj * 7 + 3
    if isinstance(obj, float):
        return -2.5 * obj + 0.7
    return obj


def test_no_figure_selects_by_value(built):
    """Every value moved (numbers, truth values; the texts kept): the same marks, the same kinds, in the same order."""
    (toys, _), _, (decision, scores, sims, cost, files) = built
    again = FG.build(moved(decision), moved(scores), moved(sims), cost, moved(files))
    try:
        for a, b in zip(toys, again):
            assert [(r['panel'], r['series'], r['item'], r['kind']) for r in a.rows] == \
                   [(r['panel'], r['series'], r['item'], r['kind']) for r in b.rows], a.key
    finally:
        for F in again:
            FG.plt.close(F.fig)


def test_the_palette(built):
    """The marks' colours: the validated palette's first three slots and the chrome (muted, the surface), nothing else."""
    from matplotlib.colors import to_hex
    allowed = {FG.S1, FG.S2, FG.S3, FG.MUTED, FG.SURFACE}
    for figs, _ in built[:2]:
        for F in figs:
            for ax in F.axes.values():
                for c in ax.collections:
                    if (c.get_gid() or '').split('|')[0] in ('point', 'novalue', 'interval'):
                        for col in list(c.get_facecolors()) + list(c.get_edgecolors()):
                            if len(col) == 4 and col[3] == 0:          # no fill (an interval's line has none)
                                continue
                            assert to_hex(col) in allowed, (F.key, to_hex(col))


def test_the_committed_development_outputs_are_the_plotters(tmp_path):
    """plots_dev.py's outputs, committed, are what it writes on the committed inputs, byte for byte (the PDFs and PNGs
    among them)."""
    out = tmp_path / 'figures_dev'
    PDV.main(str(out))
    for sub in ('on_the_toys', 'on_decision_dryrun'):
        names = sorted(os.listdir(os.path.join(DEV, sub)))
        assert names == sorted(os.listdir(out / sub)), sub
        for f in names:
            if f == 'manifest.json' and sub == 'on_the_toys':      # it names simulations_toy.json in its folder
                a = json.load(open(os.path.join(DEV, sub, f)))
                b = json.load(open(out / sub / f))
                for s in a['sources'] + b['sources']:
                    s.pop('path') if s['label'] == 'simulations.json' else None
                assert a == b
                continue
            with open(os.path.join(DEV, sub, f), 'rb') as x, open(out / sub / f, 'rb') as y:
                assert x.read() == y.read(), (sub, f)


def test_the_plot_on_the_confirmation_data_waits_for_the_development_record(monkeypatch, tmp_path):
    monkeypatch.setattr(FG, 'DEV', str(tmp_path / 'figures_dev'))
    called = []
    monkeypatch.setattr(FG, 'render', lambda *a, **k: called.append(a))
    with pytest.raises(SystemExit, match='not plotted'):
        FG.main()
    assert called == []


def test_the_elapsed_conversion():
    for text, s in (('0:13.71', 13.71), ('21:51.84', 1311.84), ('1:02:03.40', 3723.4), ('30:00.05', 1800.05)):
        assert FG.seconds(text) == seconds_ref(text) and abs(FG.seconds(text) - s) < 1e-9
    assert FG.seconds('n/a') is None and FG.seconds(None) is None and FG.seconds(12) is None


# -------------------------------------------------------------------------------- planted faults: each check fails
def test_planted_a_value_moved_is_seen(monkeypatch, built):
    decision, scores, sims, cost, files = built[2]
    monkeypatch.setattr(FG, 'number', lambda v: v + 1e-9 if isinstance(v, float) else
                        (v if isinstance(v, int) and not isinstance(v, bool) else None))
    figs = FG.build(decision, scores, sims, cost, files)
    try:
        assert check_values(figs, sources(decision, scores, sims, files))
    finally:
        for F in figs:
            FG.plt.close(F.fig)


def test_planted_a_mark_drawn_elsewhere_is_seen(monkeypatch, built):
    """A point drawn at another value than the one recorded (the record kept honest) is seen in the artists."""
    decision, scores, sims, cost, files = built[2]
    orig = FG.Figure.point

    def point(self, panel, series, item, x, src, place, value, colour, **kw):
        orig(self, panel, series, item, x, src, place, value, colour, **kw)
        if value is not None and self.key == 'F1':
            self.axes[panel].collections[-1].set_offsets([[x, value * 1.01 + 0.01]])
    monkeypatch.setattr(FG.Figure, 'point', point)
    figs = FG.build(decision, scores, sims, cost, files)
    try:
        assert check_marks(figs)
    finally:
        for F in figs:
            FG.plt.close(F.fig)


def test_planted_a_row_left_out_is_seen(monkeypatch, built):
    decision, scores, sims, cost, files = built[2]
    orig = TB.ordered
    monkeypatch.setattr(TB, 'ordered', lambda keys, first=(): orig(keys, first)[:-1])
    figs = FG.build(decision, scores, sims, cost, files)
    try:
        assert check_scope(figs, decision, scores, sims, cost)
    finally:
        for F in figs:
            FG.plt.close(F.fig)


def test_planted_a_disorder_is_seen(monkeypatch, built):
    decision, scores, sims, cost, files = built[2]
    monkeypatch.setattr(TB, 'ordered', lambda keys, first=(): list(reversed(list(keys))))
    monkeypatch.setattr(TB, 'dataset_order', lambda names: list(reversed(list(names))))
    figs = FG.build(decision, scores, sims, cost, files)
    try:
        assert check_order(figs)
    finally:
        for F in figs:
            FG.plt.close(F.fig)


# ------------------------------------------------------------- the same checks on the confirmation's figures
@pytest.mark.skipif(not os.environ.get('FIGURES_CHECK'), reason='FIGURES_CHECK names no plotted folder')
def test_a_plotted_folder():
    """FIGURES_CHECK=results/benchmark/confirm/figures: the figures built again in memory from the files its manifest
    names (each file's sha256 as recorded), every check above on them, and each saved provenance their rows."""
    folder = os.path.join(ROOT, os.environ['FIGURES_CHECK'])
    man = json.load(open(os.path.join(folder, 'manifest.json')))
    srcs = {}
    for s in man['sources']:
        assert TB.sha256(os.path.join(ROOT, s['path'])) == s['sha256'], s['label']
        srcs[s['label']] = json.load(open(os.path.join(ROOT, s['path'])))
    dl = next(k for k in srcs if k.startswith('decision'))
    decision = srcs[dl]
    scores = {k[len('scores/'):-len('.json')]: v for k, v in srcs.items() if k.startswith('scores/')}
    spec = None                                                 # the cost's runs: the confirmation's, or stage B's
    if scores and set(scores) <= set(PROTOCOL_ORDER):
        spec = TB.confirmation_cost(scores)
    elif scores:
        spec = TDV.dev_cost()
    cost = TB.read_cost(spec)[0] if spec else None
    files = {k: v for k, v in srcs.items() if k not in (dl, 'simulations.json') and not k.startswith('scores/')}
    figs = FG.build(decision, scores, srcs.get('simulations.json'), cost, files, dl)
    try:
        assert check_values(figs, srcs) == [] and check_marks(figs) == [] and check_order(figs) == []
        assert check_scope(figs, decision, scores, srcs.get('simulations.json'), cost) == []
        for F in figs:
            with open(os.path.join(folder, f'{F.key}.provenance.tsv')) as fh:
                saved = fh.read().split('\n')[1:]
            assert len([x for x in saved if x]) == len(F.rows), F.key
    finally:
        for F in figs:
            FG.plt.close(F.fig)


def test_f2_draws_ls_interval_from_the_scores_where_it_is_there():
    """F2: each dataset's L with the interval its scores hold (claim1.variance.ci95_clones_draws_held_fixed, ruling
    R9's form), copied; a dataset without one (tier 2) has none drawn and none computed."""
    decision = {'without_watermelon': {'claim1': {'datasets': {
        'C2': dict(L=0.3, per_draw=[0.2, 0.4], eligible=True), 'T1': dict(L=0.1, per_draw=[0.05], eligible=True)}},
        'beside': {}}}
    scores = {'C2': {'claim1': {'variance': dict(ci95_clones_draws_held_fixed=[0.11, 0.52], SE_c=0.1, s_d=0.1),
                                'inputs': {'ratios': {}}}},
              'T1': {'claim1': {'variance': dict(s_d=0.1, variance=0.01), 'inputs': {'ratios': {}}}}}
    src = {'C2': 'scores/C2.json', 'T1': 'scores/T1.json', 'decision': 'decision.json'}
    F = FG.f2(src, decision, scores, None)
    try:
        rows = [r for r in F.rows if r['panel'] == 'L' and r['kind'].startswith('interval')]
        assert [(r['item'], r['kind'], r['y'], r['file'], json.loads(r['place'])) for r in rows] == [
            ('C2', 'interval low', 0.11, 'scores/C2.json', ['claim1', 'variance', 'ci95_clones_draws_held_fixed', 0]),
            ('C2', 'interval high', 0.52, 'scores/C2.json', ['claim1', 'variance', 'ci95_clones_draws_held_fixed', 1])]
        assert check_marks([F]) == []
        assert check_values([F], {'decision.json': decision, 'scores/C2.json': scores['C2'],
                                  'scores/T1.json': scores['T1']}) == []
    finally:
        FG.plt.close(F.fig)


# ------------------------------------------------------------------- A13: what viewing the first plot found
def accuracy_block(tier, met):
    r = {'tier': tier, 'min2': {'entrants': {'cellrank': {'row': {'skill': 0.1, 'skill_ci95': [0.0, 0.2]}}},
                                'rows': {'reference trained on clones': {'skill': 0.3, 'skill_ci95': [0.2, 0.4]}}}}
    if met is not None:
        r['inclusion'] = {'condition_met': met}
    return r


def test_f1_groups_by_the_decisions_list_and_the_scores_tier():
    """F1: the datasets in the verdicts, Watermelon beside, those the decision lists outside every verdict, then tier 1b
    by its scores' tier (no claim's verdict rests on it), each titled with section 2.3's point 4 where its scores record
    it as not met; a grey panel for each outside the verdicts. Before A13, tier 1b stood with the verdicts."""
    scores = {'C1': accuracy_block('1', False), 'C2': accuracy_block('1', True), 'C7': accuracy_block('1 beside', True),
              'B1': accuracy_block('1b', False), 'B11': accuracy_block('1b', True)}
    decision = {'without_watermelon': {'datasets': {'outside_every_verdict': {'C1': 'point 4'}}}}
    assert FG.groups(scores, decision['without_watermelon'], scores) == [
        ('in the verdicts', 'C2'), ('beside tier 1: Watermelon', 'C7'), ('outside every verdict', 'C1'),
        ('tier 1b', 'B1'), ('tier 1b', 'B11')]
    src = {ds: f'scores/{ds}.json' for ds in scores}
    F = FG.f1(src, decision, scores)
    try:
        from matplotlib.colors import to_hex
        assert {ds: ax.get_title(loc='left') for ds, ax in F.axes.items()} == {
            'C2': 'C2 cytokine (Weinreb)', 'C7': 'C7 watermelon (Oren)\n(beside tier 1: Watermelon)',
            'C1': 'C1 invivo (Weinreb)\n(outside every verdict; point 4 not met)',
            'B1': 'B1 rodriguez (Rodriguez-Fraticelli)\n(tier 1b; point 4 not met)',
            'B11': 'B11 itracer (human cerebral organoids)\n(tier 1b)'}
        assert list(F.axes) == ['C2', 'C7', 'C1', 'B1', 'B11']
        assert {ds for ds, ax in F.axes.items() if to_hex(ax.get_facecolor()) == FG.APART} == {'C7', 'C1', 'B1', 'B11'}
        # each group's panels share a y-axis, and the groups do not (the coordinating session's reading of 70c17239)
        joined = F.axes['B1'].get_shared_y_axes()
        assert joined.joined(F.axes['B1'], F.axes['B11']) and not joined.joined(F.axes['C2'], F.axes['C1'])
        assert not joined.joined(F.axes['C2'], F.axes['B1']) and not joined.joined(F.axes['C7'], F.axes['C1'])
        # the entrants by their names; the provenance keeps the ids
        assert [t.get_text() for t in F.axes['C2'].get_xticklabels()] == ['CellRank', 'reference (clones)']
        assert {r['item'] for r in F.rows if r['kind'] == 'point'} == {'cellrank', 'reference trained on clones'}
        assert check_marks([F]) == [] and check_values([F], {f'scores/{d}.json': r for d, r in scores.items()}) == []
    finally:
        FG.plt.close(F.fig)


def test_f2_ratios_on_a_log_axis_unless_one_is_at_or_below_0():
    """F2: the paired ratios on a log axis (section 9.1 takes their log); a panel holding a ratio at or below 0, which
    the log axis would not show, stays linear and says so; every value drawn either way."""
    e0, e1 = FG.CLAIM1[0], FG.CLAIM1[1]
    decision = {'without_watermelon': {'claim1': {'datasets': {'C2': dict(L=0.3, per_draw=[0.3], eligible=True)}},
                                       'beside': {}}}
    scores = {'C2': {'claim1': {'inputs': {'ratios': {e0: [0.006, 1.0, 12991.5], e1: [0.0, 2.0]}}}}}
    F = FG.f2({'C2': 'scores/C2.json', 'decision': 'decision.json'}, decision, scores, None)
    try:
        a0, a1 = F.axes[f'ratio {e0}'], F.axes[f'ratio {e1}']
        assert a0.get_yscale() == 'log' and a0.get_title(loc='left') == f'{FG.short(e0)}: paired ratio per draw'
        assert a1.get_yscale() == 'linear' and a1.get_title(loc='left').endswith('(a linear axis: a ratio at or below 0)')
        assert all(F.axes[f'ratio {e}'].get_yscale() == 'linear' for e in FG.CLAIM1[2:])     # no value: no axis to set
        assert check_marks([F]) == []
        assert check_values([F], {'decision.json': decision, 'scores/C2.json': scores['C2']}) == []
    finally:
        FG.plt.close(F.fig)


def test_f5_colour_on_a_log_scale_a_0_its_lowest_colour():
    """F5: each panel's colour on a log scale from its smallest value above 0 to its largest; a 0 takes the lowest
    colour, never the grey of no value; a panel with a value below 0 is coloured linearly; the cells are the files'."""
    from matplotlib.colors import LogNorm, to_hex
    scores = {'C2': {'stability': {'k': {'entrants': {'cellrank': {'value': 0.0}, 'palantir': {'value': 0.01},
                                                      'pba': {'value': 100.0}}},
                                   'n': {'entrants': {'cellrank': {'value': -1.0}, 'palantir': {'value': 1.0}}}}},
              'C3': {'stability': {'k': {'entrants': {'cellrank': {'value': 1.0}}}}}}
    F = FG.f5({'C2': 'scores/C2.json', 'C3': 'scores/C3.json'}, scores)
    try:
        im = F.axes['k'].images[0]
        assert isinstance(im.norm, LogNorm) and (im.norm.vmin, im.norm.vmax) == (0.01, 100.0)
        rgba = im.to_rgba(im.get_array())
        assert to_hex(rgba[0][0]) == FG.SEQ[0] and to_hex(rgba[0][2]) == FG.SEQ[-1]       # C2's 0 and its 100
        assert to_hex(rgba[1][1]) == FG.GRID                                               # C3 palantir: no value
        assert not isinstance(F.axes['n'].images[0].norm, LogNorm)
        # A13: each panel over the datasets the matrix names for its kind (their scores hold it), the others named
        assert len(F.axes['n'].images[0].get_array()) == 1 and len(F.axes['k'].images[0].get_array()) == 2
        assert [t.get_text() for t in F.axes['n'].get_yticklabels()] == ['C2 cytokine (Weinreb)']
        assert [(r['panel'], r['item']) for r in F.rows if r['kind'] == 'not in the matrix for this kind'] == \
            [('n', 'C3')]
        assert any(t.get_text() == 'not in the matrix for this kind: C3' for t in F.axes['n'].texts)
        assert [t.get_text() for t in F.axes['k'].get_xticklabels()] == ['CellRank', 'Palantir', 'PBA']
        assert check_marks([F]) == []
        assert check_values([F], {'scores/C2.json': scores['C2'], 'scores/C3.json': scores['C3']}) == []
    finally:
        FG.plt.close(F.fig)


def test_f6_a_facet_without_a_run_says_so():
    cost = [dict(dataset='C2', part='at L', runs=[('cellrank', 'rec')], manifest='man')]
    files = {'rec': {'verdict': 'finished', 'elapsed': '0:10.00', 'max_rss_kb': 1000, 'alone': '1'},
             'man': {'cells': 12000}}
    F = FG.f6(cost, files)
    try:
        said = {p for p, a in F.axes.items() if any(t.get_text() == 'no run' for t in a.texts)}
        assert said == {f'{w} {f}' for f in list(FG.ENTRANTS[1:]) + ['other runs'] for w in ('time', 'memory')}
        assert check_marks([F]) == [] and check_values([F], files) == []
    finally:
        FG.plt.close(F.fig)


def test_f2_marks_open_each_dataset_no_verdict_rests_on_and_names_a_flat_spread():
    """F2 (the coordinating session's reading of 70c17239): in the per-draw panels as in the top one, a dataset on
    which no verdict rests is drawn open, with its words beneath its name (outside every verdict, not eligible); a run
    whose spread is below 0.01 in a space is named 'flat spread' beneath the dataset and in the note, its spreads
    copied."""
    e0 = FG.CLAIM1[0]
    decision = {'without_watermelon': {
        'claim1': {'datasets': {'C2': dict(L=0.3, per_draw=[0.3], eligible=True),
                                'C5': dict(L=2.8, per_draw=[2.8], eligible=False, why_not='fewer than three')}},
        'datasets': {'outside_every_verdict': {'C1': 'point 4'}}, 'beside': {}}}
    run = lambda pca, umap: {'pca': True, 'umap': True, 'spread_pca': pca, 'spread_umap': umap}    # noqa: E731
    scores = {ds: {'claim1': {'inputs': {'ratios': {e0: [0.5, 2.0]}, 'runs': {e0: run(0.1, u)}}}}
              for ds, u in (('C1', 0.2), ('C2', 0.3), ('C5', 1.4e-05))}
    F = FG.f2({**{d: f'scores/{d}.json' for d in scores}, 'decision': 'decision.json'}, decision, scores, None)
    try:
        from matplotlib.colors import to_hex
        a = F.axes[f'ratio {e0}']
        face = {c.get_gid().split('|')[2].split(' #')[0]: to_hex(c.get_facecolors()[0]) for c in a.collections
                if (c.get_gid() or '').startswith('point|ratio|')}
        assert face == {'C1': FG.SURFACE, 'C2': FG.S1, 'C5': FG.SURFACE}
        assert [t.get_text() for t in a.get_xticklabels()] == [
            'C1 invivo (Weinreb)\noutside every verdict', 'C2 cytokine (Weinreb)',
            'C5 crest (Xie)\nnot eligible\nflat spread']
        top = {c.get_gid().split('|')[2]: to_hex(c.get_facecolors()[0]) for c in F.axes['L'].collections
               if (c.get_gid() or '').startswith('point|L|')}
        assert top == {'C2': FG.S1, 'C5': FG.SURFACE}
        notes = ' '.join(F.notes)
        assert "C5, not eligible (the decision: 'fewer than three')" in notes and 'C1, outside every verdict' in notes
        assert f'{FG.short(e0)} on C5 (PCA 0.1, UMAP 1.4e-05)' in notes
        assert 'its variance is the draws\' alone (s_d^2 / n), and its draws stand alone' in notes
        assert check_marks([F]) == []
    finally:
        FG.plt.close(F.fig)


def test_f3_marks_open_a_dataset_not_eligible_and_watermelon_beside():
    """F3: C8, not eligible (the reference condition), and C7, beside (Watermelon), drawn open in every series, the
    decision's reason in the note; the eligible drawn filled."""
    ds2 = lambda eligible, why='': dict(D=0.5, E=0.2, eligible=eligible, why_not=why)                # noqa: E731
    decision = {'without_watermelon': {'claim2': {'datasets': {
        'C2': ds2(True), 'C8': ds2(False, 'the reference condition does not hold')}}, 'beside': {}},
        'with_watermelon_beside': {'claim2': {'datasets': {'C7': ds2(True)}}, 'beside': {}}}
    scores = {ds: {'claim2': {'native_beside': {'D': 0.4, 'E': 0.1}}} for ds in ('C2', 'C8', 'C7')}
    F = FG.f3({**{d: f'scores/{d}.json' for d in scores}, 'decision': 'decision.json'}, decision, scores, None)
    try:
        from matplotlib.colors import to_hex
        for eff in ('D', 'E'):
            face = {tuple(c.get_gid().split('|')[1:]): to_hex(c.get_facecolors()[0]) for c in F.axes[eff].collections
                    if (c.get_gid() or '').startswith('point|')}
            assert face == {('matched', 'C2'): FG.S1, ('native', 'C2'): FG.S2, ('matched', 'C8'): FG.SURFACE,
                            ('native', 'C8'): FG.SURFACE, ('matched', 'C7'): FG.SURFACE, ('native', 'C7'): FG.SURFACE}
            assert [t.get_text() for t in F.axes[eff].get_xticklabels()] == [
                'C2\ncytokine\n(Weinreb)', 'C8\ncordblood\n(Gao)\nnot eligible',
                'C7\nwatermelon\n(Oren)\nbeside: Watermelon']
        notes = ' '.join(F.notes)
        assert "C8, not eligible (the decision: 'the reference condition does not hold')" in notes
        assert 'C7, beside: Watermelon' in notes
    finally:
        FG.plt.close(F.fig)


def test_the_peak_conversion():
    for text, k in (('579.8M', 579.8 * 1024), ('1.4G', 1.4 * 1024 ** 2), ('32G', 32 * 1024 ** 2), ('512K', 512.0),
                    ('2T', 2 * 1024 ** 3)):
        assert FG.kib(text) == kib_ref(text) and abs(FG.kib(text) - k) < 1e-6
    assert FG.kib('unknown') is None and FG.kib(None) is None and FG.kib('512B') is None and FG.kib(5) is None


def test_f6_plots_the_scopes_peak_and_max_rss_kb_only_where_the_record_has_none():
    """F6 (the coordinating session's reading of 70c17239): a run's peak memory is its scope's (scope_memory_peak, in
    KiB) where the record has one; max_rss_kb only where it has none, each point's field in the provenance."""
    cost = [dict(dataset='C2', part='at 49,116 cells', runs=[('pba', 'killed'), ('statot', 'old')], manifest='man')]
    files = {'killed': {'verdict': 'killed by the memory limit', 'elapsed': '3:00.00', 'max_rss_kb': 99028,
                        'scope_memory_peak': '32G', 'alone': '1'},
             'old': {'verdict': 'finished', 'elapsed': '0:10.00', 'max_rss_kb': 1000, 'scope_memory_peak': 'unknown',
                     'alone': '1'},
             'man': {'cells': 49116}}
    F = FG.f6(cost, files)
    try:
        mem = {r['item'].split()[-1]: (r['y'], json.loads(r['place'])) for r in F.rows
               if r['panel'].startswith('memory') and r['kind'] == 'point'}
        assert mem == {'pba': (32 * 1024 ** 2, ['scope_memory_peak']), 'statot': (1000, ['max_rss_kb'])}
        assert F.axes['memory pba'].get_ylabel() in ('', 'peak memory (KiB)') and \
            F.axes['memory cellrank'].get_ylabel() == 'peak memory (KiB)'
        assert F.axes['time pba'].get_title(loc='left') == 'PBA'
        assert check_marks([F]) == [] and check_values([F], files) == []
    finally:
        FG.plt.close(F.fig)
