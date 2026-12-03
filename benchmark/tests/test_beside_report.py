"""The report's additions beside the frozen verdicts (benchmark/beside/report.py), on the committed files.

- F1b holds F1 whole: its provenance rows first and unchanged, its axes' ranges unchanged.
- Every mark F1b adds is the value of its file at its place. One within F1's axis is a point at that value; one beyond
  it is drawn at the panel's edge, its value beyond the axis.
- T2-beside's entrants hold the frozen scores' skills, and its references beside hold the beside analyses' values.
- S-flags and S-sizes hold the values of their files.
"""
import json
import os
import sys

import numpy as np
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'benchmark', 'beside'))
import report as RP  # noqa: E402

FG, TB = RP.FG, RP.TB


@pytest.fixture(scope='module')
def built():
    decision = RP.load(os.path.join(RP.CONFIRM, 'decision.json'))
    scores = TB.read_scores(os.path.join(RP.CONFIRM, 'scores'))
    src = {ds: f'scores/{ds}.json' for ds in scores}
    src['decision'] = 'decision.json'
    F1 = FG.f1(src, decision, scores)
    lims = {ds: ax.get_ylim() for ds, ax in F1.axes.items()}
    rows1 = list(F1.rows)
    FG.plt.close(F1.fig)
    F = RP.f1b(src, decision, scores)
    yield dict(F=F, rows1=rows1, lims=lims, scores=scores)
    FG.plt.close(F.fig)


def test_f1b_holds_f1_whole(built):
    F, rows1 = built['F'], built['rows1']
    assert F.rows[:len(rows1)] == rows1
    for ds, lim in built['lims'].items():
        assert np.allclose(F.axes[ds].get_ylim(), lim)


def test_every_mark_beside_is_its_files_value(built):
    F = built['F']
    beside = [r for r in F.rows if r['series'] == 'beside']
    assert beside, 'F1b adds marks'
    seen = 0
    for r in beside:
        if r['kind'] in ('point', 'off-scale point'):
            v = FG.value_at(RP.load(os.path.join(ROOT, r['file'])), json.loads(r['place']))
            assert np.isclose(v, r['y'])
            ax = F.axes[r['panel']]
            lo, hi = ax.get_ylim()
            if r['kind'] == 'point':
                assert lo <= r['y'] <= hi
                pts = [c for c in ax.collections if c.get_gid() == f"point|beside|{r['item']}"]
            else:
                assert r['y'] < lo or r['y'] > hi
                pts = [c for c in ax.collections if c.get_gid() == f"offscale|beside|{r['item']}"]
            assert len(pts) == 1
            y = pts[0].get_offsets()[0][1]
            assert np.isclose(y, r['y']) if r['kind'] == 'point' else (lo <= y <= hi)
            seen += 1
    assert seen >= 12 * 3                               # the constant, the centroid and absorption on twelve datasets


def test_t2_beside_holds_the_frozen_and_the_beside_values(built):
    rows = RP.t2_beside(built['scores'])
    ent = [r for r in rows if r[2].startswith('entrant')]
    assert ent
    for r in ent:
        row = ((built['scores'][r[0]]['min2']['entrants'].get(r[1]) or {}).get('row') or {})
        assert (r[5] is None and 'skill' not in row) or np.isclose(r[5], row['skill'])
    for r in rows:
        if r[1] == 'nearest centroid':
            f = RP.load(RP.refs_file(r[0]))['floors']['floor_centroid']
            assert np.isclose(r[5], f['skill'])
        if r[1] == 'clone-mean constant':
            assert np.isclose(r[5], RP.load(RP.const_file(r[0]))['constant']['scores']['skill'])


def test_the_supplements_hold_their_files_values():
    npr, cov = RP.flags_rows()
    fl = RP.load(os.path.join(RP.BESIDE, 'references', 'flags.json'))
    assert len(npr) == sum(len(v) for v in fl['not_probabilities'].values())
    assert len(cov) == sum(len(v) for v in fl['low_coverage'].values())
    for r in RP.size_rows():
        rec = RP.load(os.path.join(ROOT, r[-1]))['entrants'][r[2]]
        assert (r[3] is None and rec.get('skill_L') is None) or np.isclose(r[3], rec['skill_L'])
        assert (r[5] is None and rec.get('skill_larger') is None) or np.isclose(r[5], rec['skill_larger'])


def test_f4b_holds_f4_and_every_reference_is_its_files_value():
    """F4b: F4's provenance rows first and unchanged, its legend's entries kept; each reference's point is its file's
    mean |R_B| and mean R_P, inside its panel; F4's region reaches the panel's top."""
    decision = RP.load(os.path.join(RP.CONFIRM, 'decision.json'))
    src = {'decision': 'decision.json'}
    F4 = FG.f4(src, decision)
    rows4, lims4 = list(F4.rows), {k: (a.get_xlim(), a.get_ylim()) for k, a in F4.axes.items()}
    labels4 = [t.get_text() for t in F4.fig.legends[0].get_texts()]
    FG.plt.close(F4.fig)
    F = RP.f4b(src, decision)
    if F is None:
        pytest.skip('round 2\'s item 3 not written in this checkout')
    try:
        assert F.rows[:len(rows4)] == rows4
        assert [t.get_text() for t in F.fig.legends[0].get_texts()][:len(labels4)] == labels4
        assert np.allclose(F.axes['real'].get_ylim(), lims4['real'][1])
        beside = [r for r in F.rows[len(rows4):]]
        assert beside and all(r['series'] == 'beside' for r in beside)
        pts = [r for r in beside if r['kind'] == 'point']
        assert len(pts) == len(RP.F4B_REFS) * 2                     # three references in two families
        for r in beside:
            v = FG.value_at(RP.load(os.path.join(ROOT, r['file'])), json.loads(r['place']))
            assert np.isclose(v, r['y'])
        for r in pts:
            ax = F.axes[r['panel']]
            got = [c for c in ax.collections if c.get_gid() == f"point|beside|{r['item']}"]
            assert len(got) == 1
            x, y = got[0].get_offsets()[0]
            assert np.isclose(x, r['x']) and np.isclose(y, r['y'])
            (x0, x1), (y0, y1) = ax.get_xlim(), ax.get_ylim()
            assert x0 <= x <= x1 and y0 <= y <= y1
        for fam in [k for k in F.axes if k != 'real']:
            ax = F.axes[fam]
            (x0, x1), (y0, y1) = lims4[fam]
            nx, ny = ax.get_xlim(), ax.get_ylim()
            assert nx[0] == x0 and nx[1] >= x1 and ny[0] <= y0 and ny[1] >= y1      # widened only, never narrowed
            region = [p for p in ax.patches if p.get_gid() == 'definition|region']
            assert len(region) == 1 and np.isclose(region[0].get_y() + region[0].get_height(), max(ny[1], 0.5))
    finally:
        FG.plt.close(F.fig)


def test_f4b_no_label_covers_a_mark_or_another_label():
    """F4b's family panels, drawn: no label's box overlaps another label's, or the marker of a point not its own."""
    decision = RP.load(os.path.join(RP.CONFIRM, 'decision.json'))
    F = RP.f4b({'decision': 'decision.json'}, decision)
    if F is None:
        pytest.skip('round 2\'s item 3 not written in this checkout')
    try:
        F.fig.canvas.draw()
        renderer = F.fig.canvas.get_renderer()
        for fam in [k for k in F.axes if k != 'real']:
            ax = F.axes[fam]
            texts = [t for t in ax.texts if t.get_text()]
            boxes = [t.get_window_extent(renderer) for t in texts]
            for i in range(len(boxes)):
                for j in range(i + 1, len(boxes)):
                    assert not boxes[i].overlaps(boxes[j]), (fam, texts[i].get_text(), texts[j].get_text())
            marks = 0
            for c in ax.collections:
                if not (c.get_gid() or '').startswith('point|'):
                    continue
                half = np.sqrt(c.get_sizes()[0]) / 2 * F.fig.dpi / 72          # the marker's half-width, in pixels
                for xy in c.get_offsets():
                    px, py = ax.transData.transform(xy)
                    marks += 1
                    for t, b in zip(texts, boxes):
                        if np.allclose(t.xy, xy):                               # a label beside its own point
                            continue
                        covers = b.x0 < px + half and px - half < b.x1 and b.y0 < py + half and py - half < b.y1
                        assert not covers, (fam, t.get_text(), c.get_gid())
            assert marks >= 9                                     # six or seven entrants, and three references
    finally:
        FG.plt.close(F.fig)


def test_f2b_every_point_is_its_files_value():
    """F2b: each L and each draw's value is its file's at its place; the 2-D UMAP's are the frozen scores'."""
    F = RP.f2b()
    if F is None:
        pytest.skip('item 4 not scored in this checkout')
    try:
        pts = [r for r in F.rows if r['kind'] in ('point', 'draw point')]
        assert pts
        for r in pts:
            v = FG.value_at(RP.load(os.path.join(ROOT, r['file'])), json.loads(r['place']))
            assert np.isclose(v, r['y'])
            if r['series'].endswith('(frozen)'):
                assert r['file'].startswith('results/benchmark/confirm/scores/')
        Ls = [r for r in pts if r['kind'] == 'point']
        for r in Ls:
            got = [c for c in F.axes[r['panel']].collections if c.get_gid() == f"point|{r['series']}|{r['item']}"]
            assert len(got) == 1 and np.isclose(got[0].get_offsets()[0][1], r['y'])
    finally:
        FG.plt.close(F.fig)
