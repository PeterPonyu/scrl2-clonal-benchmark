#!/usr/bin/env python3
"""Graphical abstract of the scRL2 benchmark paper (Briefings in Bioinformatics): one picture, no data.

Writes, next to this script:
  scRL2_Fig1_graphical_abstract.svg   editable SVG, one named Inkscape layer per part, text kept as text
  scRL2_Fig1_graphical_abstract.pdf   vector PDF exported by Inkscape (Lato Bold embedded)
  scRL2_Fig1_graphical_abstract.png   600-dpi PNG exported by Inkscape
  scRL2_Fig1_caption.md               caption and alt text

The canvas is 7.0 x 3.5 in (504 x 252 pt), one SVG unit per point, so every type size is a printed size: tags 12.5 pt
(no title in the picture: the finding is drawn, and the title is the caption's). The tags are set in Lato Bold, a warm
humanist sans whose rounded details suit the drawn cells and pebbles, tracked +0.2 pt, each in a darkened colour of
what it names.

The picture. Left, a barcoded early cell and its clone: the clone's later cells give the cell's clonal output,
carried by a dashed arrow to the centre of a target. Below, the snapshot of cells (the scored early cell ringed and
linked to the clone's founder) feeds a fan of method cards. Right, the target: its centre is the clonal output, each
method's prediction for the cell is a violet dart (distance from the centre is error), and terminal abundance is the
dashed ring. Most violet darts land on or outside the ring; the dark blue dart of a reference trained on other clones
lands well inside it.

The example clone (three later cells in fate A, one in fate B), the cells, the darts and their places are
illustrative, not results. Colours are read from ../make_figures.py without running it.

Run from this folder:
    env/matrix/bin/python -I make_graphical_abstract.py
"""

from __future__ import annotations

import ast
import html
import math
import random
import re
import subprocess
from pathlib import Path
from statistics import median

import numpy as np
from PIL import Image, ImageFont

TITLE_LINES = ("Median fate-probability method stays", "at or below terminal-cell abundance")
TITLE = " ".join(TITLE_LINES)

HERE = Path(__file__).resolve().parent
MS = HERE.parents[1]  # manuscript_benchmark/
STEM = "scRL2_Fig1_graphical_abstract"
CAPTION = HERE / "scRL2_Fig1_caption.md"
FIG_CODE = MS / "figures/make_figures.py"

# The illustrative example (not a result): the later cells of the drawn clone, fate A or B.
CLONE_FATES = "AAAB"

# ------------------------------------------------------------------------------------------------------- style
W, H = 504.0, 252.0  # 7.0 x 3.5 in
FS_TITLE, FS_TAG = 16.0, 12.5
LEAD_TITLE = 19.0
MARGIN = 4.0
WORD_BUDGET = 22


def _resolve(node: ast.AST | None, env: dict):
    if node is None:
        raise ValueError
    if isinstance(node, ast.Constant):
        return node.value
    if isinstance(node, ast.Name) and node.id in env:
        return env[node.id]
    if isinstance(node, (ast.List, ast.Tuple)):
        return [_resolve(e, env) for e in node.elts]
    raise ValueError


def figure_constants() -> dict:
    """Module-level literals of make_figures.py (names resolved), read without running the file."""
    env: dict = {}
    for node in ast.parse(FIG_CODE.read_text(encoding="utf-8")).body:
        if not isinstance(node, ast.Assign) or len(node.targets) != 1:
            continue
        t, v = node.targets[0], node.value
        pairs = [(t, v)]
        if isinstance(t, ast.Tuple) and isinstance(v, ast.Tuple) and len(t.elts) == len(v.elts):
            pairs = list(zip(t.elts, v.elts))
        for tt, vv in pairs:
            if isinstance(tt, ast.Name):
                try:
                    env[tt.id] = _resolve(vv, env)
                except (ValueError, TypeError):
                    pass
    return env


K = figure_constants()
INK, GREY_DK, GREY, GREY_LT, GREY_XL = K["INK"], K["GREY_DK"], K["GREY"], K["GREY_LT"], K["GRID"]
WHITE = "#ffffff"
BLUE, ORANGE, VIOLET = K["BLUE"], K["ORANGE"], K["VIOLET"]
FATE = {"A": BLUE, "B": ORANGE}


def mix(c1: str, c2: str, k: float) -> str:
    a = [int(c1[i:i + 2], 16) for i in (1, 3, 5)]
    b = [int(c2[i:i + 2], 16) for i in (1, 3, 5)]
    return "#" + "".join(f"{round(x + (y - x) * k):02x}" for x, y in zip(a, b))


def dark(c: str, k: float = 0.28) -> str:
    return mix(c, "#000000", k)


def tint(c: str, k: float) -> str:
    """c moved toward white by k."""
    return mix(c, WHITE, k)


BOARD = [tint(BLUE, 0.83), tint(BLUE, 0.965)]  # alternating bands of the target
BOARD_EDGE = tint(BLUE, 0.45)
BLOB_IN, BLOB_OUT = tint(BLUE, 0.965), tint(BLUE, 0.88)
CARD = [tint(VIOLET, 0.90), tint(VIOLET, 0.84), tint(VIOLET, 0.78), tint(VIOLET, 0.70)]
CARD_EDGE = tint(VIOLET, 0.45)
SHAFT = GREY_DK
# tags take the colour of what they name, darkened for contrast on white and on the target (at least 4.5:1); the
# clone-trained reference's dart shares the clonal output's colour
CLONE_INK = dark(BLUE, 0.40)
TAG_COLOUR = {"clonal output": CLONE_INK, "snapshot": mix(BLUE, "#000000", 0.62), "methods": dark(VIOLET, 0.22),
              "terminal abundance": GREY_DK, "clone-trained": CLONE_INK}


def contrast(c1: str, c2: str = WHITE) -> float:
    def lum(c: str) -> float:
        v = [int(c[i:i + 2], 16) / 255 for i in (1, 3, 5)]
        v = [x / 12.92 if x <= 0.03928 else ((x + 0.055) / 1.055) ** 2.4 for x in v]
        return 0.2126 * v[0] + 0.7152 * v[1] + 0.0722 * v[2]
    a, b = sorted((lum(c1), lum(c2)), reverse=True)
    return (a + 0.05) / (b + 0.05)


# ------------------------------------------------------------------------------------------------------- fonts
def _font_file(pattern: str, expect: str) -> str:
    path = subprocess.run(["fc-match", "-f", "%{file}", pattern], check=True, capture_output=True, text=True).stdout
    assert expect in Path(path).name, f"{pattern} resolved to {path}"
    return path


FONT_FAMILY, FONT_WEIGHT, TRACK = "Lato", 700, 0.2  # tags: Lato Bold, tracked +0.2 pt
FONT = ImageFont.truetype(_font_file("Lato:style=Bold", "Lato-Bold"), 100)


def measure(s: str, size: float) -> tuple[float, float, float]:
    """Advance width (tracking included), ink top and ink bottom (relative to the baseline) of a line of the tag face."""
    _, t, _, b = FONT.getbbox(s, anchor="ls")
    return FONT.getlength(s) * size / 100 + TRACK * len(s), t * size / 100, b * size / 100


# ------------------------------------------------------------------------------------------------------- canvas
class Canvas:
    """SVG elements in named Inkscape layers, shared definitions, and the box of every text and registered mark."""

    def __init__(self) -> None:
        self.defs: list[str] = []
        self.layers: dict[str, list[str]] = {}
        self._layer: list[str] = []
        self.texts: list[tuple[float, float, float, float, str]] = []
        self.marks: list[tuple[float, float, float, float, str]] = []
        self.audit: list[dict] = []
        self._ids: set[str] = set()

    def layer(self, label: str) -> None:
        self._layer = self.layers.setdefault(label, [])

    def add(self, element: str) -> None:
        self._layer.append(element)

    def mark(self, x0: float, y0: float, x1: float, y1: float, name: str) -> None:
        self.marks.append((min(x0, x1), min(y0, y1), max(x0, x1), max(y0, y1), name))

    def _new_id(self, gid: str) -> str:
        assert gid not in self._ids, gid
        self._ids.add(gid)
        return gid

    def radial(self, gid: str, stops: list[tuple[float, str, float]], fx: float = 0.5, fy: float = 0.5) -> str:
        self._new_id(gid)
        s = "".join(f'<stop offset="{o:g}" stop-color="{col}" stop-opacity="{a:g}"/>' for o, col, a in stops)
        self.defs.append(f'<radialGradient id="{gid}" cx="0.5" cy="0.5" r="0.5" fx="{fx:g}" fy="{fy:g}">{s}'
                         f"</radialGradient>")
        return f"url(#{gid})"

    def linear(self, gid: str, stops: list[tuple[float, str, float]], x1: float, y1: float, x2: float,
               y2: float) -> str:
        self._new_id(gid)
        s = "".join(f'<stop offset="{o:g}" stop-color="{col}" stop-opacity="{a:g}"/>' for o, col, a in stops)
        self.defs.append(f'<linearGradient id="{gid}" gradientUnits="userSpaceOnUse" x1="{x1:.2f}" y1="{y1:.2f}" '
                         f'x2="{x2:.2f}" y2="{y2:.2f}">{s}</linearGradient>')
        return f"url(#{gid})"

    def text(self, x: float, y: float, s: str, size: float = FS_TAG, anchor: str = "start",
             role: str = "tag", color: str = INK) -> tuple[float, float, float, float]:
        w, top, bottom = measure(s, size)
        x0 = {"start": x, "middle": x - w / 2, "end": x - w}[anchor]
        box = (x0, y + top, x0 + w, y + bottom)
        self.texts.append((*box, s))
        self.audit.append(dict(text=s, size=size, color=color, role=role))
        a = f' text-anchor="{anchor}"' if anchor != "start" else ""
        self.add(f'<text x="{x:.2f}" y="{y:.2f}" font-size="{size:g}"{a} fill="{color}">'
                 f"{html.escape(s, quote=False)}</text>")
        return box

    def text_on_arc(self, cx: float, cy: float, r: float, mid_deg: float, s: str, size: float = FS_TAG,
                    color: str = INK) -> None:
        """Text centred at angle mid_deg (counter-clockwise from +x) on a circle of radius r (its baseline), read
        left to right over the top of the circle."""
        w, top, bottom = measure(s, size)
        half = math.degrees(w / r) / 2 + 6.0
        a0, a1 = math.radians(mid_deg + half), math.radians(mid_deg - half)
        gid = self._new_id(f"arc-{len(self._ids)}")
        p0 = (cx + r * math.cos(a0), cy - r * math.sin(a0))
        p1 = (cx + r * math.cos(a1), cy - r * math.sin(a1))
        self.defs.append(f'<path id="{gid}" d="M {p0[0]:.2f} {p0[1]:.2f} A {r:.2f} {r:.2f} 0 0 1 {p1[0]:.2f} '
                         f'{p1[1]:.2f}" fill="none"/>')
        self.add(f'<text font-size="{size:g}" fill="{color}"><textPath href="#{gid}" xlink:href="#{gid}" '
                 f'startOffset="50%" text-anchor="middle">{html.escape(s, quote=False)}</textPath></text>')
        # the ink lies between the radii r - bottom and r - top (top < 0), over the angles of the text; it is
        # registered as a chain of small boxes, one per slice of at most 6 degrees, so that the box of a long curved
        # tag does not cover the open ground inside its curve
        span = math.degrees(w / r)
        n = max(2, math.ceil(span / 6.0))
        edges = np.linspace(mid_deg - span / 2, mid_deg + span / 2, n + 1)
        for a0, a1 in zip(edges[:-1], edges[1:]):
            ang = np.radians(np.linspace(a0, a1, 8))
            pts = [(cx + rr * math.cos(a), cy - rr * math.sin(a)) for a in ang for rr in (r - bottom, r - top)]
            xs, ys = [p[0] for p in pts], [p[1] for p in pts]
            self.texts.append((min(xs), min(ys), max(xs), max(ys), s))
        self.audit.append(dict(text=s, size=size, color=color, role="tag"))

    def circle(self, cx: float, cy: float, r: float, fill: str = "none", stroke: str = "none", sw: float = 0.0,
               dash: str | None = None, opacity: float | None = None, name: str | None = None) -> None:
        d = f' stroke-dasharray="{dash}"' if dash else ""
        o = f' opacity="{opacity:g}"' if opacity is not None else ""
        st = f' stroke="{stroke}" stroke-width="{sw:g}"' if stroke != "none" else ""
        self.add(f'<circle cx="{cx:.2f}" cy="{cy:.2f}" r="{r:.2f}" fill="{fill}"{st}{d}{o}/>')
        if name:
            rr = r + sw / 2
            self.mark(cx - rr, cy - rr, cx + rr, cy + rr, name)

    def rect(self, x: float, y: float, w: float, h: float, fill: str, stroke: str = "none", sw: float = 0.0,
             rx: float = 0.0, transform: str | None = None) -> None:
        st = f' stroke="{stroke}" stroke-width="{sw:g}"' if stroke != "none" else ""
        t = f' transform="{transform}"' if transform else ""
        self.add(f'<rect x="{x:.2f}" y="{y:.2f}" width="{w:.2f}" height="{h:.2f}" rx="{rx:g}" fill="{fill}"{st}{t}/>')

    def path(self, d: str, fill: str = "none", stroke: str = "none", sw: float = 0.0, dash: str | None = None,
             opacity: float | None = None, cap: str = "round", join: str = "round") -> None:
        st = (f' stroke="{stroke}" stroke-width="{sw:g}" stroke-linecap="{cap}" stroke-linejoin="{join}"'
              if stroke != "none" else "")
        da = f' stroke-dasharray="{dash}"' if dash else ""
        o = f' opacity="{opacity:g}"' if opacity is not None else ""
        self.add(f'<path d="{d}" fill="{fill}"{st}{da}{o}/>')

    def line(self, x1: float, y1: float, x2: float, y2: float, stroke: str, sw: float, cap: str = "round",
             dash: str | None = None, opacity: float | None = None) -> None:
        da = f' stroke-dasharray="{dash}"' if dash else ""
        o = f' opacity="{opacity:g}"' if opacity is not None else ""
        self.add(f'<line x1="{x1:.2f}" y1="{y1:.2f}" x2="{x2:.2f}" y2="{y2:.2f}" stroke="{stroke}" '
                 f'stroke-width="{sw:g}" stroke-linecap="{cap}"{da}{o}/>')

    def polygon(self, pts, fill: str, stroke: str = "none", sw: float = 0.0) -> None:
        p = " ".join(f"{x:.2f},{y:.2f}" for x, y in pts)
        st = f' stroke="{stroke}" stroke-width="{sw:g}" stroke-linejoin="round"' if stroke != "none" else ""
        self.add(f'<polygon points="{p}" fill="{fill}"{st}/>')

    def svg(self, title: str, desc: str) -> str:
        groups = []
        for label, elements in self.layers.items():
            slug = re.sub(r"[^a-z0-9]+", "-", label.lower()).strip("-")
            lock = ' sodipodi:insensitive="true"' if label == "Background" else ""
            body = "\n    ".join(elements)
            groups.append(f'  <g inkscape:groupmode="layer" id="layer-{slug}" inkscape:label="{label}"{lock}>\n'
                          f"    {body}\n  </g>")
        defs = "\n    ".join(self.defs)
        return (f'<?xml version="1.0" encoding="UTF-8"?>\n'
                f'<svg xmlns="http://www.w3.org/2000/svg" xmlns:xlink="http://www.w3.org/1999/xlink" '
                f'xmlns:inkscape="http://www.inkscape.org/namespaces/inkscape" '
                f'xmlns:sodipodi="http://sodipodi.sourceforge.net/DTD/sodipodi-0.dtd" xml:space="preserve" '
                f'width="{W / 72:.4f}in" height="{H / 72:.4f}in" viewBox="0 0 {W:g} {H:g}" '
                f'font-family="{FONT_FAMILY}, sans-serif" font-weight="{FONT_WEIGHT}" letter-spacing="{TRACK:g}" '
                f'style="font-variant-ligatures:none" '  # Lato's "ti" ligature would join letters in a tag
                f'role="img" aria-labelledby="figure-title figure-description">\n'
                f'  <title id="figure-title">{html.escape(title)}</title>\n'
                f'  <desc id="figure-description">{html.escape(desc)}</desc>\n'
                f'  <sodipodi:namedview id="namedview" pagecolor="#ffffff" inkscape:document-units="pt"/>\n'
                f"  <defs>\n    {defs}\n  </defs>\n" + "\n".join(groups) + "\n</svg>\n")


def check_layout(c: Canvas, gap: float = 1.2) -> None:
    """Every text inside the canvas; no two texts, and no text and registered mark, closer than `gap` pt."""

    def near(a, b, g) -> bool:
        return min(a[2], b[2]) - max(a[0], b[0]) > -g and min(a[3], b[3]) - max(a[1], b[1]) > -g

    for t in c.texts:
        assert t[0] >= MARGIN - 0.5 and t[2] <= W - MARGIN + 0.5 and t[1] >= 0.5 and t[3] <= H - 0.5, \
            f"clipped: {t[4]}"
    for i, a in enumerate(c.texts):
        for b in c.texts[i + 1:]:
            assert a[4] == b[4] or not near(a, b, gap), f"texts touch: {a[4]!r} and {b[4]!r}"  # slices of one tag
        for m in c.marks:
            assert not near(a, m, gap), f"text {a[4]!r} {tuple(round(v, 1) for v in a[:4])} touches {m[4]} " \
                                        f"{tuple(round(v, 1) for v in m[:4])}"


def count_words(strings: list[str]) -> int:
    return sum(1 for s in strings for tok in s.split() if re.search(r"[0-9A-Za-z]", tok))


WORDS = dict(enumerate("zero one two three four five six seven eight nine ten eleven twelve".split()))


# ------------------------------------------------------------------------------------------------------- shapes
def smooth_closed(pts: list[tuple[float, float]]) -> str:
    n = len(pts)
    d = [f"M {pts[0][0]:.2f} {pts[0][1]:.2f}"]
    for i in range(n):
        p0, p1, p2, p3 = pts[i - 1], pts[i], pts[(i + 1) % n], pts[(i + 2) % n]
        c1 = (p1[0] + (p2[0] - p0[0]) / 6, p1[1] + (p2[1] - p0[1]) / 6)
        c2 = (p2[0] - (p3[0] - p1[0]) / 6, p2[1] - (p3[1] - p1[1]) / 6)
        d.append(f"C {c1[0]:.2f} {c1[1]:.2f} {c2[0]:.2f} {c2[1]:.2f} {p2[0]:.2f} {p2[1]:.2f}")
    return " ".join(d) + " Z"


BLOB_N, WOBBLE = 3.0, 0.026


def blob_points(x0: float, y0: float, w: float, h: float, k: int = 30, phase: float = 0.6) -> list[tuple[float, float]]:
    cx, cy, a, b = x0 + w / 2, y0 + h / 2, w / 2, h / 2
    pts = []
    for i in range(k):
        t = 2 * math.pi * i / k
        ct, st = math.cos(t), math.sin(t)
        wob = 1.0 - WOBBLE * (1 + math.sin(2 * t + 0.7 + phase)) - 0.6 * WOBBLE * (1 + math.sin(3 * t + 2.1 - phase))
        pts.append((cx + wob * a * math.copysign(abs(ct) ** (2 / BLOB_N), ct),
                    cy + wob * b * math.copysign(abs(st) ** (2 / BLOB_N), st)))
    return pts


def inside_blob(px: float, py: float, x0: float, y0: float, w: float, h: float, pad: float) -> bool:
    cx, cy, a, b = x0 + w / 2, y0 + h / 2, w / 2 - pad, h / 2 - pad
    wob = 1.0 - 3.2 * WOBBLE
    return (abs(px - cx) / (wob * a)) ** BLOB_N + (abs(py - cy) / (wob * b)) ** BLOB_N <= 1.0


def head(c: Canvas, tip: tuple[float, float], ux: float, uy: float, length: float, half: float, fill: str) -> None:
    bx, by = tip[0] - ux * length, tip[1] - uy * length
    c.polygon([tip, (bx - uy * half, by + ux * half), (bx + uy * half, by - ux * half)], fill)


def bezier(p0, p1, p2, p3, t: float) -> tuple[float, float]:
    u = 1 - t
    return (u ** 3 * p0[0] + 3 * u * u * t * p1[0] + 3 * u * t * t * p2[0] + t ** 3 * p3[0],
            u ** 3 * p0[1] + 3 * u * u * t * p1[1] + 3 * u * t * t * p2[1] + t ** 3 * p3[1])


# ------------------------------------------------------------------------------------------------------- cells
class Cells:
    """Shaded cells: one radial gradient per colour, highlight at the upper left."""

    def __init__(self, c: Canvas) -> None:
        self.c = c
        self.fill: dict[str, str] = {}

    def _fill(self, col: str) -> str:
        if col not in self.fill:
            self.fill[col] = self.c.radial(f"cell-{col[1:]}", [(0.0, tint(col, 0.42), 1.0), (0.55, col, 1.0),
                                                               (1.0, dark(col, 0.10), 1.0)], fx=0.34, fy=0.30)
        return self.fill[col]

    def cell(self, x: float, y: float, r: float, col: str, code: bool = False, ring: bool = False,
             sw: float = 0.6, name: str | None = None) -> None:
        self.c.circle(x, y, r, self._fill(col), dark(col), sw, name=name)
        if code:  # the clone's barcode: four thin bars, the same in every cell of the clone
            bar = GREY_DK if col in (GREY_LT, GREY_XL) else WHITE
            for off, w in ((-0.44, 0.15), (-0.16, 0.08), (0.08, 0.17), (0.38, 0.08)):
                self.c.rect(x + off * r, y - 0.46 * r, w * r, 0.92 * r, bar)
        if ring:
            self.c.circle(x, y, r + 1.9, "none", INK, 0.75)


def snapshot_cells(x0: float, y0: float, w: float, h: float, r: float, seed: int,
                   counts: dict[str, int], fixed: list[tuple[float, float, str]]) -> list[tuple[float, float, str]]:
    """Cells along a branching trajectory inside the snapshot's outline, placed at random (fixed seed) without
    touching: early cells at the upper left, a trunk to a branch point, fate A on the upper branch, B on the lower."""
    rng = random.Random(seed)
    pts = list(fixed)
    start, fork = (0.17, 0.30), (0.44, 0.58)
    up = ((0.46, 0.55), (0.60, 0.55), (0.68, 0.24), (0.86, 0.24))
    lo = ((0.46, 0.55), (0.60, 0.55), (0.68, 0.82), (0.86, 0.80))

    def where(kind: str) -> tuple[float, float]:
        if kind == "early":
            t = rng.uniform(0.0, 0.35)
            return start[0] + (fork[0] - start[0]) * t, start[1] + (fork[1] - start[1]) * t
        if kind == "mid":
            if rng.random() < 0.40:
                t = rng.uniform(0.30, 1.0)
                return start[0] + (fork[0] - start[0]) * t, start[1] + (fork[1] - start[1]) * t
            return bezier(*(up if rng.random() < 0.5 else lo), rng.uniform(0.0, 0.62))
        return bezier(*(up if kind == "A" else lo), rng.uniform(0.70, 1.0))

    for kind in ("early", "A", "B", "mid"):
        n_have = 0
        for _ in range(40000):
            if n_have >= counts.get(kind, 0):
                break
            ux, uy = where(kind)
            spread = 0.095 if kind in ("A", "B") else 0.07
            px = x0 + (ux + rng.gauss(0, 0.035)) * w
            py = y0 + (uy + rng.gauss(0, spread)) * h
            if not inside_blob(px, py, x0, y0, w, h, r + 3.0):
                continue
            if all(math.hypot(px - qx, py - qy) >= 2 * r + 1.1 for qx, qy, _ in pts):
                pts.append((px, py, kind))
                n_have += 1
        assert n_have == counts.get(kind, 0), f"could not place {kind} cells"
    return pts


# ------------------------------------------------------------------------------------------------------- scenes
def clone_tree(c: Canvas, cells: Cells, x0: float, yc: float) -> dict:
    """A scored early cell (ringed), two daughters and four later cells, all carrying the clone's barcode."""
    rE, rD, rL, pitch = 16.5, 10.0, 11.0, 23.5
    E = (x0 + 26.0, yc)
    D = [(x0 + 86.0, yc - pitch), (x0 + 86.0, yc + pitch)]
    L = [(x0 + 146.0, yc + (k - 1.5) * pitch) for k in range(len(CLONE_FATES))]

    def branch(p, q, r0, r1):
        c.path(f"M {p[0] + r0:.2f} {p[1]:.2f} C {p[0] + r0 + 14:.2f} {p[1]:.2f}, {q[0] - r1 - 14:.2f} {q[1]:.2f}, "
               f"{q[0] - r1:.2f} {q[1]:.2f}", stroke=GREY, sw=1.2)

    for d in D:
        branch(E, d, rE, rD)
    for k, leaf in enumerate(L):
        branch(D[k // 2], leaf, rD, rL)
    cells.cell(*E, rE, GREY_DK, code=True, ring=True, sw=0.7)
    for d in D:
        cells.cell(*d, rD, GREY_LT, code=True)
    for leaf, f in zip(L, CLONE_FATES):
        cells.cell(*leaf, rL, FATE[f], code=True, sw=0.7)
    c.mark(E[0] - rE - 2.3, E[1] - rE - 2.3, E[0] + rE + 2.3, E[1] + rE + 2.3, "founder")
    c.mark(D[0][0] - rD, D[0][1] - rD, D[1][0] + rD, D[1][1] + rD, "daughters")
    c.mark(L[0][0] - rL, L[0][1] - rL, L[-1][0] + rL, L[-1][1] + rL, "later cells")
    # a brace gathers the later cells: their fate mix is the clone's answer
    xb, y_a, y_b = L[0][0] + rL + 4.0, L[0][1] - rL + 1.0, L[-1][1] + rL - 1.0
    ym = (y_a + y_b) / 2
    c.path(f"M {xb:.2f} {y_a:.2f} Q {xb + 4.5:.2f} {y_a:.2f} {xb + 4.5:.2f} {y_a + 6:.2f} L {xb + 4.5:.2f} "
           f"{ym - 5:.2f} Q {xb + 4.5:.2f} {ym:.2f} {xb + 9:.2f} {ym:.2f} Q {xb + 4.5:.2f} {ym:.2f} {xb + 4.5:.2f} "
           f"{ym + 5:.2f} L {xb + 4.5:.2f} {y_b - 6:.2f} Q {xb + 4.5:.2f} {y_b:.2f} {xb:.2f} {y_b:.2f}",
           stroke=GREY_DK, sw=1.0)
    c.mark(xb, y_a, xb + 9.0, y_b, "brace")
    return {"E": E, "rE": rE, "tip": (xb + 9.0, ym)}


def snapshot(c: Canvas, cells: Cells, x0: float, y0: float, w: float, h: float) -> tuple[float, float]:
    """The snapshot as a pebble of cells; returns the ringed scored cell's centre."""
    pts = blob_points(x0, y0, w, h)
    c.path(smooth_closed([(x + 1.2, y + 2.2) for x, y in pts]), fill="#000000", opacity=0.06)
    fill = c.radial("snapshot-fill", [(0.0, BLOB_IN, 1.0), (0.6, BLOB_IN, 1.0), (1.0, BLOB_OUT, 1.0)], 0.42, 0.40)
    c.path(smooth_closed(pts), fill=fill)
    r = 3.7
    S = (x0 + 0.17 * w, y0 + 0.22 * h)
    scored = [(S[0], S[1], "scored"), (S[0] + 14.0, S[1] + 6.5, "scored"), (S[0] - 2.0, S[1] + 14.5, "scored")]
    pts_ = snapshot_cells(x0, y0, w, h, r, seed=5, counts={"early": 3, "mid": 28, "A": 12, "B": 12}, fixed=scored)
    for px, py, kind in pts_:
        col = {"scored": GREY_DK, "early": GREY_DK, "mid": GREY_LT, "A": BLUE, "B": ORANGE}[kind]
        cells.cell(px, py, r, col, ring=kind == "scored", sw=0.5)
    c.mark(x0 + 4.0, y0 + 4.0, x0 + w - 4.0, y0 + h - 4.0, "snapshot")
    return S


GLYPH_W, GLYPH_H = 52.0, 24.0


def walk_glyph(c: Canvas, cells: Cells, x: float, y: float, s: float) -> None:
    """A method at work: a walk on the neighbour graph from an early cell, mostly into fate A."""
    n = {"s": (3.5, 12), "a": (14, 6), "b": (14, 18), "c": (25, 12), "d": (35, 5.5), "e": (35, 18.5),
         "A": (47.5, 4.5), "B": (47.5, 19.5)}
    P = {k: (x + s * u, y + s * v) for k, (u, v) in n.items()}
    for u, v in ("sa", "sb", "ac", "bc", "ad", "cd", "ce", "be", "dA", "eB"):
        c.line(*P[u], *P[v], GREY_LT, 0.5 * s)
    for k in "abcde":
        cells.cell(*P[k], 1.9 * s, GREY_LT, sw=0.4)
    cells.cell(*P["s"], 2.4 * s, GREY_DK, sw=0.4)
    for k, col in (("A", BLUE), ("B", ORANGE)):
        cells.cell(*P[k], 2.8 * s, col, sw=0.4)
    for (p, q, sw_) in (("s", "a", 0.9), ("a", "c", 0.9), ("c", "d", 1.4), ("d", "A", 1.4), ("c", "e", 0.5)):
        (x1, y1), (x2, y2) = P[p], P[q]
        dx, dy = x2 - x1, y2 - y1
        L = math.hypot(dx, dy)
        ux, uy = dx / L, dy / L
        r1 = (2.4 if p == "s" else 1.9) * s + 0.4
        r2 = (2.8 if q == "A" else 1.9) * s + 0.9
        tip = (x2 - ux * r2, y2 - uy * r2)
        c.line(x1 + ux * r1, y1 + uy * r1, tip[0] - ux * 2.0, tip[1] - uy * 2.0, VIOLET, sw_ * s * 0.8)
        head(c, tip, ux, uy, 2.6 * s * 0.8 + sw_, 1.2 * s * 0.8 + sw_ * 0.6, VIOLET)


def method_fan(c: Canvas, cells: Cells, cx: float, cy: float) -> tuple[float, float]:
    """Several method cards fanned out; the front one shows a method at work. Returns the fan's throwing point."""
    cw, ch = 86.0, 52.0
    piv = (cx, cy + 1.3 * ch)
    angles = (-24.0, -15.0, -6.0, 3.0)
    for k, ang in enumerate(angles):
        front = k == len(angles) - 1
        c.rect(cx - cw / 2, cy - ch / 2, cw, ch, WHITE if front else CARD[k], CARD_EDGE, 0.8 if front else 0.7,
               rx=5.5, transform=f"rotate({ang:g} {piv[0]:.2f} {piv[1]:.2f})")
    c.add(f'<g transform="rotate({angles[-1]:g} {piv[0]:.2f} {piv[1]:.2f})">')
    s = 1.45
    walk_glyph(c, cells, cx - GLYPH_W * s / 2, cy - GLYPH_H * s / 2, s)
    c.add("</g>")
    # the fan's footprint: the corners of every card, turned
    xs, ys = [], []
    for ang in angles:
        a = math.radians(ang)
        for qx, qy in ((-cw / 2, -ch / 2), (cw / 2, -ch / 2), (cw / 2, ch / 2), (-cw / 2, ch / 2)):
            x, y = cx + qx - piv[0], cy + qy - piv[1]
            xs.append(piv[0] + x * math.cos(a) - y * math.sin(a))
            ys.append(piv[1] + x * math.sin(a) + y * math.cos(a))
    c.mark(min(xs), min(ys), max(xs), max(ys), "method cards")
    return cx + 12.0, cy - 6.0


def dart(c: Canvas, hit: tuple[float, float], frm: tuple[float, float], col: str, length: float = 25.0,
         name: str = "dart") -> None:
    """A dart stuck at `hit`, seen from the side: barrel, shaft and flights point back toward the thrower."""
    dx, dy = frm[0] - hit[0], frm[1] - hit[1]
    L = math.hypot(dx, dy)
    ux, uy = dx / L, dy / L
    P = lambda t, n=0.0: (hit[0] + ux * t - uy * n, hit[1] + uy * t + ux * n)  # noqa: E731
    c.circle(*P(0.6, 0.8), 3.4, "#000000", opacity=0.10)  # its small shadow on the board
    c.line(*P(1.5), *P(10.5), GREY_DK, 3.4, cap="round")  # barrel
    c.line(*P(10.5), *P(length - 3.0), GREY, 1.5, cap="butt")  # shaft
    c.polygon([P(length - 11.0), P(length - 4.0, 5.2), P(length + 0.8, 5.2), P(length + 0.8, -5.2),
               P(length - 4.0, -5.2)], col, dark(col, 0.2), 0.5)  # flights: swept forward, square at the tail
    c.circle(*hit, 2.9, col, WHITE, 0.9)
    xs = [P(t, n)[0] for t in (0.0, length + 1.0) for n in (-5.0, 5.0)]
    ys = [P(t, n)[1] for t in (0.0, length + 1.0) for n in (-5.0, 5.0)]
    c.mark(min(xs) - 3.8, min(ys) - 3.8, max(xs) + 3.8, max(ys) + 3.8, name)


def target(c: Canvas, cx: float, cy: float, R: float, r_ab: float) -> None:
    """The target: bands, the clone's fate mix at the centre, terminal abundance as the dashed ring."""
    c.circle(cx + 1.4, cy + 2.4, R, "#000000", opacity=0.06)
    bands = np.linspace(R, R / 5, 5)
    for k, r in enumerate(bands):
        c.circle(cx, cy, r, BOARD[k % 2])
    c.circle(cx, cy, R, "none", BOARD_EDGE, 1.6)
    c.circle(cx, cy, r_ab, "none", GREY_DK, 1.4, dash="4.2 2.6")
    # the bull: the clone's fate mix as a ring, fate A from the top, clockwise
    ro, ri = 14.0, 6.6
    share_a = CLONE_FATES.count("A") / len(CLONE_FATES)
    a_end = -math.pi / 2 + 2 * math.pi * share_a

    def arc(a0: float, a1: float, col: str) -> None:
        large = 1 if a1 - a0 > math.pi else 0
        p = [(cx + ro * math.cos(a0), cy + ro * math.sin(a0)), (cx + ro * math.cos(a1), cy + ro * math.sin(a1)),
             (cx + ri * math.cos(a1), cy + ri * math.sin(a1)), (cx + ri * math.cos(a0), cy + ri * math.sin(a0))]
        c.path(f"M {p[0][0]:.2f} {p[0][1]:.2f} A {ro} {ro} 0 {large} 1 {p[1][0]:.2f} {p[1][1]:.2f} "
               f"L {p[2][0]:.2f} {p[2][1]:.2f} A {ri} {ri} 0 {large} 0 {p[3][0]:.2f} {p[3][1]:.2f} Z",
               fill=col, stroke=WHITE, sw=0.9)

    arc(-math.pi / 2, a_end, BLUE)
    arc(a_end, 3 * math.pi / 2, ORANGE)
    c.circle(cx, cy, ri - 0.4, WHITE)
    c.mark(cx - ro - 0.5, cy - ro - 0.5, cx + ro + 0.5, cy + ro + 0.5, "bull")


# ------------------------------------------------------------------------------------------------------- build
CX, CY, R_BOARD, R_AB = 381.0, 126.0, 120.0, 66.0
# the darts (illustrative): angle in degrees, counter-clockwise from +x, and distance from the centre. Eight methods'
# darts, thrown from the cards; the reference's dart, below the centre, well inside the ring.
DARTS = [(-170.0, 70.0), (-140.0, 95.0), (-80.0, 67.0), (-56.0, 107.0), (-12.0, 80.0), (5.0, 50.0), (24.0, 100.0),
         (47.0, 50.0)]
REFERENCE = (-52.0, 30.0)
ON_RING = 3.0  # a dart within this distance of the ring is drawn as on it


def polar(ang: float, r: float) -> tuple[float, float]:
    return CX + r * math.cos(math.radians(ang)), CY - r * math.sin(math.radians(ang))


def build() -> tuple[Canvas, str]:
    radii = [r for _, r in DARTS]
    assert median(radii) >= R_AB  # as in the title: the median method is not closer than abundance
    assert sum(r < R_AB - ON_RING for r in radii) >= 2  # some methods are, here and there
    assert REFERENCE[1] < min(radii)  # the clone-trained reference lands inside the ring, nearer than the methods
    c = Canvas()
    c.layer("Background")
    c.add(f'<rect x="0" y="0" width="{W:g}" height="{H:g}" fill="{WHITE}"/>')

    c.layer("Target")
    target(c, CX, CY, R_BOARD, R_AB)

    c.layer("Clone")
    cells = Cells(c)
    tree = clone_tree(c, cells, MARGIN + 2.0, 50.0)

    c.layer("Snapshot")
    sx0, sy0, sw_, sh_ = MARGIN, 106.0, 132.0, 128.0
    S = snapshot(c, cells, sx0, sy0, sw_, sh_)
    # the ringed cell in the snapshot is the clone's founder
    E, rE = tree["E"], tree["rE"]
    for sgn in (-1, 1):
        c.line(S[0] + sgn * 4.6, S[1] - 3.2, E[0] + sgn * (rE + 1.9) * 0.92, E[1] + (rE + 1.9) * 0.42, GREY, 0.65,
               dash="1.8 1.4")

    c.layer("Methods")
    fx, fy = 218.0, 166.0
    throw = method_fan(c, cells, fx, fy)

    c.layer("Arrow: clone to target")
    tip0 = tree["tip"]
    p0 = (tip0[0] + 3.0, tip0[1])
    p3 = (CX - 17.5, CY - 2.0)
    c1, c2 = (p0[0] + 95.0, p0[1]), (p3[0] - 90.0, p3[1] - 2.0)
    c.path(f"M {p0[0]:.2f} {p0[1]:.2f} C {c1[0]:.2f} {c1[1]:.2f} {c2[0]:.2f} {c2[1]:.2f} {p3[0] - 5:.2f} "
           f"{p3[1] - 0.1:.2f}", stroke=GREY_DK, sw=1.1, dash="3.0 2.0", cap="butt")
    head(c, p3, 1.0, 0.0, 6.0, 3.3, GREY_DK)
    for t in np.linspace(0, 1, 40):
        x, y = bezier(p0, c1, c2, p3, float(t))
        c.mark(x - 0.6, y - 0.6, x + 0.6, y + 0.6, "clone arrow")

    c.layer("Darts")
    # faint flight paths from the cards to two of the darts
    for ang, r in (DARTS[0], DARTS[1]):
        hx, hy = polar(ang, r)
        mx, my = (throw[0] + hx) / 2, min(throw[1], hy) - 24.0
        c.path(f"M {throw[0] + 30:.2f} {throw[1] - 6:.2f} Q {mx:.2f} {my:.2f} {hx - 22:.2f} {hy + 2:.2f}",
               stroke=tint(VIOLET, 0.45), sw=0.8, dash="1.2 2.4")
    for ang, r in DARTS:
        dart(c, polar(ang, r), throw, VIOLET)

    c.layer("Reference dart")
    # the reference reads the same snapshot but was trained on other clones: its dart wears the clonal output's colour
    ref_hit = polar(*REFERENCE)
    dart(c, ref_hit, throw, CLONE_INK, name="reference dart")

    c.layer("Tags")
    c.text(p0[0] + 5.0, p0[1] - 7.0, "clonal output", color=TAG_COLOUR["clonal output"])
    c.text(sx0 + sw_ / 2, H - MARGIN - 2.6, "snapshot", anchor="middle", color=TAG_COLOUR["snapshot"])
    c.text(fx, H - MARGIN - 2.6, "methods", anchor="middle", color=TAG_COLOUR["methods"])
    c.text_on_arc(CX, CY, R_AB + 4.5, 90.0, "terminal abundance", color=TAG_COLOUR["terminal abundance"])
    # the reference's tag, under its dart and inside the ring
    box = c.text(CX, ref_hit[1] + 21.4, "clone-trained", anchor="middle", color=TAG_COLOUR["clone-trained"])
    corners = [(box[0], box[1]), (box[2], box[1]), (box[0], box[3]), (box[2], box[3])]
    assert max(math.hypot(x - CX, y - CY) for x, y in corners) <= R_AB - 4.0, "reference tag leaves the ring"

    check_layout(c)
    return c, alt_text()


# ------------------------------------------------------------------------------------------------------- caption
def alt_text() -> str:
    n_a, n_l = CLONE_FATES.count("A"), len(CLONE_FATES)
    inside = sum(r < R_AB - ON_RING for _, r in DARTS)
    on = sum(abs(r - R_AB) <= ON_RING for _, r in DARTS)
    outside = len(DARTS) - inside - on
    return (
        f"Left: a barcoded early cell, ringed, divides into two daughters and {WORDS[n_l]} later cells, "
        f"{WORDS[n_a]} blue (fate A) and {WORDS[n_l - n_a]} orange (fate B), all carrying the same barcode; a brace "
        "gathers the later cells and a dashed arrow, tagged clonal output, carries their fate mix to the centre of a "
        "target on the right, drawn as a ring three-quarters blue and one-quarter orange. Below the clone, a "
        "snapshot of cells, with the same early cell ringed, lies beside a fan of method cards, the front card showing "
        f"a walk on a cell graph. From the cards, {WORDS[len(DARTS)]} violet darts land on the target; a dashed "
        f"ring around the centre is tagged terminal abundance. {WORDS[inside].capitalize()} violet darts land inside "
        f"the ring, {WORDS[on]} on it and the other {WORDS[outside]} outside it. A dark blue dart, tagged "
        "clone-trained, lands just below the centre, well inside the ring."
    )


def write_caption(alt: str) -> None:
    text = f"""# Graphical abstract

**{TITLE}.** A barcoded early cell's clone gives its clonal output: the share of its later cells in each end state (left; the target's centre). Each fate-probability method reads the snapshot of cells without the barcodes and predicts the early cell's fate probabilities (violet darts; the distance from the centre is the error). Terminal abundance, the baseline, gives every early cell the end-state shares of its snapshot (dashed ring). A reference trained on other clones lands well inside the ring (dark blue dart), so the cell state carries information about clonal output. The median method's predictions were no closer to the clones than terminal abundance. The drawing is illustrative.

## Alt text

{alt}
"""
    CAPTION.write_text(text, encoding="utf-8")


def audit_text(c: Canvas) -> dict:
    strings = [a["text"] for a in c.audit]
    words = count_words(strings)
    assert words <= WORD_BUDGET, f"{words} words (budget {WORD_BUDGET})"
    assert all(contrast(a["color"]) >= 4.5 and contrast(a["color"], BOARD[0]) >= 4.5 for a in c.audit)
    assert min(a["size"] for a in c.audit) >= FS_TAG
    assert not any(a["role"] == "title" for a in c.audit)  # the finding is drawn; the title is the caption's
    return dict(words=words, min_size=min(a["size"] for a in c.audit))


# ------------------------------------------------------------------------------------------------------- main
def main() -> None:
    c, alt = build()
    report = audit_text(c)
    svg_path, pdf_path, png_path = (HERE / f"{STEM}.{ext}" for ext in ("svg", "pdf", "png"))
    svg_path.write_text(c.svg(TITLE, alt), encoding="utf-8")
    subprocess.run(["inkscape", str(svg_path), "--export-area-page", "--export-type=pdf",
                    f"--export-filename={pdf_path}"], check=True, capture_output=True)
    subprocess.run(["inkscape", str(svg_path), "--export-area-page", "--export-type=png", "--export-dpi=600",
                    "--export-background=#ffffff", "--export-background-opacity=1", f"--export-filename={png_path}"],
                   check=True, capture_output=True)
    with Image.open(png_path) as im:  # opaque RGB for submission systems
        rgb = im.convert("RGB")
    rgb.save(png_path, dpi=(600, 600))
    write_caption(alt)
    print(f"{STEM}: {W / 72:.2f} x {H / 72:.2f} in; {report['words']} words (budget {WORD_BUDGET}); smallest type "
          f"{report['min_size']:g} pt")


if __name__ == "__main__":
    main()
