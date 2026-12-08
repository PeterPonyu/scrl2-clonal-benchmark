#!/usr/bin/env python3
"""Figure 1 of the scRL2 benchmark paper: the benchmark design, drawn as pictures (SVG, PDF, PNG and a one-file HTML copy).

Panels: (a) the clonal truth: a scored early cell of the snapshot, its clone's later cells and their fate composition,
and the datasets; (b) the shared inputs and the eleven methods, drawn as six approaches; (c) the score: a prediction and
terminal abundance, each set against the clonal output, and the skill scale; (d) the questions, each with the figure that
answers it. Definitions, tiers, rules and statistics are in the caption, not in the figure.

The canvas is drawn at print size, the 185-mm text width, one SVG unit per point, so font sizes are printed sizes: tags
10 pt, secondary tags (method names, figure badges) 9.5 pt, panel titles 10.5 pt, panel letters 12 pt bold (the only
bold text); all text is black. Panels sit on one grid (outer margin 3 pt beyond the ink, gutters 10 pt); the drawings
are scaled to fill their panels and the height is cropped to the content. Method colours, marker shapes and names are
read from ../figures/make_figures.py (METHOD_COLORS, METHOD_MARKERS, METHOD_NAMES) without running it, so the schematic
matches the data figures. Fate A is blue, fate B orange, early cells dark grey and other cells light grey. Every text
box and every drawing is registered and checked: nothing may overlap, touch or leave the canvas.

Run from manuscript_benchmark/latex:
    <matrix python> -I make_fig1_schematic.py
"""

from __future__ import annotations

import ast
import html
import math
import random
import subprocess
from collections.abc import Callable, Sequence
from pathlib import Path

from PIL import ImageFont

HERE = Path(__file__).resolve().parent
FIG_DIR = HERE / "figures"
MAIN_FIG_DIR = HERE.parent / "figures"
FIGURES_PY = MAIN_FIG_DIR / "make_figures.py"
FONT_DIR = Path.home() / ".local/share/fonts/scmetaintel-article"

W = 185.0 / 25.4 * 72.0                        # the text width, 185 mm, in points (524.41)
H_MAX = 4.5 * 72.0                             # the height cap, 4.5 in
INK, GREY_DK, GREY, GREY_LT, GREY_XL, WHITE = "#000000", "#4d4d4d", "#8c8c8c", "#c2c2c2", "#e7e7e7", "#ffffff"
FAMILY = "Arial, 'Liberation Sans', Helvetica, sans-serif"
FS_LETTER, FS_TITLE, FS_TAG, FS_SEC = 12.0, 10.5, 10.0, 9.5
FS_MIN = 8.0                                   # nothing prints smaller
MARGIN, GUTTER = 3.0, 10.0                     # outer margin; gutter between the panel columns
LEFT_W = 204.0                                 # the left column (a, c); the right column (b, d) takes the rest
ROW_GAP = 7.5                                  # between the bottom of row 1 and the top of the row-2 titles
H_TARGET = 321.5                               # the height before the type was enlarged (4.465 in); not exceeded
GAP_TEXT = 1.0                                 # least clearance around any text box, in points
GAP_OBJ = 1.5                                  # least clearance between registered drawings


# ------------------------------------------------------------------------------------------------- shared colours
def _resolve(node: ast.AST | None, env: dict):
    if node is None:                           # a ** entry in a dict display
        raise ValueError
    if isinstance(node, ast.Constant):
        return node.value
    if isinstance(node, ast.Name) and node.id in env:
        return env[node.id]
    if isinstance(node, ast.Dict):
        return {_resolve(k, env): _resolve(v, env) for k, v in zip(node.keys, node.values)}
    if isinstance(node, (ast.List, ast.Tuple)):
        return [_resolve(e, env) for e in node.elts]
    if isinstance(node, ast.Set):
        return {_resolve(e, env) for e in node.elts}
    raise ValueError


def figure_constants() -> dict:
    """Module-level literals of make_figures.py (names resolved), read without running the file."""
    env: dict = {}
    for node in ast.parse(FIGURES_PY.read_text(encoding="utf-8")).body:
        if not isinstance(node, ast.Assign) or len(node.targets) != 1:
            continue
        t, v = node.targets[0], node.value
        pairs: list[tuple[ast.expr, ast.expr]] = [(t, v)]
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
BLUE, ORANGE, RED = K["BLUE"], K["ORANGE"], K["RED"]
METHOD_ORDER = list(K["METHOD_ORDER"])
METHOD_COLORS, METHOD_MARKERS, METHOD_NAMES = K["METHOD_COLORS"], K["METHOD_MARKERS"], K["METHOD_NAMES"]
assert (GREY_DK, GREY, GREY_LT) == (K["GREY_DK"], K["GREY"], K["GREY_LT"])
assert set(METHOD_COLORS) == set(METHOD_MARKERS) == set(METHOD_NAMES) == set(METHOD_ORDER)
FATE = {"A": BLUE, "B": ORANGE}
SKILL_MID = "#efefef"                          # the grey midpoint of the data figures' diverging skill scale
PSEUDOTIME = ("#cce3fd", "#84b9f3", BLUE)      # the data figures' one-hue magnitude ramp

# The eleven methods as six approaches (Table 2 classes): graph absorption (CellRank, Palantir, PBA) and graph walks
# (FateCompass) share the graph-walk glyph; optimal transport across times (moscot, Waddington-OT) and the generative
# model (PRESCIENT) share the two-time glyph. Row 1 holds the approaches with several methods.
APPROACHES = [
    ("graph walk", ["cellrank", "palantir", "pba", "fatecompass"]),
    ("transport", ["statot"]),
    ("across times", ["moscot", "wot", "prescient"]),
    ("grid", ["scrl"]),
    ("classifier", ["stemnet"]),
    ("curve", ["slingshot"]),
]
assert sorted(m for _, ms in APPROACHES for m in ms) == sorted(METHOD_ORDER)
NUMBER_WORDS = dict(enumerate("zero one two three four five six seven eight nine ten eleven twelve".split()))

# Panel a: dataset counts of Table 1 (clonal: tier 1 C1-C5, C7, C8 and tier 1b B1, B2, B6, B9, B11; no clones: tier 2
# T1, T2, T4, T5) and the three simulators of the Methods; the snapshot cap.
CLONAL = ["C1", "C2", "C3", "C4", "C5", "C7", "C8", "B1", "B2", "B6", "B9", "B11"]
NO_CLONES = ["T1", "T2", "T4", "T5"]
SIMULATORS = ["Wright-Fisher", "branching diffusion", "LineageSim"]
SNAPSHOT_CAP = 12_000
CLONE_FATES = "AAAB"                           # the later cells of the drawn clone

# Panel c: an illustrative two-fate case (not a result): fate-A shares of the prediction, the clone and abundance.
EXAMPLE = {"prediction": 0.45, "clonal output": CLONE_FATES.count("A") / len(CLONE_FATES), "abundance": 0.50}
EXAMPLE_ENDS = "AAABBB"                        # the end cells drawn above the abundance bar
assert EXAMPLE["abundance"] == EXAMPLE_ENDS.count("A") / len(EXAMPLE_ENDS)

# Panel d: the questions in the order of the Results, with the figures that answer them.
QUESTIONS = [
    ("accuracy", "Figs 2–3"),
    ("recalibration", "Fig. 3"),
    ("embedding", "Fig. 4"),
    ("abundance vs propensity", "Fig. 5"),
    ("timing", "Fig. 5"),
    ("cost", "Fig. 6"),
]


# ------------------------------------------------------------------------------------------------- colour helpers
def _rgb(c: str) -> tuple[int, int, int]:
    return int(c[1:3], 16), int(c[3:5], 16), int(c[5:7], 16)


def mix(c1: str, c2: str, t: float) -> str:
    """c1 moved a fraction t toward c2."""
    a, b = _rgb(c1), _rgb(c2)
    return "#" + "".join(f"{round(x + (y - x) * t):02x}" for x, y in zip(a, b))


GREY_STEP = {GREY_XL: GREY_LT, GREY_LT: GREY, GREY: GREY_DK, GREY_DK: INK}


def darker(c: str) -> str:
    """One shade darker: the next grey of the ramp, or a palette colour moved 30% toward black."""
    return GREY_STEP.get(c.lower(), mix(c, INK, 0.30))


def tint(c: str, t: float = 0.30) -> str:
    """A tint: c at strength t over white."""
    return mix(WHITE, c, t)


def ramp(stops: tuple[str, ...], t: float) -> str:
    t = min(max(t, 0.0), 1.0) * (len(stops) - 1)
    k = min(int(t), len(stops) - 2)
    return mix(stops[k], stops[k + 1], t - k)


# ------------------------------------------------------------------------------------------------- text metrics
_fonts: dict[bool, ImageFont.FreeTypeFont] = {}


def _font(bold: bool) -> ImageFont.FreeTypeFont:
    if bold not in _fonts:
        _fonts[bold] = ImageFont.truetype(str(FONT_DIR / ("Arial Bold.ttf" if bold else "Arial.ttf")), 100)
    return _fonts[bold]


def width(s: str, size: float, bold: bool = False) -> float:
    """Printed width in points."""
    return _font(bold).getlength(s) * size / 100


def mid_baseline(y: float, size: float) -> float:
    """The baseline that centres a line of lower-case and capital text of this size on y."""
    return y + (0.72 - 0.21) / 2 * size


# ------------------------------------------------------------------------------------------------- canvas
class Canvas:
    """SVG elements, with every text box, drawing box and tinted frame kept for the layout checks."""

    def __init__(self) -> None:
        self.parts: list[str] = []
        self.texts: list[tuple[float, float, float, float, str, float, bool, str]] = []
        self.objs: list[tuple[float, float, float, float, str]] = []
        self.frames: list[tuple[float, float, float, float, str]] = []
        self.defs: list[str] = []

    def add(self, element: str) -> None:
        self.parts.append(element)

    def obj(self, x0: float, y0: float, x1: float, y1: float, name: str) -> None:
        """Register a drawing that no text and no other drawing may touch."""
        self.objs.append((min(x0, x1), min(y0, y1), max(x0, x1), max(y0, y1), name))

    def frame(self, x0: float, y0: float, x1: float, y1: float, name: str) -> None:
        """Register a tinted frame: what lies wholly inside it is fine; nothing may cross its edge."""
        self.frames.append((x0, y0, x1, y1, name))

    def group(self, x: float, y: float, scale: float, draw: Callable[["Canvas"], None]) -> None:
        """Run draw() in local coordinates, translated to (x, y) and scaled."""
        self.add(f'<g transform="translate({x:.2f} {y:.2f}) scale({scale:.4f})">')
        draw(self)
        self.add("</g>")

    def text(self, x: float, y: float, s: str, size: float = FS_TAG, anchor: str = "start", bold: bool = False,
             fill: str = INK) -> float:
        assert fill in (INK, GREY_DK) and size >= FS_MIN, s
        w = width(s, size, bold)
        x0 = {"start": x, "middle": x - w / 2, "end": x - w}[anchor]
        self.texts.append((x0, y - 0.72 * size, x0 + w, y + 0.21 * size, s, size, bold, fill))
        a = f' text-anchor="{anchor}"' if anchor != "start" else ""
        b = ' font-weight="700"' if bold else ""
        self.add(f'<text x="{x:.2f}" y="{y:.2f}" font-size="{size:g}"{b}{a} fill="{fill}">'
                 f'{html.escape(s, quote=False)}</text>')
        return w

    def circle(self, x: float, y: float, r: float, fill: str = "none", stroke: str = "none", sw: float = 0.0,
               dash: str | None = None, opacity: float | None = None) -> None:
        d = f' stroke-dasharray="{dash}"' if dash else ""
        o = f' fill-opacity="{opacity:g}"' if opacity is not None else ""
        self.add(f'<circle cx="{x:.2f}" cy="{y:.2f}" r="{r:.2f}" fill="{fill}"{o} stroke="{stroke}" '
                 f'stroke-width="{sw:g}"{d}/>')

    def ellipse(self, x: float, y: float, rx: float, ry: float, fill: str, opacity: float = 1.0) -> None:
        self.add(f'<ellipse cx="{x:.2f}" cy="{y:.2f}" rx="{rx:.2f}" ry="{ry:.2f}" fill="{fill}" '
                 f'fill-opacity="{opacity:g}"/>')

    def rect(self, x: float, y: float, w: float, h: float, fill: str = "none", stroke: str = "none", sw: float = 0.0,
             rx: float = 0.0, dash: str | None = None, opacity: float | None = None) -> None:
        d = f' stroke-dasharray="{dash}"' if dash else ""
        o = f' fill-opacity="{opacity:g}"' if opacity is not None else ""
        self.add(f'<rect x="{x:.2f}" y="{y:.2f}" width="{w:.2f}" height="{h:.2f}" rx="{rx:g}" fill="{fill}"{o} '
                 f'stroke="{stroke}" stroke-width="{sw:g}"{d}/>')

    def line(self, x1: float, y1: float, x2: float, y2: float, color: str = GREY, sw: float = 0.5,
             dash: str | None = None, cap: str = "butt") -> None:
        d = f' stroke-dasharray="{dash}"' if dash else ""
        self.add(f'<line x1="{x1:.2f}" y1="{y1:.2f}" x2="{x2:.2f}" y2="{y2:.2f}" stroke="{color}" '
                 f'stroke-width="{sw:g}" stroke-linecap="{cap}"{d}/>')

    def path(self, d: str, color: str = GREY, sw: float = 0.8, fill: str = "none", dash: str | None = None,
             cap: str = "round", join: str = "round") -> None:
        ds = f' stroke-dasharray="{dash}"' if dash else ""
        self.add(f'<path d="{d}" fill="{fill}" stroke="{color}" stroke-width="{sw:g}" stroke-linecap="{cap}" '
                 f'stroke-linejoin="{join}"{ds}/>')

    def polygon(self, pts: Sequence[tuple[float, float]], fill: str, stroke: str = "none", sw: float = 0.0) -> None:
        p = " ".join(f"{x:.2f},{y:.2f}" for x, y in pts)
        self.add(f'<polygon points="{p}" fill="{fill}" stroke="{stroke}" stroke-width="{sw:g}" '
                 f'stroke-linejoin="round"/>')

    def head(self, x: float, y: float, dx: float, dy: float, color: str, size: float = 3.4) -> None:
        """A filled arrowhead with its tip at (x, y), pointing along (dx, dy)."""
        n = math.hypot(dx, dy)
        ux, uy = dx / n, dy / n
        bx, by = x - ux * size, y - uy * size
        hw = 0.42 * size
        self.polygon([(x, y), (bx - uy * hw, by + ux * hw), (bx + uy * hw, by - ux * hw)], color)

    def arrow(self, x1: float, y1: float, x2: float, y2: float, color: str = GREY_DK, sw: float = 0.8,
              size: float = 3.4, both: bool = False) -> None:
        dx, dy = x2 - x1, y2 - y1
        n = math.hypot(dx, dy)
        assert n >= (2.6 if both else 1.9) * size, f"arrow of {n:.1f} pt too short for a {size:g}-pt head"
        ux, uy = dx / n, dy / n
        s0 = size * 0.7 if both else 0.0
        self.line(x1 + ux * s0, y1 + uy * s0, x2 - ux * size * 0.7, y2 - uy * size * 0.7, color, sw)
        self.head(x2, y2, dx, dy, color, size)
        if both:
            self.head(x1, y1, -dx, -dy, color, size)

    def curve_arrow(self, p0, p1, p2, p3, color: str = GREY_DK, sw: float = 0.8, size: float = 3.0) -> None:
        """A cubic Bezier from p0 to p3 with an arrowhead at p3."""
        dx, dy = p3[0] - p2[0], p3[1] - p2[1]
        n = math.hypot(dx, dy)
        e = (p3[0] - dx / n * size * 0.7, p3[1] - dy / n * size * 0.7)
        self.path(f"M {p0[0]:.2f} {p0[1]:.2f} C {p1[0]:.2f} {p1[1]:.2f}, {p2[0]:.2f} {p2[1]:.2f}, "
                  f"{e[0]:.2f} {e[1]:.2f}", color, sw)
        self.head(p3[0], p3[1], dx, dy, color, size)

    def svg(self, height: float) -> str:
        body = "\n  ".join(self.parts)
        defs = "\n    ".join(self.defs)
        return f"""<?xml version="1.0" encoding="UTF-8"?>
<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W:.2f} {height:.2f}" width="{W / 72:.4f}in" height="{height / 72:.4f}in" font-family="{FAMILY}">
  <defs>
    {defs}
  </defs>
  <rect x="0" y="0" width="{W:.2f}" height="{height:.2f}" fill="{WHITE}"/>
  {body}
</svg>
"""


def check_layout(c: Canvas, height: float) -> None:
    """Every text and drawing inside the canvas; no text touches another text or a drawing; no two drawings touch;
    nothing crosses the edge of a tinted frame."""
    def apart(a, b, gap: float) -> bool:
        return a[2] + gap <= b[0] or b[2] + gap <= a[0] or a[3] + gap <= b[1] or b[3] + gap <= a[1]

    for t in c.texts + c.objs + c.frames:
        assert t[0] >= 0.5 and t[2] <= W - 0.5 and t[1] >= 0.5 and t[3] <= height - 0.5, f"outside: {t[4]}"
    for i, a in enumerate(c.texts):
        for b in c.texts[i + 1:]:
            assert apart(a, b, GAP_TEXT), f"texts touch: {a[4]!r} and {b[4]!r}"
        for o in c.objs:
            assert apart(a, o, GAP_TEXT), f"text {a[4]!r} touches {o[4]}"
    for i, a in enumerate(c.objs):
        for b in c.objs[i + 1:]:
            assert apart(a, b, GAP_OBJ), f"drawings touch: {a[4]} and {b[4]}"
    for f in c.frames:
        for t in c.texts + c.objs:
            inside = f[0] + 1.0 <= t[0] and t[2] <= f[2] - 1.0 and f[1] + 1.0 <= t[1] and t[3] <= f[3] - 1.0
            assert inside or apart(t, f, GAP_TEXT), f"{t[4]!r} crosses the edge of {f[4]}"


# ------------------------------------------------------------------------------------------------- cells and markers
def barcode(c: Canvas, x: float, y: float, r: float, color: str) -> None:
    """The clone's barcode: four thin vertical bars, the same pattern in every cell of the clone."""
    for off, w in ((-0.44, 0.15), (-0.16, 0.08), (0.08, 0.17), (0.38, 0.08)):
        c.rect(x + off * r, y - 0.48 * r, w * r, 0.96 * r, fill=color)


def cell(c: Canvas, x: float, y: float, r: float, color: str, code: bool = False, ring: bool = False,
         sw: float = 0.6) -> None:
    """A cell: a soft fill and a stroke one shade darker; optional barcode glyph and scored-cell ring."""
    c.circle(x, y, r, fill=color, stroke=darker(color), sw=sw)
    if code:
        barcode(c, x, y, r, GREY_DK if color in (GREY_LT, GREY_XL) else WHITE)
    if ring:
        c.circle(x, y, r + 1.7, stroke=INK, sw=0.6)


def marker(c: Canvas, kind: str, x: float, y: float, s: float, fill: str, ring: str = WHITE, rw: float = 0.45) -> None:
    """A method marker (the matplotlib shape of the data figures) of about s points across, centred at (x, y)."""
    r = s / 2
    st = f' stroke="{ring}" stroke-width="{rw:g}" stroke-linejoin="round"'
    if kind == "o":
        c.add(f'<circle cx="{x:.2f}" cy="{y:.2f}" r="{r:.2f}" fill="{fill}"{st}/>')
        return
    if kind == "s":
        h = 0.86 * r
        pts = [(x - h, y - h), (x + h, y - h), (x + h, y + h), (x - h, y + h)]
    elif kind in "^v<>":
        R = 1.12 * r
        base = {"^": -90, "v": 90, "<": 180, ">": 0}[kind]
        sx = {"<": 0.25 * R, ">": -0.25 * R}.get(kind, 0.0)        # centre the bounding box on (x, y)
        sy = {"^": 0.25 * R, "v": -0.25 * R}.get(kind, 0.0)
        pts = [(x + sx + R * math.cos(math.radians(base + k * 120)), y + sy + R * math.sin(math.radians(base + k * 120)))
               for k in range(3)]
    elif kind == "D":
        R = 1.08 * r
        pts = [(x, y - R), (x + R, y), (x, y + R), (x - R, y)]
    elif kind in "ph":
        n, R = (5, 1.06 * r) if kind == "p" else (6, 1.04 * r)
        pts = [(x + R * math.cos(math.radians(-90 + k * 360 / n)), y + R * math.sin(math.radians(-90 + k * 360 / n)))
               for k in range(n)]
    elif kind in "PX":
        a, b = 0.36 * r, 1.0 * r
        base_pts = [(-a, -b), (a, -b), (a, -a), (b, -a), (b, a), (a, a), (a, b), (-a, b), (-a, a), (-b, a), (-b, -a),
                    (-a, -a)]
        th = math.radians(45 if kind == "X" else 0)
        pts = [(x + px * math.cos(th) - py * math.sin(th), y + px * math.sin(th) + py * math.cos(th))
               for px, py in base_pts]
    else:
        raise ValueError(kind)
    p = " ".join(f"{px:.2f},{py:.2f}" for px, py in pts)
    c.add(f'<polygon points="{p}" fill="{fill}"{st}/>')


MARKER_S, MARKER_GAP = 6.2, 2.6                # a method marker's size and its gap to the name


def method_tag_width(m: str) -> float:
    return MARKER_S + MARKER_GAP + width(METHOD_NAMES[m], FS_SEC)


def method_tag(c: Canvas, m: str, x: float, y: float) -> float:
    """A method's marker and name, the baseline at y; returns the right edge."""
    yc = y - 0.36 * FS_SEC                     # the marker sits on the name's x-height centre
    marker(c, METHOD_MARKERS[m], x + MARKER_S / 2, yc, MARKER_S, METHOD_COLORS[m])
    c.obj(x - 0.1, yc - MARKER_S / 2 - 0.3, x + MARKER_S + 0.1, yc + MARKER_S / 2 + 0.3, f"marker {m}")
    w = c.text(x + MARKER_S + MARKER_GAP, y, METHOD_NAMES[m], FS_SEC)
    return x + MARKER_S + MARKER_GAP + w


def bezier(p0, p1, p2, p3, t: float) -> tuple[float, float]:
    u = 1 - t
    return (u ** 3 * p0[0] + 3 * u * u * t * p1[0] + 3 * u * t * t * p2[0] + t ** 3 * p3[0],
            u ** 3 * p0[1] + 3 * u * u * t * p1[1] + 3 * u * t * t * p2[1] + t ** 3 * p3[1])


def trajectory_cells(x0: float, y0: float, w: float, h: float, r: float, seed: int, counts: dict[str, int],
                     fixed: Sequence[tuple[float, float, str]] = (),
                     tilt: float = 0.0) -> list[tuple[float, float, str, float]]:
    """A snapshot along a branching trajectory: (x, y, kind, pseudotime) for early, mid, A and B cells.

    The trunk runs from the left (early cells) to a branch point; the upper branch ends in fate A and the lower in
    fate B. Cells are placed at random (fixed seed) without touching one another.
    """
    rng = random.Random(seed)
    pts = [(fx, fy, k, 0.0) for fx, fy, k in fixed]
    start, fork = (0.10, 0.50 - tilt), (0.46, 0.52)
    up = ((0.46, 0.52), (0.62, 0.52), (0.70, 0.20), (0.90, 0.20))
    lo = ((0.46, 0.52), (0.62, 0.52), (0.70, 0.84), (0.90, 0.84))

    def where(kind: str) -> tuple[float, float, float]:
        if kind == "early":
            t = rng.uniform(0.0, 0.30)
            return start[0] + (fork[0] - start[0]) * t, start[1] + (fork[1] - start[1]) * t, 0.45 * t
        if kind == "mid":
            if rng.random() < 0.40:
                t = rng.uniform(0.25, 1.0)
                return start[0] + (fork[0] - start[0]) * t, start[1] + (fork[1] - start[1]) * t, 0.45 * t
            br, t = (up if rng.random() < 0.5 else lo), rng.uniform(0.0, 0.62)
            px, py = bezier(*br, t)
            return px, py, 0.45 + 0.55 * t
        br = up if kind == "A" else lo
        t = rng.uniform(0.72, 1.0)
        px, py = bezier(*br, t)
        return px, py, 0.45 + 0.55 * t

    for kind in ("early", "A", "B", "mid"):
        n_have = 0
        for _ in range(20000):
            if n_have >= counts.get(kind, 0):
                break
            ux, uy, pt = where(kind)
            spread = 0.10 if kind in ("A", "B") else 0.075
            px = x0 + (ux + rng.gauss(0, 0.035)) * w
            py = y0 + (uy + rng.gauss(0, spread)) * h
            if not (x0 + r + 1.5 <= px <= x0 + w - r - 1.5 and y0 + r + 1.5 <= py <= y0 + h - r - 1.5):
                continue
            if all(math.hypot(px - qx, py - qy) >= 2 * r + 0.9 for qx, qy, _, _ in pts):
                pts.append((px, py, kind, pt))
                n_have += 1
        assert n_have == counts.get(kind, 0), f"could not place {kind} cells"
    return pts


def tinted_frame(c: Canvas, x: float, y: float, w: float, h: float, name: str) -> None:
    c.rect(x, y, w, h, fill=GREY_XL, rx=5.0, opacity=0.55)
    c.frame(x, y, x + w, y + h, name)


def knn_edges(pts: list[tuple[float, float]], k: int = 2) -> set[tuple[int, int]]:
    edges = set()
    for i, (x, y) in enumerate(pts):
        near = sorted(range(len(pts)), key=lambda j: (pts[j][0] - x) ** 2 + (pts[j][1] - y) ** 2)[1:k + 1]
        for j in near:
            edges.add((min(i, j), max(i, j)))
    return edges


# ------------------------------------------------------------------------------------------------- approach glyphs
# Each draws in local coordinates, in a box GW x GH with its top-left corner at the origin.
GW, GH = 52.0, 24.0


def glyph_graph_walk(c: Canvas) -> None:
    n: dict[str, tuple[float, float]] = {
        "s": (3.5, 12), "a": (14, 6), "b": (14, 18), "c": (25, 12), "d": (35, 5.5), "e": (35, 18.5),
        "A": (47.5, 4.5), "B": (47.5, 19.5)}
    for u, v in ("sa", "sb", "ac", "bc", "ad", "cd", "ce", "be", "dA", "eB"):
        c.line(*n[u], *n[v], GREY_LT, 0.5)
    for k in "abcde":
        cell(c, *n[k], 1.9, GREY_LT, sw=0.5)
    cell(c, *n["s"], 2.4, GREY_DK, sw=0.5)
    for k, col in (("A", BLUE), ("B", ORANGE)):
        cell(c, *n[k], 2.9, col, sw=0.5)
        c.circle(*n[k], 4.1, stroke=darker(col), sw=0.6)
    # the walk: arrow width is the transition weight; most of it is absorbed in fate A
    c.path(f"M {n['s'][0] + 2.4:.2f} {n['s'][1] - 0.7:.2f} L {n['a'][0]:.2f} {n['a'][1] + 0.6:.2f} "
           f"L {n['c'][0] - 1.0:.2f} {n['c'][1] - 0.3:.2f}", GREY_DK, 0.9)
    c.arrow(n["c"][0] + 1.2, n["c"][1] - 1.0, n["d"][0] - 2.2, n["d"][1] + 1.4, GREY_DK, 1.2, 2.7)
    c.arrow(n["c"][0] + 1.2, n["c"][1] + 1.0, n["e"][0] - 2.2, n["e"][1] - 1.2, GREY_DK, 0.5, 2.0)
    c.arrow(n["d"][0] + 2.0, n["d"][1] - 0.2, n["A"][0] - 4.6, n["A"][1] + 0.3, GREY_DK, 1.2, 2.7)


def glyph_grid(c: Canvas) -> None:
    s, nx, ny = 6.6, 7, 3
    gx, gy = (GW - nx * s) / 2, (GH - ny * s) / 2
    for i in range(nx):
        for j in range(ny):
            fill = WHITE
            if (i, j) == (0, 1):
                fill = GREY_DK
            elif (i, j) == (nx - 1, 0):
                fill = tint(BLUE, 0.55)
            elif (i, j) == (nx - 1, 2):
                fill = tint(ORANGE, 0.55)
            c.rect(gx + i * s, gy + j * s, s, s, fill=fill, stroke=GREY_LT, sw=0.5)
    # the walker: a stepped path from the start square to the fate-A square
    xy = [(gx + (i + 0.5) * s, gy + (j + 0.5) * s) for i, j in ((0, 1), (2, 1), (2, 0), (nx - 1, 0))]
    d = " ".join(f"{'M' if k == 0 else 'L'} {px:.2f} {py:.2f}" for k, (px, py) in enumerate(xy[:-1]))
    ex, ey = xy[-1][0] - s * 0.5, xy[-1][1]
    c.path(f"{d} L {ex - 2.0:.2f} {ey:.2f}", GREY_DK, 0.9)
    c.head(ex + 0.4, ey, 1, 0, GREY_DK, 3.0)


def glyph_transport(c: Canvas) -> None:
    for sx, sy in ((5, 7), (10.5, 12.5), (4.5, 17.5), (12, 5), (12.5, 19)):
        cell(c, sx, sy, 2.0, GREY_LT, sw=0.5)
    for k, (px, py) in (("A", (46, 6.0)), ("B", (46, 18.5))):
        cell(c, px, py, 4.0, FATE[k], sw=0.6)
    # mass moving to the sinks; width is the mass
    c.curve_arrow((15, 5.5), (25, 3.5), (33, 5.0), (41.0, 6.0), GREY_DK, 1.3, 3.0)
    c.curve_arrow((14.5, 12.0), (25, 12.0), (31, 8.0), (41.2, 7.6), GREY_DK, 0.9, 2.6)
    c.curve_arrow((15.5, 19.0), (25, 20.5), (33, 19.0), (41.2, 18.6), GREY_DK, 0.5, 2.3)


def glyph_classifier(c: Canvas) -> None:
    for px, py in ((33, 4), (40, 6.5), (46, 3.5), (45, 10.5), (38.5, 12.5)):
        cell(c, px, py, 2.1, BLUE, sw=0.5)
    for px, py in ((34, 20), (41, 17.5), (47, 20.5)):
        cell(c, px, py, 2.1, ORANGE, sw=0.5)
    for px, py in ((6, 12), (13, 9.5), (19, 14.5)):
        cell(c, px, py, 2.1, GREY_LT, sw=0.5)
    # the decision boundary between the two end populations, extended over the progenitors
    c.line(3, 21.5, 50, 13.8, GREY_DK, 0.7, dash="2 1.2")


def glyph_curve(c: Canvas) -> None:
    up = ((26, 12), (34, 12), (38, 4.5), (49, 4.5))
    lo = ((26, 12), (34, 12), (38, 19.5), (49, 19.5))
    for px, py, col in ((5.5, 8.0, GREY_LT), (11.5, 16.0, GREY_LT), (17.5, 8.0, GREY_LT), (23.5, 16.0, GREY_LT),
                        (31.0, 7.5, GREY_LT), (39.0, 9.0, GREY_LT), (46.5, 1.6, BLUE), (45.5, 8.0, BLUE),
                        (31.0, 16.5, GREY_LT), (39.0, 15.0, GREY_LT), (46.5, 22.4, ORANGE), (45.5, 16.0, ORANGE)):
        cell(c, px, py, 1.9, col, sw=0.5)
    for br in (up, lo):
        c.path(f"M 3 12 L 26 12 C {br[1][0]} {br[1][1]}, {br[2][0]} {br[2][1]}, {br[3][0]} {br[3][1]}", GREY_DK, 0.9)


def glyph_times(c: Canvas) -> None:
    c.ellipse(9.5, 12, 9, 11, GREY_XL, 0.8)
    c.ellipse(42.5, 12, 9, 11, GREY_XL, 0.8)
    for px, py, col in ((6.5, 6.5, GREY_DK), (12.5, 9.5, GREY_DK), (7, 14.5, GREY_LT), (13, 17, GREY_LT)):
        cell(c, px, py, 2.1, col, sw=0.5)
    for px, py, col in ((40, 5, BLUE), (46, 8, BLUE), (39.5, 11.5, BLUE), (45.5, 15.5, ORANGE), (40.5, 19, ORANGE)):
        cell(c, px, py, 2.1, col, sw=0.5)
    c.curve_arrow((15.5, 8.5), (22, 4), (28, 4), (34.5, 6.5), GREY_DK, 0.8, 2.6)
    c.curve_arrow((16.0, 13.5), (22, 12.5), (28, 12.5), (35.0, 13.0), GREY_DK, 0.8, 2.6)
    c.curve_arrow((15.5, 18.5), (22, 21.5), (28, 21.5), (34.5, 19.5), GREY_DK, 0.8, 2.6)


GLYPHS: dict[str, Callable[[Canvas], None]] = {
    "graph walk": glyph_graph_walk, "grid": glyph_grid, "transport": glyph_transport,
    "classifier": glyph_classifier, "curve": glyph_curve, "across times": glyph_times}


def expression_matrix(c: Canvas, x: float, y: float, w: float, h: float) -> None:
    """Expression: a cells-by-genes matrix in grey levels."""
    rng = random.Random(3)
    nx, ny = 14, 4
    sx, sy = w / nx, h / ny
    levels = (WHITE, GREY_XL, GREY_LT, GREY)
    for i in range(nx):
        for j in range(ny):
            c.rect(x + i * sx, y + j * sy, sx, sy, fill=levels[min(3, int(rng.random() ** 1.6 * 4))])
    c.rect(x, y, w, h, stroke=GREY, sw=0.5)
    c.obj(x, y, x + w, y + h, "expression matrix")


def group_ring(c: Canvas, pts: list[tuple[float, float]], r: float, color: str) -> None:
    """A ring around a group of cells: the start population or an end population."""
    xs, ys = [p[0] for p in pts], [p[1] for p in pts]
    cx, cy = (min(xs) + max(xs)) / 2, (min(ys) + max(ys)) / 2
    rx, ry = (max(xs) - min(xs)) / 2 + r + 2.0, (max(ys) - min(ys)) / 2 + r + 2.0
    c.add(f'<ellipse cx="{cx:.2f}" cy="{cy:.2f}" rx="{rx:.2f}" ry="{ry:.2f}" fill="none" stroke="{color}" '
          f'stroke-width="0.8" stroke-dasharray="2.2 1.2"/>')


def pc_stack(c: Canvas, x: float, y: float, w: float, h: float, name: str) -> None:
    """Principal components: a stack of sheets, the front one holding the cells."""
    for k in (2, 1, 0):
        c.rect(x + 3.5 * k, y + 3.5 * (2 - k), w - 7.0, h - 7.0, fill=WHITE, stroke=GREY, sw=0.5, rx=1.0)
    fx, fy, fw, fh = x, y + 7.0, w - 7.0, h - 7.0
    for px, py in ((0.22, 0.30), (0.42, 0.52), (0.66, 0.34), (0.30, 0.74), (0.72, 0.70), (0.52, 0.24)):
        c.circle(fx + px * fw, fy + py * fh, 1.5, fill=GREY_LT, stroke=GREY, sw=0.4)
    c.obj(x, y, x + w, y + h, name)


def umap_sheet(c: Canvas, x: float, y: float, w: float, h: float, name: str) -> None:
    """A two-dimensional embedding: one sheet with clustered cells."""
    c.rect(x, y, w, h, fill=WHITE, stroke=GREY, sw=0.5, rx=1.0)
    for px, py in ((0.20, 0.28), (0.30, 0.44), (0.16, 0.56), (0.62, 0.22), (0.78, 0.32), (0.70, 0.74),
                   (0.84, 0.62), (0.44, 0.80), (0.30, 0.74)):
        c.circle(x + px * w, y + py * h, 1.5, fill=GREY_LT, stroke=GREY, sw=0.4)
    c.obj(x, y, x + w, y + h, name)


# ------------------------------------------------------------------------------------------------- dataset glyphs
def blood_drop(c: Canvas, x: float, y: float, s: float) -> None:
    """A blood drop of height s centred at (x, y)."""
    r = 0.30 * s
    top, cy = y - s / 2, y + s / 2 - r
    c.path(f"M {x:.2f} {top:.2f} C {x + 0.35 * s:.2f} {top + 0.38 * s:.2f}, {x + r:.2f} {cy - 0.25 * r:.2f}, "
           f"{x + r:.2f} {cy:.2f} A {r:.2f} {r:.2f} 0 0 1 {x - r:.2f} {cy:.2f} "
           f"C {x - r:.2f} {cy - 0.25 * r:.2f}, {x - 0.35 * s:.2f} {top + 0.38 * s:.2f}, {x:.2f} {top:.2f} Z",
           GREY_DK, 0.6, fill=GREY_LT)


def reprogramming(c: Canvas, x: float, y: float, s: float) -> None:
    """A spindle-shaped fibroblast turning into a round cell; (x, y) is the centre, s the height."""
    c.path(f"M {x - 0.95 * s:.2f} {y:.2f} Q {x - 0.62 * s:.2f} {y - 0.32 * s:.2f} {x - 0.30 * s:.2f} {y:.2f} "
           f"Q {x - 0.62 * s:.2f} {y + 0.32 * s:.2f} {x - 0.95 * s:.2f} {y:.2f} Z", GREY_DK, 0.6, fill=GREY_LT)
    c.arrow(x - 0.24 * s, y, x + 0.20 * s, y, GREY_DK, 0.5, 1.7)
    c.circle(x + 0.55 * s, y, 0.30 * s, fill=GREY_LT, stroke=GREY_DK, sw=0.6)


def neuron(c: Canvas, x: float, y: float, s: float) -> None:
    """A neuron: soma with forked dendrites on the left and an axon with a terminal branch on the right.

    (x, y) is the soma centre, s the height of the glyph."""
    u = s / 12.0
    for ang in (150, 205, 250, 105):
        a = math.radians(ang)
        ex, ey = x + 4.6 * u * math.cos(a), y - 4.6 * u * math.sin(a)
        c.line(x, y, ex, ey, GREY_DK, 0.6, cap="round")
        for da in (-28, 28):
            b = math.radians(ang + da)
            c.line(ex, ey, ex + 1.8 * u * math.cos(b), ey - 1.8 * u * math.sin(b), GREY_DK, 0.5, cap="round")
    ax = x + 9.0 * u
    c.path(f"M {x:.2f} {y:.2f} Q {x + 4.5 * u:.2f} {y + 1.6 * u:.2f} {ax:.2f} {y + 1.0 * u:.2f}", GREY_DK, 0.6)
    for dy in (-1.6, 1.0, 3.4):
        c.line(ax, y + 1.0 * u, ax + 2.2 * u, y + (1.0 + dy) * u, GREY_DK, 0.5, cap="round")
    c.circle(x, y, 2.1 * u, fill=GREY_LT, stroke=GREY_DK, sw=0.6)


def no_clone_cell(c: Canvas, x: float, y: float, r: float) -> None:
    cell(c, x, y, r, GREY_LT, code=True, sw=0.6)
    c.line(x - 0.95 * r, y + 0.95 * r, x + 0.95 * r, y - 0.95 * r, GREY_DK, 0.8, cap="round")


def dice(c: Canvas, x: float, y: float, s: float) -> None:
    c.rect(x - s / 2, y - s / 2, s, s, fill=WHITE, stroke=GREY_DK, sw=0.6, rx=1.8)
    for px, py in ((-0.24, -0.24), (0.24, 0.24), (0, 0), (0.24, -0.24), (-0.24, 0.24)):
        c.circle(x + px * s, y + py * s, 0.075 * s, fill=GREY_DK)


# ------------------------------------------------------------------------------------------------- question pictograms
# Each draws in local coordinates, in a box PICT_W[tag] x PH with its top-left corner at the origin; the widths are
# the drawings' own, so that a pictogram scaled to the row height fills its cell.
PH = 26.0
PICT_W = {"accuracy": 45.0, "recalibration": 40.0, "embedding": 48.0, "abundance vs propensity": 62.0,
          "timing": 42.0, "cost": 42.0}


def pict_accuracy(c: Canvas) -> None:
    pw = PICT_W["accuracy"]
    cx, cy, R = pw / 2, PH - 2.0, 19.4
    for a0, a1, col in ((180, 125, RED), (125, 55, SKILL_MID), (55, 0, BLUE)):
        p0 = (cx + R * math.cos(math.radians(a0)), cy - R * math.sin(math.radians(a0)))
        p1 = (cx + R * math.cos(math.radians(a1)), cy - R * math.sin(math.radians(a1)))
        c.path(f"M {p0[0]:.2f} {p0[1]:.2f} A {R} {R} 0 0 1 {p1[0]:.2f} {p1[1]:.2f}", col, 4.6, cap="butt")
    Ro = R + 2.7
    c.path(f"M {cx - Ro:.2f} {cy:.2f} A {Ro} {Ro} 0 0 1 {cx + Ro:.2f} {cy:.2f}", GREY, 0.4)
    a = math.radians(112)
    c.line(cx, cy, cx + 0.80 * R * math.cos(a), cy - 0.80 * R * math.sin(a), INK, 1.1, cap="round")
    c.circle(cx, cy, 1.9, fill=INK)


def pict_recalibration(c: Canvas) -> None:
    sx, sy = PICT_W["recalibration"] - 1.0, PH - 1.0
    ox, oy = 0.5, 0.5 + sy
    c.line(ox, oy, ox + sx, oy, GREY_DK, 0.6)
    c.line(ox, oy, ox, oy - sy, GREY_DK, 0.6)
    c.line(ox, oy, ox + sx, oy - sy, GREY, 0.6, dash="1.6 1.2")
    c.path(f"M {ox:.2f} {oy - 0.22 * sy:.2f} C {ox + 0.45 * sx:.2f} {oy - 0.30 * sy:.2f}, {ox + 0.55 * sx:.2f} "
           f"{oy - 0.70 * sy:.2f}, {ox + sx:.2f} {oy - 0.78 * sy:.2f}", GREY, 1.0)
    c.path(f"M {ox + 0.04 * sx:.2f} {oy - 0.08 * sy:.2f} C {ox + 0.40 * sx:.2f} {oy - 0.36 * sy:.2f}, "
           f"{ox + 0.62 * sx:.2f} {oy - 0.66 * sy:.2f}, {ox + 0.96 * sx:.2f} {oy - 0.94 * sy:.2f}", BLUE, 1.1)
    c.curve_arrow((ox + 0.80 * sx, oy - 0.34 * sy), (ox + 0.80 * sx, oy - 0.48 * sy),
                  (ox + 0.78 * sx, oy - 0.58 * sy), (ox + 0.70 * sx, oy - 0.66 * sy), GREY_DK, 0.6, 2.2)


def pict_embedding(c: Canvas) -> None:
    # principal components: a stack of sheets; a subsample barely moves the predictions
    pw = PICT_W["embedding"]
    sw_, sh_ = 17.5, 17.0
    px, py = 0.5, PH - sh_ - 0.5
    for k in (2, 1, 0):
        c.rect(px + 2.6 * k, py - 2.6 * k, sw_, sh_, fill=WHITE, stroke=GREY, sw=0.5, rx=1.0)
    for qx, qy, ang in ((0.30, 0.36, -20), (0.66, 0.50, 150), (0.42, 0.76, 30)):
        cx_, cy_ = px + qx * sw_, py + qy * sh_
        a = math.radians(ang)
        c.arrow(cx_ + 1.9 * math.cos(a), cy_ + 1.9 * math.sin(a), cx_ + 5.0 * math.cos(a), cy_ + 5.0 * math.sin(a),
                GREY_DK, 0.45, 1.5)
        c.circle(cx_, cy_, 1.5, fill=GREY_LT, stroke=GREY, sw=0.4)
    # a two-dimensional map: the same subsample moves them further
    mx = px + 5.2 + sw_ + 2.3
    my, mw, mh = 0.5, pw - 0.5 - mx, PH - 1.0
    c.rect(mx, my, mw, mh, fill=WHITE, stroke=GREY, sw=0.5, rx=1.0)
    for qx, qy, ang in ((0.26, 0.26, -15), (0.70, 0.30, 160), (0.34, 0.72, 35), (0.74, 0.74, -125)):
        cx_, cy_ = mx + qx * mw, my + qy * mh
        a = math.radians(ang)
        c.arrow(cx_ + 2.0 * math.cos(a), cy_ + 2.0 * math.sin(a), cx_ + 7.6 * math.cos(a), cy_ + 7.6 * math.sin(a),
                GREY_DK, 0.6, 2.3)
        c.circle(cx_, cy_, 1.5, fill=GREY_LT, stroke=GREY, sw=0.4)


def slider(c: Canvas, x0: float, x1: float, y: float, at: float) -> None:
    """A lever: a track with its knob at fraction `at`."""
    c.line(x0, y, x1, y, GREY_LT, 1.7, cap="round")
    c.line(x0, y, x0 + (x1 - x0) * at, y, GREY_DK, 1.7, cap="round")
    c.circle(x0 + (x1 - x0) * at, y, 2.3, fill=WHITE, stroke=GREY_DK, sw=0.7)


def pict_abundance_propensity(c: Canvas) -> None:
    dice(c, 6.5, PH / 2 - 1.5, 12.0)
    # lever 1: thin an end population (dashed cells are removed)
    lx = 17.0
    for k, (qx, qy) in enumerate(((2.8, 3.6), (9.6, 2.4), (16.4, 4.0), (5.0, 10.4), (11.8, 9.8), (18.4, 11.2))):
        px, py = lx + qx, 1.0 + qy
        if k in (1, 3, 5):
            c.circle(px, py, 2.5, stroke=GREY, sw=0.5, dash="1.2 0.8")
        else:
            cell(c, px, py, 2.5, ORANGE, sw=0.5)
    slider(c, lx + 1.0, lx + 20.5, PH - 2.8, 0.25)
    # lever 2: shift the fate bias (the fork's weight moves toward fate A)
    fx, ym = lx + 27.5, 8.2
    c.path(f"M {fx:.2f} {ym:.2f} L {fx + 4.5:.2f} {ym:.2f} C {fx + 9:.2f} {ym:.2f}, {fx + 10.5:.2f} {ym - 6:.2f}, "
           f"{fx + 16.5:.2f} {ym - 6:.2f}", BLUE, 2.2)
    c.path(f"M {fx + 4.5:.2f} {ym:.2f} C {fx + 9:.2f} {ym:.2f}, {fx + 10.5:.2f} {ym + 6:.2f}, {fx + 16.5:.2f} "
           f"{ym + 6:.2f}", ORANGE, 0.8)
    c.circle(fx, ym, 2.2, fill=GREY_DK, stroke=INK, sw=0.5)
    slider(c, fx + 0.5, fx + 16.5, PH - 2.8, 0.75)


def pict_timing(c: Canvas) -> None:
    pw = PICT_W["timing"]
    ax0, ax1, ay = 0.8, pw - 0.8, PH - 1.8
    c.rect(ax0, 0.8, (ax1 - ax0) / 3, ay - 0.8, fill=GREY_XL)
    c.arrow(ax0, ay, ax1, ay, GREY_DK, 0.6, 2.6)
    my = ay / 2 + 1.0
    c.path(f"M {ax0 + 1:.2f} {my:.2f} C {ax0 + 11:.2f} {my:.2f}, {ax0 + 16:.2f} 3.2, {ax1 - 2.5:.2f} 2.8", BLUE, 1.2)
    c.path(f"M {ax0 + 1:.2f} {my:.2f} C {ax0 + 11:.2f} {my:.2f}, {ax0 + 16:.2f} {ay - 3:.2f}, {ax1 - 2.5:.2f} "
           f"{ay - 3.4:.2f}", ORANGE, 1.2)


def pict_cost(c: Canvas) -> None:
    pw = PICT_W["cost"]
    R = 11.2
    cx, cy = 0.5 + R, PH / 2
    c.circle(cx, cy, R, fill=WHITE, stroke=GREY_DK, sw=0.8)
    for k in range(12):
        a = math.radians(k * 30)
        c.line(cx + 0.80 * R * math.cos(a), cy + 0.80 * R * math.sin(a), cx + 0.91 * R * math.cos(a),
               cy + 0.91 * R * math.sin(a), GREY, 0.5)
    c.line(cx, cy, cx, cy - 0.68 * R, INK, 0.9, cap="round")
    c.line(cx, cy, cx + 0.48 * R, cy + 0.19 * R, INK, 0.9, cap="round")
    mw, mh = 15.0, 12.5
    mx, my = pw - 0.5 - mw, cy - mh / 2
    for k in range(4):
        px = mx + 2.4 + k * (mw - 4.8) / 3
        c.line(px, my - 2.8, px, my, GREY_DK, 0.7)
        c.line(px, my + mh, px, my + mh + 2.8, GREY_DK, 0.7)
    c.rect(mx, my, mw, mh, fill=GREY_LT, stroke=GREY_DK, sw=0.6, rx=1.0)
    c.rect(mx + 3.6, my + 3.1, mw - 7.2, mh - 6.2, fill=GREY, rx=0.6)


PICTOGRAMS: dict[str, Callable[[Canvas], None]] = {
    "accuracy": pict_accuracy, "recalibration": pict_recalibration, "embedding": pict_embedding,
    "abundance vs propensity": pict_abundance_propensity, "timing": pict_timing, "cost": pict_cost}


# ------------------------------------------------------------------------------------------------- panels
def panel_title(c: Canvas, x: float, y0: float, letter: str, title: str) -> float:
    """Letter and title on one baseline; returns the baseline."""
    y = y0 + 0.72 * FS_LETTER
    c.text(x, y, letter, FS_LETTER, bold=True)
    c.text(x + width(letter, FS_LETTER, True) + 4.0, y, title, FS_TITLE)
    return y


def panel_a(c: Canvas, x0: float, x1: float, y0: float) -> float:
    """Clonal truth. Returns the baseline of its bottom tag."""
    panel_title(c, x0, y0, "a", "Clonal truth")
    # lineage: a scored early cell, two daughters, four later cells of the clone, then the clone's composition
    rL, pitch = 6.5, 14.5
    L = [(x0 + 143.0, y0 + 36.0 + pitch * k) for k in range(len(CLONE_FATES))]
    E, rE = (x0 + 22.0, (L[0][1] + L[-1][1]) / 2), 8.0
    D, rD = [(x0 + 83.0, (L[0][1] + L[1][1]) / 2), (x0 + 83.0, (L[2][1] + L[3][1]) / 2)], 5.6

    def branch(p, q, r0, r1):
        c.path(f"M {p[0] + r0:.2f} {p[1]:.2f} C {p[0] + r0 + 18:.2f} {p[1]:.2f}, {q[0] - r1 - 18:.2f} {q[1]:.2f}, "
               f"{q[0] - r1:.2f} {q[1]:.2f}", GREY, 1.0)

    for d in D:
        branch(E, d, rE, rD)
    for k, leaf in enumerate(L):
        branch(D[k // 2], leaf, rD, rL)
    cell(c, *E, rE, GREY_DK, code=True, ring=True, sw=0.7)
    for d in D:
        cell(c, *d, rD, GREY_LT, code=True)
    for leaf, f in zip(L, CLONE_FATES):
        cell(c, *leaf, rL, FATE[f], code=True, sw=0.7)
    c.obj(E[0] - rE - 1.7, E[1] - rE - 1.7, E[0] + rE + 1.7, E[1] + rE + 1.7, "early cell")
    c.obj(E[0] + rE + 1.7 + GAP_OBJ, L[0][1] - rL, L[-1][0] + rL, L[-1][1] + rL, "clone tree")   # leaves the early cell
    # time runs left to right, just under the title
    ty = y0 + 23.5
    c.text(E[0], ty, "early", anchor="middle")
    xa0, xa1 = E[0] + width("early", FS_TAG) / 2 + 4.0, L[0][0] - width("late", FS_TAG) / 2 - 4.0
    ya = ty - 0.36 * FS_TAG
    c.arrow(xa0, ya, xa1, ya, GREY_DK, 0.8, 3.6)
    c.obj(xa0, ya - 1.6, xa1, ya + 1.6, "time arrow")
    c.text(L[0][0], ty, "late", anchor="middle")
    # the clone's composition: one bar segment per later cell
    bx, bw = L[0][0] + rL + 7.0, 12.0
    btop, bbot = L[0][1] - rL, L[-1][1] + rL
    ysplit = btop + (bbot - btop) * EXAMPLE["clonal output"]
    c.rect(bx, btop, bw, ysplit - btop, fill=BLUE, stroke=darker(BLUE), sw=0.5)
    c.rect(bx, ysplit, bw, bbot - ysplit, fill=ORANGE, stroke=darker(ORANGE), sw=0.5)
    c.obj(bx, btop, bx + bw, bbot, "clonal output bar")
    c.text(bx + bw + 4.0, mid_baseline((btop + ysplit) / 2, FS_TAG), "fate A")
    c.text(bx + bw + 4.0, mid_baseline((ysplit + bbot) / 2, FS_TAG), "fate B")
    y_out = bbot + 10.4
    c.text(bx + bw / 2, y_out, "clonal output", anchor="middle")

    # the datasets, at the right of the snapshot: each row's glyphs at the left, its tag right after them
    labels = [f"clonal {len(CLONAL)}", f"no clones {len(NO_CLONES)}", f"simulators {len(SIMULATORS)}"]
    sys_w, one_w = 51.5, 13.0                  # the three system glyphs side by side; the single glyphs
    x_g = x1 - (sys_w + 3.5 + width(labels[0], FS_TAG))
    assert x_g + one_w + 3.5 + max(width(t, FS_TAG) for t in labels[1:]) <= x1, "dataset tags leave the panel"
    # the snapshot: early cells (the scored ones ringed), the trajectory and the two end populations
    fx, fy = x0, bbot + 7.0
    fw, fh = x_g - 4.0 - x0, 62.5
    tinted_frame(c, fx, fy, fw, fh, "snapshot")
    S = (E[0], fy + 8.5)
    scored = [(S[0], S[1], "scored"), (S[0] - 9.0, S[1] + 14.0, "scored"), (S[0] + 8.0, S[1] + 20.5, "scored")]
    cells = trajectory_cells(fx, fy, fw, fh, 2.7, seed=11, counts={"early": 4, "mid": 18, "A": 8, "B": 8},
                             fixed=scored, tilt=0.22)
    for px, py, kind, _ in cells:
        col = {"scored": GREY_DK, "early": GREY_DK, "mid": GREY_LT, "A": BLUE, "B": ORANGE}[kind]
        cell(c, px, py, 2.7, col, sw=0.5, ring=kind == "scored")
    # zoom: the ringed scored cell is the lineage's early cell
    r1, r2 = 2.7 + 1.7, rE + 1.7
    for sgn in (-1, 1):
        c.line(S[0] + sgn * r1, S[1] - 0.6, E[0] + sgn * r2 * 0.92, E[1] + r2 * 0.40, GREY, 0.5, dash="1.6 1.2")
    c.obj(E[0] - r2, E[1] + rE + 1.7 + GAP_OBJ, E[0] + r2, fy - GAP_TEXT - 0.1, "zoom")   # cell to frame
    y_tag = fy + fh + 9.7
    c.text(fx + fw / 2, y_tag, "snapshot", anchor="middle")

    rows = [max(fy + 9.5, y_out + 0.21 * FS_TAG + 3.0 + 7.0), 0.0, fy + fh - 9.5]
    rows[1] = (rows[0] + rows[2]) / 2
    blood_drop(c, x_g + 4.0, rows[0], 13.0)
    reprogramming(c, x_g + 20.9, rows[0], 11.0)
    neuron(c, x_g + 39.3, rows[0], 13.0)
    c.obj(x_g, rows[0] - 7.0, x_g + sys_w, rows[0] + 7.0, "system glyphs")
    c.text(x_g + sys_w + 3.5, mid_baseline(rows[0], FS_TAG), labels[0])
    no_clone_cell(c, x_g + one_w / 2, rows[1], 6.4)
    c.obj(x_g - 0.4, rows[1] - 6.9, x_g + one_w + 0.4, rows[1] + 6.9, "no-clone glyph")
    c.text(x_g + one_w + 3.5, mid_baseline(rows[1], FS_TAG), labels[1])
    dice(c, x_g + one_w / 2, rows[2], 12.6)
    c.obj(x_g - 0.4, rows[2] - 6.7, x_g + one_w + 0.4, rows[2] + 6.7, "die")
    c.text(x_g + one_w + 3.5, mid_baseline(rows[2], FS_TAG), labels[2])
    assert fw >= 88.0, f"snapshot too narrow: {fw:.1f}"
    return y_tag


def panel_b(c: Canvas, x0: float, x1: float, y0: float, base: float) -> float:
    """Shared inputs, eleven methods, filling the panel down to the baseline `base` (that of panel a's bottom tag),
    on which the PCs and UMAP tags and the second row of method names sit. Returns the bottom edge used."""
    n = len(METHOD_ORDER)
    panel_title(c, x0, y0, "b", "Inputs and methods")
    # the shared inputs, top to bottom in one tinted block: the expression matrix; the snapshot with its neighbour
    # graph, pseudotime (light to dark blue) and start and end populations (rings); the PCs and the UMAP
    ix, iy, iw = x0, y0 + 19.0, 70.0
    ih = base + 4.0 - iy                       # PCs and UMAP have no descenders
    tinted_frame(c, ix, iy, iw, ih, "inputs block")
    expression_matrix(c, ix + 5.0, iy + 5.0, iw - 10.0, 17.0)
    pw, ph = 32.0, 30.0                        # the PC stack; the UMAP sheet is 4 pt smaller
    ty = base                                  # the PCs and UMAP tags' baseline
    sheets_bottom = ty - 0.72 * FS_TAG - 2.3
    cy0 = iy + 26.0
    ch = sheets_bottom - ph - 3.0 - cy0
    cells = trajectory_cells(ix + 3.0, cy0, iw - 6.0, ch, 2.5, seed=5,
                             counts={"early": 6, "mid": 22, "A": 8, "B": 8})
    xy = [(px, py) for px, py, _, _ in cells]
    for i, j in sorted(knn_edges(xy, 2)):
        c.line(*xy[i], *xy[j], GREY_LT, 0.5)
    for px, py, _, pt in cells:
        cell(c, px, py, 2.5, ramp(PSEUDOTIME, pt), sw=0.5)
    for kind, col in (("early", GREY_DK), ("A", BLUE), ("B", ORANGE)):
        group_ring(c, [(px, py) for px, py, k, _ in cells if k == kind], 2.5, col)
    c.obj(ix + 3.0, cy0, ix + iw - 3.0, cy0 + ch, "input snapshot")
    pc_stack(c, ix + 4.0, sheets_bottom - ph, pw, ph, "PC stack")
    umap_sheet(c, ix + iw - 4.0 - (pw - 4.0), sheets_bottom - (ph - 4.0), pw - 4.0, ph - 4.0, "UMAP sheet")
    c.text(ix + 4.0 + (pw - 7.0) / 2, ty, "PCs", anchor="middle")
    c.text(ix + iw - 4.0 - (pw - 4.0) / 2, ty, "UMAP", anchor="middle")

    # the six approaches, three columns by two rows: tag, glyph, then each method's marker and name. Column k holds
    # approaches k and k + 3 and is as wide as its glyph or its widest name; the last column ends at the margin.
    gx0 = ix + iw + 13.0
    scale = 1.3
    gw, gh = GW * scale, GH * scale
    cols = [APPROACHES[k][1] + APPROACHES[k + 3][1] for k in range(3)]
    need_w = [max(gw, max(method_tag_width(m) for m in ms)) for ms in cols]
    gap = (x1 - gx0 - sum(need_w)) / 2
    assert gap >= 3.0, f"approach columns too wide: gap {gap:.1f}"
    colx = [gx0, gx0 + need_w[0] + gap, gx0 + need_w[0] + need_w[1] + 2 * gap]
    lead = 11.0
    n_rows = [max(len(ms) for _, ms in APPROACHES[:3]), max(len(ms) for _, ms in APPROACHES[3:])]
    head = 0.93 * FS_TAG + 3.0                 # the tag line and its gap to the glyph
    need_h = [head + gh + 4.0 + 0.72 * FS_SEC + lead * (k - 1) + 0.21 * FS_SEC for k in n_rows]
    # row 2's names share the baseline of the PCs and UMAP tags; the spare height goes between the rows
    row_y = [y0 + 15.5, 0.0]
    row_y[1] = ty + 0.21 * FS_SEC - need_h[1]
    assert row_y[1] - (row_y[0] + need_h[0]) >= 2.0, "approach rows overlap"
    ya = iy + ih / 2
    c.arrow(ix + iw + 2.5, ya, gx0 - 3.0, ya, GREY_DK, 1.0, 3.8)
    c.obj(ix + iw + 2.5, ya - 2.0, gx0 - 3.0, ya + 2.0, "inputs arrow")
    used = 0.0
    for k, (tag, methods) in enumerate(APPROACHES):
        cx, cy = colx[k % 3], row_y[k // 3]
        c.text(cx, cy + 0.72 * FS_TAG, tag)
        gy = cy + head
        c.group(cx, gy, scale, GLYPHS[tag])
        c.obj(cx, gy, cx + gw, gy + gh, f"{tag} glyph")
        for j, m in enumerate(methods):
            yb = gy + gh + 4.0 + 0.72 * FS_SEC + lead * j
            right = method_tag(c, m, cx, yb)
            assert right <= x1 + 0.01, (m, right, x1)
            used = max(used, yb + 0.21 * FS_SEC)
    return max(used, iy + ih)


def mini_method(c: Canvas, x: float, y: float) -> None:
    """A method, small: a walk on a graph from a start cell to an absorbing end. (x, y) is the centre."""
    pts = [(x - 7.5, y + 1.0), (x - 2.0, y - 3.5), (x + 0.5, y + 3.5), (x + 7.0, y - 1.0)]
    for (ax_, ay_), (bx_, by_) in ((pts[0], pts[1]), (pts[0], pts[2]), (pts[1], pts[2]), (pts[2], pts[3]),
                                   (pts[1], pts[3])):
        c.line(ax_, ay_, bx_, by_, GREY_LT, 0.5)
    for px, py in pts[1:3]:
        cell(c, px, py, 1.7, GREY_LT, sw=0.4)
    cell(c, *pts[0], 2.0, GREY_DK, sw=0.4)
    cell(c, *pts[3], 2.3, BLUE, sw=0.4)
    c.path(f"M {pts[0][0] + 1.8:.2f} {pts[0][1] - 1.3:.2f} L {pts[1][0]:.2f} {pts[1][1] + 1.4:.2f} "
           f"L {pts[3][0] - 4.0:.2f} {pts[3][1] - 0.2:.2f}", GREY_DK, 0.7)
    c.head(pts[3][0] - 2.3, pts[3][1], 1, 0.03, GREY_DK, 2.3)


def mini_population(c: Canvas, x: float, y: float, fates: str) -> None:
    """End cells of the snapshot in their fates; (x, y) is the centre."""
    xy = [(x - 5.4, y - 2.6), (x, y - 2.6), (x + 5.4, y - 2.6), (x - 5.4, y + 2.6), (x, y + 2.6), (x + 5.4, y + 2.6)]
    for (px, py), f in zip(xy, fates):
        cell(c, px, py, 2.2, FATE[f], sw=0.45)


def panel_c(c: Canvas, x0: float, x1: float, y0: float, bottom: float) -> float:
    """Score against the clone, filling the panel; the gauge tags sit on `bottom`. Returns the ink bottom."""
    panel_title(c, x0, y0, "c", "Score")
    names = ["prediction", "clonal output", "abundance"]
    tw = [width(nm, FS_TAG) for nm in names]
    bar_w, icon_s = 20.0, 1.3                  # bar width; the icons over the bars at 1.3 times their base size
    xs = [x0 + tw[0] / 2, (x0 + x1) / 2 - 1.0, x1 - tw[2] / 2]
    g_tag = bottom                             # the gauge tags' baseline (worse, abundance, better: no descenders)
    gh = 7.5                                   # the gauge's height
    gy = g_tag - 0.72 * FS_TAG - 4.0 - gh      # the gauge's top
    tag_y = gy - 7.9 - 0.21 * FS_TAG           # the bar tags' baseline, clear of the skill pointer
    iy = y0 + 0.93 * FS_LETTER + 3.0 + 5.5 * icon_s       # the icons' centre line, under the title
    bar_top = iy + 5.5 * icon_s + 3.0
    bar_h = tag_y - 0.72 * FS_TAG - 2.5 - bar_top
    fills = {"prediction": (tint(BLUE, 0.55), tint(ORANGE, 0.55)), "clonal output": (BLUE, ORANGE),
             "abundance": (GREY_LT, GREY_XL)}
    split = {}
    for xc, nm in zip(xs, names):
        fa, fb = fills[nm]
        ys = bar_top + bar_h * EXAMPLE[nm]
        split[nm] = ys
        bx = xc - bar_w / 2
        if nm == "abundance":
            c.rect(bx, bar_top, bar_w, ys - bar_top, fill=fa)
            c.rect(bx, ys, bar_w, bar_top + bar_h - ys, fill=fb)
            c.rect(bx, bar_top, bar_w, bar_h, stroke=GREY, sw=0.6, dash="2 1.2")
            c.line(bx, ys, bx + bar_w, ys, GREY, 0.6, dash="2 1.2")
        else:
            c.rect(bx, bar_top, bar_w, ys - bar_top, fill=fa, stroke=darker(fa), sw=0.5)
            c.rect(bx, ys, bar_w, bar_top + bar_h - ys, fill=fb, stroke=darker(fb), sw=0.5)
        c.obj(bx - 0.3, bar_top - 0.3, bx + bar_w + 0.3, bar_top + bar_h + 0.3, f"{nm} bar")
        c.text(xc, tag_y, nm, anchor="middle")
    # where each bar comes from: a method, the clone, the end populations
    c.group(xs[0], iy, icon_s, lambda cc: mini_method(cc, 0.0, 0.0))
    c.obj(xs[0] - 9.8 * icon_s, iy - 5.3 * icon_s, xs[0] + 9.6 * icon_s, iy + 5.4 * icon_s, "method icon")
    cell(c, xs[1], iy, 5.0 * icon_s, GREY_DK, code=True)
    c.obj(xs[1] - 5.3 * icon_s, iy - 5.3 * icon_s, xs[1] + 5.3 * icon_s, iy + 5.3 * icon_s, "clone icon")
    c.group(xs[2], iy, icon_s, lambda cc: mini_population(cc, 0.0, 0.0, EXAMPLE_ENDS))
    c.obj(xs[2] - 8.0 * icon_s, iy - 5.2 * icon_s, xs[2] + 8.0 * icon_s, iy + 5.2 * icon_s, "population icon")
    # errors: each set against the clonal output; the square on each error is its squared error, the Brier score
    # of a two-fate cell up to a factor of two
    for (xa, na), (xb, nb) in (((xs[0], "prediction"), (xs[1], "clonal output")),
                               ((xs[2], "abundance"), (xs[1], "clonal output"))):
        ya, yb = split[na], split[nb]
        y_hi, y_lo = min(ya, yb), max(ya, yb)
        side = y_lo - y_hi
        left, right = min(xa, xb) + bar_w / 2 + 2.0, max(xa, xb) - bar_w / 2 - 2.0
        span = 2.8 + 2.5 + side                # the double arrow and the square; the tag sits above them
        assert max(span, width("error", FS_TAG)) <= right - left, f"no room for the {na} error"
        xm = (left + right) / 2 - span / 2 + 1.4
        sx = xm + 1.4 + 2.5
        for yy in (ya, yb):                    # the guides run along the square's top and bottom edges
            c.line(left, yy, right, yy, GREY, 0.5, dash="1.2 1.0")
            c.obj(left, yy - 0.3, sx - GAP_OBJ, yy + 0.3, f"guide {na} {yy:.0f} left")
            c.obj(sx + side + GAP_OBJ, yy - 0.3, right, yy + 0.3, f"guide {na} {yy:.0f} right")
        c.arrow(xm, y_hi + 0.4, xm, y_lo - 0.4, GREY_DK, 0.8, 3.0, both=True)
        c.rect(sx, y_hi, side, side, fill=GREY_XL, stroke=GREY_DK, sw=0.6)
        c.obj(sx, y_hi, sx + side, y_lo, f"{na} squared error")
        c.text((left + right) / 2, y_hi - 0.3 - GAP_TEXT - 0.21 * FS_TAG - 0.4, "error", anchor="middle")
    # the skill scale: worse than abundance (red), abundance (0), better (blue)
    sw_ = width("skill", FS_TAG)
    gx0, gx1 = x0 + sw_ + 4.0, x1 - 0.5
    c.defs.append(f'<linearGradient id="f1-skill" x1="0" y1="0" x2="1" y2="0">'
                  f'<stop offset="0" stop-color="{RED}"/><stop offset="0.5" stop-color="{SKILL_MID}"/>'
                  f'<stop offset="1" stop-color="{BLUE}"/></linearGradient>')
    c.rect(gx0, gy, gx1 - gx0, gh, fill="url(#f1-skill)", stroke=GREY, sw=0.4, rx=1.5)
    gm = (gx0 + gx1) / 2
    c.line(gm, gy - 2.5, gm, gy + gh + 2.5, GREY_DK, 0.9)
    # the example's skill, 1 - (prediction's squared error) / (abundance's squared error), on a scale from -1 to 1
    err = {nm: abs(EXAMPLE[nm] - EXAMPLE["clonal output"]) for nm in ("prediction", "abundance")}
    skill = 1.0 - (err["prediction"] / err["abundance"]) ** 2
    assert -1.0 < skill < 1.0
    px = gm + skill * (gx1 - gx0) / 2
    c.head(px, gy - 0.6, 0, 1, INK, 4.8)
    c.obj(gx0, gy - 5.4, gx1, gy + gh + 2.5, "skill gauge")
    c.text(x0, mid_baseline(gy + gh / 2, FS_TAG), "skill")
    c.text(gx0, g_tag, "worse")
    c.text(gm, g_tag, "abundance", anchor="middle")
    c.text(gx1, g_tag, "better", anchor="end")
    return g_tag


def panel_d(c: Canvas, x0: float, x1: float, y0: float, bottom: float) -> float:
    """Questions, filling the panel; the second row's badges end at `bottom`. Returns the ink bottom.

    Two rows of three; under each pictogram its tag and, on the same line, its figure badge. The pictograms share one
    scale, as large as the row height allows; each row spans the panel, its cells as wide as their pictogram or their
    tag line, with equal gaps between them."""
    panel_title(c, x0, y0, "d", "Questions")
    badge_h, pad, gap_tb, gap_pb = 11.5, 3.0, 4.0, 3.0      # badge height and padding; tag to badge; pictogram to line
    top, row_gap, min_gap = y0 + 0.93 * FS_LETTER + 3.0, 5.0, 8.0

    def line_w(k: int) -> float:
        tag, fig = QUESTIONS[k]
        return width(tag, FS_TAG) + gap_tb + width(fig, FS_SEC) + 2 * pad

    rowh = (bottom - top - row_gap) / 2
    scale = (rowh - badge_h - gap_pb) / PH
    rows = [list(range(3)), list(range(3, 6))]

    def cells_w(ks: list[int], s: float) -> list[float]:
        return [max(PICT_W[QUESTIONS[k][0]] * s, line_w(k)) for k in ks]

    while any(sum(cells_w(ks, scale)) + 2 * min_gap > x1 - x0 for ks in rows):
        scale -= 0.01
    ph = PH * scale
    used = 0.0
    for r, ks in enumerate(rows):
        cw = cells_w(ks, scale)
        gap = (x1 - x0 - sum(cw)) / 2
        by = top + r * (rowh + row_gap) + rowh - badge_h       # the badge's top
        py = by - gap_pb - ph                                    # the pictogram's top
        cx = x0
        for k, w in zip(ks, cw):
            tag, fig = QUESTIONS[k]
            mid = cx + w / 2
            pw = PICT_W[tag] * scale
            c.group(mid - pw / 2, py, scale, PICTOGRAMS[tag])
            c.obj(mid - pw / 2, py, mid + pw / 2, py + ph, f"pictogram {tag}")
            tx = mid - line_w(k) / 2
            c.text(tx, mid_baseline(by + badge_h / 2, FS_TAG), tag)
            bx = tx + width(tag, FS_TAG) + gap_tb
            bw = width(fig, FS_SEC) + 2 * pad
            c.text(bx + bw / 2, mid_baseline(by + badge_h / 2, FS_SEC), fig, FS_SEC, anchor="middle")
            used = max(used, by + badge_h)
            cx += w + gap
    return used


def build_svg() -> tuple[str, Canvas, float]:
    c = Canvas()
    xl0, xl1 = MARGIN, MARGIN + LEFT_W                 # left column: a, c
    xr0, xr1 = xl1 + GUTTER, W - MARGIN               # right column: b, d
    a_base = panel_a(c, xl0, xl1, MARGIN)
    a_bottom = a_base + 0.21 * FS_TAG
    b_bottom = panel_b(c, xr0, xr1, MARGIN, a_base)
    row2 = max(a_bottom, b_bottom) + ROW_GAP
    ink_bottom = H_TARGET - MARGIN                     # row 2 fills the height the figure had before
    c_bottom = panel_c(c, xl0, xl1, row2, ink_bottom)
    d_bottom = panel_d(c, xr0, xr1, row2, ink_bottom)
    height = round(max(c_bottom, d_bottom) + MARGIN, 2)
    assert height <= H_MAX, f"too tall: {height / 72:.3f} in"
    check_layout(c, height)
    print(f"Fig 1: {W:.2f} x {height:.1f} pt ({W / 72:.3f} x {height / 72:.3f} in)")
    return c.svg(height), c, height


# The proposed caption (definitions, tiers and statistics live here, not in the figure), built from the counts above.
_TIER1 = [d for d in CLONAL if d.startswith("C")]
_TIER1B = [d for d in CLONAL if d.startswith("B")]
_SORTED = ["C7"]
assert set(_SORTED) <= set(_TIER1)
CAPTION = (
    f"Figure 1. Benchmark design. (a) The target for a scored early cell (ringed) is its clone's fate composition among "
    f"later end-state cells. Tier 1 holds {NUMBER_WORDS[len(_TIER1) - len(_SORTED)]} longitudinal cohorts and "
    f"{NUMBER_WORDS[len(_SORTED)]} sorted, tier 1b {NUMBER_WORDS[len(_TIER1B)]} single-harvest cohorts and tier 2 "
    f"{NUMBER_WORDS[len(NO_CLONES)]} datasets without clones, plus {NUMBER_WORDS[len(SIMULATORS)]} simulators. "
    f"Snapshots hold at most {SNAPSHOT_CAP:,} cells; a quarter of the clones is never scored. (b) Inputs computed once "
    f"per dataset and the {NUMBER_WORDS[len(METHOD_ORDER)]} methods by class. (c) Skill is 1 − B̄/B̄ab: B̄ is the "
    f"noise-corrected Brier score (squares, squared errors) averaged within, then across clones; B̄ab is terminal "
    f"abundance's. Values are illustrative. (d) Questions and their figures; embedding, timing and abundance versus "
    f"propensity are claims 1–3, under one Holm procedure; intervals are 95% clone-bootstrap intervals."
)


def write_single_file_html(svg_text: str, out_html: Path) -> None:
    doc = f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8"/>
<title>Figure 1. Benchmark design</title>
<style>
  body {{ margin: 0; padding: 16px; font-family: Arial, Helvetica, sans-serif; color: #1E242B; }}
  svg {{ display: block; width: 100%; max-width: 1200px; height: auto; }}
  p {{ max-width: 1200px; font-size: 13px; line-height: 1.45; }}
</style>
</head>
<body>
{svg_text.split("?>", 1)[1].strip()}
<p>{html.escape(CAPTION).replace("B̄ab", "B̄<sub>ab</sub>")}</p>
</body>
</html>
"""
    out_html.write_text(doc, encoding="utf-8")


def main() -> None:
    svg_text, _, _ = build_svg()
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    MAIN_FIG_DIR.mkdir(parents=True, exist_ok=True)
    for out_dir in (FIG_DIR, MAIN_FIG_DIR):
        svg_path = out_dir / "Fig1_schematic.svg"
        pdf_path = out_dir / "Fig1_schematic.pdf"
        png_path = out_dir / "Fig1_schematic.png"
        svg_path.write_text(svg_text, encoding="utf-8")
        write_single_file_html(svg_text, out_dir / "Fig1_schematic.html")
        if out_dir == FIG_DIR:
            subprocess.run(["inkscape", str(svg_path), "--export-type=pdf",
                            f"--export-filename={pdf_path}"], check=True)
            subprocess.run(["inkscape", str(svg_path), "--export-type=png", "--export-dpi=300",
                            f"--export-filename={png_path}"], check=True)
        else:
            pdf_path.write_bytes((FIG_DIR / "Fig1_schematic.pdf").read_bytes())
            png_path.write_bytes((FIG_DIR / "Fig1_schematic.png").read_bytes())
    print(f"Generated Fig1_schematic in {FIG_DIR} and {MAIN_FIG_DIR}")


if __name__ == "__main__":
    main()
