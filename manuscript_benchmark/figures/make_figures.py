#!/usr/bin/env python3
"""Generate the cohesive publication-grade figure suite (SVG, PDF, 300-dpi PNG,
provenance TSVs, and single-file self-contained scRL2-figures.html) for scRL2.

Every plotted data value is loaded directly from the frozen result files under
results/benchmark/ and manuscript_benchmark/reviews/round3_2026_12_02/.
"""

from __future__ import annotations

import csv
import html
import json
import math
import re
import shutil
import sys
from collections import defaultdict
from pathlib import Path
from statistics import mean, median

import matplotlib as mpl
import matplotlib.gridspec as gridspec
import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import matplotlib.ticker as mticker
from matplotlib import font_manager as fm
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
from matplotlib.lines import Line2D
import numpy as np

# ── Paths ────────────────────────────────────────────────────────────────────
FIG_OUT = Path(__file__).resolve().parent
MANUSCRIPT_DIR = FIG_OUT.parent
ROOT = MANUSCRIPT_DIR.parent
LATEX_FIG = MANUSCRIPT_DIR / "latex" / "figures"
BENCH = ROOT / "results" / "benchmark"
TABLES = BENCH / "confirm" / "tables"
REPORTED = BENCH / "beside" / "report"
REVIEW = MANUSCRIPT_DIR / "reviews" / "round3_2026_12_02"
REVIEW4 = MANUSCRIPT_DIR / "reviews" / "round4_2026_12_06"
REVIEW6 = MANUSCRIPT_DIR / "reviews" / "round6_2026_12_06"
REDRAWS = BENCH / "beside" / "redraws" / "scores.json"
TIMING_DEPTH = BENCH / "beside" / "timing_depth" / "gate_scores.json"
# Post hoc runs outside the protocol: an 8-hour time limit, and a 200-GiB memory cap on the server.
POST_HOC = BENCH / "beside" / "round7"
SERVER_RUNS = BENCH / "l20-local/return/clean_a1/extracted/results/benchmark/beside/truesize/runs"


def post_hoc_runs() -> dict[str, dict]:
    """Every post hoc fill run, keyed '<cohort>_<cells>_<method>' or '<cohort>_s<draw>_<method>'. A run counts
    as filled only when its record says so and holds a skill; records are read afresh at every build."""
    runs: dict[str, dict] = {}
    for part in ("timeouts_8h", "memory_200g"):
        rec = POST_HOC / "fills" / part / "analysis.json"
        for key, r in json.loads(rec.read_text())["runs"].items():
            runs[key] = dict(r, record=str(rec.relative_to(ROOT)))
    return runs


def post_hoc_skill(r: dict, larger: bool = False) -> tuple[float, tuple[float, float]] | None:
    """(skill, 95% interval) of a filled post hoc run, else None."""
    if r.get("status") != "filled":
        return None
    sk, ci = (r.get("skill_larger"), r.get("skill_larger_ci95")) if larger else (r.get("skill"), r.get("skill_ci95"))
    return (float(sk), (float(ci[0]), float(ci[1]))) if sk is not None and ci else None


def absent_cause(verdict: str) -> str:
    """One cause per absent value, from the verdict its record gives."""
    v = verdict.lower()
    if "not in the matrix" in v or "not applicable" in v or "sampling times" in v:
        return "not applicable"
    if "memory" in v or "oom" in v:
        return "memory limit"
    if "exceeded" in v or "time limit" in v:
        return "time limit"
    if "failed" in v or "exit" in v or "error" in v:
        return "error"
    if "not started" in v or "not run" in v or "not scheduled" in v:
        return "not run"
    return "no estimate"


def absent_row(figure: str, panel: str, item: str, verdict: str, source: str) -> dict[str, str]:
    """Provenance row for a position drawn without a value (collected into the absent-value register)."""
    return {"panel": f"{figure} {panel}", "series": "absent", "item": item, "value": "NA",
            "ci_or_extra": f"{absent_cause(verdict)}: {verdict}", "source": source}

# ── Print geometry ───────────────────────────────────────────────────────────
# The manuscript (OUP authoring template, option `large`) has a 7.284 in text width and a 9.40 in
# text height. Every figure is drawn at the printed width and saved at exactly its drawn size, so
# it prints at scale 1 and the type sizes below are the printed sizes. Heights stay under the caps:
# Figs 2-6 at most 6.6 in, Figs S1-S3 at most 7.7 in. The supplement (A4, 14-mm side margins) has a
# 7.165 in text width, so Figs S1-S3 are drawn 7.16 in wide and print at scale 1 there too.
FIG_W = 7.28
FIG_W_SUPP = 7.16

# Printed type sizes (pt). Panel letters are the only bold text; all text is black.
FS = 9.0           # ticks, legends, annotations, direct labels
FS_DENSE = 8.0     # dense annotations and heatmap cell values (never with sub- or superscripts)
FS_LABEL = 9.5     # axis labels
FS_TITLE = 9.5     # panel titles, normal weight
FS_LETTER = 12.0   # panel letters


def _pick_font() -> str:
    for name in ("Arial", "Liberation Sans"):
        try:
            fm.findfont(fm.FontProperties(family=name), fallback_to_default=False)
            return name
        except ValueError:
            continue
    return "DejaVu Sans"


def _face_ok(family: str, **kw) -> bool:
    """True when the face exists and its glyph table can be subset for PDF export."""
    try:
        path = fm.findfont(fm.FontProperties(family=family, **kw), fallback_to_default=False)
        from fontTools.ttLib import TTFont

        font = TTFont(path)
        if "glyf" in font:
            _ = font["glyf"]
        return True
    except Exception:
        return False


FONT = _pick_font()
ITALIC = next((f for f in (FONT, "Liberation Sans") if _face_ok(f, style="italic")), "DejaVu Sans")
# ── Palette: eight categorical slots in fixed order, neutrals, one ramp, one diverging scale ──
INK = "#000000"          # all text, spines, ticks
GREY_DK = "#4d4d4d"
GREY = "#8c8c8c"         # reference and threshold lines, de-emphasised marks
GREY_LT = "#c2c2c2"      # light fills, unthinned or background references
GRID = "#e7e7e7"         # hairline grid, value axis only
WHITE = "#FFFFFF"
BLUE, ORANGE, AQUA, YELLOW = "#257de0", "#f47230", "#00b894", "#f2a600"
MAGENTA, GREEN, VIOLET, RED = "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"
BETTER, WORSE = BLUE, RED            # direction of a change, as on the diverging skill scale

mpl.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": [FONT, "Liberation Sans", "DejaVu Sans"],
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "svg.fonttype": "none",
    "font.size": FS,
    "text.color": INK,
    "axes.titlesize": FS_TITLE,
    "axes.titleweight": "normal",
    "axes.titlecolor": INK,
    "axes.titlepad": 3.0,
    "axes.labelsize": FS_LABEL,
    "axes.labelcolor": INK,
    "axes.labelpad": 2.5,
    "axes.edgecolor": INK,
    "axes.linewidth": 0.6,
    "axes.facecolor": WHITE,
    "figure.facecolor": WHITE,
    "savefig.facecolor": WHITE,
    "xtick.labelsize": FS,
    "ytick.labelsize": FS,
    "xtick.color": INK,
    "ytick.color": INK,
    "xtick.major.width": 0.6,
    "ytick.major.width": 0.6,
    "xtick.minor.width": 0.5,
    "ytick.minor.width": 0.5,
    "xtick.major.size": 2.5,
    "ytick.major.size": 2.5,
    "xtick.minor.size": 1.5,
    "ytick.minor.size": 1.5,
    "xtick.major.pad": 2.0,
    "ytick.major.pad": 2.0,
    "legend.fontsize": FS,
    "legend.frameon": False,
    "legend.handlelength": 1.5,
    "legend.handletextpad": 0.4,
    "legend.labelspacing": 0.28,
    "legend.columnspacing": 1.0,
    "legend.borderpad": 0.15,
    "legend.borderaxespad": 0.25,
    "grid.color": GRID,
    "grid.linewidth": 0.5,
    "lines.linewidth": 1.2,
    "hatch.color": GREY_LT,
    "hatch.linewidth": 0.5,
    "mathtext.fontset": "custom",
    "mathtext.rm": FONT,
    "mathtext.it": f"{ITALIC}:italic",
    "mathtext.bf": f"{FONT}:bold",
    "mathtext.fallback": "stixsans",
})
# Sub- and superscripts at 88% of the text size (matplotlib draws them at 70%), so a script on 9-pt
# text still prints at 7.9 pt.
import matplotlib._mathtext as _mathtext  # noqa: E402
_mathtext.SHRINK_FACTOR = 0.88

# Skill: zero (no gain over terminal abundance) is the grey midpoint, positive (better) blue,
# negative red. The arms end at the palette blue and red so black cell numbers stay legible.
DIV_CMAP = LinearSegmentedColormap.from_list("skill_diverging", [(0.0, RED), (0.5, "#efefef"), (1.0, BLUE)])
# Magnitudes: one-hue blue ramp, never darker than the palette blue (black cell numbers).
SEQ_CMAP = LinearSegmentedColormap.from_list("magnitude_blue", ["#cce3fd", "#84b9f3", BLUE])

# ── Plain human-readable display names ───────────────────────────────────────
METHOD_ORDER = [
    "cellrank", "palantir", "pba", "fatecompass",
    "statot", "stemnet", "slingshot", "scrl",
    "moscot", "wot", "prescient",
]
COMMON8 = {"cellrank", "moscot", "pba", "prescient", "scrl", "statot", "stemnet", "wot"}
METHOD_NAMES = {
    "cellrank": "CellRank",
    "palantir": "Palantir",
    "pba": "PBA",
    "fatecompass": "FateCompass",
    "statot": "StationaryOT",
    "stemnet": "STEMNET",
    "slingshot": "Slingshot",
    "scrl": "scRL",
    "moscot": "moscot",
    "wot": "Waddington-OT",
    "prescient": "PRESCIENT",
}
# One colour and one marker per method in every figure: the common eight take the eight palette
# slots in METHOD_ORDER order; the three methods outside it are grey, never a new hue.
METHOD_COLORS = {
    "cellrank": BLUE,
    "palantir": GREY,
    "pba": ORANGE,
    "fatecompass": GREY_DK,
    "statot": AQUA,
    "stemnet": YELLOW,
    "slingshot": GREY,
    "scrl": MAGENTA,
    "moscot": GREEN,
    "wot": VIOLET,
    "prescient": RED,
}
METHOD_MARKERS = {
    "cellrank": "o",
    "palantir": "p",
    "pba": "s",
    "fatecompass": "<",
    "statot": "^",
    "stemnet": "D",
    "slingshot": ">",
    "scrl": "v",
    "moscot": "P",
    "wot": "X",
    "prescient": "h",
}
# Marker area (pt^2) giving each shape about the same visual weight as a circle of area 1.
MARKER_SCALE = {"o": 1.0, "s": 0.85, "^": 1.1, "v": 1.1, "<": 1.1, ">": 1.1, "D": 0.75, "p": 1.05,
                "h": 1.0, "P": 1.0, "X": 1.0}
COHORT_SHORT = {
    "C2": "Cytokine (C2)",
    "C3": "CellTag LSK (C3)",
    "C4": "CellTag iEP (C4)",
    "C5": "CREST (C5)",
    "C8": "Cord blood (C8)",
    "C1": "In vivo* (C1)",
    "C7": "Watermelon (C7)",
    "B1": "LT-HSC (B1)",
    "B2": "DARLIN (B2)",
    "B6": "scGESTALT (B6)",
    "B9": "TREX (B9)",
    "B11": "iTracer (B11)",
    "T1": "Bone marrow (T1)",
    "T2": "Pancreas (T2)",
    "T4": "Lung (T4)",
    "T5": "Blood ageing (T5)",
}
COHORT_TINY = {
    "C2": "Cytokine\n(C2)",
    "C3": "LSK\n(C3)",
    "C4": "iEP\n(C4)",
    "C5": "CREST\n(C5)",
    "C8": "Cord\n(C8)",
    "C1": "In vivo†\n(C1)",
    "C7": "Waterm.‡\n(C7)",
    "B1": "LT-HSC\n(B1)",
    "B2": "DARLIN\n(B2)",
    "B6": "GESTALT\n(B6)",
    "B9": "TREX\n(B9)",
    "B11": "iTracer\n(B11)",
    "T1": "Marrow\n(T1)",
    "T2": "Pancreas\n(T2)",
    "T4": "Lung\n(T4)",
    "T5": "Ageing\n(T5)",
}
PERTURB_LABELS = {
    "keep 0.9 @pca": "90% subsample (50 PCs)",
    "method seeds": "Method random seed",
    "UMAP seeds @umap2": "2-D UMAP random seed",
    "keep 0.5 @pca": "50% subsample (50 PCs)",
    "root": "Alternate root cell",
    "keep 0.9 @umap2": "90% subsample (2-D UMAP)",
    "keep 0.9 @umap3": "90% subsample (3-D UMAP)",
    "pseudotime_palantir": "Alternate pseudotime",
}
MEDIA_LABELS = {
    "full cocktail": "Full cocktail",
    "G-csf": "G-CSF",
    "M-csf": "M-CSF",
    "Epo": "Epo (<50)",
    "SCF": "SCF (<50)",
}


# ── Helpers ──────────────────────────────────────────────────────────────────
def load_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def parse_ci(text: str) -> tuple[float, float] | None:
    if not text or " to " not in text:
        return None
    parts = text.replace("−", "-").split(" to ")
    try:
        return float(parts[0]), float(parts[1])
    except ValueError:
        return None


def parse_elapsed_sec(text: str) -> float | None:
    if not text or text in ("—", "None"):
        return None
    parts = text.strip().split(":")
    try:
        return sum(float(p) * (60 ** i) for i, p in enumerate(reversed(parts)))
    except ValueError:
        return None


def parse_mem_gib(scope_text: str | None, rss_kb: str | int | None) -> float | None:
    if scope_text and scope_text not in ("", "None", "—"):
        m = re.match(r"^([0-9.]+)\s*([KMGT]?)(?:i?B)?$", scope_text.strip(), re.I)
        if m:
            val = float(m.group(1))
            unit = m.group(2).upper()
            scale = {"": 1 / 2**30, "K": 1 / 2**20, "M": 1 / 2**10, "G": 1.0, "T": 1024.0}
            return val * scale[unit]
    if rss_kb not in (None, "", "None", "—"):
        try:
            return float(rss_kb) / (2**20)
        except ValueError:
            return None
    return None


def clean_ax(ax: plt.Axes, grid_axis: str | None = None) -> None:
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    if grid_axis:
        ax.grid(True, axis=grid_axis, color=GRID, linewidth=0.5, zorder=0)
        ax.set_axisbelow(True)


def new_figure(height: float, width: float = FIG_W) -> plt.Figure:
    return plt.figure(figsize=(width, height))


def ax_at(fig: plt.Figure, left: float, top: float, width: float, height: float) -> plt.Axes:
    """Axes placed in inches: left edge, distance of the top edge below the figure top, width, height."""
    fw, fh = fig.get_size_inches()
    return fig.add_axes([left / fw, (fh - top - height) / fh, width / fw, height / fh])


def panel_tag(fig: plt.Figure, x: float, baseline: float, letter: str, title: str = "") -> None:
    """Panel letter (12 pt bold) and its title (9.5 pt, normal) on one baseline; inches from the
    figure's left edge and top."""
    fw, fh = fig.get_size_inches()
    y = 1.0 - baseline / fh
    fig.text(x / fw, y, letter, fontsize=FS_LETTER, fontweight="bold", ha="left", va="baseline")
    if title:
        fig.text((x + 0.175) / fw, y, title, fontsize=FS_TITLE, ha="left", va="baseline")


def fig_text(fig: plt.Figure, x: float, baseline: float, s: str, **kw) -> None:
    """Text placed in inches from the figure's left edge and top (baseline)."""
    fw, fh = fig.get_size_inches()
    kw.setdefault("fontsize", FS)
    kw.setdefault("va", "baseline")
    fig.text(x / fw, 1.0 - baseline / fh, s, **kw)


def ref_line(ax: plt.Axes, x: float | None = None, y: float | None = None, ls="--", color: str = GREY,
             lw: float = 0.8, zorder: float = 1, **kw) -> None:
    """Reference or threshold line: grey, dashed, 0.8 pt."""
    if x is not None:
        ax.axvline(x, color=color, linestyle=ls, linewidth=lw, zorder=zorder, **kw)
    if y is not None:
        ax.axhline(y, color=color, linestyle=ls, linewidth=lw, zorder=zorder, **kw)


def yfrac(lo: float, hi: float, y: float) -> float:
    """Axes fraction of data value y for limits (lo, hi): stops reference lines at a legend band."""
    return (y - lo) / (hi - lo)


def msize(marker: str, s: float) -> float:
    return s * MARKER_SCALE.get(marker, 1.0)


def method_scatter(ax: plt.Axes, m: str, x, y, s: float = 26, filled: bool = True, **kw):
    """A method's points in its fixed colour and marker, with a thin white ring (open: white face)."""
    mk = METHOD_MARKERS[m]
    col = kw.pop("color", METHOD_COLORS[m])
    if filled:
        kw.setdefault("edgecolors", WHITE)
        kw.setdefault("linewidths", 0.45)
        return ax.scatter(x, y, marker=mk, s=msize(mk, s), color=col, **kw)
    kw.setdefault("linewidths", 1.0)
    return ax.scatter(x, y, marker=mk, s=msize(mk, s), facecolors=WHITE, edgecolors=col, **kw)


def method_handle(m: str, ms: float = 5.0, filled: bool = True, label: str | None = None) -> Line2D:
    mk = METHOD_MARKERS[m]
    col = METHOD_COLORS[m]
    size = ms * math.sqrt(MARKER_SCALE.get(mk, 1.0))
    return Line2D([0], [0], color="none", marker=mk, ms=size, mfc=col if filled else WHITE,
                  mec=WHITE if filled else col, mew=0.45 if filled else 1.0,
                  label=METHOD_NAMES[m] if label is None else label)


def minus(s: str) -> str:
    return s.replace("-", "−")


def save_figure(fig: plt.Figure, stem: str, prov_rows: list[dict[str, str]]) -> None:
    FIG_OUT.mkdir(parents=True, exist_ok=True)
    LATEX_FIG.mkdir(parents=True, exist_ok=True)
    svg_p = FIG_OUT / f"{stem}.svg"
    pdf_p = FIG_OUT / f"{stem}.pdf"
    png_p = FIG_OUT / f"{stem}.png"
    prov_p = FIG_OUT / f"{stem}.provenance.tsv"

    # Saved at exactly the drawn size (no tight bounding box), so the file prints at scale 1.
    fig.savefig(svg_p, format="svg")
    svg_txt = svg_p.read_text(encoding="utf-8")
    svg_txt = svg_txt.replace("'Liberation Sans'", "'Arial', 'Liberation Sans', Helvetica, sans-serif")
    svg_p.write_text(svg_txt, encoding="utf-8")
    fig.savefig(pdf_p, format="pdf")
    fig.savefig(png_p, format="png", dpi=300)
    shutil.copy2(pdf_p, LATEX_FIG / f"{stem}.pdf")
    shutil.copy2(svg_p, LATEX_FIG / f"{stem}.svg")

    with prov_p.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["panel", "series", "item", "value", "ci_or_extra", "source"], delimiter="\t")
        w.writeheader()
        w.writerows(prov_rows)
    plt.close(fig)
    w_in, h_in = fig.get_size_inches()
    print(f"  Built {stem} ({w_in:.2f} x {h_in:.2f} in, {len(prov_rows)} provenance rows)")


# ═════════════════════════════════════════════════════════════════════════════
# FIGURE 2: Clonal accuracy at the 12,000-cell cap (absorbs old F1b + Table 3)
# ═════════════════════════════════════════════════════════════════════════════
def make_fig2() -> None:
    prov: list[dict[str, str]] = []
    t2 = [r for r in load_tsv(TABLES / "T2.tsv") if r["minimum"] == "min2"]
    t2_map = {(r["dataset"], r["entrant"]): r for r in t2}
    t2b = load_tsv(REPORTED / "T2-beside.tsv")
    t2b_const = {(r["dataset"], r["row"]): r for r in t2b if r["kind"].startswith("entrant")}
    t2b_ref = {(r["dataset"], r["row"]): r for r in t2b if not r["kind"].startswith("entrant")}
    med = json.loads((REVIEW / "median_sensitivity.json").read_text())
    outside = json.loads((REVIEW4 / "a1_outside_snapshot.json").read_text())["datasets"]

    cohorts_all = ["C2", "C3", "C4", "C5", "C8", "C1", "C7", "B1", "B2", "B6", "B9", "B11"]
    elig5 = ["C2", "C3", "C4", "C5", "C8"]

    H = 6.10
    fig = new_figure(H)
    L_EDGE = 1.04                      # shared left edge of the heatmap and panel b
    HM_TOP, ROW = 0.40, 0.19           # heatmap top and row height (in)
    BC_TOP = 3.08                      # top of panels b and c
    BC_H = H - BC_TOP - 0.39

    # ── Panel a: Diverging Brier-skill heatmap across all 12 clonal cohorts ──
    ax_a = ax_at(fig, L_EDGE, HM_TOP, 6.73 - L_EDGE, ROW * len(METHOD_ORDER))
    cax = ax_at(fig, 6.815, HM_TOP + 0.30, 0.085, ROW * len(METHOD_ORDER) - 0.60)
    mat = np.full((len(METHOD_ORDER), len(cohorts_all)), np.nan)
    ci_pos = np.zeros_like(mat, dtype=bool)
    ci_const = np.zeros_like(mat, dtype=bool)

    for i, m in enumerate(METHOD_ORDER):
        for j, ds in enumerate(cohorts_all):
            r = t2_map.get((ds, m))
            if r and r["row.skill"] not in ("", "—"):
                val = float(r["row.skill"])
                mat[i, j] = val
                ci = parse_ci(r["row.skill_ci95"])
                if ci and ci[0] > 0:
                    ci_pos[i, j] = True
                rc = t2b_const.get((ds, m))
                if rc:
                    cic = parse_ci(rc["minus_constant_ci95"])
                    if cic and cic[0] > 0:
                        ci_const[i, j] = True
                prov.append({
                    "panel": "a", "series": "skill_heatmap", "item": f"{ds}:{m}",
                    "value": f"{val:.4f}", "ci_or_extra": r["row.skill_ci95"],
                    "source": "results/benchmark/confirm/tables/T2.tsv",
                })

    # Post hoc runs with an 8-hour limit fill tiles the protocol left empty; they are coloured on the same
    # scale, framed, and stay outside every count printed in the panel title.
    proto = mat.copy()
    post = post_hoc_runs()
    is_post = np.zeros_like(mat, dtype=bool)
    for i, m in enumerate(METHOD_ORDER):
        for j, ds in enumerate(cohorts_all):
            r = post.get(f"{ds}_12000_{m}")
            got = post_hoc_skill(r) if (r and np.isnan(mat[i, j])) else None
            if got:
                mat[i, j], is_post[i, j] = got[0], True
                prov.append({"panel": "a", "series": "skill_heatmap_post_hoc", "item": f"{ds}:{m}",
                             "value": f"{got[0]:.4f}", "ci_or_extra": f"[{got[1][0]:.4f}, {got[1][1]:.4f}]",
                             "source": r["record"]})

    norm = TwoSlopeNorm(vmin=-2.5, vcenter=0.0, vmax=0.6)
    masked = np.ma.masked_invalid(mat)
    cmap = DIV_CMAP.copy()
    cmap.set_bad(color=WHITE)
    im = ax_a.imshow(np.clip(masked, -2.5, 0.6), cmap=cmap, norm=norm, aspect="auto", interpolation="nearest")
    ax_a.grid(False)

    tag = {"error": "error", "time limit": ">30m", "no estimate": "no est.", "memory limit": "OOM", "not run": "not run"}
    for i, m in enumerate(METHOD_ORDER):
        for j, ds in enumerate(cohorts_all):
            val = mat[i, j]
            if np.isnan(val):
                verdict = t2_map[(ds, m)]["verdict"] if (ds, m) in t2_map else "not run"
                cause = absent_cause(verdict)
                ax_a.add_patch(mpatches.Rectangle(
                    (j - 0.5, i - 0.5), 1, 1, facecolor=WHITE, edgecolor=GREY_LT,
                    linewidth=0.4, hatch="////" if cause == "not applicable" else None, zorder=2,
                ))
                pending = post.get(f"{ds}_12000_{m}")
                label = tag.get(cause, "")
                if pending and absent_cause(pending["verdict"]) == "time limit":
                    assert "28800 s" in pending["verdict"], pending["verdict"]
                    label = ">8 h"                # the post hoc run stopped at its 8-hour limit too
                if cause != "not applicable":     # failures and limits are named; hatching alone means by design
                    ax_a.text(j, i, label, ha="center", va="center", fontsize=FS_DENSE, color=GREY_DK, zorder=4)
                prov.append(absent_row("Fig. 2", "a", f"{ds}:{m}",
                                       verdict + (f"; post hoc run: {pending['verdict']}" if pending else ""),
                                       "results/benchmark/confirm/tables/T2.tsv"
                                       + (f"; {pending['record']}" if pending else "")))
            else:
                txt = (f"{val:+.2f}" if abs(val) < 9.95 else f"{val:.1f}").replace("-", "−")
                if ci_const[i, j] and j < 5:
                    txt += "**"
                elif ci_pos[i, j] and j < 5:
                    txt += "*"
                ax_a.text(j, i, txt, ha="center", va="center", fontsize=FS_DENSE, zorder=4)
                if is_post[i, j]:
                    ax_a.add_patch(mpatches.Rectangle((j - 0.40, i - 0.36), 0.80, 0.72, facecolor="none",
                                                      edgecolor=INK, linewidth=0.8, linestyle=(0, (2.0, 1.4)), zorder=5))

    ax_a.set_xticks(np.arange(len(cohorts_all)))
    ax_a.set_xticklabels([COHORT_TINY[c] for c in cohorts_all], fontsize=FS_DENSE)   # crowded column labels
    ax_a.set_yticks(np.arange(len(METHOD_ORDER)))
    ylabels = [f"• {METHOD_NAMES[m]}" if m in COMMON8 else f"  {METHOD_NAMES[m]}" for m in METHOD_ORDER]
    ax_a.set_yticklabels(ylabels)
    ax_a.set_xticks(np.arange(-0.5, len(cohorts_all), 1), minor=True)
    ax_a.set_yticks(np.arange(-0.5, len(METHOD_ORDER), 1), minor=True)
    ax_a.grid(which="minor", color=WHITE, linewidth=0.8, zorder=3)
    ax_a.tick_params(which="minor", length=0)
    ax_a.tick_params(which="major", length=0, pad=2.5)

    for xv in (4.5, 6.5):
        ax_a.axvline(xv, color=INK, linewidth=1.0, zorder=6)
    ax_a.axhline(7.5, color=INK, linewidth=0.8, linestyle="--", zorder=6)

    # Group banners above the heatmap columns
    banners = [
        (0, 4, "Eligible longitudinal cohorts (5)"),
        (5, 6, "Excluded (2)"),
        (7, 11, "Single harvest, tier 1b (5)"),
    ]
    for x0, x1, label in banners:
        ax_a.plot([x0 - 0.42, x1 + 0.42], [-0.66, -0.66], color=INK, linewidth=0.6, clip_on=False, zorder=7)
        ax_a.text((x0 + x1) / 2, -0.76, label, ha="center", va="bottom", fontsize=FS, clip_on=False, zorder=8)
    ax_a.set_xlim(-0.5, len(cohorts_all) - 0.5)          # the banner lines must not widen the limits
    ax_a.set_ylim(len(METHOD_ORDER) - 0.5, -0.5)

    # Header and colour bar
    elig = slice(0, 5)
    n_pairs = int(np.isfinite(proto[:, elig]).sum())          # protocol runs only; framed tiles are post hoc
    n_ci = int(ci_pos[:, elig].sum())
    n_const = int(ci_const[:, elig].sum())
    assert (n_pairs, n_ci, n_const) == (52, 11, 6), (n_pairs, n_ci, n_const)
    panel_tag(fig, 0.02, 0.145, "a",
              f"Skill at 12,000 cells: interval above zero in {n_ci} of {n_pairs} eligible method–cohort pairs, "
              f"above the clone constant in {n_const}")
    cb = fig.colorbar(im, cax=cax, orientation="vertical", ticks=[-2.5, -1.25, 0.0, 0.3, 0.6])
    cb.ax.set_yticklabels(["≤−2.5", "−1.25", "0", "+0.3", "+0.6"])
    cb.ax.tick_params(length=2.0, width=0.6, pad=1.5)
    cb.outline.set_linewidth(0.6)
    cax.set_title("Skill", fontsize=FS, pad=7, loc="left")

    for sp in ax_a.spines.values():
        sp.set_linewidth(0.6)
        sp.set_color(INK)

    # ── Panel b: Cohort medians across three method panels (absorbs Table 3!) ──
    ax_b = ax_at(fig, L_EDGE, BC_TOP, 2.50, BC_H)
    clean_ax(ax_b, grid_axis="x")
    ref_line(ax_b, x=0.0, ymin=yfrac(-1.24, 4.64, -0.40))

    y_pos = np.arange(len(elig5))[::-1]
    lbl_w = 0.86          # width of a value label, in data units of panel b
    for idx, ds in enumerate(elig5):
        row = med["datasets"][ds]
        y = y_pos[idx]
        c8_m = row["common_method_median"]
        c8_lo, c8_hi = row["common_method_clone_ci95"]
        av_m = row["matched_median"]
        av_lo, av_hi = row["median_clone_ci95"]
        hi90 = row["high_coverage_median"]
        out = outside[ds]["outside_snapshot_outcome_on_retained"]
        out_m = out["common_median"]
        out_lo, out_hi = out["common_ci95"]
        if ds == "C2":
            assert c8_m > 0
        else:
            assert max(c8_m, av_m, hi90, out_m) < 0, ds

        ax_b.plot([c8_lo, c8_hi], [y + 0.24, y + 0.24], color=INK, linewidth=1.8, zorder=5)
        ax_b.scatter([c8_m], [y + 0.24], color=INK, marker="D", s=msize("D", 30), edgecolors=WHITE,
                     linewidths=0.45, zorder=6)
        ax_b.plot([out_lo, out_hi], [y + 0.08, y + 0.08], color=INK, linewidth=0.9, zorder=3)
        ax_b.scatter([out_m], [y + 0.08], color=WHITE, edgecolors=INK, marker="D", s=msize("D", 24),
                     linewidths=0.9, zorder=4)
        ax_b.plot([av_lo, av_hi], [y - 0.08, y - 0.08], color=GREY, linewidth=1.2, zorder=3)
        ax_b.scatter([av_m], [y - 0.08], color=WHITE, edgecolors=GREY, s=22, linewidths=1.1, zorder=4)
        ax_b.scatter([hi90], [y - 0.24], color=GREY, marker="^", s=msize("^", 24), edgecolors=WHITE,
                     linewidths=0.45, zorder=4)

        lbl = f"{c8_m:+.3f} [{c8_lo:+.3f}, {c8_hi:+.3f}]".replace("-", "−")
        if c8_hi - lbl_w < -1.55:
            ax_b.text(c8_lo, y + 0.47, lbl, ha="left", va="center", fontsize=FS_DENSE)
        else:          # right end at the interval's end, kept clear of the zero line
            ax_b.text(min(c8_hi, -0.03), y + 0.47, lbl, ha="right", va="center", fontsize=FS_DENSE)
        prov.append({"panel": "b", "series": "common8_outside_snapshot_median", "item": ds,
                     "value": f"{out_m:.6f}", "ci_or_extra": f"[{out_lo:.6f}, {out_hi:.6f}]",
                     "source": "manuscript_benchmark/reviews/round4_2026_12_06/a1_outside_snapshot.json"})

        prov.append({"panel": "b", "series": "common8_median", "item": ds,
                     "value": f"{c8_m:.6f}", "ci_or_extra": f"[{c8_lo:.6f}, {c8_hi:.6f}]",
                     "source": "manuscript_benchmark/reviews/round3_2026_12_02/median_sensitivity.json"})
        prov.append({"panel": "b", "series": "all_available_median", "item": ds,
                     "value": f"{av_m:.6f}", "ci_or_extra": f"[{av_lo:.6f}, {av_hi:.6f}]",
                     "source": "manuscript_benchmark/reviews/round3_2026_12_02/median_sensitivity.json"})
        prov.append({"panel": "b", "series": "cov90_median", "item": ds,
                     "value": f"{hi90:.6f}", "ci_or_extra": f"n={row['high_coverage_n']}",
                     "source": "manuscript_benchmark/reviews/round3_2026_12_02/median_sensitivity.json"})

    ax_b.set_yticks(y_pos)
    ax_b.set_yticklabels([f"{COHORT_SHORT[d]}\n(n = {med['datasets'][d]['scored_clones']})" for d in elig5])
    ax_b.set_xlim(-1.58, 0.35)
    ax_b.set_ylim(-1.24, 4.64)       # bottom band holds the key
    ax_b.set_xlabel("Cohort median Brier skill (95% paired clone bootstrap)")
    leg_b = [
        Line2D([0], [0], color=INK, marker="D", ms=4.6, mfc=INK, mec=WHITE, mew=0.45, lw=1.8, label="Common eight"),
        Line2D([0], [0], color=INK, marker="D", ms=4.2, mfc=WHITE, mec=INK, mew=0.9, lw=0.9,
               label="Outside snapshot"),
        Line2D([0], [0], color=GREY, marker="o", ms=4.6, mfc=WHITE, mec=GREY, mew=1.1, lw=1.2, label="All available"),
        Line2D([0], [0], color="none", marker="^", ms=5.2, mfc=GREY, mec=WHITE, mew=0.45, label="≥90% coverage"),
    ]
    ax_b.legend(handles=leg_b, loc="lower left", ncol=2, borderaxespad=0.15, columnspacing=1.0)
    panel_tag(fig, 0.02, BC_TOP - 0.10, "b", "Median skill below zero in ≥4 of 5 cohorts in every panel")

    # ── Panel c: Reference comparators across the five eligible cohorts ──
    ax_c = ax_at(fig, 4.45, BC_TOP, 2.80, BC_H)
    clean_ax(ax_c, grid_axis="x")
    ref_line(ax_c, x=0.0, ymax=yfrac(-0.72, 5.55, 4.36))

    ref_specs = [
        ("reference trained on clones", "Cross-fitted kNN", INK, "s", True, +0.26),
        ("equal-training kNN", "Equal-training kNN", INK, "s", False, +0.13),
        ("clone-mean constant", "Clone-mean constant", GREY_DK, "D", True, 0.0),
        ("LineageOT (held-out clones)", "LineageOT", GREY_DK, "^", True, -0.13),
        ("undirected absorption", "Undirected absorption", GREY, "o", True, -0.26),
    ]
    for idx, ds in enumerate(elig5):
        y = y_pos[idx]
        for key in ("reference trained on clones", "equal-training kNN"):
            ci_ref = parse_ci(t2b_ref[(ds, key)]["skill_ci95"])
            assert ci_ref and ci_ref[0] > 0, (ds, key)
        for key, label, col, mk, filled, off in ref_specs:
            r = t2b_ref.get((ds, key))
            if not r or r["skill"] in ("", "—"):
                continue
            val = float(r["skill"])
            ci = parse_ci(r["skill_ci95"])
            if ci:
                ax_c.plot([max(ci[0], -1.2), min(ci[1], 0.98)], [y + off, y + off],
                          color=col, linewidth=1.0, zorder=3)
            if filled:
                ax_c.scatter([val], [y + off], color=col, marker=mk, s=msize(mk, 24),
                             edgecolors=WHITE, linewidths=0.45, zorder=4)
            else:
                ax_c.scatter([val], [y + off], color=WHITE, marker=mk, s=msize(mk, 22),
                             edgecolors=col, linewidths=0.9, zorder=4)
            prov.append({"panel": "c", "series": key, "item": ds,
                         "value": f"{val:.4f}", "ci_or_extra": r["skill_ci95"],
                         "source": "results/benchmark/beside/report/T2-beside.tsv"})
        rcent = t2b_ref.get((ds, "nearest centroid"))
        if rcent and rcent["skill"] not in ("", "—"):
            cv = float(rcent["skill"])
            if cv < -1.15:          # off scale to the left: the cross at the axis limit, an arrowhead, and the value
                ax_c.scatter([-1.13], [y - 0.54], color=GREY, marker="x", s=20, linewidths=1.0, zorder=4)
                ax_c.scatter([-1.185], [y - 0.54], color=GREY, marker="<", s=12, linewidths=0, zorder=4)
                ax_c.text(-1.09, y - 0.54, f"{cv:.2f}".replace("-", "−"),
                          fontsize=FS_DENSE, ha="left", va="center")
            else:
                ax_c.scatter([cv], [y - 0.42], color=GREY, marker="x", s=20, linewidths=1.0, zorder=4)
            prov.append({"panel": "c", "series": "nearest centroid", "item": ds,
                         "value": f"{cv:.4f}", "ci_or_extra": rcent["skill_ci95"],
                         "source": "results/benchmark/beside/report/T2-beside.tsv"})

    ax_c.set_yticks(y_pos)
    ax_c.set_yticklabels([COHORT_SHORT[d].split(" (")[0] for d in elig5])
    ax_c.set_xlim(-1.20, 0.98)
    ax_c.set_ylim(-0.72, 5.55)     # top band holds the key
    ax_c.set_xlabel("Comparator Brier skill (95% clone bootstrap)")
    leg_c = [
        Line2D([0], [0], color=col, marker=mk, ms=4.6 * math.sqrt(MARKER_SCALE[mk]), lw=1.0, label=lbl,
               mfc=col if filled else WHITE, mec=WHITE if filled else col, mew=0.45 if filled else 0.9)
        for _, lbl, col, mk, filled, _ in ref_specs
    ] + [Line2D([0], [0], color="none", marker="x", mec=GREY, ms=4.6, mew=1.0, label="Nearest centroid")]
    leg_c = [leg_c[k] for k in (0, 1, 5, 2, 3, 4)]       # columns of equal width: the long names share one
    ax_c.legend(handles=leg_c, loc="upper left", ncol=2, handlelength=1.1, handletextpad=0.3,
                columnspacing=0.7, borderaxespad=0.1)
    panel_tag(fig, 3.62, BC_TOP - 0.10, "c", "Clone-trained references exceed abundance on all five")

    save_figure(fig, "Fig2_accuracy_cap", prov)


# ═════════════════════════════════════════════════════════════════════════════
# FIGURE 3: Larger snapshots (up to 65k) & clone-held-out calibration
# ═════════════════════════════════════════════════════════════════════════════
def make_fig3() -> None:
    prov: list[dict[str, str]] = []
    s_sizes = load_tsv(REPORTED / "S-sizes.tsv")
    sm = json.loads((REVIEW / "size_medians.json").read_text())
    cal = json.loads((REVIEW / "calibration.json").read_text())

    size_panels = [                     # strip titles: cohort and snapshot size (cells, as in the panel title)
        ("C2", "49,116", "Cytokine 49,116"),
        ("C2", "65,075", "Cytokine 65,075"),
        ("C3", "49,116", "LSK 49,116"),
        ("C5", "47,893", "CREST 47,893"),
        ("C8", "24,885", "Cord blood 24,885"),
        ("C4", "49,116", "iEP 49,116"),          # post hoc snapshot: every value comes from a post hoc run
    ]
    s_map = {}
    for r in s_sizes:
        cnt = r["larger"].split("(")[1].split(" cells)")[0]
        s_map[(r["dataset"], cnt, r["entrant"])] = r
    post = post_hoc_runs()
    t2_skill = {(r["dataset"], r["entrant"]): r for r in load_tsv(TABLES / "T2.tsv") if r["minimum"] == "min2"}

    H = 6.50
    fig = new_figure(H)
    L_EDGE = 1.04                       # left edge of the panel-a strips
    A_TOP, A_ROW = 0.56, 0.16
    BC_TOP = 2.97
    BC_H = H - BC_TOP - 0.38

    # Header: panel title, then the key on its own line (open and filled points are named in the axis label)
    panel_tag(fig, 0.02, 0.145, "a", "Skill at 12,000 cells and in larger snapshots")
    leg_a = [
        Line2D([0], [0], color=BETTER, marker="o", mfc=BETTER, mec=WHITE, mew=0.45, ms=5.0, lw=1.5,
               label="Larger, higher"),
        Line2D([0], [0], color=WORSE, marker="o", mfc=WORSE, mec=WHITE, mew=0.45, ms=5.0, lw=1.5,
               label="Larger, lower"),
        Line2D([0], [0], color=GREY_DK, marker="D", mfc=GREY_DK, mec=WHITE, mew=0.45, ms=4.6, lw=1.1, ls=(0, (2, 1.2)),
               label="Post hoc run (8 h or 200 GiB)"),
        Line2D([0], [0], color="none", marker="o", mfc="none", mec=INK, ms=7.0, mew=0.8, label="Coverage < 50%"),
    ]
    fig.legend(handles=leg_a, loc="center left", bbox_to_anchor=(L_EDGE / FIG_W, 1 - 0.30 / H), ncol=4,
               handlelength=1.6, handletextpad=0.35, columnspacing=1.1, borderpad=0.0, borderaxespad=0.0)

    # ── Panel a: paired dumbbell columns ──
    n_strip = len(size_panels)
    strip_w = (7.27 - L_EDGE - (n_strip - 1) * 0.06) / n_strip
    y_m = np.arange(len(METHOD_ORDER))[::-1]
    xlims_a = {
        ("C2", "49,116"): (-0.95, 0.42),
        ("C2", "65,075"): (-0.95, 0.42),
        ("C3", "49,116"): (-3.15, 0.45),
        ("C5", "47,893"): (-3.45, 0.50),
        ("C8", "24,885"): (-1.75, 0.88),
        ("C4", "49,116"): (-2.40, 0.80),
    }
    xticks_a = {("C2", "49,116"): [-0.5, 0.0], ("C2", "65,075"): [-0.5, 0.0], ("C3", "49,116"): [-3, -2, -1, 0],
                ("C5", "47,893"): [-3, -2, -1, 0], ("C8", "24,885"): [-1, 0], ("C4", "49,116"): [-2, -1, 0]}

    for p_idx, (ds, cnt, title) in enumerate(size_panels):
        ax = ax_at(fig, L_EDGE + p_idx * (strip_w + 0.06), A_TOP, strip_w, A_ROW * len(METHOD_ORDER))
        clean_ax(ax, grid_axis="x")
        xlo, xhi = xlims_a[(ds, cnt)]
        ref_line(ax, x=0.0)
        cells = int(cnt.replace(",", ""))

        for m_idx, m in enumerate(METHOD_ORDER):
            y = y_m[m_idx]
            r = s_map.get((ds, cnt, m))
            fill = post.get(f"{ds}_{cells}_{m}")
            got_b = post_hoc_skill(fill, larger=True) if fill else None
            if not r and not fill:
                continue
            from_post = not r
            if not r:                   # a post hoc snapshot: both ends come from the post hoc record
                r = {"skill_L": "" if fill.get("skill_L") is None else str(fill["skill_L"]), "skill_larger": "",
                     "coverage_L": "", "coverage_larger": str(fill.get("coverage_larger", "")),
                     "verdict_larger": fill["verdict"], "larger_minus_L": ""}
            sk_l = float(r["skill_L"]) if r["skill_L"] not in ("", "—") else None
            sk_b = float(r["skill_larger"]) if r["skill_larger"] not in ("", "—") else None
            cov_l = float(r["coverage_L"]) if r["coverage_L"] not in ("", "—") else 1.0
            cov_b = float(r["coverage_larger"]) if r["coverage_larger"] not in ("", "—") else 1.0
            verdict = r.get("verdict_larger", "")
            post_b = sk_b is None and got_b is not None
            post_l = False
            if post_b:
                sk_b = got_b[0]
                if sk_l is None:        # the 12,000-cell end is post hoc too (CREST Slingshot)
                    got_l = post_hoc_skill(post.get(f"{ds}_12000_{m}") or {})
                    if got_l:
                        sk_l, post_l = got_l[0], True
                    elif fill.get("skill_L") is not None:
                        sk_l = float(fill["skill_L"])
                elif fill.get("skill_L") is not None:
                    assert abs(float(fill["skill_L"]) - sk_l) < 6e-3, (ds, cnt, m, fill["skill_L"], sk_l)   # S-sizes.tsv prints 2-3 decimals
                    sk_l = float(fill["skill_L"])
                prov.append({"panel": "a", "series": f"{ds}_{cnt}_post_hoc", "item": m,
                             "value": f"{sk_l:.4f}->{sk_b:.4f}", "ci_or_extra": f"[{got_b[1][0]:.4f}, {got_b[1][1]:.4f}]",
                             "source": fill["record"]})

            if sk_l is not None and sk_b is not None:
                c_seg = GREY_DK if abs(sk_b - sk_l) < 5e-4 else (BETTER if sk_b > sk_l else WORSE)
                x1 = max(sk_l, xlo + 0.03 * (xhi - xlo))
                x2 = max(sk_b, xlo + 0.03 * (xhi - xlo))
                ax.plot([x1, x2], [y, y], color=c_seg, linewidth=1.5 if not post_b else 1.1,
                        linestyle="-" if not post_b else (0, (2, 1.2)), zorder=3)
                if post_l:
                    ax.scatter([x1], [y], color=WHITE, edgecolors=INK, marker="D", s=msize("D", 20), linewidths=0.9, zorder=4)
                else:
                    ax.scatter([x1], [y], color=WHITE, edgecolors=INK, s=20, linewidths=0.9, zorder=4)
                if post_b:
                    ax.scatter([x2], [y], color=c_seg, edgecolors=WHITE, marker="D", s=msize("D", 30), linewidths=0.45, zorder=5)
                else:
                    ax.scatter([x2], [y], color=c_seg, edgecolors=WHITE, s=26, linewidths=0.45, zorder=5)
                if cov_l < 0.5:
                    ax.scatter([x1], [y], facecolors="none", edgecolors=INK, s=64, linewidths=0.8, zorder=6)
                if cov_b < 0.5:
                    ax.scatter([x2], [y], facecolors="none", edgecolors=INK, s=64, linewidths=0.8, zorder=6)
                if sk_b < xlo:          # off-scale value printed beside the 12,000-cell point
                    ax.text(x1 + 0.06 * (xhi - xlo), y, f"← {sk_b:.2f}".replace("-", "−"),
                            fontsize=FS_DENSE, ha="left", va="center")
                if not post_b:
                    prov.append({"panel": "a", "series": f"{ds}_{cnt}", "item": m,
                                 "value": f"{sk_l:.4f}->{sk_b:.4f}", "ci_or_extra": f"delta={r['larger_minus_L']}",
                                 "source": "results/benchmark/beside/report/S-sizes.tsv"})
            else:
                if sk_l is None and (ds, m) in t2_skill and t2_skill[(ds, m)]["row.skill"] not in ("", "—"):
                    sk_l = float(t2_skill[(ds, m)]["row.skill"])       # 12,000-cell value of a post hoc snapshot
                prov.append(absent_row("Fig. 3", "a", f"{ds}_{cnt}:{m}",
                                       (verdict or "not run") + (f"; post hoc run: {fill['verdict']}" if fill and not from_post else ""),
                                       "; ".join(([] if from_post else ["results/benchmark/beside/report/S-sizes.tsv"])
                                                 + ([fill["record"]] if fill else []))))
                if sk_l is not None:
                    ax.scatter([max(sk_l, xlo + 0.04 * (xhi - xlo))], [y],
                               color=WHITE, edgecolors=GREY, s=20, linewidths=0.9, zorder=4)
                if "memory" in verdict or "OOM" in verdict:
                    tag = "× OOM"
                elif "30 min" in verdict:
                    tag = "× >30m"
                elif "time limit" in verdict:
                    assert "20952 s" in verdict, verdict          # the server's 5.8-hour limit
                    tag = "× >5.8h"
                elif "not started" in verdict:
                    tag = "× not run"
                else:
                    tag = "× no est."
                if sk_l is None or (xhi - sk_l) < 0.36 * (xhi - xlo):
                    tx, ha_tag = xlo + 0.04 * (xhi - xlo), "left"
                else:
                    tx, ha_tag = xhi - 0.03 * (xhi - xlo), "right"
                ax.text(tx, y, tag, fontsize=FS_DENSE, ha=ha_tag, va="center", zorder=6,
                        bbox=dict(facecolor=WHITE, edgecolor="none", pad=0.3))

        ax.axhline(2.5, color=GREY_LT, linewidth=0.6, linestyle=":")
        ax.set_xlim(xlo, xhi)
        ax.set_xticks(xticks_a[(ds, cnt)])
        ax.set_ylim(-0.6, len(METHOD_ORDER) - 0.4)
        ax.set_yticks(y_m)
        if p_idx == 0:
            ax.set_yticklabels([f"• {METHOD_NAMES[m]}" if m in COMMON8 else f"  {METHOD_NAMES[m]}"
                                for m in METHOD_ORDER])
        else:
            ax.set_yticklabels([])
        ax.set_title(title, fontsize=FS, pad=3)
    fig_text(fig, (L_EDGE + 7.27) / 2, A_TOP + A_ROW * len(METHOD_ORDER) + 0.38,
             "Brier skill (open, 12,000 cells; filled, larger snapshot)", ha="center", fontsize=FS_LABEL)

    # ── Panel b: eight-method median rank bounds (protocol runs; post hoc fills as a second, labelled set) ──
    B_LEFT = 1.13
    YB = (-1.95, 5.42)
    ax_b = ax_at(fig, B_LEFT, BC_TOP, 2.30, BC_H)
    clean_ax(ax_b, grid_axis="x")
    ref_line(ax_b, x=0.0, ymin=yfrac(*YB, -0.46))

    def rank_bounds8(points: list[float]) -> tuple[float | None, float | None]:
        miss = 8 - len(points)
        ends = [median(list(points) + [tail] * miss) for tail in (-math.inf, math.inf)]
        return tuple(e if math.isfinite(e) else None for e in ends)

    sm_map = {(r["dataset"], r["cells"]): r for r in sm["comparisons"]}
    rows_b = [("C2", 49116, "Cytokine"), ("C2", 65075, "Cytokine"), ("C3", 49116, "CellTag LSK"),
              ("C5", 47893, "CREST"), ("C8", 24885, "Cord blood"), ("C4", 49116, "CellTag iEP")]
    yb = np.arange(len(rows_b))[::-1]
    labels_b = []
    for idx, (ds, cells, name) in enumerate(rows_b):
        y = yb[idx]
        cnt = f"{cells:,}"
        proto_pts, post_pts = {}, {}
        r = sm_map.get((ds, cells))
        size_rec = json.loads((ROOT / r["source"]).read_text())["entrants"] if r else {}    # full precision
        for m in sorted(COMMON8):
            e = size_rec.get(m) or {}
            if e.get("skill_larger") is not None and e.get("skill_L") is not None:
                proto_pts[m] = (float(e["skill_L"]), float(e["skill_larger"]))
                continue
            fill = post.get(f"{ds}_{cells}_{m}")
            got = post_hoc_skill(fill, larger=True) if fill else None
            if got and fill.get("skill_L") is not None:
                post_pts[m] = (float(fill["skill_L"]), got[0])
        r = sm_map.get((ds, cells))
        if r:
            assert sorted(proto_pts) == sorted(r["paired_methods"]), (ds, cells)
            lo, hi = r["larger_eight_rank_bounds"]
            u95 = r["upper_rank_bound_clone_u95"]
            pm_cap, pm_lrg = r["paired_median_capped"], r["paired_median_larger"]
            if lo is not None and hi is not None:
                ax_b.barh(y, hi - lo, left=lo, height=0.30, color=GREY_LT, edgecolor=GREY_DK, linewidth=0.8, zorder=2)
                ax_b.plot([lo, hi], [y, y], color=GREY_DK, linewidth=2.0, zorder=3)
                ax_b.scatter([pm_cap], [y], color=WHITE, edgecolors=INK, s=22, linewidths=0.9, zorder=5)
                ax_b.scatter([pm_lrg], [y], color=INK, edgecolors=WHITE, s=26, linewidths=0.45, zorder=6)
                if u95 is not None:
                    ax_b.plot([u95, u95], [y - 0.19, y + 0.19], color=INK, linewidth=1.5, zorder=7)
                    ax_b.scatter([u95], [y + 0.19], color=INK, marker="v", s=16, linewidths=0, zorder=7)
                    if r["n_paired"] == 8:     # no bounds bar: the note sits on the row, left of the points
                        txt = f"median {pm_lrg:+.3f};\n95% limit {u95:+.3f}".replace("-", "−")
                        ax_b.text(min(pm_cap, pm_lrg) - 0.08, y, txt, ha="right", va="center", fontsize=FS_DENSE,
                                  linespacing=1.1)
                    elif ds == "C2":           # a short bar near zero: the note sits on the row, left of the bar
                        txt = f"bounds {lo:+.3f} to {hi:+.3f};\n95% limit {u95:+.3f}".replace("-", "−")
                        ax_b.text(min(lo, pm_cap, pm_lrg) - 0.08, y, txt, ha="right", va="center", fontsize=FS_DENSE,
                                  linespacing=1.1)
                    else:                      # a long bar: the note sits above it, from its left end
                        txt = f"upper bound {hi:+.3f};\n95% limit {u95:+.3f}".replace("-", "−")
                        ax_b.text(lo, y + 0.19, txt, ha="left", va="bottom", fontsize=FS_DENSE, linespacing=1.1)
            else:
                ax_b.annotate("", xy=(0.24, y), xytext=(-2.25, y),
                              arrowprops=dict(arrowstyle="<->", color=GREY, lw=1.0, ls="--"), zorder=2)
                ax_b.scatter([pm_cap], [y], color=WHITE, edgecolors=INK, s=22, linewidths=0.9, zorder=5)
                ax_b.scatter([pm_lrg], [y], color=INK, edgecolors=WHITE, s=26, linewidths=0.45, zorder=6)
                ax_b.text(-1.15, y + 0.30, f"not bounded: {8 - r['n_paired']} of 8 methods missing",
                          ha="center", va="center", fontsize=FS_DENSE)
            prov.append({"panel": "b", "series": "rank_bounds_8", "item": f"{ds}_{cells}",
                         "value": f"[{lo}, {hi}]", "ci_or_extra": f"u95={u95}; paired={pm_cap:.4f}->{pm_lrg:.4f}",
                         "source": "manuscript_benchmark/reviews/round3_2026_12_02/size_medians.json"})
        label = f"{name} {cells / 1000:.1f}k\n"
        if post_pts:                   # the post hoc set: protocol runs plus post hoc fills, below the row
            pts = {**proto_pts, **post_pts}
            plo, phi = rank_bounds8([v[1] for v in pts.values()])
            p_cap, p_lrg = median(v[0] for v in pts.values()), median(v[1] for v in pts.values())
            yp = y - 0.30 if r else y
            if plo is not None and phi is not None:
                ax_b.plot([plo, phi], [yp, yp], color=INK, linewidth=1.0, zorder=4)
                ax_b.scatter([plo, phi], [yp, yp], marker="|", color=INK, s=22, linewidths=1.0, zorder=4)
            ax_b.scatter([p_cap], [yp], marker="D", color=WHITE, edgecolors=INK, s=msize("D", 20), linewidths=0.9, zorder=5)
            ax_b.scatter([p_lrg], [yp], marker="D", color=INK, edgecolors=WHITE, s=msize("D", 24), linewidths=0.45, zorder=6)
            label += (f"({len(proto_pts)}/8; post hoc {len(pts)}/8)" if r else f"(post hoc {len(pts)}/8)")
            prov.append({"panel": "b", "series": "rank_bounds_8_post_hoc", "item": f"{ds}_{cells}",
                         "value": f"[{plo}, {phi}]", "ci_or_extra": f"paired={p_cap:.4f}->{p_lrg:.4f}; "
                         f"methods={','.join(sorted(pts))}; post hoc={','.join(sorted(post_pts))}",
                         "source": (r["source"] + " + " if r else "") + "results/benchmark/beside/round7/fills"})
        else:
            label += f"({len(proto_pts)}/8 scored)"
        labels_b.append(label)

    ax_b.set_yticks(yb)
    ax_b.set_yticklabels(labels_b)
    ax_b.set_xlim(-2.25, 0.25)
    ax_b.set_ylim(*YB)             # bottom band holds the key
    ax_b.spines["left"].set_bounds(-0.55, YB[1])
    ax_b.set_xlabel("Common-eight median Brier skill, larger snapshot")
    leg_b = [
        mpatches.Patch(facecolor=GREY_LT, edgecolor=GREY_DK, linewidth=0.8, label="Rank bounds"),
        Line2D([0], [0], color=INK, marker="v", ms=4.2, lw=1.5, label="95% limit of upper bound"),
        Line2D([0], [0], color="none", marker="o", mfc=WHITE, mec=INK, mew=0.9, ms=4.6,
               label="Paired median, 12,000 cells"),
        Line2D([0], [0], color="none", marker="o", mfc=INK, mec=WHITE, mew=0.45, ms=5.0, label="Paired median, larger"),
        Line2D([0], [0], color=INK, marker="|", ms=5, lw=1.0, label="Post hoc bounds"),
        Line2D([0], [0], color="none", marker="D", mfc=INK, mec=WHITE, mew=0.45, ms=4.6, label="Post hoc medians"),
    ]
    # the key spans the band under the rows, label column included
    ax_b.legend(handles=[leg_b[k] for k in (0, 2, 4, 1, 3, 5)], loc="lower left",
                bbox_to_anchor=((0.02 - B_LEFT) / 2.30, 0.0), ncol=2,
                handlelength=1.2, handletextpad=0.35, columnspacing=0.8, borderaxespad=0.1)
    for ds_chk, cells_chk in (("C3", 49116), ("C5", 47893), ("C8", 24885)):
        r_chk = sm_map[(ds_chk, cells_chk)]
        assert r_chk["larger_eight_rank_bounds"][1] < 0 and r_chk["upper_rank_bound_clone_u95"] < 0, ds_chk
    panel_tag(fig, 0.02, BC_TOP - 0.10, "b", "Upper bound below zero on LSK, CREST and cord blood")

    # ── Panel c: Within-cohort clone-held-out calibration (Table S11) ──
    C_LEFT, C_RIGHT = 4.42, 6.35
    ax_c = ax_at(fig, C_LEFT, BC_TOP, C_RIGHT - C_LEFT, BC_H)
    clean_ax(ax_c, grid_axis="x")
    ax_c.set_xscale("symlog", linthresh=0.002, linscale=0.55)
    ref_line(ax_c, x=0.0, ymax=yfrac(-0.55, 5.12, 4.36))

    elig5 = ["C2", "C3", "C4", "C5", "C8"]
    yc = np.arange(len(elig5))[::-1]
    rng = np.random.default_rng(7)

    for idx, ds in enumerate(elig5):
        drow = cal["datasets"][ds]
        y = yc[idx]
        for m in METHOD_ORDER:
            mv = drow["methods"].get(m)
            if not mv or not mv.get("evaluated"):
                continue
            g = mv["gain_over_constant"]
            jit = float(rng.uniform(-0.18, 0.18))
            if g > 1e-12:
                if mv.get("positive_in_all_21"):
                    ax_c.scatter([g], [y + jit], color=BETTER, edgecolors=WHITE, s=24, linewidths=0.45, zorder=5)
                    cat = "improved_all21"
                else:
                    ax_c.scatter([g], [y + jit], color=WHITE, edgecolors=BETTER, s=22, linewidths=1.0, zorder=4)
                    cat = "improved_seed0"
            elif abs(g) <= 1e-12:
                ax_c.scatter([0.0], [y + jit], color=GREY, marker="D", edgecolors=WHITE, s=msize("D", 24),
                             linewidths=0.45, zorder=4)
                cat = "tied"
            else:
                ax_c.scatter([g], [y + jit], color=WORSE, marker="X", edgecolors=WHITE, s=30, linewidths=0.45,
                             zorder=5)
                cat = "worse"
            prov.append({"panel": "c", "series": cat, "item": f"{ds}:{m}",
                         "value": f"{g:.6f}", "ci_or_extra": f"all21={mv.get('positive_in_all_21')}",
                         "source": "manuscript_benchmark/reviews/round3_2026_12_02/calibration.json"})

        med_g = drow["median_gain_over_constant"]
        ax_c.plot([med_g, med_g], [y - 0.30, y + 0.30], color=INK, linewidth=1.6, zorder=6)
        n_pos = drow["gain_over_constant_positive"]
        n_ev = drow["n_evaluated"]
        n_21 = drow["positive_in_all_21"]
        med_txt = f"{med_g:.5f}" if med_g < 0.001 else f"{med_g:.4f}"
        ax_c.text(1.02, y, f"{n_pos} of {n_ev} gain\nmedian +{med_txt}", transform=ax_c.get_yaxis_transform(),
                  ha="left", va="center", fontsize=FS_DENSE, linespacing=1.1)

    ax_c.set_yticks(yc)
    ax_c.set_yticklabels([COHORT_SHORT[d].split(" (")[0] for d in elig5])
    ax_c.set_xlim(-0.012, 0.35)
    ax_c.set_xticks([-0.01, -0.002, 0.0, 0.002, 0.01, 0.1])
    ax_c.set_xticklabels(["−0.01", "", "0", "", "+0.01", "+0.1"])
    ax_c.set_ylim(-0.55, 5.12)     # top band holds the key
    ax_c.set_xlabel("Raw Brier gain over clone-mean constant (symlog)")
    leg_c = [
        Line2D([0], [0], color="none", marker="o", mfc=BETTER, mec=WHITE, mew=0.45, ms=5.0, label="Gain, all 21 (33)"),
        Line2D([0], [0], color="none", marker="o", mfc=WHITE, mec=BETTER, ms=4.6, mew=1.0, label="Gain, seed 0 (6)"),
        Line2D([0], [0], color="none", marker="D", mfc=GREY, mec=WHITE, mew=0.45, ms=4.4, label="Tied (8)"),
        Line2D([0], [0], color="none", marker="X", mfc=WORSE, mec=WHITE, mew=0.45, ms=5.4, label="Worse (5)"),
    ]
    ax_c.legend(handles=leg_c, loc="upper left", ncol=2, handlelength=1.0, columnspacing=0.8, borderaxespad=0.1)
    n_gain = sum(cal["datasets"][d]["gain_over_constant_positive"] for d in elig5)
    n_raw = sum(cal["datasets"][d]["gain_over_original_positive"] for d in elig5)
    n_all = sum(cal["datasets"][d]["n_evaluated"] for d in elig5)
    assert (n_gain, n_raw, n_all) == (39, 50, 52), (n_gain, n_raw, n_all)
    panel_tag(fig, 3.66, BC_TOP - 0.10, "c", f"Recalibration beats the clone constant in {n_gain} of {n_all}")

    save_figure(fig, "Fig3_scaling_calibration", prov)


# ═════════════════════════════════════════════════════════════════════════════
# FIGURE 4: Embedding stability and perturbation budget (F2 + F2b + T5 budget)
# ═════════════════════════════════════════════════════════════════════════════
def make_fig4() -> None:
    prov: list[dict[str, str]] = []
    dec = json.loads((BENCH / "confirm/decision.json").read_text())["without_watermelon"]
    c1 = dec["claim1"]
    f2_prov = load_tsv(BENCH / "confirm/figures/F2.provenance.tsv")
    f2b_prov = load_tsv(REPORTED / "F2b.provenance.tsv")
    t5 = load_tsv(TABLES / "T5.tsv")

    H = 5.72
    fig = new_figure(H)
    R1_TOP, R1_BOT = 0.25, 2.29         # panel a top and the shared bottom of row 1
    B_TOP = 0.42                        # panel b's title takes two lines
    R2_TOP = 2.95
    R2_H = H - R2_TOP - 0.37

    # ── Panel a: Mean log ratio L (2D UMAP, 3D UMAP, 2D PCA vs 50 PCs) ──
    ax_a = ax_at(fig, 0.55, R1_TOP, 3.37, R1_BOT - R1_TOP)
    clean_ax(ax_a, grid_axis="y")
    elig7 = ["C2", "C3", "C4", "C8", "T1", "T4", "T5"]
    x_pos = np.arange(len(elig7))
    ref_line(ax_a, y=0.0)

    mu_L = c1["across"]["t_test"]["mu"]
    lo_L, hi_L = c1["across"]["t_test"]["ci95"]
    ax_a.axhspan(lo_L, hi_L, color=GREY_LT, alpha=0.35, linewidth=0, zorder=0)
    ax_a.axhline(mu_L, color=INK, linestyle=":", linewidth=0.9, zorder=1)

    u3_map = {r["item"]: float(r["y"]) for r in f2_prov if r["series"] == "3-D UMAP" and r["y"] not in ("", "None")}
    pca2_L = {r["item"]: float(r["y"]) for r in f2b_prov if r["panel"] == "a" and r["series"] == "2-D PCA (beside)" and r["kind"] == "point"}
    pca2_draws = defaultdict(list)
    for r in f2b_prov:
        if r["panel"] == "a" and r["series"] == "2-D PCA (beside)" and r["kind"] == "draw" and r["y"] not in ("", "None"):
            pca2_draws[r["item"].split()[0]].append(float(r["y"]))

    rng = np.random.default_rng(11)
    for i, ds in enumerate(elig7):
        drec = c1["datasets"][ds]
        draws = [v for v in drec["per_draw"] if v is not None]
        L_val = drec["L"]
        jit = rng.uniform(-0.10, 0.10, size=len(draws))
        ax_a.scatter(np.full(len(draws), i - 0.15) + jit, draws, color=GREY, alpha=0.55, s=9, linewidths=0, zorder=2)
        ax_a.scatter([i - 0.15], [L_val], color=INK, edgecolors=WHITE, s=34, linewidths=0.5, zorder=5)
        prov.append({"panel": "a", "series": "2D_UMAP_L", "item": ds, "value": f"{L_val:.5f}",
                     "ci_or_extra": f"n_draws={len(draws)}", "source": "results/benchmark/confirm/decision.json"})

        if ds in u3_map:
            ax_a.scatter([i], [u3_map[ds]], color=GREY, marker="s", edgecolors=WHITE, s=msize("s", 32),
                         linewidths=0.5, zorder=5)
            prov.append({"panel": "a", "series": "3D_UMAP_L", "item": ds, "value": f"{u3_map[ds]:.5f}",
                         "ci_or_extra": "", "source": "results/benchmark/confirm/figures/F2.provenance.tsv"})

        if ds in pca2_L:
            pdraws = pca2_draws[ds]
            pjit = rng.uniform(-0.08, 0.08, size=len(pdraws))
            ax_a.scatter(np.full(len(pdraws), i + 0.18) + pjit, pdraws, color=GREY, alpha=0.55, s=9, linewidths=0,
                         zorder=2)
            if ds == "C8":
                ax_a.scatter([i + 0.18], [pca2_L[ds]], color=WHITE, edgecolors=GREY_DK, marker="D", s=msize("D", 32),
                             linewidths=1.0, zorder=5)
                ax_a.text(i + 0.18, pca2_L[ds] - 0.17, "open: two\nmethods", ha="center", va="top",
                          fontsize=FS_DENSE, linespacing=1.05)
            else:
                ax_a.scatter([i + 0.18], [pca2_L[ds]], color=GREY_DK, edgecolors=WHITE, marker="D",
                             s=msize("D", 34), linewidths=0.5, zorder=5)
            prov.append({"panel": "a", "series": "2D_PCA_L", "item": ds, "value": f"{pca2_L[ds]:.5f}",
                         "ci_or_extra": "2 methods only" if ds == "C8" else "eligible",
                         "source": "results/benchmark/beside/report/F2b.provenance.tsv"})

    ax_a.set_xticks(x_pos)
    ax_a.set_xticklabels([COHORT_TINY[d] for d in elig7])
    ax_a.set_ylabel("Mean log ratio of scaled change, $L$")
    ax_a.set_ylim(-1.66, 3.02)          # every subsample shown (C8 reaches 2.50); the key sits top left
    ax_a.set_yticks([-1.0, -0.5, 0.0, 0.5, 1.0, 1.5, 2.0, 2.5])
    ax_a.set_xlim(-0.55, len(elig7) - 0.45)
    p_claims = [c1["across"]["p_supported"],
                1.0 if dec["claim2"]["across"]["p_supported"] is None else dec["claim2"]["across"]["p_supported"],
                dec["claim3"]["verdict"]["p_supported"]]
    order_p = sorted(range(3), key=lambda k: p_claims[k])
    holm, run_max = [0.0] * 3, 0.0
    for rank_p, k in enumerate(order_p):
        run_max = max(run_max, min(1.0, (3 - rank_p) * p_claims[k]))
        holm[k] = run_max
    h_exp = math.floor(math.log10(holm[0]))
    h_man = holm[0] / 10 ** h_exp
    assert all(v > 0 for v in [c1["datasets"][d]["L"] for d in elig7])
    assert max(pca2_L.values()) < 0.15
    ax_a.text(0.99, 0.025,
              f"mean $L$ = {mu_L:.2f} ({lo_L:.2f} to {hi_L:.2f}), {math.exp(mu_L):.1f}-fold\n"
              f"Holm-adjusted $P$ = {h_man:.1f} $\\times$ $10^{{{h_exp}}}$",
              transform=ax_a.transAxes, ha="right", va="bottom", fontsize=FS, linespacing=1.15)
    leg_a = [
        Line2D([0], [0], color="none", marker="o", mfc=INK, mec=WHITE, mew=0.5, ms=5.4, label="2-D UMAP"),
        Line2D([0], [0], color="none", marker="s", mfc=GREY, mec=WHITE, mew=0.5, ms=5.0, label="3-D UMAP"),
        Line2D([0], [0], color="none", marker="D", mfc=GREY_DK, mec=WHITE, mew=0.5, ms=4.6, label="2-D PCA"),
    ]
    ax_a.legend(handles=leg_a, loc="upper left", ncol=2, handlelength=0.8, handletextpad=0.3, columnspacing=0.6,
                borderaxespad=0.15)
    panel_tag(fig, 0.02, 0.145, "a", "2-D UMAP enlarges the subsampling change; 2-D PCA does not")

    # ── Panel b: Paired method-draw ratios (4 eligible methods) ──
    ax_b = ax_at(fig, 4.82, B_TOP, 7.25 - 4.82, R1_BOT - B_TOP)
    clean_ax(ax_b, grid_axis="x")
    ax_b.set_xscale("log")
    ref_line(ax_b, x=1.0)
    b_medians = []

    c1_methods = ["statot", "cellrank", "palantir", "pba"]
    yb = np.arange(len(c1_methods))[::-1]
    for i, m in enumerate(c1_methods):
        vals = [float(r["y"]) for r in f2_prov
                if r["panel"] == f"ratio {m}" and r["series"] == "ratio" and r["y"] not in ("", "None")]
        y = yb[i]
        med_v = median(vals)
        q25, q75 = np.percentile(vals, [25, 75])
        clipped = [min(max(v, 0.08), 38.0) for v in vals]
        n_over = sum(v > 38.0 for v in vals)
        jit = rng.uniform(-0.18, 0.18, size=len(clipped))
        mk = METHOD_MARKERS[m]
        ax_b.scatter(clipped, np.full(len(clipped), y) + jit, color=METHOD_COLORS[m], marker=mk, alpha=0.5,
                     s=msize(mk, 11), linewidths=0, zorder=2)
        ax_b.plot([q25, min(q75, 38.0)], [y, y], color=INK, linewidth=2.0, zorder=4)
        ax_b.scatter([med_v], [y], color=WHITE, edgecolors=INK, s=32, linewidths=1.2, zorder=5)
        extra = f"; {n_over} above 38×" if n_over else ""
        b_medians.append(med_v)
        tx = {"palantir": 4.2, "pba": 2.4, "cellrank": 2.7}.get(m, med_v)
        ax_b.text(tx, y + 0.27, f"{med_v:.2f}× (n = {len(vals)}{extra})",
                  ha="center", va="bottom", fontsize=FS_DENSE, zorder=6)
        prov.append({"panel": "b", "series": "method_ratios", "item": m,
                     "value": f"{med_v:.4f}", "ci_or_extra": f"iqr=[{q25:.3f},{q75:.3f}]; n={len(vals)}",
                     "source": "results/benchmark/confirm/figures/F2.provenance.tsv"})

    ax_b.set_yticks(yb)
    ax_b.set_yticklabels([METHOD_NAMES[m] for m in c1_methods])
    ax_b.set_xlim(0.08, 48.0)
    ax_b.set_xticks([0.1, 0.5, 1, 2, 5, 10, 30])
    ax_b.set_xticklabels(["0.1×", "0.5×", "1×", "2×", "5×", "10×", "30×"])
    ax_b.xaxis.set_minor_formatter(mticker.NullFormatter())
    ax_b.set_ylim(-0.50, 3.62)
    ax_b.set_xlabel("Scaled-change ratio, 2-D UMAP / 50 PCs")
    assert min(b_medians) > 1.0
    panel_tag(fig, 4.14, 0.145, "b", "Ratio above 1 in all four methods:")
    fig_text(fig, 4.14 + 0.175, 0.145 + 0.155, f"medians {min(b_medians):.1f}× to {max(b_medians):.1f}×",
             fontsize=FS_TITLE)

    # ── Panel c: Simulation L (LineageSim / WF) + 10 vs 20 draws sensitivity ──
    ax_c = ax_at(fig, 0.55, R2_TOP, 2.95, R2_H)
    clean_ax(ax_c, grid_axis="y")
    ref_line(ax_c, y=0.0)

    ls_seeds = [float(r["y"]) for r in f2_prov if r["panel"] == "simulations lineagesim" and r["series"] == "seed" and r["y"] not in ("", "None")]
    ls_p = c1["simulations"]["lineagesim"]["p"]
    ls_p_exp = math.floor(math.log10(ls_p))
    ls_p_man = ls_p / 10 ** ls_p_exp
    wf_seeds = [float(r["y"]) for r in f2_prov if r["panel"] == "simulations wf" and r["series"] == "seed" and r["y"] not in ("", "None")]

    X_SIM = (0.0, 1.62)                   # x positions of the two simulators
    X_MORE = (2.92, 3.92, 4.92)           # x positions of the three 10-vs-20 datasets
    for x0, seeds, name, note, note_xy in [
        (X_SIM[0], ls_seeds, "LineageSim\n(24/30)",
         f"$L$ = {mean(ls_seeds):.2f}\n$P$ = {ls_p_man:.0f} $\\times$ $10^{{{ls_p_exp}}}$", ("left", "below")),
        (X_SIM[1], wf_seeds, "Wright–Fisher\n(5/10)", "5 of 10 seeds\ndefined (< 2/3)", ("center", "above")),
    ]:
        jit = rng.uniform(-0.14, 0.14, size=len(seeds))
        ax_c.scatter(np.full(len(seeds), x0) + jit, seeds, color=GREY, alpha=0.6, s=14, linewidths=0, zorder=3)
        ax_c.scatter([x0], [mean(seeds)], color=INK, edgecolors=WHITE, s=38, linewidth=0.5, zorder=5)
        ha_n, where = note_xy
        x_note = -0.52 if ha_n == "left" else x0
        if where == "above":
            ax_c.text(x_note, max(seeds) + 0.12, note, ha=ha_n, va="bottom", fontsize=FS_DENSE, linespacing=1.15)
        else:
            ax_c.text(x_note, min(seeds) - 0.14, note, ha=ha_n, va="top", fontsize=FS, linespacing=1.15)
        prov.append({"panel": "c", "series": "simulation_L", "item": name.split("\n")[0],
                     "value": f"{mean(seeds):.5f}", "ci_or_extra": f"n={len(seeds)}",
                     "source": "results/benchmark/confirm/figures/F2.provenance.tsv"})

    ax_c.axvline(2.30, color=GREY_LT, linewidth=0.8, linestyle="-")
    ax_c.text(0.81, 3.16, "Simulations", ha="center", va="top", fontsize=FS)
    ax_c.text(2.39, 3.16, "10 and 20 subsamples,\n2-D UMAP", ha="left", va="top", fontsize=FS, linespacing=1.1)

    more_ds = ["C4", "T4", "T5"]
    for j, ds in enumerate(more_ds):
        x = X_MORE[j]
        l10 = c1["datasets"][ds]["L"]
        mj = json.loads((BENCH / f"beside/claim1/scores/more_{ds}.json").read_text())["umap2"]["decision"]
        l20, n20 = mj["L"], mj["defined"]
        n10 = c1["datasets"][ds]["defined"]
        ax_c.plot([x - 0.14, x + 0.14], [l10, l20], color=GREY_DK, linewidth=1.0, zorder=3)
        ax_c.scatter([x - 0.14], [l10], color=WHITE, edgecolors=INK, s=28, linewidths=1.0, zorder=4)
        ax_c.scatter([x + 0.14], [l20], color=INK, edgecolors=WHITE, s=32, linewidths=0.5, zorder=5)
        assert l10 > 0 and l20 > 0
        note = f"{l10:.2f} → {l20:.2f}\nn = {n10} → {n20}"
        if j == 1:             # alternate above and below so neighbouring notes never meet
            ax_c.text(x, min(l10, l20) - 0.16, note, ha="center", va="top", fontsize=FS_DENSE, linespacing=1.15)
        else:
            ax_c.text(x, max(l10, l20) + 0.14, note, ha="center", va="bottom", fontsize=FS_DENSE, linespacing=1.15)
        prov.append({"panel": "c", "series": "draws_10_vs_20", "item": ds,
                     "value": f"{l10:.5f}->{l20:.5f}", "ci_or_extra": f"defined={n10}->{n20}",
                     "source": f"results/benchmark/beside/claim1/scores/more_{ds}.json"})

    ax_c.set_xticks([X_SIM[0], X_SIM[1], *X_MORE])
    ax_c.set_xticklabels(["LineageSim\n(24/30)", "Wright–Fisher\n(5/10)", "iEP\n(C4)", "Lung\n(T4)", "Ageing\n(T5)"])
    ax_c.set_xlim(-0.60, 5.36)
    ax_c.set_ylim(-0.62, 3.25)          # every seed shown (one Wright-Fisher seed at -0.42)
    ax_c.set_ylabel("Mean log ratio of scaled change, $L$")
    leg_c = [
        Line2D([0], [0], color="none", marker="o", mfc=WHITE, mec=INK, ms=4.8, mew=1.0, label="10 subsamples"),
        Line2D([0], [0], color="none", marker="o", mfc=INK, mec=WHITE, ms=5.2, mew=0.5, label="20 subsamples"),
    ]
    ax_c.legend(handles=leg_c, loc="lower right", bbox_to_anchor=(1.0, yfrac(-0.62, 3.25, 0.07)), ncol=1,
                handlelength=0.8, borderaxespad=0.3)
    panel_tag(fig, 0.02, R2_TOP - 0.10, "c", "$L$ stays positive in LineageSim and with 20 subsamples")

    # ── Panel d: Cross-perturbation instability budget (T5.tsv, eligible 5) ──
    ax_d = ax_at(fig, 5.25, R2_TOP, 2.0, R2_H)
    clean_ax(ax_d, grid_axis="x")
    elig5 = ("C2", "C3", "C4", "C5", "C8")
    p_data = []
    for src_key, nice_lbl in PERTURB_LABELS.items():
        vals = [float(r["median"]) for r in t5 if r["entrant"] == "all" and r["source"] == src_key and r["dataset"] in elig5 and r["median"] not in ("", "—")]
        p_data.append((src_key, nice_lbl, median(vals), vals))
    p_data.sort(key=lambda x: x[2])

    yd = np.arange(len(p_data))
    for idx, (src_key, nice_lbl, med_v, vals) in enumerate(p_data):
        ax_d.hlines(idx, 0, med_v, color=INK, linewidth=2.0, zorder=3)
        ax_d.scatter([med_v], [idx], color=INK, edgecolors=WHITE, s=32, linewidths=0.5, zorder=5)
        clipped_v = [min(v, 2.20) for v in vals]
        ax_d.scatter(clipped_v, np.full(len(vals), idx) + rng.uniform(-0.14, 0.14, len(vals)),
                     color=GREY, alpha=0.6, s=12, linewidths=0, zorder=2)
        ax_d.text(med_v + 0.05, idx + 0.20, f"{med_v:.2f}", va="bottom", ha="left", fontsize=FS_DENSE, zorder=6)
        prov.append({"panel": "d", "series": "perturbation_budget_elig5", "item": src_key,
                     "value": f"{med_v:.4f}", "ci_or_extra": f"cohorts={vals}",
                     "source": "results/benchmark/confirm/tables/T5.tsv"})

    ax_d.set_yticks(yd)
    ax_d.set_yticklabels([x[1] for x in p_data])
    ax_d.set_xlim(0.0, 2.25)
    ax_d.set_ylim(-0.5, len(p_data) - 0.3)
    ax_d.set_xlabel("Median scaled change, five eligible cohorts", loc="right")
    panel_tag(fig, 3.70, R2_TOP - 0.10, "d", "Scaled change under eight perturbations")

    save_figure(fig, "Fig4_embedding_stability", prov)


# ═════════════════════════════════════════════════════════════════════════════
# FIGURE 5: Abundance vs fate propensity & commitment timing (F4b + F3)
# ═════════════════════════════════════════════════════════════════════════════
def make_fig5() -> None:
    prov: list[dict[str, str]] = []
    dec = json.loads((BENCH / "confirm/decision.json").read_text())["without_watermelon"]
    so = json.loads((BENCH / "beside/round2/state_only/state_only.json").read_text())
    f4b = load_tsv(REPORTED / "F4b.provenance.tsv")
    f3 = load_tsv(BENCH / "confirm/figures/F3.provenance.tsv")

    H = 5.64
    fig = new_figure(H)
    R1_TOP, R1_H = 0.25, 2.15
    R2_TOP = 3.04
    R2_H = H - R2_TOP - 0.39
    L_EDGE = 0.86                     # left edge of panel c

    c3v = dec["claim3"]["verdict"]["per_family"]
    c3chk = dec["claim3"]["check"]["states"]
    snap7 = ["cellrank", "palantir", "pba", "fatecompass", "statot", "stemnet", "scrl"]

    # Direct labels: (dx, dy, ha) from each method's point, in data units.
    offsets_wf = {
        "stemnet": (0.05, -0.08, "left"),
        "cellrank": (-0.05, 0.06, "right"),
        "statot": (0.05, -0.07, "left"),
        "fatecompass": (0.06, 0.0, "left"),
        "pba": (0.06, 0.0, "left"),
        "palantir": (0.05, 0.0, "left"),
        "scrl": (-0.05, 0.0, "right"),
    }
    offsets_ls = {
        "cellrank": (-0.05, 0.0, "right"),
        "stemnet": (-0.04, 0.03, "right"),
        "scrl": (0.04, 0.04, "left"),
        "statot": (0.04, -0.03, "left"),
        "pba": (0.04, -0.02, "left"),
        "palantir": (0.0, 0.15, "center"),      # above the point: the key sits lower left
    }
    # References in dark grey with shapes no method uses: star, plus, cross.
    ref_defs = [
        ("reader of the truth (ridge on the base progenitors)", "ridge reader of true probability", "*", 72),
        ("state-only transfer reference", "state-only transfer model", "+", 48),
        ("reference trained on each member's own clones", "own-clone model", "x", 34),
    ]
    target_fill = dict(facecolor=GREY_LT, alpha=0.35, linewidth=0)

    for p_idx, (fam, title, offsets, xlim, ylim, left, width, tag_x, xticks) in enumerate([
        ("wf", "Wright–Fisher: no method in the target region", offsets_wf, (-0.12, 2.08), (-0.42, 1.95),
         0.64, 2.98, 0.02, [0.0, 0.5, 1.0, 1.5, 2.0]),
        ("lineagesim", "LineageSim: no method in the target region", offsets_ls, (-0.12, 1.62), (-0.25, 1.80),
         4.02, 3.16, 3.72, [0.0, 0.4, 0.8, 1.2, 1.6]),
    ]):
        ax = ax_at(fig, left, R1_TOP, width, R1_H)
        clean_ax(ax, grid_axis="both")
        ax.add_patch(mpatches.Rectangle((0.0, 0.5), 0.20, ylim[1] - 0.5, zorder=0.5, **target_fill))
        if p_idx == 0:
            ref_line(ax, x=0.2)
        else:                       # stops above the key in the lower-left corner
            ref_line(ax, x=0.2, ymin=yfrac(*ylim, 0.42))
        ref_line(ax, y=0.5)

        for m in snap7:
            rec = c3v[fam][m]
            if not rec.get("evaluable"):
                continue
            xb, yp = rec["mean_abs_R_B"], rec["mean_R_P"]
            assert not (xb <= 0.2 and yp >= 0.5), (fam, m)
            chk = c3chk[m]["state"]
            # filled: zero visibility bounded; open: inconclusive
            method_scatter(ax, m, [xb], [yp], s=46, filled=(chk == "bounded"), zorder=5)
            dx, dy, ha = offsets[m]
            ax.text(xb + dx, yp + dy, METHOD_NAMES[m], fontsize=FS, ha=ha, va="center", zorder=6)
            prov.append({"panel": "a" if p_idx == 0 else "b", "series": f"{fam}_method",
                         "item": m, "value": f"R_B={xb:.4f};R_P={yp:.4f}",
                         "ci_or_extra": f"zero_vis={chk}", "source": "results/benchmark/confirm/decision.json"})

        refs = so["families"][fam]["references"]
        for rkey, rlbl, rmk, rsz in ref_defs:
            rx, ry = refs[rkey]["mean_abs_R_B"], refs[rkey]["mean_R_P"]
            if rmk == "*":
                ax.scatter([rx], [ry], color=GREY_DK, marker=rmk, edgecolors=WHITE, s=rsz, linewidths=0.5, zorder=7)
            else:
                ax.scatter([rx], [ry], color=GREY_DK, marker=rmk, s=rsz, linewidths=1.4, zorder=7)
            prov.append({"panel": "a" if p_idx == 0 else "b", "series": f"{fam}_reference",
                         "item": rlbl, "value": f"R_B={rx:.4f};R_P={ry:.4f}", "ci_or_extra": "",
                         "source": "results/benchmark/beside/round2/state_only/state_only.json"})

        ax.set_xlim(*xlim)
        ax.set_ylim(*ylim)
        ax.set_xticks(xticks)
        ax.set_yticks([0.0, 0.5, 1.0, 1.5])
        ax.set_xlabel("Mean thinning response ($|R_B|$; ideal $\\leq 0.2$)")
        if p_idx == 0:
            ax.set_ylabel("Mean propensity response\n($R_P$; ideal $\\geq 0.5$)", linespacing=1.1)
            # longest entry on top, so the key clears PBA's point below its right end
            leg_a = [
                Line2D([0], [0], color="none", marker="o", mfc=WHITE, mec=INK, mew=1.0, ms=5.2,
                       label="zero visibility inconclusive (4)"),
                Line2D([0], [0], color="none", marker="o", mfc=INK, mec=WHITE, mew=0.45, ms=5.6,
                       label="zero visibility bounded (3)"),
                mpatches.Patch(label="target region", **target_fill),
            ]
            ax.legend(handles=leg_a, loc="upper left", handlelength=1.0, handletextpad=0.35, borderaxespad=0.1,
                      bbox_to_anchor=((0.24 - xlim[0]) / (xlim[1] - xlim[0]), 1.0))
        else:
            leg_b = [
                Line2D([0], [0], color="none", marker="*", mfc=GREY_DK, mec=WHITE, mew=0.5, ms=8.6,
                       label=ref_defs[0][1] + "\n($R_B$ = 0 by construction)"),
                Line2D([0], [0], color="none", marker="+", mec=GREY_DK, mew=1.4, ms=7.0, label=ref_defs[1][1]),
                Line2D([0], [0], color="none", marker="x", mec=GREY_DK, mew=1.4, ms=5.8, label=ref_defs[2][1]),
            ]
            ax.legend(handles=leg_b, loc="lower left", handlelength=1.0, handletextpad=0.35, borderaxespad=0.1)
        panel_tag(fig, tag_x, 0.145, "a" if p_idx == 0 else "b", title)

    # ── Panel c: Real-cohort end-population depletion response (R_B) ──
    ax_c = ax_at(fig, L_EDGE, R2_TOP, 3.62 - L_EDGE, R2_H)
    clean_ax(ax_c, grid_axis="x")
    ref_line(ax_c, x=0.0)
    ref_line(ax_c, x=1.0)
    ax_c.text(-0.08, 6.72, "ignores depletion (0)", fontsize=FS_DENSE, ha="right", va="center")
    ax_c.text(1.08, 6.72, "follows abundance (1)", fontsize=FS_DENSE, ha="left", va="center")

    real_rb = defaultdict(list)
    for r in f4b:
        if r["panel"] == "real" and r["series"] == "R_B" and r["y"] not in ("", "None"):
            m = r["item"].split()[0]
            real_rb[m].append((r["item"], float(r["y"])))

    yc = np.arange(len(snap7))[::-1]
    rng = np.random.default_rng(19)
    for idx, m in enumerate(snap7):
        y = yc[idx]
        items = real_rb[m]
        vals = [v for _, v in items]
        jit = rng.uniform(-0.14, 0.14, len(vals))
        method_scatter(ax_c, m, vals, np.full(len(vals), y) + jit, s=24, alpha=0.85, zorder=4)
        if vals:
            mv = mean(vals)
            ax_c.plot([mv, mv], [y - 0.28, y + 0.28], color=INK, linewidth=1.8, zorder=5)
            prov.append({"panel": "c", "series": "real_depletion_RB", "item": m,
                         "value": f"{mv:.4f}", "ci_or_extra": f"n={len(vals)}; vals={[round(v,3) for v in vals]}",
                         "source": "results/benchmark/beside/report/F4b.provenance.tsv"})

    ax_c.set_yticks(yc)
    ax_c.set_yticklabels([METHOD_NAMES[m] for m in snap7])
    ax_c.set_xlim(-3.3, 3.8)
    ax_c.set_ylim(-0.6, 7.05)
    ax_c.set_xlabel("Depletion response $R_B$ (dots, datasets; ticks, means)")
    panel_tag(fig, 0.02, R2_TOP - 0.10, "c", "Depletion response on real datasets")

    # ── Panel d: Commitment timing D and E (matched, native, 49k) ──
    D_LEFT = 5.12
    ax_d = ax_at(fig, D_LEFT, R2_TOP, 7.25 - D_LEFT, R2_H)
    clean_ax(ax_d, grid_axis="x")
    D_COL, E_COL = INK, GREY
    D_YLIM = (-0.55, 6.45)
    ref_line(ax_d, x=0.0, ymax=yfrac(*D_YLIM, 5.45))   # stops below the key

    f3_parsed: dict[tuple[str, str, str, str], float] = {}
    for r in f3:
        if r["panel"] in ("D", "E") and r["series"] != "definition" and r["y"] not in ("", "None"):
            f3_parsed[(r["panel"], r["series"], r["item"], r["kind"])] = float(r["y"])

    c2_cohorts = ["C2", "C3", "C4", "C5", "C8"]
    yd = np.arange(len(c2_cohorts) + 1)[::-1]

    for idx, ds in enumerate(c2_cohorts):
        y = yd[idx]
        is_elig = ds != "C8"
        for metric, off, col in (("D", +0.15, D_COL), ("E", -0.15, E_COL)):
            pt = f3_parsed.get((metric, "matched", ds, "point"))
            lo = f3_parsed.get((metric, "matched", ds, "interval low"))
            hi = f3_parsed.get((metric, "matched", ds, "interval high"))
            if pt is not None:
                if lo is not None and hi is not None:
                    ax_d.plot([lo, hi], [y + off, y + off], color=col, linewidth=1.2 if is_elig else 0.8, zorder=3)
                if is_elig:
                    ax_d.scatter([pt], [y + off], color=col, edgecolors=WHITE, s=32, linewidths=0.5, zorder=4)
                else:          # not eligible: open
                    ax_d.scatter([pt], [y + off], color=WHITE, edgecolors=col, s=28, linewidths=1.0, zorder=4)
                prov.append({"panel": "d", "series": f"timing_{metric}_matched", "item": ds,
                             "value": f"{pt:.4f}", "ci_or_extra": f"[{lo}, {hi}]",
                             "source": "results/benchmark/confirm/figures/F3.provenance.tsv"})
            nat = f3_parsed.get((metric, "native", ds, "point"))
            if nat is not None:
                ax_d.scatter([nat], [y + off], color=WHITE, edgecolors=col, marker="D", s=msize("D", 30),
                             linewidths=1.0, zorder=5)
            sz = f3_parsed.get((metric, "at 49,116 cells", ds, "point"))
            if sz is not None:
                ax_d.scatter([sz], [y + off], color=col, edgecolors=WHITE, marker="^", s=msize("^", 30),
                             linewidths=0.5, zorder=5)

    ax_d.axhline(0.5, color=GREY_LT, linewidth=0.6, zorder=1)
    for metric, off, col in (("D", +0.15, D_COL), ("E", -0.15, E_COL)):
        mt = dec["claim2"]["across"][metric]["t_test"]
        ax_d.plot(mt["ci95"], [0 + off, 0 + off], color=col, linewidth=2.0, zorder=4)
        ax_d.scatter([mt["mu"]], [0 + off], color=col, edgecolors=WHITE, marker="D", s=msize("D", 44),
                     linewidths=0.5, zorder=5)
        prov.append({"panel": "d", "series": f"timing_{metric}_mean4", "item": "mean_4elig",
                     "value": f"{mt['mu']:.4f}", "ci_or_extra": f"{mt['ci95']}",
                     "source": "results/benchmark/confirm/decision.json"})

    ax_d.set_yticks(yd)
    ax_d.set_yticklabels([COHORT_SHORT[d].split(" (")[0] + (" (not eligible)" if d == "C8" else "") for d in c2_cohorts]
                         + ["Mean, four eligible"])
    ax_d.set_xlim(-1.05, 1.55)
    ax_d.set_ylim(*D_YLIM)
    ax_d.set_xlabel("Timing statistic, $D$ (black) and $E$ (grey)", loc="right")
    leg_d = [
        Line2D([0], [0], color=D_COL, marker="o", ms=5.4, mec=WHITE, mew=0.5, lw=1.2, label="$D$, matched"),
        Line2D([0], [0], color=E_COL, marker="o", ms=5.4, mec=WHITE, mew=0.5, lw=1.2, label="$E$, matched"),
        Line2D([0], [0], color="none", marker="D", mfc=WHITE, mec=INK, mew=1.0, ms=4.6, label="native"),
        Line2D([0], [0], color="none", marker="^", mfc=INK, mec=WHITE, mew=0.5, ms=5.6, label="49,116 cells"),
    ]
    ax_d.legend(handles=leg_d, loc="upper left", ncol=2, handlelength=1.4, borderaxespad=0.1)
    for metric in ("D", "E"):
        lo_m, hi_m = dec["claim2"]["across"][metric]["t_test"]["ci95"]
        assert lo_m < 0 < hi_m, metric
    panel_tag(fig, 3.70, R2_TOP - 0.10, "d", "Timing means span zero; claim 2 unresolved")

    save_figure(fig, "Fig5_propensity_timing", prov)


# ═════════════════════════════════════════════════════════════════════════════
# FIGURE 6: Computational scalability & worked cytokine-medium example
# ═════════════════════════════════════════════════════════════════════════════
def make_fig6() -> None:
    prov: list[dict[str, str]] = []
    t13 = load_tsv(TABLES / "T13.tsv")

    def bin_cells(n: int) -> int:
        if 47000 <= n <= 50000:
            return 49116
        return n

    run_pts: dict[tuple[str, int], list[tuple[float, float, str, str]]] = defaultdict(list)
    for r in t13:
        if r["alone"] != "1" or not r["cells"].isdigit():
            continue
        m = r["entrant"]
        if m not in METHOD_NAMES:
            continue
        n = bin_cells(int(r["cells"]))
        sec = parse_elapsed_sec(r["elapsed"])
        gib = parse_mem_gib(r["scope_memory_peak"], r["max_rss_kb"])
        if sec is not None and gib is not None:
            run_pts[(m, n)].append((sec, gib, r["verdict"], r["dataset"]))

    ts_root = BENCH / "beside/truesize/runs"
    for ds_ts, n_ts in (("C8", 24885), ("C2", 65075)):
        for m in METHOD_ORDER:
            cand_dirs = [ts_root / ds_ts / m]
            if m == "cellrank" and (ts_root / ds_ts / "cellrank_remedy_direct/run_status.json").exists():
                cand_dirs.insert(0, ts_root / ds_ts / "cellrank_remedy_direct")
            for cd in cand_dirs:
                st = cd / "run_status.json"
                if not st.exists():
                    continue
                d = json.loads(st.read_text())
                verd = d.get("verdict", "")
                if verd.startswith("not started") or verd.startswith("stopped"):
                    continue
                sec = parse_elapsed_sec(d.get("elapsed", ""))
                gib = parse_mem_gib(d.get("scope_memory_peak"), d.get("max_rss_kb"))
                if sec is not None and gib is not None:
                    run_pts[(m, n_ts)].append((sec, gib, verd, ds_ts))
                    break

    H = 5.80
    fig = new_figure(H)
    R1_TOP, R1_H = 0.25, 2.30
    R2_TOP = 3.18
    R2_H = H - R2_TOP - 0.395
    L_EDGE = 0.72                       # shared left edge of panels a and c
    X_MIN, X_MAX = 9500, 195000         # snapshot sizes; the right end holds the method labels

    ax_t = ax_at(fig, L_EDGE, R1_TOP, 2.80, R1_H)
    ax_m = ax_at(fig, 4.20, R1_TOP, 3.02, R1_H)
    clean_ax(ax_t, grid_axis="y")
    clean_ax(ax_m, grid_axis="y")

    def dec_per_in(ax: plt.Axes) -> float:
        return math.log10(X_MAX / X_MIN) / (ax.get_position().width * FIG_W)

    for ax in (ax_t, ax_m):
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlim(X_MIN, X_MAX)
        ax.set_xticks([10802, 24885, 49116, 65075])
        ax.set_xticklabels(["10.8k", "25k", "49k", "65k"])
        ax.xaxis.set_minor_locator(mticker.FixedLocator([1e4, 2e4, 3e4, 4e4, 5e4, 6e4]))
        ax.xaxis.set_minor_formatter(mticker.NullFormatter())
        ax.set_xlabel("Snapshot size (cells, log scale)")
        ref_line(ax, x=12000)

    ax_t.text(12400, 2.2, "12,000 cells", fontsize=FS_DENSE, va="bottom", ha="left")
    ax_m.text(12400, 0.27, "12,000 cells", fontsize=FS_DENSE, va="bottom", ha="left")

    # Limits stop where the label column starts; their values are the tick labels (30 m, 32 GiB).
    ax_t.plot([X_MIN, 70000], [1800, 1800], color=GREY, linestyle="--", linewidth=0.8, zorder=2)
    ax_m.plot([X_MIN, 70000], [32.0, 32.0], color=GREY, linestyle="--", linewidth=0.8, zorder=2)

    # Methods stopped at the same limit and size are set side by side so every cross shows.
    fail_groups: dict[tuple[str, int], list[str]] = defaultdict(list)
    for (m, n), recs in run_pts.items():
        for _, _, verd, _ in recs:
            kind = "time" if "30 min" in verd else ("mem" if ("memory" in verd or "OOM" in verd) else "")
            if verd != "finished" and kind and m not in fail_groups[(kind, n)]:
                fail_groups[(kind, n)].append(m)

    def dodge(kind: str, n: int, m: str) -> float:
        grp = sorted(fail_groups[(kind, n)], key=METHOD_ORDER.index)
        return n * 10 ** ((grp.index(m) - (len(grp) - 1) / 2) * 0.05)

    t_ends, m_ends = [], []
    for m in METHOD_ORDER:
        col = METHOD_COLORS[m]
        mk = METHOD_MARKERS[m]
        xs_ok, ts_ok, ms_ok = [], [], []
        for n in sorted({k[1] for k in run_pts if k[0] == m}):
            recs = run_pts[(m, n)]
            fin = [r for r in recs if r[2] == "finished"]
            fail = [r for r in recs if r[2] != "finished"]
            if fin:
                mt = median([r[0] for r in fin])
                mm = max([r[1] for r in fin])
                xs_ok.append(n)
                ts_ok.append(mt)
                ms_ok.append(mm)
                prov.append({"panel": "a/b", "series": "finished_scaling", "item": f"{m}@{n}",
                             "value": f"time={mt:.2f}s;mem={mm:.2f}GiB", "ci_or_extra": f"n={len(fin)}",
                             "source": "results/benchmark/confirm/tables/T13.tsv + truesize"})
            for sec, gib, verd, ds_run in fail:
                if "30 min" in verd:
                    ax_t.scatter([dodge("time", n, m)], [1800], color=col, marker="x", s=34, linewidth=1.4, zorder=6)
                    prov.append(absent_row("Fig. 6", "a", f"{ds_run}:{m}@{n}", verd, "results/benchmark/confirm/tables/T13.tsv + truesize"))
                elif "memory" in verd or "OOM" in verd:
                    ax_m.scatter([dodge("mem", n, m)], [32.0], color=col, marker="x", s=34, linewidth=1.4, zorder=6)
                    prov.append(absent_row("Fig. 6", "b", f"{ds_run}:{m}@{n}", verd, "results/benchmark/confirm/tables/T13.tsv + truesize"))
                prov.append({"panel": "a/b", "series": "failed_scaling", "item": f"{m}@{n}",
                             "value": f"time={sec:.2f}s;mem={gib:.2f}GiB", "ci_or_extra": verd,
                             "source": "results/benchmark/confirm/tables/T13.tsv + truesize"})

        if xs_ok:
            for ax, ys in ((ax_t, ts_ok), (ax_m, ms_ok)):
                ax.plot(xs_ok, ys, color=col, linewidth=1.2, marker=mk, ms=4.4 * math.sqrt(MARKER_SCALE[mk]),
                        mfc=col, mec=WHITE, mew=0.4, zorder=4)
            t_ends.append((xs_ok[-1], ts_ok[-1], m))
            m_ends.append((xs_ok[-1], ms_ok[-1], m))

    # Runs under longer limits (post hoc): the server runs behind the full-size snapshots and the 8-hour and
    # 200-GiB fills of the same snapshots. Open markers for finished runs, plus signs for runs that stopped.
    finished_ws = {(m, n) for (m, n), recs in run_pts.items() if any(r[2] == "finished" for r in recs)}
    long_runs: list[tuple[str, int, float, float, str, str]] = []
    for st in sorted(SERVER_RUNS.glob("C*/*/run_status.json")):
        m, ds_s = st.parent.name, st.parent.parent.name
        d = json.loads(st.read_text())
        n_s = {"C2": 65075, "C8": 24885}[ds_s]
        if m in METHOD_NAMES and (m, n_s) not in finished_ws and "30 minutes" not in d["verdict"]:
            long_runs.append((m, n_s, parse_elapsed_sec(d["elapsed"]), parse_mem_gib(d["scope_memory_peak"], d.get("max_rss_kb")),
                              d["verdict"], str(st.relative_to(ROOT))))
    for key, r in post_hoc_runs().items():
        ds_k, size_k, m = key.split("_", 2)
        if ds_k not in ("C2", "C3", "C5", "B6", "larry") or m not in METHOD_NAMES or r.get("elapsed") is None:
            continue                     # timing set: the snapshots of Fig. 6 only
        if size_k.startswith("s") and m != "slingshot":
            continue                     # CellRank's redraw fill finished with the direct solver after the default failed
        n_k = 12000 if size_k == "12000" or size_k.startswith("s") else bin_cells(int(size_k))
        long_runs.append((m, n_k, parse_elapsed_sec(r["elapsed"]), parse_mem_gib(r.get("scope_memory_peak"), r.get("max_rss_kb")),
                          r["verdict"], r["record"] + f" [{key}]"))
    by_pos: dict[tuple[str, int], int] = defaultdict(int)
    n_pos = defaultdict(int)
    for m, n, *_ in long_runs:
        n_pos[(m, n)] += 1
    for m, n, sec, gib, verd, src in sorted(long_runs, key=lambda x: (METHOD_ORDER.index(x[0]), x[1], x[2])):
        k = by_pos[(m, n)]
        by_pos[(m, n)] += 1
        xd = n * 10 ** ((k - (n_pos[(m, n)] - 1) / 2) * 0.018 + (METHOD_ORDER.index(m) - 5) * 0.006)
        col, mk = METHOD_COLORS[m], METHOD_MARKERS[m]
        done = verd == "finished"
        for ax, yv in ((ax_t, sec), (ax_m, gib)):
            if done:
                ax.scatter([xd], [yv], marker=mk, s=msize(mk, 22), facecolors=WHITE, edgecolors=col, linewidths=1.0, zorder=5)
            else:                        # stopped at the longer limit or failed under it
                ax.scatter([xd], [yv], marker="*", s=46, color=col, edgecolors=WHITE, linewidths=0.3, zorder=5)
        prov.append({"panel": "a/b", "series": "longer_limits_finished" if done else "longer_limits_stopped",
                     "item": f"{m}@{n}", "value": f"time={sec:.2f}s;mem={gib:.2f}GiB", "ci_or_extra": verd, "source": src})

    def label_ends(ax: plt.Axes, ends: list[tuple[int, float, str]], ymin: float, ymax: float) -> None:
        """Method labels in one column right of the data, spread to one label height apart and joined to
        each line's last point by a thin leader in the method's colour."""
        dpi_x = dec_per_in(ax)
        ax_h = ax.get_position().height * H
        lo, hi = math.log10(ymin), math.log10(ymax)
        gap = (hi - lo) * 0.128 / ax_h
        ends_s = sorted(ends, key=lambda e: e[1])
        ys = [math.log10(e[1]) for e in ends_s]
        for k in range(1, len(ys)):
            ys[k] = max(ys[k], ys[k - 1] + gap)
        if ys[-1] > hi - 0.6 * gap:
            ys[-1] = hi - 0.6 * gap
            for k in range(len(ys) - 2, -1, -1):
                ys[k] = min(ys[k], ys[k + 1] - gap)
        x_mk = 10 ** (math.log10(65075) + 0.15 * dpi_x)
        x_tx = 10 ** (math.log10(x_mk) + 0.08 * dpi_x)
        for (x_end, y_end, m), yl in zip(ends_s, ys):
            y_lbl = 10 ** yl
            col = METHOD_COLORS[m]
            mk = METHOD_MARKERS[m]
            ax.plot([x_end * 10 ** (0.05 * dpi_x), x_mk / 10 ** (0.05 * dpi_x)], [y_end, y_lbl],
                    color=col, lw=0.5, alpha=0.8, zorder=2)
            ax.plot([x_mk], [y_lbl], ls="none", marker=mk, ms=4.4 * math.sqrt(MARKER_SCALE[mk]), mfc=col,
                    mec=WHITE, mew=0.4, zorder=5, clip_on=False)
            ax.text(x_tx, y_lbl, METHOD_NAMES[m], fontsize=FS, va="center", ha="left")

    T_LIM, M_LIM = (2.0, 45000), (0.25, 330.0)
    ax_t.plot([X_MIN, 70000], [28800, 28800], color=GREY, linestyle=":", linewidth=0.9, zorder=1)
    ax_m.plot([X_MIN, 70000], [200.0, 200.0], color=GREY, linestyle=":", linewidth=0.9, zorder=1)
    ax_t.set_ylim(*T_LIM)
    ax_t.set_yticks([2, 10, 60, 300, 1800, 7200, 28800])
    ax_t.set_yticklabels(["2 s", "10 s", "1 m", "5 m", "30 m", "2 h", "8 h"])
    ax_t.set_ylabel("Median wall time")
    label_ends(ax_t, t_ends, *T_LIM)
    panel_tag(fig, 0.02, 0.145, "a", "Wall time by snapshot size")

    ax_m.set_ylim(*M_LIM)
    ax_m.set_yticks([0.5, 2, 8, 32, 200])
    ax_m.set_yticklabels(["0.5", "2", "8", "32", "200"])
    ax_m.set_ylabel("Peak memory (GiB)")
    label_ends(ax_m, m_ends, *M_LIM)
    panel_tag(fig, 3.70, 0.145, "b", "Peak memory by snapshot size")

    # ── Bottom row: Worked cytokine example ──
    sys.path.insert(0, str(ROOT / "benchmark/beside"))
    with mpl.rc_context():  # these modules load the benchmark's own plotting style; keep the paper's
        import constant as const_mod
        import cytokine as cyto_mod

    c2j = json.loads((BENCH / "beside/round2/cytokine/C2.json").read_text())
    ctab = load_tsv(BENCH / "beside/round2/cytokine/table.tsv")

    # c, left: neutrophil shares as horizontal bars on the rows of the media they belong to.
    media_ord = ["full cocktail", "G-csf", "M-csf", "Epo", "SCF"]
    ym = np.arange(len(media_ord))[::-1]
    C_YLIM = (-0.55, 4.62)
    ax_c1 = ax_at(fig, L_EDGE, R2_TOP, 1.32, R2_H)
    clean_ax(ax_c1, grid_axis="x")

    media_2 = ["full cocktail", "G-csf"]
    obs_neu = [c2j["media"][m]["entrants"]["cellrank"]["levels"]["Neu"]["truth"] for m in media_2]
    abu_neu = [c2j["media"][m]["floor"]["Neu"] for m in media_2]
    cr_neu = [c2j["media"][m]["entrants"]["cellrank"]["levels"]["Neu"]["share"] for m in media_2]

    bar_specs = [
        (obs_neu, INK, +0.26, "Clone-weighted"),
        (abu_neu, GREY_LT, 0.0, "Abundance baseline"),
        (cr_neu, BLUE, -0.26, "CellRank"),
    ]
    for vals, col, off, _ in bar_specs:
        for j, v in enumerate(vals):
            yy = ym[j] + off
            ax_c1.barh(yy, v, height=0.24, color=col, linewidth=0, zorder=3)
            ax_c1.text(v + 0.015, yy, f"{v:.3f}", ha="left", va="center", fontsize=FS_DENSE)
    for m_name, o, a, c in zip(media_2, obs_neu, abu_neu, cr_neu):
        prov.append({"panel": "c_left", "series": "neutrophil_share", "item": m_name,
                     "value": f"obs={o:.4f};abund={a:.4f};cr={c:.4f}", "ci_or_extra": "",
                     "source": "results/benchmark/beside/round2/cytokine/C2.json"})

    ax_c1.set_yticks(ym)
    ax_c1.set_yticklabels([MEDIA_LABELS[m] for m in media_ord])
    ax_c1.set_ylim(*C_YLIM)
    ax_c1.set_xlim(0, 0.80)
    ax_c1.set_xticks([0.0, 0.2, 0.4, 0.6])
    ax_c1.set_xlabel("Neutrophil share")
    ax_c1.legend(handles=[mpatches.Patch(facecolor=col, linewidth=0, label=lbl) for _, col, _, lbl in bar_specs],
                 loc="upper left", bbox_to_anchor=(0.0, yfrac(*C_YLIM, 2.50)), handlelength=0.9, handletextpad=0.35)
    panel_tag(fig, 0.02, R2_TOP - 0.10, "c", "Cytokine media: neutrophil share and skill by medium")

    # c, right: per-medium skill across 7 snapshot methods, same rows.
    ax_c2 = ax_at(fig, 2.14, R2_TOP, 1.46, R2_H)
    clean_ax(ax_c2, grid_axis="x")
    ref_line(ax_c2, x=0.0)
    snap7 = ["cellrank", "palantir", "pba", "fatecompass", "statot", "stemnet", "scrl"]

    const_sk = {}
    for med_name in c2j["block"]["media_in"]:
        ctx = cyto_mod.medium_context(med_name)
        pred, _, _ = const_mod.constant_shares(ctx["t"], ctx["t"])
        const_sk[med_name] = ctx["acc"].score(pred)["skill"]

    med_rows = {(r["pair_or_medium"], r["entrant"]): r for r in ctab if r["part"] == "medium"}
    rng = np.random.default_rng(23)
    for idx, med_name in enumerate(media_ord):
        y = ym[idx]
        is_in = med_name in c2j["block"]["media_in"]
        for m in snap7:
            r = med_rows.get((med_name, m))
            if not r or r["skill"] in ("", "—"):
                continue
            sk = float(r["skill"])
            sk_c = max(sk, -2.55)
            jit = float(rng.uniform(-0.18, 0.18))
            if is_in:
                method_scatter(ax_c2, m, [sk_c], [y + jit], s=24, alpha=0.9, zorder=4)
            else:            # Epo and SCF: fewer than 50 clones, light grey
                method_scatter(ax_c2, m, [sk_c], [y + jit], s=20, color=GREY_LT, zorder=3)
            prov.append({"panel": "c_right", "series": f"medium_skill_{med_name}", "item": m,
                         "value": f"{sk:.4f}", "ci_or_extra": r["skill_ci95"],
                         "source": "results/benchmark/beside/round2/cytokine/table.tsv"})
        if med_name in const_sk:
            ax_c2.plot([const_sk[med_name], const_sk[med_name]], [y - 0.28, y + 0.28],
                       color=INK, linewidth=1.8, zorder=6)

    x_cc = const_sk["full cocktail"]
    ax_c2.text(x_cc + 0.03, ym[0] + 0.32, "clone constant", fontsize=FS_DENSE, ha="right", va="bottom")
    ax_c2.set_yticks(ym)
    ax_c2.set_yticklabels([])
    ax_c2.set_ylim(*C_YLIM)
    ax_c2.set_xlim(-2.65, 0.55)
    ax_c2.set_xlabel("Skill within medium")

    # ── Panel d: Pooled calibration slopes within each cytokine medium ──
    D_LEFT = 4.55
    ax_d = ax_at(fig, D_LEFT, R2_TOP, 7.25 - D_LEFT, R2_H)
    clean_ax(ax_d, grid_axis="x")
    D_YLIM = (-0.55, 7.55)
    ax_d.axvline(0.0, color=GREY_LT, linewidth=0.6, zorder=1, ymax=yfrac(*D_YLIM, 6.45))
    ref_line(ax_d, x=1.0, ymax=yfrac(*D_YLIM, 6.45))      # both stop below the key
    ax_d.text(1.03, -0.45, "ideal (1)", fontsize=FS_DENSE, ha="left", va="bottom")
    n_below, n_slopes = 0, 0

    yd = np.arange(len(snap7))[::-1]
    med_styles = [
        ("full cocktail", INK, "o", +0.16, "Full cocktail"),
        ("G-csf", GREY_DK, "s", 0.0, "G-CSF"),
        ("M-csf", GREY, "^", -0.16, "M-CSF"),
    ]
    for m_idx, m in enumerate(snap7):
        y = yd[m_idx]
        for med_name, col, mk, off, _ in med_styles:
            r = med_rows.get((med_name, m))
            if not r or r["calibration_slope"] in ("", "—"):
                continue
            sl = float(r["calibration_slope"])
            n_slopes += 1
            n_below += sl < 1.0
            ax_d.scatter([sl], [y + off], color=col, marker=mk, edgecolors=WHITE, s=msize(mk, 30),
                         linewidths=0.4, zorder=4)
            prov.append({"panel": "d", "series": f"calib_slope_{med_name}", "item": m,
                         "value": f"{sl:.4f}", "ci_or_extra": "",
                         "source": "results/benchmark/beside/round2/cytokine/table.tsv"})
        for med_name in ("Epo", "SCF"):
            r = med_rows.get((med_name, m))
            if r and r["calibration_slope"] not in ("", "—"):
                ax_d.scatter([float(r["calibration_slope"])], [y], color=GREY_LT, s=16, linewidths=0, zorder=2)

    ax_d.set_yticks(yd)
    ax_d.set_yticklabels([METHOD_NAMES[m] for m in snap7])
    ax_d.set_xlim(-0.25, 1.40)
    ax_d.set_ylim(*D_YLIM)
    ax_d.set_xlabel("Calibration slope within medium")
    leg_d = [
        Line2D([0], [0], color="none", marker=mk, mfc=col, mec=WHITE, mew=0.4,
               ms=5.4 * math.sqrt(MARKER_SCALE[mk]), label=lbl)
        for _, col, mk, _, lbl in med_styles
    ] + [Line2D([0], [0], color="none", marker="o", mfc=GREY_LT, mec=GREY_LT, ms=4.0,
                label="Epo, SCF (< 50 clones)")]
    ax_d.legend(handles=leg_d, loc="upper left", ncol=2, handlelength=1.0, borderaxespad=0.1)
    panel_tag(fig, 3.70, R2_TOP - 0.10, "d", f"Slope below 1 in {n_below} of {n_slopes} method–medium pairs")

    save_figure(fig, "Fig6_scalability_cytokine", prov)


# ═════════════════════════════════════════════════════════════════════════════
# SUPPLEMENTARY FIGURE S1: Per-cohort 95% CIs + Matched vs Native + min2 vs min5
# ═════════════════════════════════════════════════════════════════════════════
def make_figS1() -> None:
    prov: list[dict[str, str]] = []
    t2 = load_tsv(TABLES / "T2.tsv")
    t3 = load_tsv(TABLES / "T3.tsv")
    t2b = load_tsv(REPORTED / "T2-beside.tsv")

    t2_min2 = {(r["dataset"], r["entrant"]): r for r in t2 if r["minimum"] == "min2"}
    t2_min5 = {(r["dataset"], r["entrant"]): r for r in t2 if r["minimum"] == "min5"}
    t3_min2 = {(r["dataset"], r["entrant"]): r for r in t3 if r["minimum"] == "min2"}
    t2b_ref = {(r["dataset"], r["row"]): r for r in t2b if not r["kind"].startswith("entrant")}

    elig5 = ["C2", "C3", "C4", "C5", "C8"]
    redraws = json.loads(REDRAWS.read_text())["cohorts"]
    draws6 = json.loads((REVIEW6 / "a6_redraws.json").read_text())["cohorts"]
    post = post_hoc_runs()
    H = 7.70
    fig = new_figure(H, FIG_W_SUPP)
    RX = FIG_W_SUPP - 0.05              # right edge of the plotting area
    L_EDGE = 0.97                       # shared left edge of panels a and b
    RIGHT_X = 3.90                      # letters of panels c and e
    BLUE_LT = "#84b9f3"                 # middle step of the blue ramp: above 0, interval spans 0

    # ── Panel a: per-cohort forest strips ──
    nM = len(METHOD_ORDER)
    ROW_IN = 0.175
    A_TOP = 0.70                        # key rows and cohort names sit above the strips
    A_H = (nM + 0.2) * ROW_IN
    a_ylim = (-0.6, nM - 0.4)
    STRIP_GAP = 0.12
    strip_w = (RX - L_EDGE - 4 * STRIP_GAP) / 5
    panel_tag(fig, 0.02, 0.145, "a",
              "Skill of each method with 95% clone-bootstrap intervals at 12,000 cells and in four redrawn snapshots")
    leg_a = [
        Line2D([0], [0], color=BLUE, marker="o", ms=4.6, mec=WHITE, mew=0.4, lw=1.2, label="interval above 0"),
        Line2D([0], [0], color="none", marker="o", mfc=WHITE, mec=GREY_DK, ms=3.8, mew=0.7, label="redrawn snapshot"),
        Line2D([0], [0], color=BLUE_LT, marker="o", ms=4.6, mec=WHITE, mew=0.4, lw=1.2,
               label="above 0, interval spans 0"),
        Line2D([0], [0], color=GREY_DK, ls="-.", lw=0.9, label="cross-fitted reference"),
        Line2D([0], [0], color=RED, marker="o", ms=4.6, mec=WHITE, mew=0.4, lw=1.2, label="below 0"),
        Line2D([0], [0], color=GREY_DK, ls=":", lw=1.1, label="clone-mean constant"),
        Line2D([0], [0], color=GREY_DK, marker="D", ms=4.0, mec=WHITE, mew=0.4, lw=1.0, ls=(0, (2, 1.2)),
               label="post hoc run (8 h)"),
        Line2D([0], [0], color="none", marker="x", mec=GREY, ms=4.2, mew=0.8, label="no estimate"),
    ]
    # Key in two rows (interval states; redraws and references) between the panel title and the cohort names.
    fig.legend(handles=leg_a, loc="center", ncol=4, bbox_to_anchor=(0.5, 1.0 - 0.345 / H), handlelength=1.1,
               handletextpad=0.35, columnspacing=1.0, labelspacing=0.2)

    y_m = np.arange(nM)[::-1]
    xlims = {
        "C2": (-0.95, 0.55),
        "C3": (-3.6, 0.35),
        "C4": (-1.7, 0.80),
        "C5": (-3.5, 0.45),
        "C8": (-2.1, 0.95),
    }
    xticks_a = {"C2": [-0.5, 0.0, 0.5], "C3": [-3, -2, -1, 0], "C4": [-1, 0], "C5": [-3, -2, -1, 0],
                "C8": [-2, -1, 0]}
    for idx, ds in enumerate(elig5):
        ax = ax_at(fig, L_EDGE + idx * (strip_w + STRIP_GAP), A_TOP, strip_w, A_H)
        clean_ax(ax, grid_axis="x")
        xlo, xhi = xlims[ds]
        ref_line(ax, x=0.0)
        rk = t2b_ref.get((ds, "reference trained on clones"))
        rc = t2b_ref.get((ds, "clone-mean constant"))
        if rk:
            ax.axvline(float(rk["skill"]), color=GREY_DK, linestyle="-.", linewidth=0.9, zorder=1)
        if rc:
            ax.axvline(float(rc["skill"]), color=GREY_DK, linestyle=":", linewidth=1.1, zorder=1)

        for mi, m in enumerate(METHOD_ORDER):
            y = y_m[mi]
            r = t2_min2.get((ds, m))
            if r and r["row.skill"] not in ("", "—"):
                val = float(r["row.skill"])
                ci = parse_ci(r["row.skill_ci95"])
                col = BLUE if (ci and ci[0] > 0) else (BLUE_LT if val > 0 else RED)
                if ci:
                    ax.plot([max(ci[0], xlo), min(ci[1], xhi)], [y, y], color=col, lw=1.2, zorder=3)
                ax.scatter([max(val, xlo)], [y], color=col, edgecolors=WHITE, s=22, linewidths=0.4, zorder=4)
                prov.append({"panel": "a", "series": f"ci_forest_{ds}", "item": m,
                             "value": f"{val:.4f}", "ci_or_extra": r["row.skill_ci95"],
                             "source": "results/benchmark/confirm/tables/T2.tsv"})
            elif (got := post_hoc_skill(post.get(f"{ds}_12000_{m}") or {})):   # post hoc run, 8-hour limit
                val, ci = got
                col = BLUE if ci[0] > 0 else (BLUE_LT if val > 0 else RED)
                ax.plot([max(ci[0], xlo), min(ci[1], xhi)], [y, y], color=col, lw=1.0, ls=(0, (2, 1.2)), zorder=3)
                ax.scatter([max(val, xlo)], [y], color=col, marker="D", edgecolors=WHITE, s=msize("D", 24), linewidths=0.4,
                           zorder=4)
                prov.append({"panel": "a", "series": f"ci_forest_{ds}_post_hoc", "item": m, "value": f"{val:.4f}",
                             "ci_or_extra": f"[{ci[0]:.4f}, {ci[1]:.4f}]", "source": post[f"{ds}_12000_{m}"]["record"]})
            else:              # no estimate in this cohort
                ax.scatter([0.0], [y], marker="x", color=GREY, s=14, linewidths=0.8, zorder=3)
                prov.append(absent_row("Fig. S1", "a", f"{ds}:{m}", (r or {}).get("verdict", "not run"),
                                       "results/benchmark/confirm/tables/T2.tsv"))
            # draws 1-4 of the unscored background (server runs); off-scale values as triangles at the axis limit;
            # post hoc fills of draws the protocol runs left empty as open diamonds
            drawn, filled = [], []
            for k in ("1", "2", "3", "4"):
                e = redraws[ds]["by_seed"][k]["entrants"].get(m, {})
                if e.get("skill") is not None:
                    drawn.append(e["skill"])
                elif (got := post_hoc_skill(post.get(f"{ds}_s{k}_{m}") or {})):
                    filled.append(got[0])
            inside = [v for v in drawn if xlo <= v <= xhi]
            ax.scatter(inside, [y + 0.32] * len(inside), facecolors="none", edgecolors=GREY_DK, s=11,
                       linewidths=0.6, zorder=3.5)
            ax.scatter([max(v, xlo) for v in filled], [y + 0.32] * len(filled), marker="D", facecolors="none",
                       edgecolors=INK, s=msize("D", 13), linewidths=0.7, zorder=3.6)
            for v in drawn:
                if v < xlo:
                    ax.scatter([xlo + 0.015 * (xhi - xlo)], [y + 0.32], marker="<", color=GREY_DK, s=13,
                               linewidths=0, zorder=3.5)
            if drawn:
                prov.append({"panel": "a", "series": f"redraws_{ds}", "item": m,
                             "value": ";".join(f"{v:.4f}" for v in drawn), "ci_or_extra": f"n={len(drawn)}",
                             "source": "results/benchmark/beside/redraws/scores.json"})
            if filled:
                prov.append({"panel": "a", "series": f"redraws_{ds}_post_hoc", "item": m,
                             "value": ";".join(f"{v:.4f}" for v in filled), "ci_or_extra": f"n={len(filled)}",
                             "source": "results/benchmark/beside/round7/fills/timeouts_8h/analysis.json"})

        ax.axhline(2.5, color=GREY_LT, lw=0.6, ls=":", zorder=0.5)   # snapshot methods above, time courses below
        ax.set_xlim(xlo, xhi)
        ax.set_xticks(xticks_a[ds])
        ax.set_ylim(*a_ylim)
        ax.set_yticks(y_m)
        if idx == 0:
            ax.set_yticklabels([METHOD_NAMES[m] for m in METHOD_ORDER])
        else:
            ax.set_yticklabels([])
        ax.set_title(COHORT_TINY[ds].replace("\n", " "), fontsize=FS, pad=3)
        if idx == 2:
            ax.set_xlabel("Noise-corrected Brier skill (95% clone-bootstrap interval)")

    # ── Panels b and c ──
    A_BOT = A_TOP + A_H
    BC_TOP = A_BOT + 0.62
    BC_H = 1.75

    ax_b = ax_at(fig, L_EDGE, BC_TOP, 2.90, BC_H)
    clean_ax(ax_b, grid_axis="both")
    ax_b.plot([-3.3, 0.85], [-3.3, 0.85], color=GREY, linestyle="--", linewidth=0.8, zorder=1)
    ax_b.axhline(0, color=GREY_LT, lw=0.6, zorder=0.6)
    ax_b.axvline(0, color=GREY_LT, lw=0.6, zorder=0.6)
    native_m = ["cellrank", "palantir", "pba", "fatecompass", "statot", "stemnet", "scrl"]
    for ds in elig5:
        for m in native_m:
            rm = t2_min2.get((ds, m))
            rn = t3_min2.get((ds, m))
            if rm and rn and rm["row.skill"] not in ("", "—") and rn["row.skill"] not in ("", "—"):
                xm, yn = float(rm["row.skill"]), float(rn["row.skill"])
                method_scatter(ax_b, m, [xm], [yn], s=30, zorder=4)
                if ds == "C4" and m == "scrl":
                    ax_b.annotate("scRL (iEP): +0.40 → −2.09", xy=(xm, yn), xytext=(xm - 0.12, yn + 0.40),
                                  fontsize=FS_DENSE, ha="right", va="center",
                                  arrowprops=dict(arrowstyle="->", color=GREY_DK, lw=0.7, shrinkA=1, shrinkB=3))
                elif ds == "C2" and m == "scrl":
                    ax_b.annotate("scRL (C2)", xy=(xm, yn), xytext=(xm + 0.08, yn - 0.30),
                                  fontsize=FS_DENSE, ha="left", va="center",
                                  arrowprops=dict(arrowstyle="->", color=GREY_DK, lw=0.7, shrinkA=1, shrinkB=3))
                prov.append({"panel": "b", "series": "matched_vs_native", "item": f"{ds}:{m}",
                             "value": f"matched={xm:.4f};native={yn:.4f}", "ci_or_extra": "",
                             "source": "results/benchmark/confirm/tables/T2.tsv + T3.tsv"})
    ax_b.set_xlim(-3.2, 0.85)
    ax_b.set_ylim(-4.0, 0.72)          # bottom band holds the key, below every point
    ax_b.set_yticks([-3, -2, -1, 0])
    ax_b.set_xlabel("Matched-input skill")
    ax_b.set_ylabel("Native-preprocessing skill")
    ax_b.legend(handles=[method_handle(m) for m in native_m], loc="lower right", ncol=3,
                handlelength=0.9, handletextpad=0.3, columnspacing=0.8, borderaxespad=0.15, labelspacing=0.2)
    panel_tag(fig, 0.02, BC_TOP - 0.10, "b", "Matched inputs against native preprocessing")

    C_LEFT = 4.47
    ax_c = ax_at(fig, C_LEFT, BC_TOP, RX - C_LEFT, BC_H)
    clean_ax(ax_c, grid_axis="both")
    ax_c.plot([-3.6, 0.75], [-3.6, 0.75], color=GREY, linestyle="--", linewidth=0.8, zorder=1)
    ax_c.axhline(0, color=GREY_LT, lw=0.6, zorder=0.6)
    ax_c.axvline(0, color=GREY_LT, lw=0.6, zorder=0.6)
    # Cohorts are named by their number (C2 -> 2), never by colour.
    cohort_mk = {d: f"${d[1:]}$" for d in elig5}
    for ds in elig5:
        for m in METHOD_ORDER:
            r2 = t2_min2.get((ds, m))
            r5 = t2_min5.get((ds, m))
            if r2 and r5 and r2["row.skill"] not in ("", "—") and r5["row.skill"] not in ("", "—"):
                x2, y5 = float(r2["row.skill"]), float(r5["row.skill"])
                ax_c.scatter([max(x2, -3.5)], [max(y5, -4.7)], marker=cohort_mk[ds], color=INK, s=36,
                             linewidths=0, zorder=4)
                prov.append({"panel": "c", "series": "min2_vs_min5", "item": f"{ds}:{m}",
                             "value": f"min2={x2:.4f};min5={y5:.4f}", "ci_or_extra": "",
                             "source": "results/benchmark/confirm/tables/T2.tsv"})
    ax_c.set_xlim(-3.3, 0.72)
    ax_c.set_ylim(-4.8, 0.72)
    ax_c.set_xlabel("Skill with ≥2 later cells per clone")
    ax_c.set_ylabel("Skill with ≥5 later cells per clone")
    leg_c = [Line2D([0], [0], color="none", marker=cohort_mk[d], mfc=INK, mec=INK, mew=0, ms=6.0,
                    label=COHORT_SHORT[d]) for d in elig5]
    ax_c.legend(handles=leg_c, loc="upper left", handlelength=0.8, handletextpad=0.4)
    panel_tag(fig, RIGHT_X, BC_TOP - 0.10, "c", "Clone depth: ≥ 2 against ≥ 5 later cells")

    # ── Panel d: cohort medians in five 12,000-cell draws (draw 0, the analysed snapshot; draws 1-4 redrawn) ──
    DE_TOP = BC_TOP + BC_H + 0.62
    DE_H = H - DE_TOP - 0.39
    ax_d = ax_at(fig, 1.06, DE_TOP, 2.71, DE_H)
    clean_ax(ax_d, grid_axis="x")
    ref_line(ax_d, x=0.0)
    yd = np.arange(len(elig5))[::-1]
    series_d = (("common_eight", INK, "D", +0.17), ("all_available", GREY, "o", -0.17))
    for idx, ds in enumerate(elig5):
        rows_d = draws6[ds]["draws"]
        for key, col, mk, off in series_d:
            yy = yd[idx] + off
            for k in ("0", "1", "2", "3", "4"):
                s = rows_d[k][key]
                lo, hi = s["rank_bounds"]
                if s["n"] < s["of"]:
                    ax_d.plot([lo, hi], [yy, yy], color=col, lw=0.9, zorder=2)
                    ax_d.scatter([lo, hi], [yy, yy], marker="|", color=col, s=16, linewidths=0.9, zorder=2)
                if k == "0":
                    ax_d.scatter([s["median"]], [yy], marker=mk, facecolors=WHITE, edgecolors=col,
                                 s=msize(mk, 32), linewidths=1.1, zorder=5)
                else:
                    ax_d.scatter([s["median"]], [yy], marker=mk, color=col, edgecolors=WHITE, s=msize(mk, 20),
                                 linewidths=0.35, zorder=4)
                prov.append({"panel": "d", "series": f"{key}_draw{k}", "item": ds, "value": f"{s['median']:.4f}",
                             "ci_or_extra": f"n={s['n']}/{s['of']};bounds={lo},{hi}",
                             "source": "manuscript_benchmark/reviews/round6_2026_12_06/a6_redraws.json"})
        # Post hoc fills (8-hour limit): CellRank in draw 2 and Slingshot in every draw of CREST, where the common
        # eight are also the all-available panel; the nine-method median with its rank bounds, below the row.
        panel9 = sorted(COMMON8 | {"slingshot"})
        post_draws = []
        for k in ("0", "1", "2", "3", "4"):
            pts, n_post = [], 0
            for m in panel9:
                if k == "0":
                    row = t2_min2.get((ds, m))
                    v = float(row["row.skill"]) if row and row["row.skill"] not in ("", "—") else None
                else:
                    v = redraws[ds]["by_seed"][k]["entrants"].get(m, {}).get("skill")
                if v is None and (got := post_hoc_skill(post.get(f"{ds}_{'12000' if k == '0' else 's' + k}_{m}") or {})):
                    v, n_post = got[0], n_post + 1
                if v is not None:
                    pts.append(v)
            if n_post:
                post_draws.append((k, pts, n_post))
        for k, pts, n_post in post_draws:
            yy = yd[idx] - 0.40
            miss = len(panel9) - len(pts)
            lo, hi = (median(pts + [t] * miss) for t in (-math.inf, math.inf))
            if miss:
                ax_d.plot([lo, hi], [yy, yy], color=INK, lw=0.8, zorder=2)
                ax_d.scatter([lo, hi], [yy, yy], marker="|", color=INK, s=14, linewidths=0.8, zorder=2)
            ax_d.scatter([median(pts)], [yy], marker="D", color=INK if k != "0" else WHITE, edgecolors=INK if k == "0" else WHITE,
                         s=msize("D", 18), linewidths=0.6, zorder=4)
            prov.append({"panel": "d", "series": f"post_hoc_nine_draw{k}", "item": ds, "value": f"{median(pts):.4f}",
                         "ci_or_extra": f"n={len(pts)}/{len(panel9)};bounds={lo},{hi};post hoc values={n_post}",
                         "source": "results/benchmark/beside/redraws/scores.json + results/benchmark/beside/round7/fills/timeouts_8h"})
    ax_d.set_yticks(yd)
    ax_d.set_yticklabels([COHORT_SHORT[d] for d in elig5])
    ax_d.set_xlim(-2.32, 0.16)
    ax_d.set_ylim(-0.55, len(elig5) - 0.45)
    ax_d.set_xlabel("Cohort median skill in five 12,000-cell draws")
    leg_d = [
        Line2D([0], [0], color="none", marker="D", mfc=INK, mec=WHITE, mew=0.35, ms=4.2, label="Common eight"),
        Line2D([0], [0], color="none", marker="o", mfc=GREY, mec=WHITE, mew=0.35, ms=4.8, label="All available"),
        Line2D([0], [0], color="none", marker="o", mfc=WHITE, mec=INK, ms=5.0, mew=1.1, label="Analysed draw"),
        Line2D([0], [0], color=GREY_DK, marker="|", ms=5, lw=0.9, label="Rank bounds"),
        Line2D([0], [0], color="none", marker="D", mfc=INK, mec=WHITE, mew=0.6, ms=4.0, label="Post hoc, nine methods"),
    ]
    ax_d.legend(handles=leg_d, loc="upper left", handlelength=1.2, borderaxespad=0.15)
    n_all = sum(draws6[d]["draws_below_zero"]["all_available"] for d in elig5)
    assert n_all == 5 * len(elig5), n_all
    panel_tag(fig, 0.02, DE_TOP - 0.10, "d", "Every all-available median below zero in five draws")

    # ── Panel e: spread over draws against the clone-bootstrap standard error, per method and cohort ──
    E_LEFT = 4.90
    ax_e = ax_at(fig, E_LEFT, DE_TOP, RX - E_LEFT, DE_H)
    clean_ax(ax_e, grid_axis="x")
    ax_e.set_xscale("log")
    ref_line(ax_e, x=1.0)
    ye = np.arange(len(METHOD_ORDER))[::-1]
    e_off = {"C2": 0.22, "C3": 0.11, "C4": 0.0, "C5": -0.11, "C8": -0.22}   # cohort by position in the row
    n_pairs = n_flag = 0
    for mi, m in enumerate(METHOD_ORDER):
        for ds in elig5:
            e = redraws[ds]["by_method"].get(m, {})
            sd, se = e.get("sd_draw"), e.get("se_boot0")
            if sd is None or se is None:
                continue
            n_pairs += 1
            n_flag += bool(e["draw_sensitive"])
            assert bool(e["draw_sensitive"]) == (sd > se), (ds, m)
            ratio = min(max(sd / se, 0.0045), 35.0)
            ax_e.scatter([ratio], [ye[mi] + e_off[ds]], marker=cohort_mk[ds], color=INK, s=30, linewidths=0,
                         zorder=4)
            prov.append({"panel": "e", "series": "sd_draw_over_se_boot0", "item": f"{ds}:{m}",
                         "value": f"{sd / se:.4f}", "ci_or_extra": f"sd_draw={sd:.4f};se_boot0={se:.4f}",
                         "source": "results/benchmark/beside/redraws/scores.json"})
    ax_e.set_yticks(ye)
    ax_e.set_yticklabels([METHOD_NAMES[m] for m in METHOD_ORDER])
    ax_e.set_xlim(0.004, 40)
    ax_e.set_xticks([0.01, 0.1, 1, 10])
    ax_e.set_xticklabels(["0.01", "0.1", "1", "10"])
    ax_e.xaxis.set_minor_formatter(mticker.NullFormatter())
    ax_e.set_ylim(-0.6, len(METHOD_ORDER) - 0.4)
    ax_e.set_xlabel("SD over draws / clone-bootstrap SE (log scale)", loc="right")
    assert (n_flag, n_pairs) == (20, 51), (n_flag, n_pairs)
    panel_tag(fig, RIGHT_X, DE_TOP - 0.10, "e", f"Draw spread above bootstrap error in {n_flag} of {n_pairs} pairs")

    save_figure(fig, "FigS1_accuracy_sensitivities", prov)


# ═════════════════════════════════════════════════════════════════════════════
# SUPPLEMENTARY FIGURE S2: Clean per-perturbation heatmaps (replaces giant F5)
# ═════════════════════════════════════════════════════════════════════════════
def make_figS2() -> None:
    """Supplementary Fig. S3: perturbation heat maps (a) and the embedding effect by source study (b)."""
    prov: list[dict[str, str]] = []
    f5 = [r for r in load_tsv(BENCH / "confirm/figures/F5.provenance.tsv") if r["kind"] == "cell"]
    # Post hoc tier-2 blocks (the protocol trimmed tier 2 to claim 1's draws): framed tiles.
    fill_rows = load_tsv(POST_HOC / "fills/tier2_stability/F5.provenance.tsv")
    fills = {(r["panel"], *r["item"].split()): float(r["y"]) for r in fill_rows if r["kind"] == "cell" and r["y"]}
    fill_notes = {(r["panel"], *r["item"].split()): r["note"] for r in fill_rows if r["kind"] != "cell"}
    scores: dict[str, dict] = {}

    def why_empty(pkey: str, ds: str, m: str) -> str:
        if (pkey, ds, m) in fill_notes:
            note = fill_notes[(pkey, ds, m)]
            return "not applicable: no sampling times (deviation 5)" if "sampling times" in note else (note or "no estimate")
        if m in ("moscot", "wot") and ds in ("T1", "T2", "T5"):
            return "not applicable: no sampling times (deviation 5)"
        if ds not in scores:
            scores[ds] = json.loads((BENCH / "confirm/scores" / f"{ds}.json").read_text())
        block = scores[ds].get("stability", {}).get(pkey)
        if block is None:
            return "not run: block outside the protocol's tier-2 matrix"
        ent = block.get("entrants", {}).get(m)
        if ent is None:
            return "not run: method outside this block"
        reasons = "; ".join(str(v) for v in (ent.get("left_out") or {}).values())
        return reasons or "no estimate"

    panel_order = [
        "keep 0.9 @pca", "keep 0.5 @pca", "keep 0.9 @umap2", "keep 0.9 @umap3",
        "UMAP seeds @umap2", "method seeds", "root", "pseudotime_palantir",
    ]
    ds_ord = ["C2", "C3", "C4", "C5", "C8", "C1", "C7", "T1", "T2", "T4", "T5"]
    m_ord = ["cellrank", "palantir", "pba", "statot", "stemnet", "scrl", "moscot", "wot"]

    cells: dict[tuple[str, str, str], float] = {}
    for r in f5:
        ds, m = r["item"].split()
        if r["y"] not in ("", "None"):
            cells[(r["panel"], ds, m)] = float(r["y"])

    def fmt_cell_num(v: float) -> str:
        if v >= 1000:
            return f"{v/1000:.0f}k"
        if v >= 100:
            return f"{v:.0f}"
        if v >= 10:
            return f"{v:.0f}"
        if v >= 1.0:
            return f"{v:.1f}"
        return f"{v:.2f}"[1:]

    is_fill = set()
    for key, v in fills.items():
        if key not in cells and key[2] in m_ord and key[1] in ds_ord:
            cells[key] = v
            is_fill.add(key)
            prov.append({"panel": key[0], "series": "scaled_change_post_hoc", "item": f"{key[1]}:{key[2]}",
                         "value": f"{v:.5f}", "ci_or_extra": "",
                         "source": "results/benchmark/beside/round7/fills/tier2_stability/F5.provenance.tsv"})
    ds_bottom = [d for d in ds_ord if any((pk, d, m) in cells for pk in panel_order[4:] for m in m_ord)]
    L_EDGE, GAP, CH = 1.08, 0.10, 0.185          # heatmap left edge, gap between heatmaps, cell height (in)
    T_TOP = 0.51                                 # top row of heatmaps (two-line titles above)
    B_TOP = T_TOP + len(ds_ord) * CH + 1.20      # bottom row (room for the upright method names)
    B2_TOP = B_TOP + len(ds_bottom) * CH + 1.12  # panel b, under the bottom row's upright method names
    B2_ROW = 0.165
    H = B2_TOP + 6 * B2_ROW + 0.50
    fig = new_figure(H, FIG_W_SUPP)
    RX = FIG_W_SUPP - 0.05              # right edge of the plotting area
    panel_tag(fig, 0.02, 0.14, "a", "Scaled change by perturbation, cohort and method")
    # Heatmap titles in two lines, so every heatmap is as wide as its columns need.
    titles2 = {k: v.replace(" (", "\n(").replace(" random seed", "\nrandom seed").replace("Alternate ", "Alternate\n")
               for k, v in PERTURB_LABELS.items()}
    n_cols = {pk: sum(any((pk, ds, m) in cells for ds in (ds_ord if i < 4 else ds_bottom)) for m in m_ord)
              for i, pk in enumerate(panel_order)}
    cw_top = (RX - L_EDGE - 3 * GAP) / sum(n_cols[pk] for pk in panel_order[:4])   # one column width, top row
    cw_bot = 0.36                                                                    # bottom row: fewer columns
    min_w_bot = {4: 0.0, 5: 0.80, 6: 0.56, 7: 0.70}                                 # two-line titles fit
    cmap = SEQ_CMAP.copy()
    cmap.set_bad(WHITE)

    im_ref = None
    x_top, x_bot = L_EDGE, L_EDGE
    for idx, pkey in enumerate(panel_order):
        rows_ds = ds_ord if idx < 4 else ds_bottom
        pres_m = [m for m in m_ord if any((pkey, ds, m) in cells for ds in rows_ds)]
        assert len(pres_m) == n_cols[pkey]
        if idx < 4:    # top row: width from the column count
            w = cw_top * len(pres_m)
            ax = ax_at(fig, x_top, T_TOP, w, len(rows_ds) * CH)
            x_top += w + GAP
        else:          # bottom row: width from the column count, never narrower than the title
            w = max(cw_bot * len(pres_m), min_w_bot[idx])
            ax = ax_at(fig, x_bot, B_TOP, w, len(rows_ds) * CH)
            x_bot += w + GAP
        mat = np.full((len(rows_ds), len(pres_m)), np.nan)
        for i, ds in enumerate(rows_ds):
            for j, m in enumerate(pres_m):
                v = cells.get((pkey, ds, m))
                if v is not None:
                    mat[i, j] = math.log10(max(v, 0.02))
                    if (pkey, ds, m) not in is_fill:      # post hoc tiles have their own provenance row
                        prov.append({"panel": pkey, "series": "scaled_change", "item": f"{ds}:{m}",
                                     "value": f"{v:.5f}", "ci_or_extra": f"log10={mat[i,j]:.4f}",
                                     "source": "results/benchmark/confirm/figures/F5.provenance.tsv"})
        im_ref = ax.imshow(np.ma.masked_invalid(mat), cmap=cmap, vmin=-1.3, vmax=1.0, aspect="auto",
                           interpolation="nearest")
        ax.grid(False)
        for i in range(len(rows_ds)):
            for j in range(len(pres_m)):
                v = cells.get((pkey, rows_ds[i], pres_m[j]))
                if v is not None:
                    ax.text(j, i, fmt_cell_num(v), ha="center", va="center", fontsize=FS_DENSE, zorder=4)
                    if (pkey, rows_ds[i], pres_m[j]) in is_fill:
                        ax.add_patch(mpatches.Rectangle((j - 0.42, i - 0.38), 0.84, 0.76, facecolor="none", edgecolor=INK,
                                                        linewidth=0.7, linestyle=(0, (1.6, 1.2)), zorder=5))
                else:      # empty: the pattern gives the cause
                    why = why_empty(pkey, rows_ds[i], pres_m[j])
                    cause = absent_cause(why)
                    ax.add_patch(mpatches.Rectangle((j - 0.5, i - 0.5), 1, 1, facecolor=WHITE, edgecolor=GREY_LT,
                                                    linewidth=0.4, zorder=2,
                                                    hatch={"not applicable": "....", "not run": "xxx"}.get(cause, "////")))
                    prov.append(absent_row("Fig. S3", f"a {pkey}", f"{rows_ds[i]}:{pres_m[j]}", why,
                                           f"results/benchmark/confirm/scores/{rows_ds[i]}.json"))
        ax.set_xticks(np.arange(-0.5, len(pres_m), 1), minor=True)
        ax.set_yticks(np.arange(-0.5, len(rows_ds), 1), minor=True)
        ax.grid(which="minor", color=WHITE, linewidth=0.8, zorder=3)
        ax.tick_params(which="minor", length=0)
        ax.set_xticks(np.arange(len(pres_m)))
        ax.set_xticklabels([METHOD_NAMES[m] for m in pres_m], rotation=90)
        ax.set_yticks(np.arange(len(rows_ds)))
        if idx % 4 == 0:
            ax.set_yticklabels([COHORT_SHORT[d] for d in rows_ds])
        else:
            ax.set_yticklabels([])
        ax.set_xlim(-0.5, len(pres_m) - 0.5)
        ax.set_ylim(len(rows_ds) - 0.5, -0.5)
        ax.set_title(titles2[pkey], fontsize=FS, pad=3, linespacing=1.05)
        ax.tick_params(which="major", length=0, pad=2.5)
        for sp in ax.spines.values():
            sp.set_visible(True)
            sp.set_linewidth(0.6)
            sp.set_color(INK)

    # Colour bar beside the bottom row, with the reading of colour and cell text beside it.
    cax = ax_at(fig, x_bot + 0.10, B_TOP + 0.05, 0.10, len(ds_bottom) * CH - 0.05)
    cb = fig.colorbar(im_ref, cax=cax, orientation="vertical", ticks=[-1.0, -0.5, 0.0, 0.5, 1.0])
    cb.ax.set_yticklabels(["0.1", "0.32", "1.0", "3.2", "≥10"])
    cb.ax.tick_params(length=2.0, width=0.6, pad=1.5)
    cb.outline.set_linewidth(0.6)
    fig_text(fig, x_bot + 0.10, B_TOP - 0.08, "Scaled change")
    fig_text(fig, x_bot + 0.62, B_TOP + 0.14, "Colour: log scale;\ncell text: raw value,\nk = ×10³", va="top",
             linespacing=1.25)
    present = {r["ci_or_extra"].split(":")[0] for r in prov if r["series"] == "absent"}
    leg_p = [mpatches.Patch(facecolor=WHITE, edgecolor=GREY_DK, linewidth=0.5, hatch=h, label=lbl) for h, lbl, c in
             (("////", "no estimate", "no estimate"), ("....", "not applicable", "not applicable"), ("xxx", "not run", "not run"))
             if c in present or (c == "no estimate" and present - {"not applicable", "not run"})]
    leg_p.append(mpatches.Patch(facecolor="none", edgecolor=INK, linewidth=0.7, linestyle=(0, (1.6, 1.2)),
                                label="post hoc"))
    fig.legend(handles=leg_p, loc="upper left", bbox_to_anchor=((x_bot + 0.62) / FIG_W_SUPP, 1 - (B_TOP + 0.74) / H),
               handlelength=1.3, handleheight=1.0, handletextpad=0.4, labelspacing=0.25, borderaxespad=0.0)

    # ── Panel b: claim 1's embedding effect by source study ──
    from scipy import stats as sstats
    across = json.loads((BENCH / "confirm/decision.json").read_text())["without_watermelon"]["claim1"]["across"]["sources_test"]
    names = {"Weinreb": "Weinreb (C2)", "Jindal": "Jindal (C3, C4)", "Gao and Barile": "Gao, Barile (C8)",
             "setty": "Setty (T1)", "lung": "Strunz (T4)", "hemato": "Poscablo (T5)"}
    logs = [float(v) for v in across["means"]]
    n_s = len(logs)
    mean_l, se_l = mean(logs), float(np.std(logs, ddof=1)) / math.sqrt(n_s)
    tq = float(sstats.t.ppf(0.975, n_s - 1))
    six, lo6, hi6 = math.exp(mean_l), math.exp(mean_l - tq * se_l), math.exp(mean_l + tq * se_l)
    loo = [math.exp((sum(logs) - v) / (n_s - 1)) for v in logs]
    ax_s = ax_at(fig, L_EDGE, B2_TOP, RX - L_EDGE - 1.55, n_s * B2_ROW)
    clean_ax(ax_s, grid_axis="x")
    ax_s.set_xscale("log")
    ax_s.axvspan(lo6, hi6, color=GRID, zorder=0)
    ax_s.axvline(six, color=INK, lw=1.0, zorder=1)
    ref_line(ax_s, x=1.0)
    ys = np.arange(n_s)[::-1]
    for k, (src, v) in enumerate(zip(across["sources"], logs)):
        ax_s.scatter([math.exp(v)], [ys[k]], color=INK, s=24, edgecolors=WHITE, linewidths=0.45, zorder=4)
        ax_s.scatter([loo[k]], [ys[k]], marker="D", facecolors=WHITE, edgecolors=INK, s=msize("D", 20), linewidths=0.9, zorder=4)
        prov.append({"panel": "b", "series": "study_fold_change", "item": names[src], "value": f"{math.exp(v):.4f}",
                     "ci_or_extra": f"L={v:.4f}; without study={loo[k]:.4f}",
                     "source": "results/benchmark/confirm/decision.json (without_watermelon.claim1.across.sources_test)"})
    prov.append({"panel": "b", "series": "six_study_fold_change", "item": "all", "value": f"{six:.4f}",
                 "ci_or_extra": f"t95=[{lo6:.4f}, {hi6:.4f}]", "source": "results/benchmark/confirm/decision.json"})
    ax_s.set_yticks(ys)
    ax_s.set_yticklabels([names[s_] for s_ in across["sources"]])
    ax_s.set_ylim(-0.6, n_s - 0.4)
    lo_x = min(0.9, min(math.exp(v) for v in logs) / 1.2)
    ax_s.set_xlim(lo_x, max(math.exp(v) for v in logs) * 1.25)
    ax_s.set_xticks([1, 2, 3, 4, 6])
    ax_s.xaxis.set_major_formatter(mticker.FuncFormatter(lambda x, _: f"{x:g}"))
    ax_s.xaxis.set_minor_formatter(mticker.NullFormatter())
    ax_s.set_xlabel("Fold change of claim 1's ratio (log scale)")
    leg_s = [Line2D([0], [0], color="none", marker="o", mfc=INK, mec=WHITE, mew=0.45, ms=5.0, label="Study"),
             Line2D([0], [0], color="none", marker="D", mfc=WHITE, mec=INK, mew=0.9, ms=4.4, label="Others, study omitted"),
             Line2D([0], [0], color=INK, lw=1.0, label=f"Six studies ({six:.2f})"),
             mpatches.Patch(color=GRID, label="95% t interval")]
    fig.legend(handles=leg_s, loc="center left", bbox_to_anchor=((RX - 1.42) / FIG_W_SUPP, 1 - (B2_TOP + n_s * B2_ROW / 2) / H),
               handlelength=1.2, handletextpad=0.4, labelspacing=0.3, borderaxespad=0.0)
    panel_tag(fig, 0.02, B2_TOP - 0.12, "b",
              f"Embedding effect by source study: {six:.2f}-fold over six studies, {min(loo):.2f} to {max(loo):.2f} omitting one")
    save_figure(fig, "FigS3_perturbation_embedding", prov)


# ═════════════════════════════════════════════════════════════════════════════
# SUPPLEMENTARY FIGURE S3: Timing simulation seeds & Cytokine paired slopes/cov
# ═════════════════════════════════════════════════════════════════════════════
def make_figS3() -> None:
    prov: list[dict[str, str]] = []
    f3 = load_tsv(BENCH / "confirm/figures/F3.provenance.tsv")
    ct = load_tsv(BENCH / "beside/round2/cytokine/table.tsv")

    H = 5.84
    fig = new_figure(H, FIG_W_SUPP)
    RX = FIG_W_SUPP - 0.05              # right edge of the plotting area
    TOP_T, TOP_H = 0.26, 1.95
    BOT_T = TOP_T + TOP_H + 0.66
    BOT_H = H - BOT_T - 0.385

    rng = np.random.default_rng(31)
    for p_idx, (fam, title, left, tag_x) in enumerate([
        ("wf", "Wright–Fisher seeds (7/30 defined)", 0.55, 0.02),
        ("diffusion", "Diffusion seeds (7/30 defined)", 2.82, 2.48),
    ]):
        ax = ax_at(fig, left, TOP_T, 1.50, TOP_H)
        clean_ax(ax, grid_axis="y")
        ref_line(ax, y=0.0)
        for m_idx, (metric, col) in enumerate([("D", INK), ("E", GREY)]):
            rows = [r for r in f3 if r["panel"] == f"simulations {fam} {metric}" and r["series"] == "seed"]
            def_vals = [float(r["y"]) for r in rows if r["kind"] == "point" and r["y"] not in ("", "None")]
            undef_n = sum(1 for r in rows if r["kind"] == "no value")
            clipped = [max(min(v, 3.0), -3.2) for v in def_vals]
            jit = rng.uniform(-0.14, 0.14, len(clipped))
            ax.scatter(np.full(len(clipped), m_idx) + jit, clipped, color=col, edgecolors=WHITE,
                       s=30, linewidths=0.4, alpha=0.9, zorder=4)
            if def_vals:
                med_v = median(def_vals)
                ax.plot([m_idx - 0.24, m_idx + 0.24], [max(min(med_v, 3.0), -3.2)] * 2, color=INK, lw=1.8, zorder=5)
            for v in def_vals:
                if v < -3.2:
                    ax.text(m_idx + 0.18, -3.05, f"↓ {v:.1f}".replace("-", "−"), fontsize=FS_DENSE)
            prov.append({"panel": "a" if p_idx == 0 else "b", "series": f"sim_{fam}_{metric}",
                         "item": metric, "value": f"n_def={len(def_vals)};n_undef={undef_n}",
                         "ci_or_extra": f"vals={[round(v,3) for v in def_vals]}",
                         "source": "results/benchmark/confirm/figures/F3.provenance.tsv"})
        ax.set_xticks([0, 1])
        ax.set_xticklabels(["$D$", "$E$"])
        ax.set_xlim(-0.55, 1.55)
        ax.set_ylim(-3.50, 3.60)
        if p_idx == 0:
            ax.set_ylabel("Simulation timing estimate")
        panel_tag(fig, tag_x, 0.145, "a" if p_idx == 0 else "b", title)

    # ── Panel c: earliest-third reference skill against later-sample depth (20 new seeds per setting) ──
    C_TOP = TOP_T + 0.155                       # panel c's title takes two lines
    ax_t = ax_at(fig, 5.32, C_TOP, RX - 5.32, TOP_T + TOP_H - C_TOP)
    clean_ax(ax_t, grid_axis="y")
    ref_line(ax_t, y=0.0)
    gate = json.loads(TIMING_DEPTH.read_text())
    assert gate["any_depth_passed"] is False and gate["passing_depths_any"] == []
    cells = {(c["family"], c["level"], c["later_scale"]): c for c in gate["cells"]}
    assert len(cells) == 12
    depth_series = (
        ("wf", "calibrated", INK, "o", True, -0.12, "Wright–Fisher, calibrated"),
        ("wf", "higher", INK, "o", False, -0.04, "Wright–Fisher, full signal"),
        ("diffusion", "calibrated", GREY, "s", True, 0.04, "Diffusion, calibrated"),
        ("diffusion", "higher", GREY, "s", False, 0.12, "Diffusion, full signal"),
    )
    depths = (1.0, 4.0, 8.0)
    leg_t = []
    for fam, level, col, mk, filled, off, lbl in depth_series:
        xs, ys = [], []
        for i, dep in enumerate(depths):
            c = cells[(fam, level, dep)]
            e = c["tertile_equal_clones"]["earliest"]
            assert not c["passes_gate"]
            xs.append(i + off)
            ys.append(e["mean"])
            ax_t.plot([i + off] * 2, e["ci95"], color=col, lw=0.9, zorder=3)
            prov.append({"panel": "c", "series": f"{fam}_{level}", "item": f"depth {dep:g}x",
                         "value": f"{e['mean']:.4f}", "ci_or_extra": f"ci95={e['ci95']};seeds_gt0_max={e['gt0_seeds_max']};"
                                                               f"readable={c['readable_share']:.4f}",
                         "source": "results/benchmark/beside/timing_depth/gate_scores.json"})
        ls = "-" if filled else "--"
        ax_t.plot(xs, ys, color=col, lw=1.1, ls=ls, zorder=3)
        ax_t.scatter(xs, ys, marker=mk, s=msize(mk, 26), linewidths=1.0, zorder=4,
                     facecolors=col if filled else WHITE, edgecolors=col)
        leg_t.append(Line2D([0], [0], color=col, ls=ls, lw=1.1, marker=mk, ms=4.8 * math.sqrt(MARKER_SCALE[mk]),
                            mfc=col if filled else WHITE, mec=col, mew=1.0, label=lbl))
    readable = max(c["readable_share"] for c in gate["cells"])
    ax_t.set_xticks(range(len(depths)))
    ax_t.set_xticklabels(["1×", "4×", "8×"])
    ax_t.set_xlim(-0.4, len(depths) - 0.6)
    ax_t.set_ylim(-0.30, 0.075)
    ax_t.set_xlabel("Later cells sampled (× calibrated depth)", loc="right")
    ax_t.set_ylabel("Reference skill, earliest third")
    ax_t.text(0.99, 0.985, f"readable readings ≤ {100 * readable:.1f}%", transform=ax_t.transAxes,
              ha="right", va="top", fontsize=FS_DENSE)
    ax_t.legend(handles=leg_t, loc="lower right", handlelength=2.0, borderaxespad=0.15)
    panel_tag(fig, 4.66, 0.145, "c", "Earliest third below zero")
    fig_text(fig, 4.66 + 0.175, 0.145 + 0.155, "at every depth", fontsize=FS_TITLE)

    # ── Panel d: Paired cytokine response slopes (unbounded CIs) ──
    D_YLIM = (-0.55, 7.95)                      # the top band holds the key
    ax_c = ax_at(fig, 0.86, BOT_T, 2.59, BOT_H)
    clean_ax(ax_c, grid_axis="x")
    ax_c.axvline(0.0, color=GREY_LT, linewidth=0.6, zorder=1, ymax=yfrac(*D_YLIM, 6.45))
    ref_line(ax_c, x=1.0, ymax=yfrac(*D_YLIM, 6.45))

    snap7 = ["cellrank", "palantir", "pba", "fatecompass", "statot", "stemnet", "scrl"]
    pairs = [
        ("full cocktail | G-csf", "Cocktail–G-CSF (12 clones)", INK, "o", +0.17),
        ("full cocktail | M-csf", "Cocktail–M-CSF (24 clones)", GREY_DK, "s", 0.0),
        ("G-csf | M-csf", "G-CSF–M-CSF (26 clones)", GREY, "^", -0.17),
    ]
    pair_rows = {(r["pair_or_medium"], r["entrant"]): r for r in ct if r["part"] == "pair"}
    yc = np.arange(len(snap7))[::-1]
    for mi, m in enumerate(snap7):
        y = yc[mi]
        for pkey, _, col, mk, off in pairs:
            r = pair_rows.get((pkey, m))
            if not r or r["slope"] in ("", "—"):
                continue
            sl = float(r["slope"])
            ci_txt = r["slope_ci95"]
            if "∞" in ci_txt:
                ax_c.annotate("", xy=(1.22, y + off), xytext=(-0.62, y + off),
                              arrowprops=dict(arrowstyle="<->", color=col, lw=0.8, ls=":"), zorder=2)
            else:
                ci = parse_ci(ci_txt)
                if ci:
                    ax_c.plot([max(ci[0], -0.62), min(ci[1], 1.22)], [y + off, y + off], color=col, lw=1.1, zorder=3)
            ax_c.scatter([max(min(sl, 1.18), -0.58)], [y + off], marker=mk, color=col, edgecolors=WHITE,
                         s=msize(mk, 26), linewidths=0.4, zorder=4)
            prov.append({"panel": "d", "series": f"pair_{pkey}", "item": m,
                         "value": f"{sl:.4f}", "ci_or_extra": ci_txt,
                         "source": "results/benchmark/beside/round2/cytokine/table.tsv"})
    ax_c.set_yticks(yc)
    ax_c.set_yticklabels([METHOD_NAMES[m] for m in snap7])
    ax_c.set_xlim(-0.68, 1.28)
    ax_c.set_ylim(*D_YLIM)
    ax_c.set_xlabel("Paired response slope (dotted arrows, unbounded interval)")
    leg_c = [Line2D([0], [0], color=col, marker=mk, ms=5.0 * math.sqrt(MARKER_SCALE[mk]), mec=WHITE, mew=0.4,
                    lw=1.1, label=lbl) for _, lbl, col, mk, _ in pairs]
    ax_c.legend(handles=leg_c, loc="upper left", handlelength=1.4, borderaxespad=0.1)
    panel_tag(fig, 0.02, BOT_T - 0.10, "d", "Cytokine paired-medium response slopes")

    # ── Panel e: Per-medium cell coverage across all five cytokine media (rows level with panel d) ──
    upi = (D_YLIM[1] - D_YLIM[0]) / BOT_H                   # panel d units per inch
    e_bot = BOT_T + BOT_H - (-0.5 - D_YLIM[0]) / upi
    e_h = 7.0 / upi
    ax_d = ax_at(fig, 4.42, e_bot - e_h, RX - 4.42, e_h)
    med_ord = ["full cocktail", "G-csf", "M-csf", "Epo", "SCF"]
    med_rows = {(r["pair_or_medium"], r["entrant"]): r for r in ct if r["part"] == "medium"}
    cmat = np.full((len(snap7), len(med_ord)), np.nan)
    for i, m in enumerate(snap7):
        for j, mn in enumerate(med_ord):
            r = med_rows.get((mn, m))
            if r and r["coverage"] not in ("", "—"):
                cmat[i, j] = float(r["coverage"]) * 100.0
                prov.append({"panel": "e", "series": f"coverage_{mn}", "item": m,
                             "value": f"{cmat[i,j]:.1f}%", "ci_or_extra": "",
                             "source": "results/benchmark/beside/round2/cytokine/table.tsv"})
    ax_d.imshow(cmat, cmap=SEQ_CMAP, vmin=0, vmax=100, aspect="auto", interpolation="nearest")
    ax_d.grid(False)
    ax_d.set_xticks(np.arange(-0.5, len(med_ord), 1), minor=True)
    ax_d.set_yticks(np.arange(-0.5, len(snap7), 1), minor=True)
    ax_d.grid(which="minor", color=WHITE, linewidth=0.9, zorder=3)
    ax_d.tick_params(which="minor", length=0)

    for i in range(len(snap7)):
        for j in range(len(med_ord)):
            v = cmat[i, j]
            if not np.isnan(v):
                ax_d.text(j, i, f"{v:.0f}%", ha="center", va="center", fontsize=FS_DENSE, zorder=4)
    ax_d.set_xticks(np.arange(len(med_ord)))
    ax_d.set_xticklabels([MEDIA_LABELS[m] for m in med_ord], fontsize=FS_DENSE)
    ax_d.set_yticks(np.arange(len(snap7)))
    ax_d.set_yticklabels([METHOD_NAMES[m] for m in snap7])
    ax_d.axvline(2.5, color=INK, linewidth=1.0, linestyle="--", zorder=5)   # fewer than 50 clones to the right
    ax_d.tick_params(which="major", length=0, pad=2.5)
    for sp in ax_d.spines.values():
        sp.set_visible(True)
        sp.set_linewidth(0.6)
        sp.set_color(INK)
    panel_tag(fig, 3.62, BOT_T - 0.10, "e", "Per-medium scored-cell coverage (%)")

    save_figure(fig, "FigS4_commitment_cytokine_detail", prov)


# ═════════════════════════════════════════════════════════════════════════════
# SINGLE-FILE SELF-CONTAINED HTML BUNDLE (scRL2-figures.html)
# ═════════════════════════════════════════════════════════════════════════════
FIGURE_CATALOG = [
    ("Fig1_schematic", "Figure 1"),
    ("Fig2_accuracy_cap", "Figure 2"),
    ("Fig3_scaling_calibration", "Figure 3"),
    ("Fig4_embedding_stability", "Figure 4"),
    ("Fig5_propensity_timing", "Figure 5"),
    ("Fig6_scalability_cytokine", "Figure 6"),
    ("FigS1_accuracy_sensitivities", "Supplementary Figure S1"),
    ("FigS2_settings_ranking_transfer", "Supplementary Figure S2"),
    ("FigS3_perturbation_embedding", "Supplementary Figure S3"),
    ("FigS4_commitment_cytokine_detail", "Supplementary Figure S4"),
    ("FigS5_growth_kernels_via", "Supplementary Figure S5"),
]


def _tex_to_text(tex: str) -> str:
    out = re.sub(r"\\(?:ref|label|cite[pt]?)\{[^}]*\}", "", tex)
    for a, b in (("$\\ge$", "\u2265"), ("$\\le$", "\u2264"), ("$>$", ">"), ("$<$", "<"), ("\\times", "\u00d7"),
                 ("\\pm", "\u00b1"), ("\\%", "%"), ("---", "\u2014"), ("--", "\u2013"), ("~", " "), ("\\,", " "), ("\\ge", "\u2265"),
                 ("\\le", "\u2264"), ("\\dagger", "\u2020"), ("\\ddagger", "\u2021")):
        out = out.replace(a, b)
    out = re.sub(r"\\emph\{([^}]*)\}", r"\1", out)
    out = out.replace("$", "").replace("{", "").replace("}", "")
    return re.sub(r"\s+", " ", out).strip()


def _manuscript_captions() -> dict[str, tuple[str, str]]:
    """Titles and captions as printed: main figures from latex/main.tex, supplementary ones from SUPPLEMENT.md."""
    tex = (MANUSCRIPT_DIR / "latex" / "main.tex").read_text(encoding="utf-8")
    caps: dict[str, tuple[str, str]] = {}
    for m in re.finditer(r"\\figfile\{(\w+)\}\{[^}]*\}\s*\\caption\{(.*?)\\label\{", tex, re.S):
        title, _, rest = _tex_to_text(m.group(2)).partition(". ")
        caps[m.group(1)] = (title.rstrip("."), rest)
    sup = (MANUSCRIPT_DIR / "SUPPLEMENT.md").read_text(encoding="utf-8")
    for m in re.finditer(r"^### Figure S\d+\. (.+?)\n\n!\[[^\]]*\]\(figures/(\w+)\.png\)", sup, re.M):
        caps[m.group(2)] = (m.group(1).rstrip("."), "")
    return caps


def build_html_bundle() -> None:
    nav_links = []
    cards = []
    caps = _manuscript_captions()
    for idx, (stem, label) in enumerate(FIGURE_CATALOG):
        title, caption = caps.get(stem, (label, ""))   # a new figure before SUPPLEMENT.md is rebuilt
        svg_path = FIG_OUT / f"{stem}.svg"
        if not svg_path.exists():
            raise FileNotFoundError(f"Missing SVG for HTML bundle: {svg_path}")
        raw_svg = svg_path.read_text(encoding="utf-8")
        svg_clean = re.sub(r"<\?xml[^>]*\?>\s*", "", raw_svg)
        svg_clean = re.sub(r"<!DOCTYPE[^>]*>\s*", "", svg_clean)
        svg_clean = svg_clean.replace("</script>", "<\\/script>")
        fid = f"fig-{idx + 1}"
        nav_links.append(f'<a class="pill" href="#{fid}">{html.escape(label)}</a>')
        cards.append(f"""
  <section class="card" id="{fid}">
    <div class="card-head">
      <div>
        <span class="badge">{html.escape(label)}</span>
        <span class="card-title">{html.escape(title)}</span>
      </div>
      <button class="dl-btn" data-target="{fid}" data-file="{stem}.svg">Download SVG</button>
    </div>
    <div class="stage">
{svg_clean}
    </div>
    <p class="caption"><strong>{html.escape(label)}. {html.escape(title)}.</strong> {html.escape(caption)}</p>
  </section>""")

    doc = f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8"/>
<meta name="viewport" content="width=device-width, initial-scale=1"/>
<title>Single-cell fate-probability methods rarely predict clonal output better than terminal-cell abundance — Vector Figure Suite</title>
<style>
  * {{ box-sizing: border-box; }}
  body {{ margin: 0; background: #F1F5F9; color: #1E242B; font-family: Arial, Liberation Sans, Helvetica, sans-serif; line-height: 1.45; }}
  header {{ position: sticky; top: 0; z-index: 20; background: #1F4E79; color: #FFFFFF; padding: 12px 20px; box-shadow: 0 2px 8px rgba(15,23,42,0.16); }}
  .hdr-top {{ max-width: 1180px; margin: 0 auto; display: flex; justify-content: space-between; align-items: baseline; flex-wrap: wrap; gap: 8px; }}
  h1 {{ margin: 0; font-size: 16px; font-weight: 700; letter-spacing: 0.2px; }}
  .sub {{ font-size: 12px; color: #D8E6F2; }}
  nav {{ max-width: 1180px; margin: 8px auto 0; display: flex; flex-wrap: wrap; gap: 6px; }}
  .pill {{ color: #FFFFFF; background: rgba(255,255,255,0.14); text-decoration: none; font-size: 11.5px; font-weight: 700; padding: 4px 10px; border-radius: 999px; border: 1px solid rgba(255,255,255,0.22); }}
  .pill:hover {{ background: rgba(255,255,255,0.28); }}
  main {{ max-width: 1180px; margin: 18px auto 40px; padding: 0 16px; display: flex; flex-direction: column; gap: 22px; }}
  .card {{ background: #FFFFFF; border: 1px solid #CBD5E1; border-radius: 10px; padding: 18px 20px; box-shadow: 0 2px 8px rgba(15,23,42,0.05); scroll-margin-top: 96px; }}
  .card-head {{ display: flex; justify-content: space-between; align-items: center; gap: 12px; flex-wrap: wrap; margin-bottom: 12px; padding-bottom: 8px; border-bottom: 1px solid #E2E8F0; }}
  .badge {{ display: inline-block; background: #1F4E79; color: #FFFFFF; font-size: 11.5px; font-weight: 700; padding: 2px 8px; border-radius: 4px; margin-right: 8px; }}
  .card-title {{ font-size: 14.5px; font-weight: 700; color: #1F4E79; }}
  .dl-btn {{ background: #0E7C61; color: #FFFFFF; border: none; border-radius: 5px; padding: 6px 12px; font-size: 12px; font-weight: 700; cursor: pointer; }}
  .dl-btn:hover {{ background: #0A5E49; }}
  .stage {{ width: 100%; overflow-x: auto; background: #FFFFFF; border: 1px solid #E6EAF0; border-radius: 6px; padding: 8px; }}
  .stage svg {{ display: block; width: 100%; max-width: 1080px; height: auto; margin: 0 auto; }}
  .caption {{ margin: 12px 0 0; font-size: 12.5px; color: #334155; }}
  footer {{ max-width: 1180px; margin: 0 auto 28px; padding: 0 16px; font-size: 11.5px; color: #5A6577; text-align: center; }}
</style>
</head>
<body>
<header>
  <div class="hdr-top">
    <h1>Single-cell fate-probability methods rarely predict clonal output better than terminal-cell abundance — Vector Figure Suite</h1>
    <div class="sub">Zeyu Fu (2026) · Briefings in Bioinformatics · Self-contained offline SVG bundle (6 Main + 5 Supplementary Figures)</div>
  </div>
  <nav>{"".join(nav_links)}</nav>
</header>
<main>{"".join(cards)}
</main>
<footer>All vector figures are embedded inline with zero external dependencies. Click any "Download SVG" button to extract an individual publication-ready vector file.</footer>
<script>
document.querySelectorAll('.dl-btn').forEach(function (btn) {{
  btn.addEventListener('click', function () {{
    var sec = document.getElementById(btn.getAttribute('data-target'));
    var svg = sec.querySelector('.stage svg');
    if (!svg) return;
    var src = '<?xml version="1.0" encoding="UTF-8"?>\\n' + svg.outerHTML;
    var blob = new Blob([src], {{ type: 'image/svg+xml;charset=utf-8' }});
    var a = document.createElement('a');
    a.href = URL.createObjectURL(blob);
    a.download = btn.getAttribute('data-file');
    a.click();
    URL.revokeObjectURL(a.href);
  }});
}});
</script>
</body>
</html>
"""
    out_html = FIG_OUT / "scRL2-figures.html"
    out_html.write_text(doc, encoding="utf-8")
    print(f"  Built {out_html.name} ({out_html.stat().st_size:,} B, {len(FIGURE_CATALOG)} embedded SVGs)")


def main() -> None:
    print("Generating cohesive scRL2 figure suite (SVG + PDF + 300-dpi PNG + provenance)...")
    if not (FIG_OUT / "Fig1_schematic.svg").exists():
        import subprocess
        subprocess.run([sys.executable, str(MANUSCRIPT_DIR / "latex" / "make_fig1_schematic.py")], check=True)
    make_fig2()
    make_fig3()
    make_fig4()
    make_fig5()
    make_fig6()
    make_figS1()
    make_figS2()
    make_figS3()
    # Supplementary Figs S2 and S5 and the HTML bundle of all figures come from make_supp_figures.py, run next.
    print("Done.")


if __name__ == "__main__":
    main()
