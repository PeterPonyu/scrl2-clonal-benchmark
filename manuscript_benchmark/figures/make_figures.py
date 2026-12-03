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

# ── Typography & Matplotlib global style (1:1 BiB 174 mm = 6.85 in print) ───
FIG_W = 6.85
mpl.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Liberation Sans", "DejaVu Sans"],
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "svg.fonttype": "none",
    "font.size": 7.5,
    "axes.titlesize": 8.0,
    "axes.titleweight": "bold",
    "axes.labelsize": 7.5,
    "axes.labelcolor": "#1E242B",
    "axes.edgecolor": "#334155",
    "axes.linewidth": 0.75,
    "axes.facecolor": "#FFFFFF",
    "figure.facecolor": "#FFFFFF",
    "xtick.labelsize": 6.8,
    "ytick.labelsize": 6.8,
    "xtick.color": "#334155",
    "ytick.color": "#334155",
    "xtick.major.width": 0.65,
    "ytick.major.width": 0.65,
    "xtick.major.size": 3.0,
    "ytick.major.size": 3.0,
    "legend.fontsize": 6.5,
    "legend.frameon": False,
    "grid.color": "#E6EAF0",
    "grid.linewidth": 0.55,
    "mathtext.fontset": "dejavusans",
})

# ── Cohesive Okabe–Ito / Nature-BiB Palette ──────────────────────────────────
NAVY = "#1F4E79"
VERM = "#D55E00"
TEAL = "#009E73"
TEAL_DK = "#0E7C61"
AMBER = "#E69F00"
AMBER_DK = "#B45309"
SKY = "#56B4E9"
PLUM = "#7B4B94"
SLATE = "#5A6577"
INK = "#1E242B"
GRID = "#E6EAF0"

DIV_CMAP = LinearSegmentedColormap.from_list(
    "bib_diverging",
    [(0.0, "#A83214"), (0.35, "#E07A52"), (0.72, "#F6CFC0"), (0.806, "#FFFFFF"),
     (0.90, "#97D8C4"), (1.0, "#0C7759")],
)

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
METHOD_COLORS = {
    "cellrank": "#1F4E79",
    "palantir": "#56B4E9",
    "pba": "#009E73",
    "fatecompass": "#66A61E",
    "statot": "#0072B2",
    "stemnet": "#CC79A7",
    "slingshot": "#8C6D31",
    "scrl": "#D55E00",
    "moscot": "#7B4B94",
    "wot": "#E69F00",
    "prescient": "#475569",
}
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
    "UMAP seeds @umap2": "2D UMAP random seed",
    "keep 0.5 @pca": "50% subsample (50 PCs)",
    "root": "Alternate root cell",
    "keep 0.9 @umap2": "90% subsample (2D UMAP)",
    "keep 0.9 @umap3": "90% subsample (3D UMAP)",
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
        ax.grid(True, axis=grid_axis, color=GRID, linewidth=0.55, zorder=0)
        ax.set_axisbelow(True)


def panel_tag(ax: plt.Axes, letter: str, title: str = "", dx: float = -0.14, dy: float = 1.05, gap: float = 0.065) -> None:
    ax.text(dx, dy, letter, transform=ax.transAxes, fontsize=10.0, fontweight="bold",
            color=INK, va="bottom", ha="left")
    if title:
        ax.text(dx + gap, dy + 0.004, title, transform=ax.transAxes, fontsize=7.8,
                fontweight="bold", color=NAVY, va="bottom", ha="left")


def save_figure(fig: plt.Figure, stem: str, prov_rows: list[dict[str, str]]) -> None:
    FIG_OUT.mkdir(parents=True, exist_ok=True)
    LATEX_FIG.mkdir(parents=True, exist_ok=True)
    svg_p = FIG_OUT / f"{stem}.svg"
    pdf_p = FIG_OUT / f"{stem}.pdf"
    png_p = FIG_OUT / f"{stem}.png"
    prov_p = FIG_OUT / f"{stem}.provenance.tsv"

    fig.savefig(svg_p, format="svg", bbox_inches="tight", pad_inches=0.06)
    svg_txt = svg_p.read_text(encoding="utf-8")
    svg_txt = svg_txt.replace("'Liberation Sans'", "'Arial', 'Liberation Sans', Helvetica, sans-serif")
    svg_p.write_text(svg_txt, encoding="utf-8")
    fig.savefig(pdf_p, format="pdf", bbox_inches="tight", pad_inches=0.06)
    fig.savefig(png_p, format="png", dpi=300, bbox_inches="tight", pad_inches=0.06)
    shutil.copy2(pdf_p, LATEX_FIG / f"{stem}.pdf")
    shutil.copy2(svg_p, LATEX_FIG / f"{stem}.svg")

    with prov_p.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["panel", "series", "item", "value", "ci_or_extra", "source"], delimiter="\t")
        w.writeheader()
        w.writerows(prov_rows)
    plt.close(fig)
    print(f"  Built {stem} ({len(prov_rows)} provenance rows)")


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

    cohorts_all = ["C2", "C3", "C4", "C5", "C8", "C1", "C7", "B1", "B2", "B6", "B9", "B11"]
    elig5 = ["C2", "C3", "C4", "C5", "C8"]

    fig = plt.figure(figsize=(FIG_W, 7.25))
    gs = gridspec.GridSpec(
        2, 2, figure=fig,
        height_ratios=[1.22, 1.0],
        width_ratios=[1.12, 1.0],
        hspace=0.47, wspace=0.34,
        left=0.13, right=0.985, top=0.89, bottom=0.115,
    )

    # ── Panel a: Diverging Brier-skill heatmap across all 12 clonal cohorts ──
    ax_a = fig.add_subplot(gs[0, :])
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

    norm = TwoSlopeNorm(vmin=-2.5, vcenter=0.0, vmax=0.6)
    masked = np.ma.masked_invalid(mat)
    cmap = DIV_CMAP.copy()
    cmap.set_bad(color="#F1F5F9")
    im = ax_a.imshow(np.clip(masked, -2.5, 0.6), cmap=cmap, norm=norm, aspect="auto", interpolation="nearest")
    ax_a.grid(False)

    for i in range(len(METHOD_ORDER)):
        for j in range(len(cohorts_all)):
            val = mat[i, j]
            if np.isnan(val):
                ax_a.add_patch(mpatches.Rectangle(
                    (j - 0.5, i - 0.5), 1, 1, facecolor="#EEF2F6", edgecolor="#CBD5E1",
                    linewidth=0.4, hatch="////", zorder=2,
                ))
                ax_a.text(j, i, "—", ha="center", va="center", fontsize=6.4, color="#94A3B8", zorder=3)
            else:
                txt = f"{val:+.2f}" if abs(val) < 9.95 else f"{val:.1f}"
                if ci_const[i, j] and j < 5:
                    txt += "**"
                elif ci_pos[i, j] and j < 5:
                    txt += "*"
                dark_bg = (val <= -1.45) or (val >= 0.48)
                tcol = "#FFFFFF" if dark_bg else INK
                weight = "bold" if (ci_pos[i, j] and j < 5) else "normal"
                ax_a.text(j, i, txt, ha="center", va="center", fontsize=5.8,
                          color=tcol, fontweight=weight, zorder=4)
                if ci_pos[i, j] and j < 5:
                    ax_a.add_patch(mpatches.Rectangle(
                        (j - 0.48, i - 0.48), 0.96, 0.96, fill=False,
                        edgecolor="#0B5345" if ci_const[i, j] else TEAL_DK,
                        linewidth=1.15 if ci_const[i, j] else 0.85, zorder=5,
                    ))

    ax_a.set_xticks(np.arange(len(cohorts_all)))
    ax_a.set_xticklabels([COHORT_TINY[c] for c in cohorts_all], fontsize=6.3)
    ax_a.set_yticks(np.arange(len(METHOD_ORDER)))
    ylabels = [f"• {METHOD_NAMES[m]}" if m in COMMON8 else f"  {METHOD_NAMES[m]}" for m in METHOD_ORDER]
    ax_a.set_yticklabels(ylabels, fontsize=6.8)
    ax_a.set_xticks(np.arange(-0.5, len(cohorts_all), 1), minor=True)
    ax_a.set_yticks(np.arange(-0.5, len(METHOD_ORDER), 1), minor=True)
    ax_a.grid(which="minor", color="#FFFFFF", linewidth=0.8, zorder=3)
    ax_a.tick_params(which="minor", length=0)
    ax_a.tick_params(which="major", length=0, pad=3)

    for xv in (4.5, 6.5):
        ax_a.axvline(xv, color=INK, linewidth=1.35, zorder=6)
    ax_a.axhline(7.5, color=INK, linewidth=0.95, linestyle="--", zorder=6)

    # Top group banners sitting cleanly below colorbar row
    banners = [
        (0, 4, "Eligible longitudinal (primary, n = 5)", "#EDF4FA", NAVY),
        (5, 6, "Excluded / sorted (2)", "#F8FAFC", SLATE),
        (7, 11, "Single-harvest Tier 1b (n = 5)", "#F8FAFC", SLATE),
    ]
    for x0, x1, label, bg, fg in banners:
        ax_a.add_patch(mpatches.FancyBboxPatch(
            (x0 - 0.45, -1.25), (x1 - x0) + 0.9, 0.56,
            boxstyle="round,pad=0.04,rounding_size=0.08",
            facecolor=bg, edgecolor="#CBD5E1", linewidth=0.6, clip_on=False, zorder=7,
        ))
        ax_a.text((x0 + x1) / 2, -0.97, label, ha="center", va="center",
                  fontsize=6.4, fontweight="bold", color=fg, clip_on=False, zorder=8)

    # Header + colorbar sitting cleanly on their own top strip above banners
    fig.text(0.015, 0.968, "a", fontsize=10.2, fontweight="bold", color=INK, va="center")
    fig.text(0.036, 0.969, "Clonal Brier skill at 12,000-cell cap (• common-8; * CI > 0; ** CI > constant)",
             fontsize=7.6, fontweight="bold", color=NAVY, va="center")
    cax = fig.add_axes([0.78, 0.960, 0.20, 0.014])
    cb = fig.colorbar(im, cax=cax, orientation="horizontal", ticks=[-2.5, -1.25, 0.0, 0.3, 0.6])
    cb.ax.set_xticklabels(["≤−2.5", "−1.25", "0", "+0.3", "+0.6"], fontsize=5.6)
    cb.ax.tick_params(length=2, pad=1.2)
    cb.outline.set_linewidth(0.5)
    fig.text(0.772, 0.967, "Skill", ha="right", va="center", fontsize=6.4, fontweight="bold", color=INK)

    for sp in ax_a.spines.values():
        sp.set_linewidth(0.6)
        sp.set_color("#94A3B8")

    # ── Panel b: Cohort medians across three method panels (absorbs Table 3!) ──
    ax_b = fig.add_subplot(gs[1, 0])
    clean_ax(ax_b, grid_axis="x")
    ax_b.axvline(0.0, color=INK, linestyle="--", linewidth=0.9, zorder=1)
    ax_b.axvspan(-1.60, 0.0, color="#FFF7F4", alpha=0.55, zorder=0)
    ax_b.axvspan(0.0, 0.35, color="#F0FAF6", alpha=0.55, zorder=0)

    y_pos = np.arange(len(elig5))[::-1]
    for idx, ds in enumerate(elig5):
        row = med["datasets"][ds]
        y = y_pos[idx]
        c8_m = row["common_method_median"]
        c8_lo, c8_hi = row["common_method_clone_ci95"]
        av_m = row["matched_median"]
        av_lo, av_hi = row["median_clone_ci95"]
        hi90 = row["high_coverage_median"]

        ax_b.plot([av_lo, av_hi], [y - 0.16, y - 0.16], color=VERM, linewidth=1.2, alpha=0.85, zorder=3)
        ax_b.scatter([av_m], [y - 0.16], color="#FFFFFF", edgecolor=VERM, s=22, linewidth=1.2, zorder=4)
        ax_b.scatter([hi90], [y - 0.31], color=TEAL, marker="^", s=22, zorder=4)
        ax_b.plot([c8_lo, c8_hi], [y + 0.08, y + 0.08], color=NAVY, linewidth=2.0, zorder=5)
        ax_b.scatter([c8_m], [y + 0.08], color=NAVY, marker="D", s=28, zorder=6)

        lbl = f"{c8_m:+.3f} [{c8_lo:+.3f}, {c8_hi:+.3f}]".replace("-", "−")
        if ds == "C5":
            ax_b.text(c8_hi + 0.04, y + 0.18, lbl, ha="left", va="center", fontsize=5.7, fontweight="bold", color=NAVY)
        elif ds == "C2":
            ax_b.text(c8_lo - 0.05, y + 0.14, lbl, ha="right", va="center", fontsize=5.7, fontweight="bold", color=NAVY)
        else:
            ax_b.text(c8_lo - 0.04, y + 0.24, lbl, ha="right", va="center", fontsize=5.7, fontweight="bold", color=NAVY)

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
    ax_b.set_yticklabels([f"{COHORT_SHORT[d]}\n(n = {med['datasets'][d]['scored_clones']})" for d in elig5], fontsize=6.3)
    ax_b.set_xlim(-1.58, 0.35)
    ax_b.set_ylim(-0.55, 4.55)
    ax_b.set_xlabel("Cohort median Brier skill (95% paired clone bootstrap)")
    leg_b = [
        Line2D([0], [0], color=NAVY, marker="D", markersize=4.5, lw=1.7, label="Common-8 (printed)"),
        Line2D([0], [0], color=VERM, marker="o", mfc="#FFFFFF", markersize=4.3, lw=1.2, label="All available"),
        Line2D([0], [0], color="none", marker="^", mfc=TEAL, mec=TEAL, markersize=4.8, label="≥90% cov."),
    ]
    ax_b.legend(handles=leg_b, loc="upper center", bbox_to_anchor=(0.45, -0.20), ncol=3,
                fontsize=5.8, handletextpad=0.3, columnspacing=0.8)
    panel_tag(ax_b, "b", "Cohort medians across method panels", dx=-0.27, dy=1.085, gap=0.065)

    # ── Panel c: Reference comparators across the five eligible cohorts ──
    ax_c = fig.add_subplot(gs[1, 1])
    clean_ax(ax_c, grid_axis="x")
    ax_c.axvline(0.0, color=INK, linestyle="--", linewidth=0.9, zorder=1)
    ax_c.axvspan(0.0, 1.0, color="#F0FAF6", alpha=0.55, zorder=0)

    ref_specs = [
        ("reference trained on clones", "Cross-fitted kNN", TEAL_DK, "s", +0.26),
        ("equal-training kNN", "Equal-training kNN", SKY, "^", +0.13),
        ("clone-mean constant", "Clone-mean constant", AMBER_DK, "D", 0.0),
        ("LineageOT (held-out clones)", "LineageOT (test)", PLUM, "P", -0.13),
        ("undirected absorption", "Undirected absorption", SLATE, "o", -0.26),
    ]
    for idx, ds in enumerate(elig5):
        y = y_pos[idx]
        for key, label, col, mk, off in ref_specs:
            r = t2b_ref.get((ds, key))
            if not r or r["skill"] in ("", "—"):
                continue
            val = float(r["skill"])
            ci = parse_ci(r["skill_ci95"])
            if ci:
                ax_c.plot([max(ci[0], -1.2), min(ci[1], 0.98)], [y + off, y + off],
                          color=col, linewidth=1.05, alpha=0.85, zorder=3)
            ax_c.scatter([val], [y + off], color=col, marker=mk, s=22,
                         edgecolor="#FFFFFF", linewidth=0.35, zorder=4)
            prov.append({"panel": "c", "series": key, "item": ds,
                         "value": f"{val:.4f}", "ci_or_extra": r["skill_ci95"],
                         "source": "results/benchmark/beside/report/T2-beside.tsv"})
        rcent = t2b_ref.get((ds, "nearest centroid"))
        if rcent and rcent["skill"] not in ("", "—"):
            cv = float(rcent["skill"])
            if cv < -1.15:
                # Place centroid note cleanly where no bar overlaps
                y_note = y - 0.40 if ds in ("C3", "C8") else y - 0.36
                ax_c.text(-1.17, y_note, f"← Centroid {cv:.2f}".replace("-", "−"),
                          fontsize=5.2, color="#788496", ha="left", va="center", style="italic")
            else:
                ax_c.scatter([cv], [y - 0.36], color="#788496", marker="x", s=18, zorder=4)
            prov.append({"panel": "c", "series": "nearest centroid", "item": ds,
                         "value": f"{cv:.4f}", "ci_or_extra": rcent["skill_ci95"],
                         "source": "results/benchmark/beside/report/T2-beside.tsv"})

    ax_c.set_yticks(y_pos)
    ax_c.set_yticklabels([COHORT_SHORT[d].split(" (")[0] for d in elig5], fontsize=6.3)
    ax_c.set_xlim(-1.20, 0.98)
    ax_c.set_ylim(-0.55, 4.55)
    ax_c.set_xlabel("Reference Brier skill (95% clone bootstrap)")
    leg_c = [
        Line2D([0], [0], color=col, marker=mk, markersize=4.3, lw=1.1, label=lbl)
        for _, lbl, col, mk, _ in ref_specs
    ]
    ax_c.legend(handles=leg_c, loc="upper center", bbox_to_anchor=(0.48, -0.19), ncol=3,
                fontsize=5.6, handletextpad=0.25, columnspacing=0.65)
    # Subtitle strip cleanly above plot box (zero overlap with data/centroid notes)
    ax_c.text(0.00, 1.015, "14/52 pairs > 0 · 11/52 CI > 0 · 6/52 CI > clone constant",
              transform=ax_c.transAxes, ha="left", va="bottom", fontsize=5.8, fontweight="bold",
              color=NAVY)
    panel_tag(ax_c, "c", "Reference comparators (eligible cohorts)", dx=-0.20, dy=1.085, gap=0.065)

    save_figure(fig, "Fig2_accuracy_cap", prov)


# ═════════════════════════════════════════════════════════════════════════════
# FIGURE 3: Larger snapshots (up to 65k) & clone-held-out calibration
# ═════════════════════════════════════════════════════════════════════════════
def make_fig3() -> None:
    prov: list[dict[str, str]] = []
    s_sizes = load_tsv(REPORTED / "S-sizes.tsv")
    sm = json.loads((REVIEW / "size_medians.json").read_text())
    cal = json.loads((REVIEW / "calibration.json").read_text())

    size_panels = [
        ("C2", "49,116", "Cytokine\n49,116 cells"),
        ("C2", "65,075", "Cytokine\n65,075 cells"),
        ("C3", "49,116", "CellTag LSK\n49,116 cells"),
        ("C5", "47,893", "CREST\n47,893 cells"),
        ("C8", "24,885", "Cord blood\n24,885 cells"),
    ]
    s_map = {}
    for r in s_sizes:
        cnt = r["larger"].split("(")[1].split(" cells)")[0]
        s_map[(r["dataset"], cnt, r["entrant"])] = r

    fig = plt.figure(figsize=(FIG_W, 7.10))
    gs_outer = gridspec.GridSpec(2, 1, figure=fig, height_ratios=[1.12, 1.0],
                                 hspace=0.40, left=0.145, right=0.985, top=0.895, bottom=0.115)

    # Top header & non-overlapping legend strip for Panel a
    fig.text(0.015, 0.968, "a", fontsize=10.2, fontweight="bold", color=INK, va="center")
    fig.text(0.036, 0.969, "Paired skill at 12,000-cell cap vs larger snapshots (same scored cells & fates)",
             fontsize=7.6, fontweight="bold", color=NAVY, va="center")
    leg_a = [
        Line2D([0], [0], color="none", marker="o", mfc="#FFFFFF", mec=INK, ms=4.3, label="12k cap"),
        Line2D([0], [0], color=TEAL, marker="o", mfc=TEAL, mec=INK, ms=4.3, lw=1.3, label="Improved"),
        Line2D([0], [0], color=VERM, marker="o", mfc=VERM, mec=INK, ms=4.3, lw=1.3, label="Worsened"),
        Line2D([0], [0], color="none", marker="o", mfc="none", mec=AMBER_DK, ms=5.8, mew=0.9, label="<50% cov."),
    ]
    fig.legend(handles=leg_a, loc="upper right", bbox_to_anchor=(0.985, 0.953), ncol=4,
               fontsize=5.8, handletextpad=0.25, columnspacing=0.75, frameon=False)

    # ── Panel a: 5 paired dumbbell columns ──
    gs_a = gridspec.GridSpecFromSubplotSpec(1, 5, subplot_spec=gs_outer[0], wspace=0.15)
    y_m = np.arange(len(METHOD_ORDER))[::-1]
    xlims_a = {
        ("C2", "49,116"): (-0.95, 0.42),
        ("C2", "65,075"): (-0.95, 0.42),
        ("C3", "49,116"): (-3.15, 0.45),
        ("C5", "47,893"): (-3.45, 0.50),
        ("C8", "24,885"): (-1.75, 0.88),
    }

    for p_idx, (ds, cnt, title) in enumerate(size_panels):
        ax = fig.add_subplot(gs_a[0, p_idx])
        clean_ax(ax, grid_axis="x")
        xlo, xhi = xlims_a[(ds, cnt)]
        ax.axvline(0.0, color=INK, linestyle="--", linewidth=0.8, zorder=1)
        ax.axvspan(0.0, xhi, color="#F0FAF6", alpha=0.5, zorder=0)

        for m_idx, m in enumerate(METHOD_ORDER):
            y = y_m[m_idx]
            r = s_map.get((ds, cnt, m))
            if not r:
                continue
            sk_l = float(r["skill_L"]) if r["skill_L"] not in ("", "—") else None
            sk_b = float(r["skill_larger"]) if r["skill_larger"] not in ("", "—") else None
            cov_l = float(r["coverage_L"]) if r["coverage_L"] not in ("", "—") else 1.0
            cov_b = float(r["coverage_larger"]) if r["coverage_larger"] not in ("", "—") else 1.0
            verdict = r.get("verdict_larger", "")

            if sk_l is not None and sk_b is not None:
                c_seg = TEAL if sk_b >= sk_l else VERM
                x1 = max(sk_l, xlo + 0.03 * (xhi - xlo))
                x2 = max(sk_b, xlo + 0.03 * (xhi - xlo))
                ax.plot([x1, x2], [y, y], color=c_seg, linewidth=1.55, zorder=3)
                ax.scatter([x1], [y], color="#FFFFFF", edgecolor=INK, s=22, linewidth=0.95, zorder=4)
                ax.scatter([x2], [y], color=c_seg, edgecolor=INK, s=26, linewidth=0.6, zorder=5)
                if cov_l < 0.5:
                    ax.scatter([x1], [y], facecolors="none", edgecolors=AMBER_DK, s=62, linewidth=0.9, zorder=6)
                if cov_b < 0.5:
                    ax.scatter([x2], [y], facecolors="none", edgecolors=AMBER_DK, s=62, linewidth=0.9, zorder=6)
                if sk_b < xlo:
                    ax.text(xlo + 0.05 * (xhi - xlo), y + 0.30, f"←{sk_b:.2f}".replace("-", "−"),
                            fontsize=5.1, color=VERM, fontweight="bold", ha="left", va="center")
                prov.append({"panel": "a", "series": f"{ds}_{cnt}", "item": m,
                             "value": f"{sk_l:.4f}->{sk_b:.4f}", "ci_or_extra": f"delta={r['larger_minus_L']}",
                             "source": "results/benchmark/beside/report/S-sizes.tsv"})
            else:
                if sk_l is not None:
                    ax.scatter([max(sk_l, xlo + 0.04 * (xhi - xlo))], [y],
                               color="#FFFFFF", edgecolor="#94A3B8", s=20, linewidth=0.9, zorder=4)
                if "memory" in verdict or "OOM" in verdict:
                    tag = "× OOM"
                elif "30 min" in verdict:
                    tag = "× >30m"
                elif "not started" in verdict:
                    tag = "× N/R"
                else:
                    tag = "× miss"
                # Place tag cleanly away from the open dot
                if sk_l is not None and (xhi - sk_l) < 0.36 * (xhi - xlo):
                    tx, ha_tag = xlo + 0.04 * (xhi - xlo), "left"
                else:
                    tx, ha_tag = xhi - 0.03 * (xhi - xlo), "right"
                ax.text(tx, y, tag, fontsize=5.1, color="#64748B", ha=ha_tag, va="center",
                        style="italic", bbox=dict(facecolor="#FFFFFF", alpha=0.80, edgecolor="none", pad=0.4), zorder=6)
                prov.append({"panel": "a", "series": f"{ds}_{cnt}_missing", "item": m,
                             "value": f"{sk_l if sk_l is not None else 'NA'}->NA", "ci_or_extra": verdict,
                             "source": "results/benchmark/beside/report/S-sizes.tsv"})

        ax.axhline(2.5, color="#CBD5E1", linewidth=0.7, linestyle=":")
        ax.set_xlim(xlo, xhi)
        ax.set_ylim(-0.65, len(METHOD_ORDER) - 0.35)
        ax.set_yticks(y_m)
        if p_idx == 0:
            ax.set_yticklabels([f"• {METHOD_NAMES[m]}" if m in COMMON8 else f"  {METHOD_NAMES[m]}" for m in METHOD_ORDER],
                               fontsize=6.4)
        else:
            ax.set_yticklabels([])
        ax.set_title(title, fontsize=6.8, fontweight="bold", color=NAVY, pad=4)
        ax.tick_params(axis="x", labelsize=5.9)
        if p_idx == 2:
            ax.set_xlabel("Brier skill (open: 12k cap; filled: larger snapshot)", fontsize=6.9)

    # ── Bottom row: Panel b (rank bounds) + Panel c (calibration) ──
    gs_bot = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=gs_outer[1], width_ratios=[1.0, 1.12], wspace=0.34)

    # ── Panel b: Post hoc eight-method median rank bounds ──
    ax_b = fig.add_subplot(gs_bot[0, 0])
    clean_ax(ax_b, grid_axis="x")
    ax_b.axvline(0.0, color=INK, linestyle="--", linewidth=0.9, zorder=1)
    ax_b.axvspan(-2.35, 0.0, color="#FFF7F4", alpha=0.55, zorder=0)
    ax_b.axvspan(0.0, 0.35, color="#F0FAF6", alpha=0.55, zorder=0)

    order_b = [
        ("C2", 49116, "Cytokine 49.1k\n(6/8 scored)"),
        ("C2", 65075, "Cytokine 65.1k\n(4/8 scored)"),
        ("C3", 49116, "CellTag LSK 49.1k\n(5/8 scored)"),
        ("C5", 47893, "CREST 47.9k\n(6/8 scored)"),
        ("C8", 24885, "Cord blood 24.9k\n(6/8 scored)"),
    ]
    sm_map = {(r["dataset"], r["cells"]): r for r in sm["comparisons"]}
    yb = np.arange(len(order_b))[::-1]

    for idx, (ds, cells, lbl) in enumerate(order_b):
        r = sm_map[(ds, cells)]
        y = yb[idx]
        lo, hi = r["larger_eight_rank_bounds"]
        u95 = r["upper_rank_bound_clone_u95"]
        pm_cap = r["paired_median_capped"]
        pm_lrg = r["paired_median_larger"]

        if lo is not None and hi is not None:
            col = NAVY if hi < 0 else AMBER_DK
            ax_b.barh(y, hi - lo, left=lo, height=0.34, color=col, alpha=0.22, edgecolor=col, linewidth=1.1, zorder=2)
            ax_b.plot([lo, hi], [y, y], color=col, linewidth=2.2, zorder=3)
            ax_b.scatter([pm_cap], [y], color="#FFFFFF", edgecolor=INK, s=24, linewidth=0.9, zorder=5)
            ax_b.scatter([pm_lrg], [y], color=col, edgecolor="#FFFFFF", s=28, linewidth=0.5, zorder=6)
            if u95 is not None:
                ax_b.plot([u95, u95], [y - 0.24, y + 0.24], color=VERM, linewidth=1.9, zorder=7)
                ax_b.scatter([u95], [y + 0.24], color=VERM, marker="v", s=16, zorder=7)
                txt = f"UB {hi:+.3f} (95% {u95:+.3f})".replace("-", "−")
                if ds == "C2" and cells == 49116:
                    ax_b.text(lo - 0.06, y, f"[{lo:+.3f}, {hi:+.3f}] · 95% {u95:+.3f}".replace("-", "−"),
                              ha="right", va="center", fontsize=5.6, color=AMBER_DK, fontweight="bold")
                elif ds == "C5":
                    ax_b.text(u95 + 0.06, y, txt, ha="left", va="center", fontsize=5.6, color=NAVY, fontweight="bold")
                else:
                    ax_b.text(u95 - 0.05, y + 0.35, txt, ha="right", va="center",
                              fontsize=5.6, color=NAVY, fontweight="bold")
        else:
            ax_b.annotate("", xy=(0.30, y), xytext=(-2.25, y),
                          arrowprops=dict(arrowstyle="<->", color="#94A3B8", lw=1.0, ls="--"), zorder=2)
            ax_b.scatter([pm_cap], [y], color="#FFFFFF", edgecolor=INK, s=24, linewidth=0.9, zorder=5)
            ax_b.scatter([pm_lrg], [y], color=SLATE, edgecolor="#FFFFFF", s=26, linewidth=0.5, zorder=6)
            ax_b.text(-1.15, y + 0.26, "Unbounded by rank alone (4/8 missing)",
                      ha="center", va="center", fontsize=5.6, color=SLATE, style="italic")

        prov.append({"panel": "b", "series": "rank_bounds_8", "item": f"{ds}_{cells}",
                     "value": f"[{lo}, {hi}]", "ci_or_extra": f"u95={u95}; paired={pm_cap:.4f}->{pm_lrg:.4f}",
                     "source": "manuscript_benchmark/reviews/round3_2026_12_02/size_medians.json"})

    ax_b.set_yticks(yb)
    ax_b.set_yticklabels([x[2] for x in order_b], fontsize=6.1)
    ax_b.set_xlim(-2.30, 0.35)
    ax_b.set_ylim(-0.55, 4.60)
    ax_b.set_xlabel("Eight-method median Brier skill rank bounds")
    leg_b = [
        mpatches.Patch(facecolor=NAVY, alpha=0.25, edgecolor=NAVY, label="Rank bounds"),
        Line2D([0], [0], color=VERM, marker="v", ms=4.2, lw=1.5, label="95% upper limit"),
        Line2D([0], [0], color="none", marker="o", mfc="#FFFFFF", mec=INK, ms=4.3, label="Paired med. (12k/lrg)"),
    ]
    ax_b.legend(handles=leg_b, loc="upper center", bbox_to_anchor=(0.45, -0.20), ncol=3,
                fontsize=5.6, handletextpad=0.3, columnspacing=0.6)
    panel_tag(ax_b, "b", "Eight-method median rank bounds (post hoc)", dx=-0.34, dy=1.05, gap=0.07)

    # ── Panel c: Within-cohort clone-held-out calibration (Table S11) ──
    ax_c = fig.add_subplot(gs_bot[0, 1])
    clean_ax(ax_c, grid_axis="x")
    ax_c.set_xscale("symlog", linthresh=0.002, linscale=0.55)
    ax_c.axvline(0.0, color=INK, linestyle="--", linewidth=0.9, zorder=1)
    ax_c.axvspan(0.0, 0.35, color="#F0FAF6", alpha=0.50, zorder=0)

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
                    ax_c.scatter([g], [y + jit], color=TEAL_DK, edgecolor="#FFFFFF", s=26, lw=0.4, zorder=5)
                    cat = "improved_all21"
                else:
                    ax_c.scatter([g], [y + jit], color="#FFFFFF", edgecolor=TEAL_DK, s=24, lw=1.1, zorder=4)
                    cat = "improved_seed0"
            elif abs(g) <= 1e-12:
                ax_c.scatter([0.0], [y + jit], color=AMBER, marker="D", edgecolor="#FFFFFF", s=20, lw=0.35, zorder=4)
                cat = "tied"
            else:
                ax_c.scatter([g], [y + jit], color=VERM, marker="X", edgecolor="#FFFFFF", s=26, lw=0.35, zorder=5)
                cat = "worse"
            prov.append({"panel": "c", "series": cat, "item": f"{ds}:{m}",
                         "value": f"{g:.6f}", "ci_or_extra": f"all21={mv.get('positive_in_all_21')}",
                         "source": "manuscript_benchmark/reviews/round3_2026_12_02/calibration.json"})

        med_g = drow["median_gain_over_constant"]
        ax_c.plot([med_g, med_g], [y - 0.30, y + 0.30], color=INK, linewidth=1.8, zorder=6)
        n_pos = drow["gain_over_constant_positive"]
        n_ev = drow["n_evaluated"]
        n_21 = drow["positive_in_all_21"]
        med_txt = f"{med_g:.5f}" if med_g < 0.001 else f"{med_g:.4f}"
        # Put summary column cleanly in dedicated right lane outside all data dots
        ax_c.text(0.42, y, f"{n_pos}/{n_ev} ({n_21} all-21)\nmed {med_txt}",
                  ha="left", va="center", fontsize=5.5, color=INK)

    ax_c.set_yticks(yc)
    ax_c.set_yticklabels([COHORT_SHORT[d].split(" (")[0] for d in elig5], fontsize=6.3)
    ax_c.set_xlim(-0.015, 2.2)
    ax_c.set_xticks([-0.01, -0.002, 0.0, 0.002, 0.01, 0.05, 0.25])
    ax_c.set_xticklabels(["−0.01", "−0.002", "0", "+0.002", "+0.01", "+0.05", "+0.25"], fontsize=5.7)
    ax_c.set_ylim(-0.55, 4.60)
    ax_c.set_xlabel("Raw Brier gain over clone-mean constant (symlog)")
    leg_c = [
        Line2D([0], [0], color="none", marker="o", mfc=TEAL_DK, mec=TEAL_DK, ms=4.3, label="Gain, all 21 (33)"),
        Line2D([0], [0], color="none", marker="o", mfc="#FFFFFF", mec=TEAL_DK, ms=4.3, mew=1.1, label="Gain, seed 0 (6)"),
        Line2D([0], [0], color="none", marker="D", mfc=AMBER, mec=AMBER, ms=3.8, label="Tied (8)"),
        Line2D([0], [0], color="none", marker="X", mfc=VERM, mec=VERM, ms=4.5, label="Worse (5)"),
    ]
    ax_c.legend(handles=leg_c, loc="upper center", bbox_to_anchor=(0.48, -0.20), ncol=2,
                fontsize=5.6, handletextpad=0.25, columnspacing=0.9)
    # Place summary pill in wide-open upper-left area
    ax_c.text(0.02, 0.96, "50/52 beat raw\n39/52 beat const.",
              transform=ax_c.transAxes, ha="left", va="top", fontsize=5.5, fontweight="bold",
              color=TEAL_DK, bbox=dict(boxstyle="round,pad=0.22", facecolor="#EDF8F4", edgecolor="#86D9BF", lw=0.6))
    panel_tag(ax_c, "c", "Within-cohort clone-held-out calibration", dx=-0.22, dy=1.05, gap=0.065)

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

    fig = plt.figure(figsize=(FIG_W, 6.10))
    gs = gridspec.GridSpec(
        2, 2, figure=fig,
        height_ratios=[1.08, 1.0],
        width_ratios=[1.18, 1.0],
        hspace=0.44, wspace=0.48,
        left=0.095, right=0.985, top=0.93, bottom=0.095,
    )

    # ── Panel a: Mean log ratio L (2D UMAP, 3D UMAP, 2D PCA vs 50 PCs) ──
    ax_a = fig.add_subplot(gs[0, 0])
    clean_ax(ax_a, grid_axis="y")
    elig7 = ["C2", "C3", "C4", "C8", "T1", "T4", "T5"]
    x_pos = np.arange(len(elig7))
    ax_a.axhline(0.0, color=INK, linestyle="--", linewidth=0.85, zorder=1)

    mu_L = c1["across"]["t_test"]["mu"]
    lo_L, hi_L = c1["across"]["t_test"]["ci95"]
    ax_a.axhspan(lo_L, hi_L, color=VERM, alpha=0.10, zorder=0)
    ax_a.axhline(mu_L, color=VERM, linestyle=":", linewidth=1.0, zorder=1)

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
        ax_a.scatter(np.full(len(draws), i - 0.15) + jit, draws, color=VERM, alpha=0.28, s=11, linewidths=0, zorder=2)
        ax_a.scatter([i - 0.15], [L_val], color=VERM, edgecolor="#FFFFFF", s=34, linewidth=0.6, zorder=5)
        prov.append({"panel": "a", "series": "2D_UMAP_L", "item": ds, "value": f"{L_val:.5f}",
                     "ci_or_extra": f"n_draws={len(draws)}", "source": "results/benchmark/confirm/decision.json"})

        if ds in u3_map:
            ax_a.scatter([i], [u3_map[ds]], color=SKY, marker="s", edgecolor=NAVY, s=26, linewidth=0.55, zorder=5)
            prov.append({"panel": "a", "series": "3D_UMAP_L", "item": ds, "value": f"{u3_map[ds]:.5f}",
                         "ci_or_extra": "", "source": "results/benchmark/confirm/figures/F2.provenance.tsv"})

        if ds in pca2_L:
            pdraws = pca2_draws[ds]
            pjit = rng.uniform(-0.08, 0.08, size=len(pdraws))
            ax_a.scatter(np.full(len(pdraws), i + 0.18) + pjit, pdraws, color=NAVY, alpha=0.22, s=10, linewidths=0, zorder=2)
            mfc = "#FFFFFF" if ds == "C8" else NAVY
            ax_a.scatter([i + 0.18], [pca2_L[ds]], color=mfc, edgecolor=NAVY, marker="D", s=26, linewidth=1.0, zorder=5)
            prov.append({"panel": "a", "series": "2D_PCA_L", "item": ds, "value": f"{pca2_L[ds]:.5f}",
                         "ci_or_extra": "2 methods only" if ds == "C8" else "eligible",
                         "source": "results/benchmark/beside/report/F2b.provenance.tsv"})

    ax_a.set_xticks(x_pos)
    ax_a.set_xticklabels([COHORT_TINY[d] for d in elig7], fontsize=6.1)
    ax_a.set_ylabel("Mean log shift ratio vs 50 PCs ($L$)")
    ax_a.set_ylim(-1.25, 2.40)
    ax_a.text(0.02, 0.97, "Mean $L$ = 1.04 (2.8×) · 6-study: 2.87× [2.11–3.90]\nHolm $P = 1.2 \\times 10^{-4}$",
              transform=ax_a.transAxes, ha="left", va="top", fontsize=5.7, fontweight="bold", color=VERM,
              bbox=dict(boxstyle="round,pad=0.22", facecolor="#FFF5F0", edgecolor="#F3B89C", lw=0.6))
    leg_a = [
        Line2D([0], [0], color="none", marker="o", mfc=VERM, mec="#FFFFFF", ms=5.0, label="2D UMAP"),
        Line2D([0], [0], color="none", marker="s", mfc=SKY, mec=NAVY, ms=4.6, label="3D UMAP"),
        Line2D([0], [0], color="none", marker="D", mfc=NAVY, mec=NAVY, ms=4.3, label="2D PCA (open: C8, 2 methods)"),
    ]
    ax_a.legend(handles=leg_a, loc="lower left", fontsize=5.6, handletextpad=0.25, borderpad=0.15)
    panel_tag(ax_a, "a", "Subsampling shift: 2D/3D UMAP & 2D PCA vs 50 PCs", dx=-0.16, dy=1.05, gap=0.055)

    # ── Panel b: Paired method-draw ratios (4 eligible methods) ──
    ax_b = fig.add_subplot(gs[0, 1])
    clean_ax(ax_b, grid_axis="x")
    ax_b.set_xscale("log")
    ax_b.axvline(1.0, color=INK, linestyle="--", linewidth=0.85, zorder=1)
    ax_b.axvspan(1.0, 50.0, color="#FFF5F0", alpha=0.55, zorder=0)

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
        ax_b.scatter(clipped, np.full(len(clipped), y) + jit,
                     color=METHOD_COLORS[m], alpha=0.35, s=11, linewidths=0, zorder=2)
        ax_b.plot([q25, min(q75, 38.0)], [y, y], color=INK, linewidth=2.2, zorder=4)
        ax_b.scatter([med_v], [y], color="#FFFFFF", edgecolor=INK, s=34, linewidth=1.3, zorder=5)
        extra = f", +{n_over} >38×" if n_over else ""
        tx = 3.2 if m == "palantir" else (2.4 if m == "pba" else med_v)
        ax_b.text(tx, y + 0.30, f"{med_v:.2f}× (n={len(vals)}{extra})",
                  ha="center", va="bottom", fontsize=5.7, fontweight="bold", color=INK,
                  bbox=dict(facecolor="#FFFFFF", alpha=0.72, edgecolor="none", pad=0.35), zorder=6)
        prov.append({"panel": "b", "series": "method_ratios", "item": m,
                     "value": f"{med_v:.4f}", "ci_or_extra": f"iqr=[{q25:.3f},{q75:.3f}]; n={len(vals)}",
                     "source": "results/benchmark/confirm/figures/F2.provenance.tsv"})

    ax_b.set_yticks(yb)
    ax_b.set_yticklabels([METHOD_NAMES[m] for m in c1_methods], fontsize=6.7)
    ax_b.set_xlim(0.08, 48.0)
    ax_b.set_xticks([0.1, 0.5, 1, 2, 5, 10, 30])
    ax_b.set_xticklabels(["0.1×", "0.5×", "1×", "2×", "5×", "10×", "30×"], fontsize=6.1)
    ax_b.set_ylim(-0.55, 3.68)
    ax_b.set_xlabel("2D UMAP / 50-PC scaled shift ratio (log)")
    panel_tag(ax_b, "b", "Paired method–draw shift ratios", dx=-0.27, dy=1.05, gap=0.075)

    # ── Panel c: Simulation L (LineageSim / WF) + 10 vs 20 draws sensitivity ──
    ax_c = fig.add_subplot(gs[1, 0])
    clean_ax(ax_c, grid_axis="y")
    ax_c.axhline(0.0, color=INK, linestyle="--", linewidth=0.85, zorder=1)

    ls_seeds = [float(r["y"]) for r in f2_prov if r["panel"] == "simulations lineagesim" and r["series"] == "seed" and r["y"] not in ("", "None")]
    wf_seeds = [float(r["y"]) for r in f2_prov if r["panel"] == "simulations wf" and r["series"] == "seed" and r["y"] not in ("", "None")]

    for x0, seeds, col, name, note in [
        (0.0, ls_seeds, TEAL_DK, "LineageSim\n(24/30)", f"$L$={mean(ls_seeds):.2f}\n$P=3\\times 10^{{-14}}$"),
        (1.0, wf_seeds, SLATE, "Wright–Fisher\n(5/10)", "5/10 seeds\n(<2/3 rule)"),
    ]:
        jit = rng.uniform(-0.14, 0.14, size=len(seeds))
        ax_c.scatter(np.full(len(seeds), x0) + jit, seeds, color=col, alpha=0.45, s=16, linewidths=0, zorder=3)
        ax_c.scatter([x0], [mean(seeds)], color=col, edgecolor="#FFFFFF", s=40, linewidth=0.7, zorder=5)
        ax_c.text(x0, max(seeds) + 0.14, note, ha="center", va="bottom", fontsize=5.5, fontweight="bold", color=col)
        prov.append({"panel": "c", "series": "simulation_L", "item": name.split("\n")[0],
                     "value": f"{mean(seeds):.5f}", "ci_or_extra": f"n={len(seeds)}",
                     "source": "results/benchmark/confirm/figures/F2.provenance.tsv"})

    ax_c.axvline(1.65, color="#CBD5E1", linewidth=0.9, linestyle="-")
    ax_c.text(0.50, 3.12, "Simulations", ha="center", va="top", fontsize=6.4, fontweight="bold", color=NAVY)
    ax_c.text(3.20, 3.12, "10 vs 20 draws (2D UMAP)", ha="center", va="top", fontsize=6.4, fontweight="bold", color=NAVY)

    more_ds = ["C4", "T4", "T5"]
    for j, ds in enumerate(more_ds):
        x = 2.3 + j * 0.9
        l10 = c1["datasets"][ds]["L"]
        mj = json.loads((BENCH / f"beside/claim1/scores/more_{ds}.json").read_text())["umap2"]["decision"]
        l20, n20 = mj["L"], mj["defined"]
        n10 = c1["datasets"][ds]["defined"]
        ax_c.plot([x - 0.14, x + 0.14], [l10, l20], color=NAVY, linewidth=1.2, zorder=3)
        ax_c.scatter([x - 0.14], [l10], color="#FFFFFF", edgecolor=VERM, s=30, linewidth=1.1, zorder=4)
        ax_c.scatter([x + 0.14], [l20], color=VERM, edgecolor="#FFFFFF", s=34, linewidth=0.6, zorder=5)
        ax_c.text(x, max(l10, l20) + 0.16, f"{l10:.2f}→{l20:.2f}\n({n10}→{n20})",
                  ha="center", va="bottom", fontsize=5.4, color=INK)
        prov.append({"panel": "c", "series": "draws_10_vs_20", "item": ds,
                     "value": f"{l10:.5f}->{l20:.5f}", "ci_or_extra": f"defined={n10}->{n20}",
                     "source": f"results/benchmark/beside/claim1/scores/more_{ds}.json"})

    ax_c.set_xticks([0.0, 1.0, 2.3, 3.2, 4.1])
    ax_c.set_xticklabels(["LineageSim\n(24/30)", "Wright–Fisher\n(5/10)", "iEP\n(C4)", "Lung\n(T4)", "Ageing\n(T5)"], fontsize=5.9)
    ax_c.set_xlim(-0.55, 4.65)
    ax_c.set_ylim(-0.32, 3.25)
    ax_c.set_ylabel("Mean log shift ratio ($L$)")
    leg_c = [
        Line2D([0], [0], color="none", marker="o", mfc="#FFFFFF", mec=VERM, ms=4.3, mew=1.1, label="10 draws"),
        Line2D([0], [0], color="none", marker="o", mfc=VERM, mec="#FFFFFF", ms=4.6, label="20 draws"),
    ]
    ax_c.legend(handles=leg_c, loc="lower right", bbox_to_anchor=(0.99, 0.10), fontsize=5.5, ncol=2,
                handletextpad=0.2, columnspacing=0.5)
    panel_tag(ax_c, "c", "Simulation check & 20-draw sensitivity", dx=-0.16, dy=1.05, gap=0.055)

    # ── Panel d: Cross-perturbation instability budget (T5.tsv, eligible 5) ──
    ax_d = fig.add_subplot(gs[1, 1])
    clean_ax(ax_d, grid_axis="x")
    elig5 = ("C2", "C3", "C4", "C5", "C8")
    p_data = []
    for src_key, nice_lbl in PERTURB_LABELS.items():
        vals = [float(r["median"]) for r in t5 if r["entrant"] == "all" and r["source"] == src_key and r["dataset"] in elig5 and r["median"] not in ("", "—")]
        p_data.append((src_key, nice_lbl, median(vals), vals))
    p_data.sort(key=lambda x: x[2])

    yd = np.arange(len(p_data))
    for idx, (src_key, nice_lbl, med_v, vals) in enumerate(p_data):
        if src_key == "keep 0.9 @pca":
            col = NAVY
        elif src_key in ("keep 0.9 @umap2", "keep 0.9 @umap3"):
            col = VERM
        elif src_key == "UMAP seeds @umap2":
            col = AMBER_DK
        else:
            col = SLATE
        ax_d.hlines(idx, 0, med_v, color=col, linewidth=2.2, zorder=3)
        ax_d.scatter([med_v], [idx], color=col, edgecolor="#FFFFFF", s=34, linewidth=0.5, zorder=5)
        clipped_v = [min(v, 2.20) for v in vals]
        ax_d.scatter(clipped_v, np.full(len(vals), idx) + rng.uniform(-0.14, 0.14, len(vals)),
                     color=col, alpha=0.30, s=12, linewidths=0, zorder=2)
        ax_d.text(med_v + 0.06, idx, f"{med_v:.2f}", va="center", ha="left",
                  fontsize=6.0, fontweight="bold" if col in (NAVY, VERM) else "normal", color=col,
                  bbox=dict(fc="#FFFFFF", ec="none", alpha=0.85, pad=0.4), zorder=6)
        prov.append({"panel": "d", "series": "perturbation_budget_elig5", "item": src_key,
                     "value": f"{med_v:.4f}", "ci_or_extra": f"cohorts={vals}",
                     "source": "results/benchmark/confirm/tables/T5.tsv"})

    ax_d.set_yticks(yd)
    ax_d.set_yticklabels([x[1] for x in p_data], fontsize=6.0)
    ax_d.set_xlim(0.0, 2.25)
    ax_d.set_xlabel("Median scaled shift across eligible cohorts")
    ax_d.text(0.98, 0.04, "Dots = per-cohort medians\n(clipped at 2.20; C4/C5 up to 18.7)",
              transform=ax_d.transAxes, ha="right", va="bottom", fontsize=5.2, color=SLATE, style="italic")
    panel_tag(ax_d, "d", "Perturbation instability budget", dx=-0.50, dy=1.05, gap=0.08)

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

    fig = plt.figure(figsize=(FIG_W, 6.15))
    gs = gridspec.GridSpec(
        2, 2, figure=fig,
        height_ratios=[1.12, 1.0],
        width_ratios=[1.0, 1.0],
        hspace=0.40, wspace=0.30,
        left=0.105, right=0.985, top=0.895, bottom=0.085,
    )

    c3v = dec["claim3"]["verdict"]["per_family"]
    c3chk = dec["claim3"]["check"]["states"]
    snap7 = ["cellrank", "palantir", "pba", "fatecompass", "statot", "stemnet", "scrl"]

    offsets_wf = {
        "stemnet": (0.06, -0.05, "left"),
        "cellrank": (0.06, 0.05, "left"),
        "statot": (0.06, -0.09, "left"),
        "fatecompass": (0.06, 0.06, "left"),
        "pba": (-0.06, -0.07, "right"),
        "palantir": (0.06, 0.04, "left"),
        "scrl": (-0.06, 0.05, "right"),
    }
    offsets_ls = {
        "cellrank": (-0.05, 0.07, "right"),
        "stemnet": (0.05, 0.05, "left"),
        "scrl": (0.05, 0.06, "left"),
        "statot": (0.05, -0.03, "left"),
        "pba": (0.05, -0.09, "left"),
        "palantir": (-0.05, 0.08, "right"),
    }

    for p_idx, (fam, title, offsets, xlim, ylim) in enumerate([
        ("wf", "Wright–Fisher simulator (n = 45 seeds)", offsets_wf, (-0.12, 2.08), (-0.42, 1.78)),
        ("lineagesim", "LineageSim simulator (n = 45 seeds)", offsets_ls, (-0.12, 1.62), (0.05, 1.80)),
    ]):
        ax = fig.add_subplot(gs[0, p_idx])
        clean_ax(ax, grid_axis="both")
        ax.add_patch(mpatches.Rectangle(
            (0.0, 0.5), 0.20, ylim[1] - 0.5, facecolor="#D5F5EA", edgecolor=TEAL_DK,
            linewidth=0.9, linestyle="--", alpha=0.65, zorder=1,
        ))
        ax.text(0.10, ylim[1] - 0.05, "Target\nzone", ha="center", va="top",
                fontsize=5.8, fontweight="bold", color=TEAL_DK, zorder=2)
        ax.axvline(0.2, color=TEAL_DK, linestyle="--", linewidth=0.75, alpha=0.7, zorder=1)
        ax.axhline(0.5, color=TEAL_DK, linestyle="--", linewidth=0.75, alpha=0.7, zorder=1)
        ax.axhline(0.0, color="#CBD5E1", linewidth=0.65, zorder=0)
        ax.axvline(0.0, color="#CBD5E1", linewidth=0.65, zorder=0)

        for m in snap7:
            rec = c3v[fam][m]
            if not rec.get("evaluable"):
                continue
            xb, yp = rec["mean_abs_R_B"], rec["mean_R_P"]
            chk = c3chk[m]["state"]
            mk = "o" if chk == "bounded" else "s"
            ax.scatter([xb], [yp], color=METHOD_COLORS[m], marker=mk, edgecolor="#FFFFFF",
                       s=40, linewidth=0.65, zorder=5)
            dx, dy, ha = offsets[m]
            ax.text(xb + dx, yp + dy, METHOD_NAMES[m], fontsize=6.0, fontweight="bold",
                    color=INK, ha=ha, va="center", zorder=6)
            prov.append({"panel": "a" if p_idx == 0 else "b", "series": f"{fam}_method",
                         "item": m, "value": f"R_B={xb:.4f};R_P={yp:.4f}",
                         "ci_or_extra": f"zero_vis={chk}", "source": "results/benchmark/confirm/decision.json"})

        refs = so["families"][fam]["references"]
        ref_defs = [
            ("reader of the truth (ridge on the base progenitors)", "True-state reader", "*", TEAL_DK, 82),
            ("state-only transfer reference", "Transfer ref.", "^", TEAL, 36),
            ("reference trained on each member's own clones", "Own-clone ref.", "D", AMBER_DK, 28),
        ]
        for rkey, rlbl, rmk, rcol, rsz in ref_defs:
            rx, ry = refs[rkey]["mean_abs_R_B"], refs[rkey]["mean_R_P"]
            ax.scatter([rx], [ry], color=rcol, marker=rmk, edgecolor="#FFFFFF", s=rsz, lw=0.5, zorder=7)
            if rlbl == "True-state reader":
                ax.text(rx + 0.05, ry - 0.11 if fam == "lineagesim" else ry + 0.10, rlbl,
                        fontsize=5.6, fontweight="bold", color=TEAL_DK, ha="left", va="center", zorder=7)
            elif rlbl == "Transfer ref.":
                ax.text(rx + 0.03, ry - 0.11 if fam == "lineagesim" else ry + 0.08, rlbl,
                        fontsize=5.4, color=TEAL_DK, ha="left", va="center", zorder=8,
                        bbox=dict(fc="#F0FDF4" if fam == "lineagesim" else "#FFFFFF", ec="none", alpha=0.90, pad=0.3))
            else:
                ax.text(rx + 0.03 if fam == "lineagesim" else rx - 0.03,
                        ry + 0.09 if fam == "lineagesim" else ry + 0.14, rlbl,
                        fontsize=5.4, color=AMBER_DK,
                        ha="left" if fam == "lineagesim" else "right", va="center", zorder=8,
                        bbox=dict(fc="#FFFFFF", ec="none", alpha=0.85, pad=0.3))
            prov.append({"panel": "a" if p_idx == 0 else "b", "series": f"{fam}_reference",
                         "item": rlbl, "value": f"R_B={rx:.4f};R_P={ry:.4f}", "ci_or_extra": "",
                         "source": "results/benchmark/beside/round2/state_only/state_only.json"})

        ax.set_xlim(*xlim)
        ax.set_ylim(*ylim)
        ax.set_xlabel("Mean thinning response ($|R_B|$; ideal $\\leq 0.2$)")
        if p_idx == 0:
            ax.set_ylabel("Mean propensity response ($R_P$; ideal $\\geq 0.5$)")
        else:
            ax.text(0.03, 0.04, "FateCompass not evaluable in LineageSim\n0/6 met both criteria · Holm $P = 1.2 \\times 10^{-4}$",
                    transform=ax.transAxes, ha="left", va="bottom", fontsize=5.5, color=AMBER_DK,
                    bbox=dict(boxstyle="round,pad=0.22", facecolor="#FEF9EC", edgecolor="#FDE68A", lw=0.6))
        panel_tag(ax, "a" if p_idx == 0 else "b", title, dx=-0.16, dy=1.05, gap=0.065)

    leg_ab = [
        Line2D([0], [0], color="none", marker="o", mfc=SLATE, mec=INK, ms=4.8, label="Zero-visibility: bounded (3)"),
        Line2D([0], [0], color="none", marker="s", mfc=SLATE, mec=INK, ms=4.8, label="Zero-visibility: inconclusive (4)"),
        Line2D([0], [0], color="none", marker="*", mfc=TEAL_DK, mec=TEAL_DK, ms=6.8, label="True-state reader"),
    ]
    fig.legend(handles=leg_ab, loc="upper center", bbox_to_anchor=(0.54, 0.992), ncol=3,
               fontsize=6.0, handletextpad=0.3, columnspacing=1.0, frameon=False)

    # ── Panel c: Real-cohort end-population depletion response (R_B) ──
    ax_c = fig.add_subplot(gs[1, 0])
    clean_ax(ax_c, grid_axis="x")
    ax_c.axvline(0.0, color=TEAL_DK, linestyle="--", linewidth=0.9, zorder=1)
    ax_c.axvline(1.0, color=VERM, linestyle=":", linewidth=0.9, zorder=1)
    ax_c.text(-0.08, 6.72, "Ideal (0)", fontsize=5.5, fontweight="bold", color=TEAL_DK, ha="right", va="center")
    ax_c.text(1.08, 6.72, "Tracks abundance (1)", fontsize=5.5, fontweight="bold", color=VERM, ha="left", va="center")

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
        ax_c.scatter(vals, np.full(len(vals), y) + jit, color=METHOD_COLORS[m], alpha=0.72,
                     edgecolor="#FFFFFF", s=24, lw=0.35, zorder=4)
        if vals:
            mv = mean(vals)
            ax_c.plot([mv, mv], [y - 0.28, y + 0.28], color=INK, linewidth=1.8, zorder=5)
            prov.append({"panel": "c", "series": "real_depletion_RB", "item": m,
                         "value": f"{mv:.4f}", "ci_or_extra": f"n={len(vals)}; vals={[round(v,3) for v in vals]}",
                         "source": "results/benchmark/beside/report/F4b.provenance.tsv"})

    ax_c.set_yticks(yc)
    ax_c.set_yticklabels([METHOD_NAMES[m] for m in snap7], fontsize=6.4)
    ax_c.set_xlim(-3.3, 3.7)
    ax_c.set_ylim(-0.6, 7.05)
    ax_c.set_xlabel("Depletion response $R_B$ on real cohorts (ticks = mean)")
    panel_tag(ax_c, "c", "End-population depletion on real datasets", dx=-0.26, dy=1.05, gap=0.07)

    # ── Panel d: Commitment timing D and E (matched, native, 49k) ──
    ax_d = fig.add_subplot(gs[1, 1])
    clean_ax(ax_d, grid_axis="x")
    ax_d.axvline(0.0, color=INK, linestyle="--", linewidth=0.85, zorder=1)

    f3_parsed: dict[tuple[str, str, str, str], float] = {}
    for r in f3:
        if r["panel"] in ("D", "E") and r["series"] != "definition" and r["y"] not in ("", "None"):
            f3_parsed[(r["panel"], r["series"], r["item"], r["kind"])] = float(r["y"])

    c2_cohorts = ["C2", "C3", "C4", "C5", "C8"]
    yd = np.arange(len(c2_cohorts) + 1)[::-1]

    for idx, ds in enumerate(c2_cohorts):
        y = yd[idx]
        is_elig = ds != "C8"
        alpha = 1.0 if is_elig else 0.45
        for metric, off, col in (("D", +0.15, NAVY), ("E", -0.15, PLUM)):
            pt = f3_parsed.get((metric, "matched", ds, "point"))
            lo = f3_parsed.get((metric, "matched", ds, "interval low"))
            hi = f3_parsed.get((metric, "matched", ds, "interval high"))
            if pt is not None:
                if lo is not None and hi is not None:
                    ax_d.plot([lo, hi], [y + off, y + off], color=col, linewidth=1.2, alpha=alpha, zorder=3)
                ax_d.scatter([pt], [y + off], color=col if is_elig else "#FFFFFF", edgecolor=col,
                             s=26, linewidth=1.0, zorder=4)
                prov.append({"panel": "d", "series": f"timing_{metric}_matched", "item": ds,
                             "value": f"{pt:.4f}", "ci_or_extra": f"[{lo}, {hi}]",
                             "source": "results/benchmark/confirm/figures/F3.provenance.tsv"})
            nat = f3_parsed.get((metric, "native", ds, "point"))
            if nat is not None:
                ax_d.scatter([nat], [y + off], color="#FFFFFF", edgecolor=col, marker="D", s=20, lw=0.9, zorder=5)
            sz = f3_parsed.get((metric, "at 49,116 cells", ds, "point"))
            if sz is not None:
                ax_d.scatter([sz], [y + off], color=SKY, edgecolor=col, marker="^", s=22, lw=0.7, zorder=5)

    ax_d.axhline(0.5, color="#CBD5E1", linewidth=0.8)
    for metric, off, col in (("D", +0.15, NAVY), ("E", -0.15, PLUM)):
        mt = dec["claim2"]["across"][metric]["t_test"]
        ax_d.plot(mt["ci95"], [0 + off, 0 + off], color=col, linewidth=1.9, zorder=4)
        ax_d.scatter([mt["mu"]], [0 + off], color=col, marker="D", s=30, zorder=5)
        prov.append({"panel": "d", "series": f"timing_{metric}_mean4", "item": "mean_4elig",
                     "value": f"{mt['mu']:.4f}", "ci_or_extra": f"{mt['ci95']}",
                     "source": "results/benchmark/confirm/decision.json"})

    ax_d.set_yticks(yd)
    ax_d.set_yticklabels([COHORT_SHORT[d].split(" (")[0] + (" (inelig.)" if d == "C8" else "") for d in c2_cohorts] + ["Mean (4 elig.)"],
                         fontsize=6.1)
    ax_d.set_xlim(-1.05, 1.55)
    ax_d.set_ylim(-0.55, 6.25)
    ax_d.set_xlabel("Timing separation statistic ($D$: navy; $E$: plum)")
    leg_d = [
        Line2D([0], [0], color=NAVY, marker="o", ms=4.3, lw=1.2, label="D (12k)"),
        Line2D([0], [0], color=PLUM, marker="o", ms=4.3, lw=1.2, label="E (12k)"),
        Line2D([0], [0], color="none", marker="D", mfc="#FFFFFF", mec=INK, ms=4.0, label="Native"),
        Line2D([0], [0], color="none", marker="^", mfc=SKY, mec=INK, ms=4.3, label="49k"),
    ]
    ax_d.legend(handles=leg_d, loc="upper center", ncol=4, fontsize=5.4,
                handletextpad=0.2, columnspacing=0.65, bbox_to_anchor=(0.50, 1.00))
    # Place inconclusive callout cleanly in wide-open left middle beside CREST/Cord blood
    ax_d.text(0.03, 0.34, "No verdict (Claim 2):\nearly clone reference valid\nin only 7/30 sim seeds",
              transform=ax_d.transAxes, ha="left", va="center", fontsize=5.3, color=AMBER_DK,
              bbox=dict(boxstyle="round,pad=0.22", facecolor="#FEF9EC", edgecolor="#FDE68A", lw=0.6))
    panel_tag(ax_d, "d", "Commitment timing estimates (inconclusive)", dx=-0.28, dy=1.05, gap=0.07)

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

    run_pts: dict[tuple[str, int], list[tuple[float, float, str]]] = defaultdict(list)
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
            run_pts[(m, n)].append((sec, gib, r["verdict"]))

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
                    run_pts[(m, n_ts)].append((sec, gib, verd))
                    break

    fig = plt.figure(figsize=(FIG_W, 6.25))
    gs = gridspec.GridSpec(
        2, 2, figure=fig,
        height_ratios=[1.10, 1.0],
        width_ratios=[1.02, 1.0],
        hspace=0.42, wspace=0.30,
        left=0.095, right=0.985, top=0.935, bottom=0.085,
    )

    ax_t = fig.add_subplot(gs[0, 0])
    ax_m = fig.add_subplot(gs[0, 1])
    clean_ax(ax_t, grid_axis="both")
    clean_ax(ax_m, grid_axis="both")

    for ax in (ax_t, ax_m):
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.axvline(12000, color="#94A3B8", linestyle=":", linewidth=0.9, zorder=1)
        ax.set_xlim(9500, 140000)
        ax.set_xticks([10802, 24885, 49116, 65075])
        ax.set_xticklabels(["10.8k", "25k", "49k", "65k"], fontsize=6.0)
        ax.xaxis.set_minor_formatter(mticker.NullFormatter())
        ax.set_xlabel("Isolated snapshot size (cells, log scale)")

    ax_t.text(12400, 2.35, "12k cap", fontsize=5.1, color=SLATE, va="bottom", ha="left")
    ax_m.text(12400, 0.285, "12k cap", fontsize=5.1, color=SLATE, va="bottom", ha="left")

    ax_t.axhline(1800, color=VERM, linestyle="--", linewidth=0.95, zorder=2)
    ax_t.text(9900, 2050, "30-min cap (1,800 s)", fontsize=5.7, fontweight="bold", color=VERM, va="bottom")
    ax_m.axhline(32.0, color=VERM, linestyle="--", linewidth=0.95, zorder=2)
    ax_m.text(9900, 35.5, "32-GiB memory cap", fontsize=5.7, fontweight="bold", color=VERM, va="bottom")

    t_ends, m_ends = [], []
    for m in METHOD_ORDER:
        col = METHOD_COLORS[m]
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
            for sec, gib, verd in fail:
                if "30 min" in verd:
                    ax_t.scatter([n], [1800], color=col, marker="x", s=34, linewidth=1.4, zorder=6)
                elif "memory" in verd or "OOM" in verd:
                    ax_m.scatter([n], [32.0], color=col, marker="x", s=34, linewidth=1.4, zorder=6)
                prov.append({"panel": "a/b", "series": "failed_scaling", "item": f"{m}@{n}",
                             "value": f"time={sec:.2f}s;mem={gib:.2f}GiB", "ci_or_extra": verd,
                             "source": "results/benchmark/confirm/tables/T13.tsv + truesize"})

        if xs_ok:
            ax_t.plot(xs_ok, ts_ok, color=col, linewidth=1.25, marker="o", markersize=3.2, zorder=4)
            ax_m.plot(xs_ok, ms_ok, color=col, linewidth=1.25, marker="o", markersize=3.2, zorder=4)
            t_ends.append((xs_ok[-1], ts_ok[-1], m, col))
            m_ends.append((xs_ok[-1], ms_ok[-1], m, col))

    def place_right_labels(ax: plt.Axes, ends: list[tuple[int, float, str, str]], ymin: float, ymax: float) -> None:
        ends_s = sorted(ends, key=lambda x: x[1])
        ys_log = [math.log10(e[1]) for e in ends_s]
        lo_log, hi_log = math.log10(ymin) + 0.08, math.log10(ymax) - 0.06
        min_gap = (hi_log - lo_log) / 13.5
        for k in range(1, len(ys_log)):
            if ys_log[k] - ys_log[k - 1] < min_gap:
                ys_log[k] = ys_log[k - 1] + min_gap
        if ys_log[-1] > hi_log:
            shift = ys_log[-1] - hi_log
            ys_log = [y - shift for y in ys_log]
        for (x_end, y_real, m, col), y_lbl_log in zip(ends_s, ys_log):
            y_lbl = 10 ** y_lbl_log
            x_txt = 75000
            ax.plot([x_end * 1.03, x_txt * 0.96], [y_real, y_lbl], color=col, lw=0.45, alpha=0.55)
            ax.text(x_txt, y_lbl, METHOD_NAMES[m], fontsize=5.3, fontweight="bold",
                    color=col, va="center", ha="left")

    ax_t.set_ylim(2.0, 4200)
    ax_t.set_yticks([2, 10, 60, 300, 1800])
    ax_t.set_yticklabels(["2 s", "10 s", "1 m", "5 m", "30 m"], fontsize=6.1)
    ax_t.set_ylabel("Median isolated wall time (log)")
    place_right_labels(ax_t, t_ends, 2.0, 4200)
    panel_tag(ax_t, "a", "Wall-clock scaling (× = >30 min timeout)", dx=-0.18, dy=1.05, gap=0.065)

    ax_m.set_ylim(0.25, 62.0)
    ax_m.set_yticks([0.5, 1, 2, 4, 8, 16, 32])
    ax_m.set_yticklabels(["0.5", "1", "2", "4", "8", "16", "32"], fontsize=6.1)
    ax_m.set_ylabel("Peak memory (GiB, log)")
    place_right_labels(ax_m, m_ends, 0.25, 62.0)
    panel_tag(ax_m, "b", "Peak memory scaling (× = >32 GiB OOM)", dx=-0.18, dy=1.05, gap=0.065)

    # ── Bottom row: Worked cytokine example ──
    sys.path.insert(0, str(ROOT / "benchmark/beside"))
    import constant as const_mod
    import cytokine as cyto_mod

    c2j = json.loads((BENCH / "beside/round2/cytokine/C2.json").read_text())
    ctab = load_tsv(BENCH / "beside/round2/cytokine/table.tsv")

    gs_c = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=gs[1, 0], width_ratios=[0.84, 1.16], wspace=0.44)
    ax_c1 = fig.add_subplot(gs_c[0, 0])
    clean_ax(ax_c1, grid_axis="y")

    media_2 = ["full cocktail", "G-csf"]
    obs_neu = [c2j["media"][m]["entrants"]["cellrank"]["levels"]["Neu"]["truth"] for m in media_2]
    abu_neu = [c2j["media"][m]["floor"]["Neu"] for m in media_2]
    cr_neu = [c2j["media"][m]["entrants"]["cellrank"]["levels"]["Neu"]["share"] for m in media_2]

    xb = np.arange(2)
    w = 0.26
    ax_c1.bar(xb - w, obs_neu, width=w, color=TEAL_DK, label="Observed clones")
    ax_c1.bar(xb, abu_neu, width=w, color="#94A3B8", label="Abundance floor")
    ax_c1.bar(xb + w, cr_neu, width=w, color=NAVY, label="CellRank")
    for x0, o, a, c in zip(xb, obs_neu, abu_neu, cr_neu):
        ax_c1.text(x0 - w, o + 0.015, f"{o:.3f}", ha="center", va="bottom", rotation=90, fontsize=4.8, color=TEAL_DK, fontweight="bold")
        ax_c1.text(x0, a + 0.015, f"{a:.3f}", ha="center", va="bottom", rotation=90, fontsize=4.8, color=SLATE)
        ax_c1.text(x0 + w, c + 0.015, f"{c:.3f}", ha="center", va="bottom", rotation=90, fontsize=4.8, color=NAVY, fontweight="bold")
    for m_name, o, a, c in zip(media_2, obs_neu, abu_neu, cr_neu):
        prov.append({"panel": "c_left", "series": "neutrophil_share", "item": m_name,
                     "value": f"obs={o:.4f};abund={a:.4f};cr={c:.4f}", "ci_or_extra": "",
                     "source": "results/benchmark/beside/round2/cytokine/C2.json"})

    ax_c1.set_xticks(xb)
    ax_c1.set_xticklabels(["Full\ncocktail", "G-CSF"], fontsize=6.1)
    ax_c1.set_ylim(0, 0.76)
    ax_c1.set_yticks([0.0, 0.2, 0.4, 0.6])
    ax_c1.set_ylabel("Neutrophil share")
    ax_c1.legend(loc="upper left", fontsize=5.2, handlelength=0.9, borderpad=0.1)
    panel_tag(ax_c1, "c", "Cytokine media: Neu share & per-medium skill", dx=-0.52, dy=1.06, gap=0.17)

    # Panel c-right: Per-medium skill across 7 snapshot methods
    ax_c2 = fig.add_subplot(gs_c[0, 1])
    clean_ax(ax_c2, grid_axis="x")
    ax_c2.axvline(0.0, color=INK, linestyle="--", linewidth=0.8, zorder=1)
    media_ord = ["full cocktail", "G-csf", "M-csf", "Epo", "SCF"]
    ym = np.arange(len(media_ord))[::-1]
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
            col = METHOD_COLORS[m] if is_in else "#94A3B8"
            ax_c2.scatter([sk_c], [y + jit], color=col, alpha=0.88 if is_in else 0.55,
                          edgecolor="#FFFFFF", s=22, lw=0.35, zorder=4)
            prov.append({"panel": "c_right", "series": f"medium_skill_{med_name}", "item": m,
                         "value": f"{sk:.4f}", "ci_or_extra": r["skill_ci95"],
                         "source": "results/benchmark/beside/round2/cytokine/table.tsv"})
        if med_name in const_sk:
            ax_c2.plot([const_sk[med_name], const_sk[med_name]], [y - 0.28, y + 0.28],
                       color=TEAL_DK, linewidth=1.8, zorder=6)

    ax_c2.set_yticks(ym)
    ax_c2.set_yticklabels([MEDIA_LABELS[m] for m in media_ord], fontsize=5.9)
    ax_c2.set_xlim(-2.65, 0.55)
    ax_c2.set_xlabel("Medium Brier skill (teal = constant)")

    # ── Panel d: Pooled calibration slopes within each cytokine medium ──
    ax_d = fig.add_subplot(gs[1, 1])
    clean_ax(ax_d, grid_axis="x")
    ax_d.axvline(0.0, color="#94A3B8", linestyle=":", linewidth=0.8, zorder=1)
    ax_d.axvline(1.0, color=TEAL_DK, linestyle="--", linewidth=0.9, zorder=1)
    ax_d.text(1.03, 6.45, "Ideal (1.0)", fontsize=5.5, color=TEAL_DK, ha="left", va="top")

    yd = np.arange(len(snap7))[::-1]
    med_styles = [
        ("full cocktail", NAVY, "o", +0.16, "Full cocktail"),
        ("G-csf", VERM, "s", 0.0, "G-CSF"),
        ("M-csf", AMBER_DK, "^", -0.16, "M-CSF"),
    ]
    for m_idx, m in enumerate(snap7):
        y = yd[m_idx]
        for med_name, col, mk, off, _ in med_styles:
            r = med_rows.get((med_name, m))
            if not r or r["calibration_slope"] in ("", "—"):
                continue
            sl = float(r["calibration_slope"])
            ax_d.scatter([sl], [y + off], color=col, marker=mk, edgecolor="#FFFFFF", s=28, lw=0.4, zorder=4)
            prov.append({"panel": "d", "series": f"calib_slope_{med_name}", "item": m,
                         "value": f"{sl:.4f}", "ci_or_extra": "",
                         "source": "results/benchmark/beside/round2/cytokine/table.tsv"})
        for med_name in ("Epo", "SCF"):
            r = med_rows.get((med_name, m))
            if r and r["calibration_slope"] not in ("", "—"):
                ax_d.scatter([float(r["calibration_slope"])], [y], color="#CBD5E1", s=16, zorder=2)

    ax_d.set_yticks(yd)
    ax_d.set_yticklabels([METHOD_NAMES[m] for m in snap7], fontsize=6.4)
    ax_d.set_xlim(-0.25, 1.40)
    ax_d.set_ylim(-0.55, 6.60)
    ax_d.set_xlabel("Within-medium pooled calibration slope")
    leg_d = [
        Line2D([0], [0], color="none", marker=mk, mfc=col, mec="#FFFFFF", ms=4.8, label=lbl)
        for _, col, mk, _, lbl in med_styles
    ] + [Line2D([0], [0], color="none", marker="o", mfc="#CBD5E1", mec="#CBD5E1", ms=4.0, label="Epo/SCF (<50)")]
    ax_d.legend(handles=leg_d, loc="upper left", fontsize=5.4, handletextpad=0.25, borderpad=0.2,
                frameon=True, facecolor="#FFFFFF", edgecolor="#E2E8F0", framealpha=0.90)
    panel_tag(ax_d, "d", "Within-medium calibration slopes (Cytokine)", dx=-0.24, dy=1.06, gap=0.065)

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
    fig = plt.figure(figsize=(FIG_W, 6.85))
    gs_outer = gridspec.GridSpec(2, 1, figure=fig, height_ratios=[1.22, 1.0],
                                 hspace=0.40, left=0.14, right=0.985, top=0.90, bottom=0.085)

    fig.text(0.015, 0.968, "a", fontsize=10.2, fontweight="bold", color=INK, va="center")
    fig.text(0.036, 0.969, "Per-method Brier skill with 95% clone-bootstrap intervals (12,000-cell cap)",
             fontsize=7.6, fontweight="bold", color=NAVY, va="center")
    leg_a = [
        Line2D([0], [0], color=TEAL_DK, marker="o", ms=4.2, lw=1.2, label="95% CI > 0"),
        Line2D([0], [0], color=NAVY, marker="o", ms=4.2, lw=1.2, label="> 0 (CI spans 0)"),
        Line2D([0], [0], color=VERM, marker="o", ms=4.2, lw=1.2, label="< 0"),
        Line2D([0], [0], color=TEAL_DK, ls="-.", lw=1.0, label="kNN ref."),
        Line2D([0], [0], color=AMBER_DK, ls=":", lw=1.1, label="Clone const."),
    ]
    fig.legend(handles=leg_a, loc="upper right", bbox_to_anchor=(0.985, 0.952), ncol=5,
               fontsize=5.6, handletextpad=0.25, columnspacing=0.7, frameon=False)

    gs_a = gridspec.GridSpecFromSubplotSpec(1, 5, subplot_spec=gs_outer[0], wspace=0.14)
    y_m = np.arange(len(METHOD_ORDER))[::-1]
    xlims = {
        "C2": (-0.95, 0.55),
        "C3": (-3.6, 0.35),
        "C4": (-1.7, 0.80),
        "C5": (-3.5, 0.45),
        "C8": (-2.1, 0.95),
    }
    for idx, ds in enumerate(elig5):
        ax = fig.add_subplot(gs_a[0, idx])
        clean_ax(ax, grid_axis="x")
        xlo, xhi = xlims[ds]
        ax.axvline(0.0, color=INK, linestyle="--", linewidth=0.8, zorder=1)
        rk = t2b_ref.get((ds, "reference trained on clones"))
        rc = t2b_ref.get((ds, "clone-mean constant"))
        if rk:
            ax.axvline(float(rk["skill"]), color=TEAL_DK, linestyle="-.", linewidth=0.9, zorder=1)
        if rc:
            ax.axvline(float(rc["skill"]), color=AMBER_DK, linestyle=":", linewidth=1.0, zorder=1)

        for mi, m in enumerate(METHOD_ORDER):
            y = y_m[mi]
            r = t2_min2.get((ds, m))
            if r and r["row.skill"] not in ("", "—"):
                val = float(r["row.skill"])
                ci = parse_ci(r["row.skill_ci95"])
                col = TEAL_DK if (ci and ci[0] > 0) else (NAVY if val > 0 else VERM)
                if ci:
                    ax.plot([max(ci[0], xlo), min(ci[1], xhi)], [y, y], color=col, lw=1.15, zorder=3)
                ax.scatter([max(val, xlo)], [y], color=col, s=18, zorder=4)
                prov.append({"panel": "a", "series": f"ci_forest_{ds}", "item": m,
                             "value": f"{val:.4f}", "ci_or_extra": r["row.skill_ci95"],
                             "source": "results/benchmark/confirm/tables/T2.tsv"})
            else:
                ax.text(0.0, y, "×", ha="center", va="center", fontsize=6.5, color="#94A3B8")

        ax.axhline(2.5, color="#CBD5E1", lw=0.65, ls=":")
        ax.set_xlim(xlo, xhi)
        ax.set_ylim(-0.6, len(METHOD_ORDER) - 0.4)
        ax.set_yticks(y_m)
        if idx == 0:
            ax.set_yticklabels([METHOD_NAMES[m] for m in METHOD_ORDER], fontsize=6.3)
        else:
            ax.set_yticklabels([])
        ax.set_title(COHORT_TINY[ds].replace("\n", " "), fontsize=6.8, fontweight="bold", color=NAVY, pad=4)
        ax.tick_params(axis="x", labelsize=5.8)
        if idx == 2:
            ax.set_xlabel("Noise-corrected Brier skill (95% clone-bootstrap interval)", fontsize=6.8)

    gs_bot = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=gs_outer[1], wspace=0.32)

    ax_b = fig.add_subplot(gs_bot[0, 0])
    clean_ax(ax_b, grid_axis="both")
    ax_b.plot([-3.3, 0.75], [-3.3, 0.75], color=SLATE, linestyle="--", linewidth=0.85, zorder=1)
    ax_b.axhline(0, color="#CBD5E1", lw=0.65)
    ax_b.axvline(0, color="#CBD5E1", lw=0.65)
    native_m = ["cellrank", "palantir", "pba", "fatecompass", "statot", "stemnet", "scrl"]
    for ds in elig5:
        for m in native_m:
            rm = t2_min2.get((ds, m))
            rn = t3_min2.get((ds, m))
            if rm and rn and rm["row.skill"] not in ("", "—") and rn["row.skill"] not in ("", "—"):
                xm, yn = float(rm["row.skill"]), float(rn["row.skill"])
                ax_b.scatter([xm], [yn], color=METHOD_COLORS[m], edgecolor="#FFFFFF", s=30, lw=0.45, zorder=4)
                if ds == "C4" and m == "scrl":
                    ax_b.annotate("scRL (iEP)\n+0.40 → −2.09", xy=(xm, yn), xytext=(xm - 1.35, yn - 0.45),
                                  fontsize=5.8, fontweight="bold", color=VERM,
                                  arrowprops=dict(arrowstyle="->", color=VERM, lw=0.8))
                elif ds == "C2" and m == "scrl":
                    ax_b.annotate("scRL (C2)", xy=(xm, yn), xytext=(xm + 0.12, yn - 0.34),
                                  fontsize=5.5, color=INK, arrowprops=dict(arrowstyle="->", color=SLATE, lw=0.6))
                prov.append({"panel": "b", "series": "matched_vs_native", "item": f"{ds}:{m}",
                             "value": f"matched={xm:.4f};native={yn:.4f}", "ci_or_extra": "",
                             "source": "results/benchmark/confirm/tables/T2.tsv + T3.tsv"})
    ax_b.set_xlim(-3.2, 0.72)
    ax_b.set_ylim(-3.2, 0.72)
    ax_b.set_xlabel("Matched-input skill (12k cap)")
    ax_b.set_ylabel("Native-preprocessing skill (12k cap)")
    leg_b = [Line2D([0], [0], color="none", marker="o", mfc=METHOD_COLORS[m], mec="#FFFFFF", ms=4.5, label=METHOD_NAMES[m])
             for m in native_m]
    ax_b.legend(handles=leg_b, loc="upper left", fontsize=5.4, ncol=2, handletextpad=0.2, columnspacing=0.5)
    panel_tag(ax_b, "b", "Matched-input vs native preprocessing", dx=-0.22, dy=1.05, gap=0.07)

    ax_c = fig.add_subplot(gs_bot[0, 1])
    clean_ax(ax_c, grid_axis="both")
    ax_c.plot([-3.6, 0.75], [-3.6, 0.75], color=SLATE, linestyle="--", linewidth=0.85, zorder=1)
    ax_c.axhline(0, color="#CBD5E1", lw=0.65)
    ax_c.axvline(0, color="#CBD5E1", lw=0.65)
    cohort_cols = {"C2": NAVY, "C3": VERM, "C4": TEAL_DK, "C5": PLUM, "C8": AMBER_DK}
    for ds in elig5:
        for m in METHOD_ORDER:
            r2 = t2_min2.get((ds, m))
            r5 = t2_min5.get((ds, m))
            if r2 and r5 and r2["row.skill"] not in ("", "—") and r5["row.skill"] not in ("", "—"):
                x2, y5 = float(r2["row.skill"]), float(r5["row.skill"])
                ax_c.scatter([max(x2, -3.5)], [max(y5, -4.7)], color=cohort_cols[ds],
                             edgecolor="#FFFFFF", s=28, lw=0.4, alpha=0.85, zorder=4)
                prov.append({"panel": "c", "series": "min2_vs_min5", "item": f"{ds}:{m}",
                             "value": f"min2={x2:.4f};min5={y5:.4f}", "ci_or_extra": "",
                             "source": "results/benchmark/confirm/tables/T2.tsv"})
    ax_c.set_xlim(-3.3, 0.72)
    ax_c.set_ylim(-4.8, 0.72)
    ax_c.set_xlabel("Skill with ≥2 later cells per clone")
    ax_c.set_ylabel("Skill with ≥5 later cells per clone")
    leg_c = [Line2D([0], [0], color="none", marker="o", mfc=cohort_cols[d], mec="#FFFFFF", ms=4.8, label=COHORT_SHORT[d])
             for d in elig5]
    ax_c.legend(handles=leg_c, loc="upper left", fontsize=5.6, handletextpad=0.25)
    panel_tag(ax_c, "c", "Clone-depth sensitivity (≥2 vs ≥5 later cells)", dx=-0.22, dy=1.05, gap=0.07)

    save_figure(fig, "FigS1_accuracy_sensitivities", prov)


# ═════════════════════════════════════════════════════════════════════════════
# SUPPLEMENTARY FIGURE S2: Clean per-perturbation heatmaps (replaces giant F5)
# ═════════════════════════════════════════════════════════════════════════════
def make_figS2() -> None:
    prov: list[dict[str, str]] = []
    f5 = [r for r in load_tsv(BENCH / "confirm/figures/F5.provenance.tsv") if r["kind"] == "cell"]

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

    fig, axes = plt.subplots(2, 4, figsize=(FIG_W, 5.50), sharey=True)
    fig.subplots_adjust(left=0.13, right=0.985, top=0.895, bottom=0.13, wspace=0.15, hspace=0.35)
    cmap = LinearSegmentedColormap.from_list("seq_instab", ["#FFFFFF", "#EBF3FA", "#8AB4D8", "#E69F00", "#D55E00", "#7F1D1D"])
    cmap.set_bad("#F1F5F9")

    im_ref = None
    for idx, pkey in enumerate(panel_order):
        ax = axes[idx // 4, idx % 4]
        pres_m = [m for m in m_ord if any((pkey, ds, m) in cells for ds in ds_ord)]
        mat = np.full((len(ds_ord), len(pres_m)), np.nan)
        for i, ds in enumerate(ds_ord):
            for j, m in enumerate(pres_m):
                v = cells.get((pkey, ds, m))
                if v is not None:
                    mat[i, j] = math.log10(max(v, 0.02))
                    prov.append({"panel": pkey, "series": "scaled_change", "item": f"{ds}:{m}",
                                 "value": f"{v:.5f}", "ci_or_extra": f"log10={mat[i,j]:.4f}",
                                 "source": "results/benchmark/confirm/figures/F5.provenance.tsv"})
        im_ref = ax.imshow(np.ma.masked_invalid(mat), cmap=cmap, vmin=-1.3, vmax=1.0, aspect="auto", interpolation="nearest")
        ax.grid(False)
        ax.set_xticks(np.arange(-0.5, len(pres_m), 1), minor=True)
        ax.set_yticks(np.arange(-0.5, len(ds_ord), 1), minor=True)
        ax.grid(which="minor", color="#FFFFFF", linewidth=0.65, zorder=3)
        ax.tick_params(which="minor", length=0)

        for i in range(len(ds_ord)):
            for j in range(len(pres_m)):
                v = cells.get((pkey, ds_ord[i], pres_m[j]))
                if v is not None:
                    tcol = "#FFFFFF" if mat[i, j] > 0.35 else INK
                    ax.text(j, i, fmt_cell_num(v), ha="center", va="center", fontsize=4.8, color=tcol, zorder=4)
        ax.set_xticks(np.arange(len(pres_m)))
        short_m = {"cellrank": "CR", "palantir": "Pal", "pba": "PBA", "statot": "StOT",
                   "stemnet": "STM", "scrl": "scRL", "moscot": "mos", "wot": "WOT"}
        ax.set_xticklabels([short_m[m] for m in pres_m], fontsize=5.5, rotation=35, ha="right")
        ax.set_yticks(np.arange(len(ds_ord)))
        if idx % 4 == 0:
            ax.set_yticklabels([COHORT_SHORT[d] for d in ds_ord], fontsize=5.8)
        ax.set_title(PERTURB_LABELS[pkey], fontsize=6.4, fontweight="bold", color=NAVY, pad=4)
        ax.tick_params(which="major", length=0)
        for sp in ax.spines.values():
            sp.set_linewidth(0.5)
            sp.set_color("#94A3B8")

    cax = fig.add_axes([0.33, 0.035, 0.36, 0.018])
    cb = fig.colorbar(im_ref, cax=cax, orientation="horizontal", ticks=[-1.0, -0.5, 0.0, 0.5, 1.0])
    cb.ax.set_xticklabels(["0.1", "0.32", "1.0", "3.2", "≥10"], fontsize=6.0)
    cb.ax.set_xlabel("Scaled probability change (log10 colour scale; cell text = raw value, k = ×10³)", fontsize=6.3, labelpad=2)
    fig.text(0.02, 0.948, "Perturbation instability across cohorts and methods (CR CellRank · Pal Palantir · StOT StationaryOT · STM STEMNET · mos moscot · WOT Waddington-OT)",
             fontsize=6.4, fontweight="bold", color=NAVY)
    save_figure(fig, "FigS2_perturbation_heatmaps", prov)


# ═════════════════════════════════════════════════════════════════════════════
# SUPPLEMENTARY FIGURE S3: Timing simulation seeds & Cytokine paired slopes/cov
# ═════════════════════════════════════════════════════════════════════════════
def make_figS3() -> None:
    prov: list[dict[str, str]] = []
    f3 = load_tsv(BENCH / "confirm/figures/F3.provenance.tsv")
    ct = load_tsv(BENCH / "beside/round2/cytokine/table.tsv")

    fig = plt.figure(figsize=(FIG_W, 5.75))
    gs = gridspec.GridSpec(
        2, 2, figure=fig,
        height_ratios=[0.95, 1.08],
        width_ratios=[1.0, 1.0],
        hspace=0.44, wspace=0.30,
        left=0.11, right=0.985, top=0.93, bottom=0.13,
    )

    rng = np.random.default_rng(31)
    for p_idx, (fam, title) in enumerate([
        ("wf", "Wright–Fisher timing seeds (7/30 defined)"),
        ("diffusion", "Branching diffusion seeds (7/30 defined)"),
    ]):
        ax = fig.add_subplot(gs[0, p_idx])
        clean_ax(ax, grid_axis="y")
        ax.axhline(0.0, color=INK, linestyle="--", linewidth=0.8, zorder=1)
        for m_idx, (metric, col) in enumerate([("D", NAVY), ("E", PLUM)]):
            rows = [r for r in f3 if r["panel"] == f"simulations {fam} {metric}" and r["series"] == "seed"]
            def_vals = [float(r["y"]) for r in rows if r["kind"] == "point" and r["y"] not in ("", "None")]
            undef_n = sum(1 for r in rows if r["kind"] == "no value")
            clipped = [max(min(v, 3.0), -3.2) for v in def_vals]
            jit = rng.uniform(-0.14, 0.14, len(clipped))
            ax.scatter(np.full(len(clipped), m_idx) + jit, clipped, color=col, edgecolor="#FFFFFF",
                       s=28, lw=0.4, alpha=0.85, zorder=4)
            if def_vals:
                med_v = median(def_vals)
                ax.plot([m_idx - 0.22, m_idx + 0.22], [max(min(med_v, 3.0), -3.2)] * 2, color=INK, lw=1.8, zorder=5)
            for v in def_vals:
                if v < -3.2:
                    ax.text(m_idx + 0.18, -3.05, f"↓ {v:.1f}".replace("-", "−"), fontsize=5.3, color=VERM)
            ax.text(m_idx, 3.95, f"{len(def_vals)} defined · {undef_n} undef.", ha="center", va="top",
                    fontsize=5.6, color=SLATE, bbox=dict(boxstyle="round,pad=0.18", facecolor="#F8FAFC", edgecolor="#CBD5E1", lw=0.5))
            prov.append({"panel": "a" if p_idx == 0 else "b", "series": f"sim_{fam}_{metric}",
                         "item": metric, "value": f"n_def={len(def_vals)};n_undef={undef_n}",
                         "ci_or_extra": f"vals={[round(v,3) for v in def_vals]}",
                         "source": "results/benchmark/confirm/figures/F3.provenance.tsv"})
        ax.set_xticks([0, 1])
        ax.set_xticklabels(["Statistic D", "Statistic E"], fontsize=6.7)
        ax.set_xlim(-0.55, 1.55)
        ax.set_ylim(-3.50, 4.25)
        if p_idx == 0:
            ax.set_ylabel("Simulation timing estimate")
        panel_tag(ax, "a" if p_idx == 0 else "b", title, dx=-0.19, dy=1.06, gap=0.065)

    # ── Panel c: Paired cytokine response slopes (unbounded CIs) ──
    ax_c = fig.add_subplot(gs[1, 0])
    clean_ax(ax_c, grid_axis="x")
    ax_c.axvline(0.0, color=INK, linestyle="--", linewidth=0.8, zorder=1)
    ax_c.axvline(1.0, color=TEAL_DK, linestyle=":", linewidth=0.85, zorder=1)

    snap7 = ["cellrank", "palantir", "pba", "fatecompass", "statot", "stemnet", "scrl"]
    pairs = [
        ("full cocktail | G-csf", "Cocktail vs G-CSF (12 clones)", VERM, +0.17),
        ("full cocktail | M-csf", "Cocktail vs M-CSF (24 clones)", NAVY, 0.0),
        ("G-csf | M-csf", "G-CSF vs M-CSF (26 clones)", TEAL_DK, -0.17),
    ]
    pair_rows = {(r["pair_or_medium"], r["entrant"]): r for r in ct if r["part"] == "pair"}
    yc = np.arange(len(snap7))[::-1]
    for mi, m in enumerate(snap7):
        y = yc[mi]
        for pkey, _, col, off in pairs:
            r = pair_rows.get((pkey, m))
            if not r or r["slope"] in ("", "—"):
                continue
            sl = float(r["slope"])
            ci_txt = r["slope_ci95"]
            if "∞" in ci_txt:
                ax_c.annotate("", xy=(1.22, y + off), xytext=(-0.62, y + off),
                              arrowprops=dict(arrowstyle="<->", color=col, lw=0.8, ls=":", alpha=0.65), zorder=2)
            else:
                ci = parse_ci(ci_txt)
                if ci:
                    ax_c.plot([max(ci[0], -0.62), min(ci[1], 1.22)], [y + off, y + off], color=col, lw=1.05, zorder=3)
            ax_c.scatter([max(min(sl, 1.18), -0.58)], [y + off], color=col, edgecolor="#FFFFFF", s=24, lw=0.4, zorder=4)
            prov.append({"panel": "c", "series": f"pair_{pkey}", "item": m,
                         "value": f"{sl:.4f}", "ci_or_extra": ci_txt,
                         "source": "results/benchmark/beside/round2/cytokine/table.tsv"})
    ax_c.set_yticks(yc)
    ax_c.set_yticklabels([METHOD_NAMES[m] for m in snap7], fontsize=6.4)
    ax_c.set_xlim(-0.68, 1.28)
    ax_c.set_ylim(-0.55, 6.55)
    ax_c.set_xlabel("Paired response slope (dotted arrows = ±∞ CI)")
    leg_c = [Line2D([0], [0], color=col, marker="o", ms=4.2, lw=1.0, label=lbl) for _, lbl, col, _ in pairs]
    ax_c.legend(handles=leg_c, loc="upper center", bbox_to_anchor=(0.48, -0.22), ncol=2,
                fontsize=5.4, handletextpad=0.25, columnspacing=0.7)
    panel_tag(ax_c, "c", "Cytokine paired-medium response slopes", dx=-0.26, dy=1.06, gap=0.07)

    # ── Panel d: Per-medium cell coverage across all five cytokine media ──
    ax_d = fig.add_subplot(gs[1, 1])
    med_ord = ["full cocktail", "G-csf", "M-csf", "Epo", "SCF"]
    med_rows = {(r["pair_or_medium"], r["entrant"]): r for r in ct if r["part"] == "medium"}
    cmat = np.full((len(snap7), len(med_ord)), np.nan)
    for i, m in enumerate(snap7):
        for j, mn in enumerate(med_ord):
            r = med_rows.get((mn, m))
            if r and r["coverage"] not in ("", "—"):
                cmat[i, j] = float(r["coverage"]) * 100.0
                prov.append({"panel": "d", "series": f"coverage_{mn}", "item": m,
                             "value": f"{cmat[i,j]:.1f}%", "ci_or_extra": "",
                             "source": "results/benchmark/beside/round2/cytokine/table.tsv"})
    cmap_cov = LinearSegmentedColormap.from_list("cov", ["#FDE8DF", "#F9C784", "#86D9BF", "#0E7C61"])
    ax_d.imshow(cmat, cmap=cmap_cov, vmin=0, vmax=100, aspect="auto", interpolation="nearest")
    ax_d.grid(False)
    ax_d.set_xticks(np.arange(-0.5, len(med_ord), 1), minor=True)
    ax_d.set_yticks(np.arange(-0.5, len(snap7), 1), minor=True)
    ax_d.grid(which="minor", color="#FFFFFF", linewidth=0.9, zorder=3)
    ax_d.tick_params(which="minor", length=0)

    for i in range(len(snap7)):
        for j in range(len(med_ord)):
            v = cmat[i, j]
            if not np.isnan(v):
                tcol = "#FFFFFF" if v >= 75 else INK
                ax_d.text(j, i, f"{v:.0f}%", ha="center", va="center", fontsize=6.0, fontweight="bold", color=tcol, zorder=4)
    ax_d.set_xticks(np.arange(len(med_ord)))
    ax_d.set_xticklabels([MEDIA_LABELS[m].replace(" (", "\n(") for m in med_ord], fontsize=6.0)
    ax_d.set_yticks(np.arange(len(snap7)))
    ax_d.set_yticklabels([METHOD_NAMES[m] for m in snap7], fontsize=6.4)
    ax_d.axvline(2.5, color=INK, linewidth=1.2, linestyle="--", zorder=5)
    ax_d.tick_params(which="major", length=0)
    for sp in ax_d.spines.values():
        sp.set_linewidth(0.5)
        sp.set_color("#94A3B8")
    panel_tag(ax_d, "d", "Per-medium scored-cell coverage (%)", dx=-0.26, dy=1.06, gap=0.07)

    save_figure(fig, "FigS3_commitment_cytokine_detail", prov)


# ═════════════════════════════════════════════════════════════════════════════
# SINGLE-FILE SELF-CONTAINED HTML BUNDLE (scRL2-figures.html)
# ═════════════════════════════════════════════════════════════════════════════
FIGURE_CATALOG = [
    ("Fig1_schematic", "Figure 1", "Study design, method taxonomy, empirical verdicts, and practitioner protocol",
     "Four-panel schematic summarizing the sixteen public datasets (Tier 1 longitudinal, Tier 1b single-harvest, Tier 2 non-clonal) and two clonal simulators, eleven fate-probability methods across four algorithmic classes against three reference comparators, empirical verdicts across all four evaluation axes, and the four-step user protocol."),
    ("Fig2_accuracy_cap", "Figure 2", "Clonal accuracy at the 12,000-cell cap and reference comparators",
     "(a) Noise-corrected Brier skill across all 11 methods and 12 clonal cohorts grouped into eligible longitudinal (n = 5), non-primary (C1 excluded; C7 sorted), and single-harvest Tier 1b (n = 5); dots mark the common-eight panel, asterisks mark nominal 95% CIs above zero (*) and above the clone-mean constant (**). (b) Cohort median skill with 95% paired clone-bootstrap intervals for the common-eight, all-available, and ≥90%-coverage panels (replacing former Table 3). (c) Reference comparators across the five eligible longitudinal cohorts."),
    ("Fig3_scaling_calibration", "Figure 3", "Larger snapshots (up to 65,075 cells) and clone-held-out calibration",
     "(a) Paired skill at 12,000 cells (open circle) versus larger snapshots (filled circle) over identical scored cells and fates; amber rings mark <50% coverage and crosses record missing runs. (b) Post hoc eight-method median rank bounds (shaded bars) and one-sided 95% clone-bootstrap upper limits (vermilion ticks), proving missing methods cannot flip the negative median in LSK, CREST, or cord blood. (c) Within-cohort five-fold clone-held-out calibration gain over the clone-mean constant (39/52 improved, 33 across all 21 fold splits; 50/52 improved over raw forecasts)."),
    ("Fig4_embedding_stability", "Figure 4", "Embedding stability and cross-perturbation instability budget",
     "(a) Mean log shift ratio L relative to 50 principal components under matched 90% subsamples for 2D UMAP, 3D UMAP, and 2D PCA across seven eligible datasets (mean L = 1.04, 2.8-fold; six-study geometric mean 2.87-fold, 95% CI 2.11–3.90, Holm P = 1.2 × 10⁻⁴). (b) Paired method–draw 2D UMAP / 50-PC ratios across the four eligible methods. (c) Simulation validation in LineageSim (24/30 seeds, mean L = 1.44) and 10- versus 20-draw sensitivity on iEP, lung, and blood ageing. (d) Median scaled change across eight perturbation types on the five eligible cohorts."),
    ("Fig5_propensity_timing", "Figure 5", "Abundance versus fate propensity and commitment timing",
     "(a–b) Mean absolute thinning response |R_B| versus mean propensity response R_P in Wright–Fisher and LineageSim; shaded green region marks the prespecified target zone (|R_B| ≤ 0.2, R_P ≥ 0.5). All six evaluable snapshot methods fall outside the zone (Holm P = 1.2 × 10⁻⁴), whereas the true-state reader (star) lands inside in both simulators. (c) End-population depletion responses (R_B) on real cohorts. (d) Commitment timing statistics D and E across matched 12k, native, and 49k runs (inconclusive: early clone reference valid in only 7/30 simulation seeds)."),
    ("Fig6_scalability_cytokine", "Figure 6", "Computational scalability and worked cytokine-medium example",
     "(a–b) Isolated wall-clock runtime (s) and peak cgroup memory (GiB) from 10,802 to 65,075 cells across all 11 methods, marking 30-min timeouts and 32-GiB OOM ceilings. (c) Worked cytokine example comparing observed clone-weighted neutrophil shares (0.158 → 0.540) with abundance (0.174 → 0.429) and CellRank (0.155 → 0.392) alongside per-medium skill across all seven snapshot methods. (d) Within-medium pooled calibration slopes."),
    ("FigS1_accuracy_sensitivities", "Supplementary Figure S1", "Per-cohort 95% intervals, native preprocessing, and clone-depth sensitivities",
     "(a) Per-method Brier skill with 95% clone-bootstrap intervals across the five eligible longitudinal cohorts alongside cross-fitted kNN (teal) and clone-mean constant (amber). (b) Matched-input versus native-preprocessing skill across the seven methods with distinct native workflows. (c) Clone-depth sensitivity comparing ≥2 versus ≥5 later end-state cells per clone."),
    ("FigS2_perturbation_heatmaps", "Supplementary Figure S2", "Per-perturbation instability across cohorts and methods",
     "Scaled probability changes (log10 colour scale; raw numeric values printed inside cells) across all eight perturbation types, eleven datasets, and eight methods."),
    ("FigS3_commitment_cytokine_detail", "Supplementary Figure S3", "Commitment-timing simulation seeds and cytokine paired response details",
     "(a–b) Simulation seeds for commitment timing statistics D and E in Wright–Fisher and branching diffusion (7/30 defined, 23/30 undefined). (c) Paired cytokine response slopes across all seven snapshot methods showing unbounded 95% bootstrap intervals (dotted arrows). (d) Per-medium scored-cell coverage across all five cytokine media."),
]


def build_html_bundle() -> None:
    nav_links = []
    cards = []
    for idx, (stem, label, title, caption) in enumerate(FIGURE_CATALOG):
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
<title>scRL2 Clonal Fate-Probability Benchmark — Complete Vector Figure Suite</title>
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
    <h1>scRL2 Clonal Fate-Probability Benchmark — Complete Vector Figure Suite</h1>
    <div class="sub">Zeyu Fu (2026) · Briefings in Bioinformatics · Self-contained offline SVG bundle (6 Main + 3 Supplementary Figures)</div>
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
    build_html_bundle()
    print("Done.")


if __name__ == "__main__":
    main()
