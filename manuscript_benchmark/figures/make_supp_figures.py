#!/usr/bin/env python3
"""Supplementary Figs S2 and S5, the absent-value register, and the HTML bundle of every figure.

Run after make_figures.py (whose palette, type sizes and helpers this script reuses). Every plotted value is read
from the result records under results/benchmark/ and manuscript_benchmark/reviews/.
  S2  settings range, rank correlation, recalibration carried between cohorts, moscot's forecast horizon
  S5  growth rates, CellRank kernels and VIA (post hoc, outside the protocol)
The register (absent_values.tsv) collects every position the figures draw without a value, with its cause.
"""

from __future__ import annotations

import csv
import json
import math
import sys
from collections import Counter
from pathlib import Path
from statistics import median

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import make_figures as mf  # noqa: E402
from make_figures import (BENCH, BLUE, COHORT_SHORT, DIV_CMAP, FIG_W_SUPP, FS, FS_DENSE, GREY, GREY_DK,  # noqa: E402
                          GREY_LT, GRID, INK, METHOD_NAMES, METHOD_ORDER, RED, ROOT, SEQ_CMAP, TABLES, WHITE,
                          absent_row, ax_at, clean_ax, fig_text, load_tsv, method_handle, method_scatter, msize,
                          new_figure, panel_tag, ref_line, save_figure)
import matplotlib.patches as mpatches  # noqa: E402
from matplotlib.colors import TwoSlopeNorm  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

ELIG = ["C2", "C3", "C4", "C5", "C8"]
NAME = {"C2": "Cytokine", "C3": "LSK", "C4": "iEP", "C5": "CREST", "C8": "Cord blood"}
REVIEW5 = mf.MANUSCRIPT_DIR / "reviews" / "round5_2026_12_06"
RX = FIG_W_SUPP - 0.05


def sgn(x: float, d: int = 3) -> str:
    return f"{x:+.{d}f}".replace("-", "−")


# ═════════════════════════════════════════════════════════════════════════════
# SUPPLEMENTARY FIGURE S2: settings range, rank correlation, transfer, horizons
# ═════════════════════════════════════════════════════════════════════════════
def make_figS2() -> None:
    prov: list[dict[str, str]] = []
    H = 6.02
    fig = new_figure(H, FIG_W_SUPP)

    # ── a: range of skill over each method's settings grid on three cohorts ──
    grid = {(r["entrant"], r["dataset"]): r for r in load_tsv(TABLES / "T10.tsv") if r["part"] == "range"}
    cols = ["C2", "C3", "C5"]
    A_TOP, ROW = 0.55, 0.19
    ax_a = ax_at(fig, 1.02, A_TOP, 1.26, ROW * len(METHOD_ORDER))
    mat = np.full((len(METHOD_ORDER), len(cols)), np.nan)
    for i, m in enumerate(METHOD_ORDER):
        for j, ds in enumerate(cols):
            r = grid.get((m, ds))
            if r and r["range"] not in ("", "—"):
                mat[i, j] = float(r["range"])
                prov.append({"panel": "a", "series": "settings_range", "item": f"{ds}:{m}", "value": r["range"],
                             "ci_or_extra": f"low={r['low']}; high={r['high']}; settings with a skill {r['settings_with_a_skill']}/{r['of']}",
                             "source": "results/benchmark/confirm/tables/T10.tsv"})
    vals = mat[np.isfinite(mat)]
    cmap = SEQ_CMAP.copy()
    cmap.set_bad(WHITE)
    im = ax_a.imshow(np.ma.masked_invalid(np.minimum(mat, 3.0)), cmap=cmap, vmin=0.0, vmax=3.0, aspect="auto",
                     interpolation="nearest")
    for i, m in enumerate(METHOD_ORDER):
        for j, ds in enumerate(cols):
            if np.isfinite(mat[i, j]):
                ax_a.text(j, i, f"{mat[i, j]:.2f}", ha="center", va="center", fontsize=FS_DENSE, zorder=4)
            else:
                r = grid.get((m, ds))
                why = (f"no setting had a skill (0 of {r['of']})" if r else "not run")
                ax_a.add_patch(mpatches.Rectangle((j - 0.5, i - 0.5), 1, 1, facecolor=WHITE, edgecolor=GREY_LT,
                                                  linewidth=0.4, zorder=2))
                ax_a.text(j, i, "no est.", ha="center", va="center", fontsize=FS_DENSE, color=GREY_DK, zorder=4)
                prov.append(absent_row("Fig. S2", "a", f"{ds}:{m}", "no estimate: " + why,
                                       "results/benchmark/confirm/tables/T10.tsv"))
    ax_a.set_xticks(range(len(cols)))
    ax_a.set_xticklabels([NAME[c] for c in cols])
    ax_a.xaxis.tick_top()
    ax_a.set_yticks(range(len(METHOD_ORDER)))
    ax_a.set_yticklabels([METHOD_NAMES[m] for m in METHOD_ORDER])
    ax_a.set_xticks(np.arange(-0.5, len(cols), 1), minor=True)
    ax_a.set_yticks(np.arange(-0.5, len(METHOD_ORDER), 1), minor=True)
    ax_a.grid(which="minor", color=WHITE, linewidth=0.8)
    ax_a.tick_params(which="both", length=0, pad=2.5)
    for sp in ax_a.spines.values():
        sp.set_linewidth(0.6)
    cax = ax_at(fig, 2.34, A_TOP + 0.25, 0.08, ROW * len(METHOD_ORDER) - 0.5)
    cb = fig.colorbar(im, cax=cax, ticks=[0, 1, 2, 3])
    cb.ax.set_yticklabels(["0", "1", "2", "≥3"])
    cb.ax.tick_params(length=2.0, width=0.6, pad=1.5)
    cb.outline.set_linewidth(0.6)
    panel_tag(fig, 0.02, 0.15, "a", f"Settings range: median {median(vals):.2f}, up to {vals.max():.2f}")

    # ── b: within-fate rank correlation of predictions with clonal shares ──
    ranks = json.loads((REVIEW5 / "a5_discrimination.json").read_text())["datasets"]
    B_LEFT = 3.62
    ax_b = ax_at(fig, B_LEFT, A_TOP - 0.10, RX - B_LEFT, ROW * len(METHOD_ORDER) + 0.10)
    clean_ax(ax_b, grid_axis="x")
    ref_line(ax_b, x=0.0)
    yb = np.arange(len(ELIG))[::-1]
    rng = np.random.default_rng(11)
    n_pos = n_all = 0
    for k, ds in enumerate(ELIG):
        d = ranks[ds]
        for m in METHOD_ORDER:
            e = d["methods"].get(m)
            if not e or e.get("rho") is None:
                continue
            n_all += 1
            n_pos += bool(e["above_zero"])
            method_scatter(ax_b, m, [e["rho"]], [yb[k] - 0.08 + float(rng.uniform(-0.16, 0.16))], s=24,
                           filled=bool(e["above_zero"]), zorder=4)
            prov.append({"panel": "b", "series": "rank_correlation", "item": f"{ds}:{m}", "value": f"{e['rho']:.4f}",
                         "ci_or_extra": f"[{e['ci95'][0]:.4f}, {e['ci95'][1]:.4f}]",
                         "source": "manuscript_benchmark/reviews/round5_2026_12_06/a5_discrimination.json"})
        ref = d["reference"]
        ax_b.plot(ref["ci95"], [yb[k] + 0.30] * 2, color=INK, lw=1.2, zorder=5)
        ax_b.scatter([ref["rho"]], [yb[k] + 0.30], marker="s", color=INK, s=msize("s", 24), edgecolors=WHITE,
                     linewidths=0.45, zorder=6)
        prov.append({"panel": "b", "series": "reference_rank_correlation", "item": ds, "value": f"{ref['rho']:.4f}",
                     "ci_or_extra": f"[{ref['ci95'][0]:.4f}, {ref['ci95'][1]:.4f}]",
                     "source": "manuscript_benchmark/reviews/round5_2026_12_06/a5_discrimination.json"})
    ax_b.set_yticks(yb)
    ax_b.set_yticklabels([NAME[d] for d in ELIG])
    ax_b.set_ylim(-0.6, len(ELIG) - 0.35)
    ax_b.set_xlim(-0.45, 0.75)
    ax_b.set_xlabel("Clone-weighted Spearman ρ within fate, mean over fates")
    used = [m for m in METHOD_ORDER if any(ranks[d]["methods"].get(m, {}).get("rho") is not None for d in ELIG)]
    leg = [method_handle(m, ms=4.6) for m in used] + [
        Line2D([0], [0], color=INK, marker="s", ms=4.4, mfc=INK, mec=WHITE, mew=0.45, lw=1.2, label="Reference")]
    KEY_Y = A_TOP + ROW * len(METHOD_ORDER) + 0.66
    fig.legend(handles=leg, loc="upper center", bbox_to_anchor=(0.5, 1 - KEY_Y / H), ncol=6, handlelength=0.9,
               handletextpad=0.3, columnspacing=1.0, labelspacing=0.25, borderaxespad=0.0)
    panel_tag(fig, 2.98, 0.15, "b", f"Rank correlation: interval above zero in {n_pos} of {n_all} pairs (filled)")

    # ── c: recalibration weight fitted on one cohort and applied to another ──
    tr = json.loads((BENCH / "beside/calibration_transfer/calibration_transfer.json").read_text())
    pairs = {**tr["primary_pairs"], **tr["secondary_pairs"]}
    srcs, tgts = ["C2", "C3", "C8"], ["C2", "C3", "C8", "C4", "C5"]
    C_TOP = A_TOP + ROW * len(METHOD_ORDER) + 1.62
    CW, CH = 0.55, 0.40
    ax_c = ax_at(fig, 1.02, C_TOP, CW * len(tgts), CH * len(srcs))
    gain = np.full((len(srcs), len(tgts)), np.nan)
    for i, s_ in enumerate(srcs):
        for j, t_ in enumerate(tgts):
            p = pairs.get(f"{s_}->{t_}")
            if p:
                gain[i, j] = p["median_gain_vs_abundance"]
    lim = float(np.nanmax(np.abs(gain)))
    imc = ax_c.imshow(np.ma.masked_invalid(gain), cmap=DIV_CMAP, norm=TwoSlopeNorm(vmin=-lim, vcenter=0.0, vmax=lim),
                      aspect="auto", interpolation="nearest")
    for i, s_ in enumerate(srcs):
        for j, t_ in enumerate(tgts):
            p = pairs.get(f"{s_}->{t_}")
            if not p:
                ax_c.add_patch(mpatches.Rectangle((j - 0.5, i - 0.5), 1, 1, facecolor=GRID, edgecolor=WHITE, lw=0.8))
                continue
            used_m = [m for m in p["methods"].values() if m["evaluated"]]
            fitted = sum(m["oof_upper_ref_vs_abundance"]["helps"] for m in used_m)
            ax_c.text(j, i - 0.12, f"{p['n_helps_vs_abundance']}/{p['n_evaluated']}", ha="center", va="center",
                      fontsize=FS_DENSE)
            ax_c.text(j, i + 0.22, f"({fitted})", ha="center", va="center", fontsize=FS_DENSE, color=GREY_DK)
            prov.append({"panel": "c", "series": "transfer", "item": f"{s_}->{t_}",
                         "value": f"beat abundance {p['n_helps_vs_abundance']}/{p['n_evaluated']}",
                         "ci_or_extra": f"beat raw {p['n_helps_vs_raw']}; median gain {p['median_gain_vs_abundance']:.5f}; "
                                        f"fitted in target {fitted}",
                         "source": "results/benchmark/beside/calibration_transfer/calibration_transfer.json"})
    ax_c.axvline(2.5, color=INK, lw=1.0)
    ax_c.set_xticks(range(len(tgts)))
    ax_c.set_xticklabels([NAME[t] for t in tgts])
    ax_c.set_yticks(range(len(srcs)))
    ax_c.set_yticklabels([NAME[s_] for s_ in srcs])
    ax_c.set_xticks(np.arange(-0.5, len(tgts), 1), minor=True)
    ax_c.set_yticks(np.arange(-0.5, len(srcs), 1), minor=True)
    ax_c.grid(which="minor", color=WHITE, linewidth=0.8)
    ax_c.tick_params(which="both", length=0, pad=2.5)
    ax_c.set_xlabel("Target cohort")
    ax_c.set_ylabel("Source cohort")
    for sp in ax_c.spines.values():
        sp.set_linewidth(0.6)
    caxc = ax_at(fig, 1.02 + CW * len(tgts) + 0.08, C_TOP, 0.08, CH * len(srcs))
    cbc = fig.colorbar(imc, cax=caxc, ticks=[-lim, 0.0, lim])
    cbc.ax.set_yticklabels([sgn(-lim, 3), "0", sgn(lim, 3)])
    cbc.ax.tick_params(length=2.0, width=0.6, pad=1.5)
    cbc.outline.set_linewidth(0.6)
    fig_text(fig, 1.02 + CW * len(tgts) + 0.02, C_TOP - 0.10, "Median gain", fontsize=FS_DENSE)
    s1 = tr["summary"]["primary_haematopoiesis"]
    panel_tag(fig, 0.02, C_TOP - 0.40, "c",
              f"Carried weight beat abundance in {s1['helps_vs_abundance']} and own output in {s1['helps_vs_raw']} of "
              f"{s1['method_pair_cells']}")

    # ── d: moscot's forecast horizon ──
    D_LEFT = 5.02
    ax_d = ax_at(fig, D_LEFT, C_TOP, RX - D_LEFT - 0.12, CH * len(srcs))
    clean_ax(ax_d, grid_axis="x")
    hz = ["C2", "C4", "C8"]
    yd = np.arange(len(hz))[::-1]
    gains = []
    for k, ds in enumerate(hz):
        r = json.loads((BENCH / "beside/round2/horizons" / f"{ds}.json").read_text())["entrants"]["moscot"]
        a, b = r["pooled"]["skill"], r["last_time"]["skill"]
        g = r["last_minus_pooled"]
        gains.append(g["difference"])
        ax_d.plot([a, b], [yd[k], yd[k]], color=BLUE if b > a else RED, lw=1.5, zorder=3)
        ax_d.scatter([a], [yd[k]], color=WHITE, edgecolors=INK, s=20, linewidths=0.9, zorder=4)
        ax_d.scatter([b], [yd[k]], color=INK, edgecolors=WHITE, s=26, linewidths=0.45, zorder=5)
        ax_d.text(-0.98, yd[k] + 0.30, f"{r['clones']} clones; gain {sgn(g['difference'])} "
                  f"[{sgn(g['ci95'][0])}, {sgn(g['ci95'][1])}]", fontsize=FS_DENSE, ha="left", va="center")
        prov.append({"panel": "d", "series": "moscot_horizon", "item": ds, "value": f"{a:.4f}->{b:.4f}",
                     "ci_or_extra": f"gain {g['difference']:.4f} [{g['ci95'][0]:.4f}, {g['ci95'][1]:.4f}]; clones {r['clones']}",
                     "source": f"results/benchmark/beside/round2/horizons/{ds}.json"})
    ax_d.set_yticks(yd)
    ax_d.set_yticklabels([NAME[d] for d in hz])
    ax_d.set_ylim(-0.5, len(hz) - 0.25)
    ax_d.set_xlim(-1.0, -0.40)
    ax_d.set_xticks([-1.0, -0.8, -0.6])
    ax_d.set_xlabel("Skill (open, pooled; filled, last time)")
    panel_tag(fig, 4.30, C_TOP - 0.40, "d", f"moscot: last time raised skill by at most {max(gains):.2f}")
    save_figure(fig, "FigS2_settings_ranking_transfer", prov)


# ═════════════════════════════════════════════════════════════════════════════
# SUPPLEMENTARY FIGURE S5: growth rates, CellRank kernels and VIA (post hoc)
# ═════════════════════════════════════════════════════════════════════════════
def make_figS5() -> None:
    prov: list[dict[str, str]] = []
    growth_rec = mf.POST_HOC / "growth/analysis.json"
    via_rec = mf.POST_HOC / "via/analysis.json"
    growth = json.loads(growth_rec.read_text())
    via = json.loads(via_rec.read_text())
    ctk_rec = mf.POST_HOC.parent / "round8/cytotrace_doc/analysis.json"
    ctk = json.loads(ctk_rec.read_text())
    assert growth["post_hoc_outside_protocol"] and via["post_hoc_outside_protocol"] and ctk["post_hoc_outside_protocol"]
    c_src = str(ctk_rec.relative_to(ROOT))
    g_src, v_src = str(growth_rec.relative_to(ROOT)), str(via_rec.relative_to(ROOT))
    H = 6.30
    fig = new_figure(H, FIG_W_SUPP)
    L_EDGE = 1.02
    ROW = 0.36
    y = np.arange(len(ELIG))[::-1]

    def point(ax, x, yy, ci, kind, mk, xlo, xhi, cov=1.0):
        """kind: default (grey, open), primary (ink, filled) or other (ink, open)."""
        col = GREY if kind == "default" else (INK if kind == "primary" else GREY_DK)
        lo, hi = max(ci[0], xlo), min(ci[1], xhi)
        ax.plot([lo, hi], [yy, yy], color=col, lw=1.0, zorder=3)
        if ci[0] < xlo:
            ax.scatter([xlo], [yy], marker="<", color=col, s=12, linewidths=0, zorder=3)
        xx = max(x, xlo)
        if x < xlo:                      # off scale: the value is printed beside the axis
            ax.text(xlo + 0.05 * (xhi - xlo), yy, f"← {sgn(x, 2)}", fontsize=FS_DENSE, va="center", ha="left", color=col)
        if kind == "primary":
            ax.scatter([xx], [yy], marker=mk, color=INK, edgecolors=WHITE, s=msize(mk, 24), linewidths=0.45, zorder=5)
        else:
            ax.scatter([xx], [yy], marker=mk, facecolors=WHITE, edgecolors=col, s=msize(mk, 22), linewidths=1.0, zorder=4)
        if cov < 0.5:
            ax.scatter([xx], [yy], facecolors="none", edgecolors=INK, s=70, linewidths=0.8, zorder=6)

    # ── a: moscot, Waddington-OT and PRESCIENT with growth rates ──
    strips = [("moscot", "moscot_growth", "moscot_growth_unbalanced", (-2.75, 0.45)),
              ("wot", "wot_growth", "wot_growth_gi3", (-0.65, 0.40)),
              ("prescient", "prescient_growth", None, (-2.85, 0.45))]
    A_TOP = 0.62
    SW = (RX - L_EDGE - 2 * 0.14) / 3
    for si, (m, prim, comp, (xlo, xhi)) in enumerate(strips):
        ax = ax_at(fig, L_EDGE + si * (SW + 0.14), A_TOP, SW, ROW * len(ELIG))
        clean_ax(ax, grid_axis="x")
        ref_line(ax, x=0.0)
        for k, ds in enumerate(ELIG):
            c = growth["cohorts"][ds]
            d = c["defaults"][m]
            point(ax, d["skill"], y[k] + 0.22, d["skill_ci95"], "default", "o", xlo, xhi, d.get("coverage", 1.0))
            for off, key, kind, mk in ((0.0, prim, "primary", "o"), (-0.22, comp, "other", "o")):
                if key is None:
                    continue
                v = c["variants"][key]
                assert v["primary"] == (kind == "primary"), key
                point(ax, v["skill"], y[k] + off, v["skill_ci95"], kind, mk, xlo, xhi, v.get("coverage", 1.0))
                prov.append({"panel": "a", "series": key, "item": ds, "value": f"{v['skill']:.4f}",
                             "ci_or_extra": f"[{v['skill_ci95'][0]:.4f}, {v['skill_ci95'][1]:.4f}]; coverage {v['coverage']:.3f}; "
                                            f"default {d['skill']:.4f}; rescues {v['rescues']}", "source": g_src})
        ax.set_xlim(xlo, xhi)
        ax.set_ylim(-0.5, len(ELIG) - 0.5)
        ax.set_yticks(y)
        ax.set_yticklabels([NAME[d] for d in ELIG] if si == 0 else [])
        ax.set_title(METHOD_NAMES[m], fontsize=FS, pad=3)
    fig_text(fig, (L_EDGE + RX) / 2, A_TOP + ROW * len(ELIG) + 0.36, "Noise-corrected Brier skill (95% clone-bootstrap interval)",
             ha="center", fontsize=FS)
    leg_a = [Line2D([0], [0], color=GREY, marker="o", mfc=WHITE, mec=GREY, mew=1.0, ms=4.6, lw=1.0, label="Default"),
             Line2D([0], [0], color=INK, marker="o", mfc=INK, mec=WHITE, mew=0.45, ms=5.0, lw=1.0, label="Growth rates"),
             Line2D([0], [0], color=GREY_DK, marker="o", mfc=WHITE, mec=GREY_DK, mew=1.0, ms=4.6, lw=1.0,
                    label="Companion setting"),
             Line2D([0], [0], color="none", marker="o", mfc="none", mec=INK, ms=7.5, mew=0.8, label="Coverage < 50%")]
    fig.legend(handles=leg_a, loc="center left", bbox_to_anchor=(L_EDGE / FIG_W_SUPP, 1 - 0.34 / H), ncol=4,
               handlelength=1.4, handletextpad=0.35, columnspacing=1.2, borderaxespad=0.0)
    rescued = sorted({(r["cohort"], r["variant"]) for r in growth["rescue_summary"]})
    assert not any(growth["cohorts"][c]["variants"][v]["primary"] for c, v in rescued), rescued
    panel_tag(fig, 0.02, 0.15, "a", "Growth rates in moscot, Waddington-OT and PRESCIENT: no method rescued")

    # ── b: CellRank kernels ──
    B_TOP = A_TOP + ROW * len(ELIG) + 1.46
    ROW_B = 0.40
    B_W = 3.02
    ax = ax_at(fig, L_EDGE, B_TOP, B_W, ROW_B * len(ELIG))
    clean_ax(ax, grid_axis="x")
    ref_line(ax, x=0.0)
    xlo, xhi = -1.75, 0.55
    kernels = [("default", None, "default", "o", 0.30, "Pseudotime kernel (default)"),
               ("cellrank_rtk_balanced", True, "primary", "s", 0.20, "Real-time, balanced"),
               ("cellrank_rtk_growth", True, "primary", "o", 0.10, "Real-time, growth"),
               ("cellrank_cytotrace_cellmapper", True, "primary", "h", 0.0, "CytoTRACE, documented path"),
               ("cellrank_rtk_growth_unbalanced", False, "other", "s", -0.10, "Real-time, growth, unbalanced"),
               ("cellrank_cytotrace_knn15", False, "other", "^", -0.20, "CytoTRACE proxy, kNN"),
               ("cellrank_cytotrace_X", False, "other", "v", -0.30, "CytoTRACE proxy, expression")]
    for k, ds in enumerate(ELIG):
        c = growth["cohorts"][ds]
        for key, prim, kind, mk, off, _ in kernels:
            if key == "cellrank_cytotrace_cellmapper":       # round 8, CellRank's documented CellMapper path
                r8 = ctk["cohorts"][ds]
                assert r8["verdict"] == "finished" and r8["skill"] is not None, ds
                assert abs(r8["default"]["skill"] - c["defaults"]["cellrank"]["skill"]) < 1e-12, ds
                e = dict(skill=r8["skill"], skill_ci95=r8["ci95"], rescues=r8["rescues"], coverage=r8["coverage"])
            else:
                e = c["defaults"]["cellrank"] if key == "default" else c["variants"][key]
                if key != "default":
                    assert e["primary"] is prim, key
            point(ax, e["skill"], y[k] + off, e["skill_ci95"], kind, mk, xlo, xhi, e.get("coverage", 1.0))
            if key != "default" and e["rescues"]:
                ax.text(min(e["skill_ci95"][1], xhi) + 0.03, y[k] + off, "*", fontsize=FS, va="center", ha="left")
            prov.append({"panel": "b", "series": key, "item": ds, "value": f"{e['skill']:.4f}",
                         "ci_or_extra": f"[{e['skill_ci95'][0]:.4f}, {e['skill_ci95'][1]:.4f}]"
                                        + ("" if key == "default" else f"; rescues {e['rescues']}"),
                         "source": c_src if key == "cellrank_cytotrace_cellmapper" else g_src})
    ax.set_xlim(xlo, xhi)
    ax.set_ylim(-0.5, len(ELIG) - 0.5)
    ax.set_yticks(y)
    ax.set_yticklabels([NAME[d] for d in ELIG])
    ax.set_xlabel("CellRank skill (95% interval)")
    leg_b = []
    for key, prim, kind, mk, _, lbl in kernels:
        col = GREY if kind == "default" else (INK if kind == "primary" else GREY_DK)
        leg_b.append(Line2D([0], [0], color=col, marker=mk, lw=1.0, ms=4.6 * math.sqrt(mf.MARKER_SCALE[mk]),
                            mfc=INK if kind == "primary" else WHITE, mec=WHITE if kind == "primary" else col,
                            mew=0.45 if kind == "primary" else 1.0, label=lbl))
    fig.legend(handles=leg_b, loc="upper left", bbox_to_anchor=(0.02 / FIG_W_SUPP, 1 - (B_TOP - 0.62) / H), ncol=2,
               handlelength=1.3, handletextpad=0.35, columnspacing=0.8, labelspacing=0.25, borderaxespad=0.0)
    n_doc = sum(bool(ctk["cohorts"][d]["rescues"]) for d in ELIG)
    words = {1: "one", 2: "two", 3: "three", 4: "four", 5: "five"}
    panel_tag(fig, 0.02, B_TOP - 0.80, "b", f"CellRank kernels: documented CytoTRACE path rescued {words.get(n_doc, n_doc)} (*)")

    # ── c: VIA beside the frozen panels ──
    C_LEFT = L_EDGE + B_W + 0.30
    axc = ax_at(fig, C_LEFT, B_TOP, RX - C_LEFT, ROW_B * len(ELIG))
    clean_ax(axc, grid_axis="x")
    ref_line(axc, x=0.0)
    xlo_c, xhi_c = -1.75, 0.55
    for k, ds in enumerate(ELIG):
        c = via["cohorts"][ds]
        med = c["frozen_panel_beside"]["median"]
        axc.plot([med, med], [y[k] - 0.30, y[k] + 0.30], color=GREY_DK, lw=1.8, zorder=2)
        for key, kind, off in (("via", "primary", 0.12), ("via_knn30", "other", -0.12)):
            v = c["variants"][key]
            if v["skill"] is None:
                axc.text(xlo_c + 0.05, y[k] + off, "no est.", fontsize=FS_DENSE, va="center", ha="left", color=GREY_DK)
                st = v.get("settings") or {}
                mapping = st.get("fate_cluster_collisions") or ""
                prov.append(absent_row("Fig. S5", "c", f"{ds}:{key}",
                                       "no estimate: end populations shared a VIA cluster" + (f" ({mapping})" if mapping else ""),
                                       v_src))
                continue
            point(axc, v["skill"], y[k] + off, v["skill_ci95"], kind, "D", xlo_c, xhi_c, v.get("coverage", 1.0))
            prov.append({"panel": "c", "series": key, "item": ds, "value": f"{v['skill']:.4f}",
                         "ci_or_extra": f"[{v['skill_ci95'][0]:.4f}, {v['skill_ci95'][1]:.4f}]; frozen median {med:.4f}",
                         "source": v_src})
    axc.set_xlim(xlo_c, xhi_c)
    axc.set_ylim(-0.5, len(ELIG) - 0.5)
    axc.set_yticks(y)
    axc.set_yticklabels([])
    axc.set_xlabel("VIA skill (95% interval)")
    leg_c = [Line2D([0], [0], color=INK, marker="D", mfc=INK, mec=WHITE, mew=0.45, ms=4.4, lw=1.0, label="VIA, 15 neighbours (shared graph)"),
             Line2D([0], [0], color=GREY_DK, marker="D", mfc=WHITE, mec=GREY_DK, mew=1.0, ms=4.2, lw=1.0, label="VIA, 30 neighbours (VIA default)"),
             Line2D([0], [0], color=GREY_DK, marker="|", ms=9, mew=1.8, lw=0, label="All-available median")]
    fig.legend(handles=leg_c, loc="upper left", bbox_to_anchor=(C_LEFT / FIG_W_SUPP, 1 - (B_TOP - 0.62) / H), ncol=1,
               handlelength=1.3, handletextpad=0.35, labelspacing=0.25, borderaxespad=0.0)
    panel_tag(fig, C_LEFT - 0.30, B_TOP - 0.80, "c", "VIA beside the 12,000-cell panels")
    save_figure(fig, "FigS5_growth_kernels_via", prov)


# ═════════════════════════════════════════════════════════════════════════════
# Absent-value register: every position drawn without a value, with its cause and record
# ═════════════════════════════════════════════════════════════════════════════
REGISTER = mf.FIG_OUT / "absent_values.tsv"


def write_register() -> None:
    rows, filled = [], Counter()
    for stem, _ in mf.FIGURE_CATALOG:
        prov = mf.FIG_OUT / f"{stem}.provenance.tsv"
        if not prov.exists():
            continue
        for r in load_tsv(prov):
            if r["series"] == "absent":
                cause, _, verdict = r["ci_or_extra"].partition(": ")
                words = r["panel"].split(" ")              # "Fig. 2 a" or "Fig. S3 a <block>"
                fig_id, panel = " ".join(words[:2]), " ".join(words[2:])
                rows.append({"figure": fig_id, "panel": panel, "position": r["item"], "cause": cause,
                             "verdict": verdict, "record": r["source"]})
            elif "post_hoc" in r["series"] or r["series"].startswith("longer_limits"):
                filled[stem] += 1
    with REGISTER.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["figure", "panel", "position", "cause", "verdict", "record"], delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    print(f"  Built {REGISTER.name} ({len(rows)} absent positions; post hoc values drawn: {dict(filled)})")


def main() -> None:
    print("Supplementary Figs S2 and S5, register and HTML bundle...")
    make_figS2()
    make_figS5()
    write_register()
    mf.build_html_bundle()
    print("Done.")


if __name__ == "__main__":
    main()
