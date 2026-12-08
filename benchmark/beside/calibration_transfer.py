"""A3 Part 2: Cross-laboratory calibration transfer (abundance-anchored shrinkage).

Pre-specified in results/benchmark/beside/calibration_transfer/PLAN.md.
Uses open scored clones only (never reads reserved clones) and modifies no frozen files.

Run from scrl2-paper root:
  env/matrix/bin/python -I -B benchmark/beside/calibration_transfer.py
"""
import json
import os
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "benchmark" / "beside"))
import common as C  # noqa: E402

OUT = ROOT / "results" / "benchmark" / "beside" / "calibration_transfer"
SOURCES = ("C2", "C3", "C8")
PRIMARY_TARGETS = ("C2", "C3", "C8")
SECONDARY_TARGETS = ("C4", "C5")
COHORT_LABELS = {
    "C2": "Weinreb cytokine (mouse)",
    "C3": "CellTag-multi LSK (mouse)",
    "C8": "CLADES cord blood (human)",
    "C4": "CellTag-multi iEP (reprogramming)",
    "C5": "CREST (mouse midbrain)",
}
REPS = 2000


def fit_alpha(acc, raw, anchor_row):
    """Clone-weighted least-squares shrinkage toward anchor_row, clipped to [0, 1]."""
    w = C.S.clone_weights(acc.clone)
    w = w / w.sum()
    direction = raw - anchor_row
    denom = float(w @ np.square(direction).sum(axis=1))
    if denom <= 0.0:
        return 0.0
    numer = float(w @ (direction * (acc.y - anchor_row)).sum(axis=1))
    return float(np.clip(numer / denom, 0.0, 1.0))


def clone_brier_per_clone(shares, acc):
    per_row = ((shares - acc.y) ** 2).sum(axis=1)
    _, by_cl = C.S.by_clone(per_row, acc.clone)
    return by_cl


def paired_gain_ci(brier_base, brier_new, bidx):
    diff = brier_base - brier_new
    point = float(diff.mean())
    draws = diff[bidx].mean(axis=1)
    lo, hi = np.quantile(draws, [0.025, 0.975])
    return dict(point=point, ci95=[float(lo), float(hi)], helps=bool(lo > 0.0))


def oof_within_cohort(acc, raw, anchor_row, folds):
    """Within-cohort 5-fold clone cross-fitted shrinkage toward abundance anchor."""
    pred = np.empty_like(raw)
    fold_alphas = []
    for f in range(5):
        test = folds == f
        train = ~test
        assert not np.intersect1d(acc.clone[train], acc.clone[test]).size
        w = C.S.clone_weights(acc.clone[train])
        w = w / w.sum()
        direction = raw[train] - anchor_row
        denom = float(w @ np.square(direction).sum(axis=1))
        numer = float(w @ (direction * (acc.y[train] - anchor_row)).sum(axis=1))
        alpha = float(np.clip(numer / denom, 0.0, 1.0)) if denom > 0.0 else 0.0
        fold_alphas.append(alpha)
        pred[test] = anchor_row + alpha * (raw[test] - anchor_row)
    return pred, fold_alphas


def load_cohort(ds):
    ctx = C.setup(ds)
    acc, truth = ctx["acc"], ctx["t"]
    anchor = np.asarray(acc.floor_row, float)
    brier_abund = clone_brier_per_clone(np.broadcast_to(anchor, acc.y.shape), acc)
    uc = np.unique(acc.clone)
    bidx = np.random.default_rng(0).integers(0, len(uc), (REPS, len(uc)))
    folds = C.folds_of(truth["clone_of_row"], folds=5, seed=0)

    methods = {}
    for name in C.SC.ENTRANTS:
        run = C.SC.shares_at(ctx["inputs"], ctx["timed"], name, truth["rows"], truth["ends"])
        if run["P"] is None or not np.isfinite(run["P"]).all(axis=1).any():
            methods[name] = dict(evaluated=False, run=run.get("run"))
            continue
        raw, covered = C.T.fill_missing(run["P"], anchor)
        brier_raw = clone_brier_per_clone(raw, acc)
        alpha_full = fit_alpha(acc, raw, anchor)
        oof_pred, oof_alphas = oof_within_cohort(acc, raw, anchor, folds)
        brier_oof = clone_brier_per_clone(oof_pred, acc)
        methods[name] = dict(
            evaluated=True,
            run=run.get("run"),
            coverage=float(covered.mean()),
            raw=raw,
            brier_raw=brier_raw,
            alpha_full=alpha_full,
            oof_alphas=oof_alphas,
            oof_gain_vs_abund=paired_gain_ci(brier_abund, brier_oof, bidx),
            oof_gain_vs_raw=paired_gain_ci(brier_raw, brier_oof, bidx),
            raw_brier=float(brier_raw.mean()),
            oof_brier=float(brier_oof.mean()),
        )
    return dict(
        ds=ds,
        label=COHORT_LABELS[ds],
        n_clones=int(len(uc)),
        n_cells=int(len(acc.y)),
        fates=list(truth["ends"]),
        anchor=anchor,
        brier_abund=brier_abund,
        abund_brier=float(brier_abund.mean()),
        bidx=bidx,
        acc=acc,
        methods=methods,
    )


def evaluate_pair(src_obj, tgt_obj):
    per_method = {}
    n_eval = 0
    n_helps_abund = 0
    n_helps_raw = 0
    n_pos_abund = 0
    gains_abund = []
    gains_raw = []
    for name in C.SC.ENTRANTS:
        sm = src_obj["methods"][name]
        tm = tgt_obj["methods"][name]
        if not (sm["evaluated"] and tm["evaluated"]):
            per_method[name] = dict(
                evaluated=False,
                source_evaluated=bool(sm["evaluated"]),
                target_evaluated=bool(tm["evaluated"]),
            )
            continue
        alpha = sm["alpha_full"]
        anchor_t = tgt_obj["anchor"]
        forecast = anchor_t + alpha * (tm["raw"] - anchor_t)
        brier_fc = clone_brier_per_clone(forecast, tgt_obj["acc"])
        g_abund = paired_gain_ci(tgt_obj["brier_abund"], brier_fc, tgt_obj["bidx"])
        g_raw = paired_gain_ci(tm["brier_raw"], brier_fc, tgt_obj["bidx"])
        n_eval += 1
        if g_abund["helps"]:
            n_helps_abund += 1
        if g_raw["helps"]:
            n_helps_raw += 1
        if g_abund["point"] > 1e-12:
            n_pos_abund += 1
        gains_abund.append(g_abund["point"])
        gains_raw.append(g_raw["point"])
        per_method[name] = dict(
            evaluated=True,
            alpha_source=alpha,
            alpha_target_full=tm["alpha_full"],
            target_coverage=tm["coverage"],
            target_abund_brier=tgt_obj["abund_brier"],
            target_raw_brier=tm["raw_brier"],
            target_transfer_brier=float(brier_fc.mean()),
            target_oof_brier=tm["oof_brier"],
            gain_vs_abundance=g_abund,
            gain_vs_raw=g_raw,
            oof_upper_ref_vs_abundance=tm["oof_gain_vs_abund"],
        )
    return dict(
        source=src_obj["ds"],
        target=tgt_obj["ds"],
        source_label=src_obj["label"],
        target_label=tgt_obj["label"],
        n_evaluated=n_eval,
        n_helps_vs_abundance=n_helps_abund,
        n_positive_vs_abundance=n_pos_abund,
        n_helps_vs_raw=n_helps_raw,
        median_gain_vs_abundance=float(np.median(gains_abund)) if gains_abund else None,
        median_gain_vs_raw=float(np.median(gains_raw)) if gains_raw else None,
        methods=per_method,
    )


def main():
    t0 = time.time()
    OUT.mkdir(parents=True, exist_ok=True)
    cohorts = {ds: load_cohort(ds) for ds in ("C2", "C3", "C8", "C4", "C5")}

    primary_pairs = {}
    for s in SOURCES:
        for t in PRIMARY_TARGETS:
            if s != t:
                primary_pairs[f"{s}->{t}"] = evaluate_pair(cohorts[s], cohorts[t])

    secondary_pairs = {}
    for s in SOURCES:
        for t in SECONDARY_TARGETS:
            secondary_pairs[f"{s}->{t}"] = evaluate_pair(cohorts[s], cohorts[t])

    # Summary JSON (strip numpy arrays)
    source_fits = {}
    for ds, obj in cohorts.items():
        source_fits[ds] = dict(
            label=obj["label"],
            n_clones=obj["n_clones"],
            n_cells=obj["n_cells"],
            abundance_brier=obj["abund_brier"],
            methods={
                m: (
                    dict(
                        evaluated=True,
                        run=r["run"],
                        coverage=r["coverage"],
                        alpha_full=r["alpha_full"],
                        oof_alphas=r["oof_alphas"],
                        raw_brier=r["raw_brier"],
                        oof_brier=r["oof_brier"],
                        oof_gain_vs_abundance=r["oof_gain_vs_abund"],
                        oof_gain_vs_raw=r["oof_gain_vs_raw"],
                    )
                    if r["evaluated"]
                    else dict(evaluated=False, run=r["run"])
                )
                for m, r in obj["methods"].items()
            },
        )

    prim_eval = sum(p["n_evaluated"] for p in primary_pairs.values())
    prim_helps = sum(p["n_helps_vs_abundance"] for p in primary_pairs.values())
    prim_helps_raw = sum(p["n_helps_vs_raw"] for p in primary_pairs.values())
    sec_eval = sum(p["n_evaluated"] for p in secondary_pairs.values())
    sec_helps = sum(p["n_helps_vs_abundance"] for p in secondary_pairs.values())
    sec_helps_raw = sum(p["n_helps_vs_raw"] for p in secondary_pairs.values())

    res = dict(
        generated_utc=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        elapsed_s=round(time.time() - t0, 2),
        plan="results/benchmark/beside/calibration_transfer/PLAN.md",
        anchor="target terminal-cell abundance (label-free)",
        bootstrap=f"{REPS} clone resamples, seed 0, 95% percentile CI",
        reading_rule="helps iff 95% CI of paired raw Brier gain over target abundance lies strictly above 0",
        summary=dict(
            primary_haematopoiesis=dict(
                ordered_pairs=len(primary_pairs),
                method_pair_cells=prim_eval,
                helps_vs_abundance=prim_helps,
                helps_vs_raw=prim_helps_raw,
            ),
            secondary_cross_system=dict(
                ordered_pairs=len(secondary_pairs),
                method_pair_cells=sec_eval,
                helps_vs_abundance=sec_helps,
                helps_vs_raw=sec_helps_raw,
            ),
        ),
        cohorts=source_fits,
        primary_pairs=primary_pairs,
        secondary_pairs=secondary_pairs,
    )
    out_json = OUT / "calibration_transfer.json"
    out_json.write_text(json.dumps(res, indent=2, allow_nan=False) + "\n")

    # Plain-language REPORT.md
    lines = [
        "# Cross-Laboratory Calibration Transfer Report (A3 Part 2)",
        "",
        f"Run command: `env/matrix/bin/python -I -B benchmark/beside/calibration_transfer.py` ({res['elapsed_s']:.2f} s).",
        "Source data: frozen 12,000-cell open-split runs (`results/benchmark/staged/timed/`) and truth (`benchmark/confirm/score.py`). Reserved clones were never read.",
        "All numbers below come from `results/benchmark/beside/calibration_transfer/calibration_transfer.json`.",
        "",
        "## Headline Summary",
        f"- **Primary cross-laboratory haematopoiesis pairs (C2, C3, C8; 6 ordered pairs):** transfer helped beat target terminal-cell abundance (95% CI > 0) in **{prim_helps} / {prim_eval}** method-pair evaluations, and beat the target's uncalibrated raw output in **{prim_helps_raw} / {prim_eval}**.",
        f"- **Secondary cross-system targets (C2/C3/C8 -> C4, C5; 6 ordered pairs):** transfer helped beat target abundance in **{sec_helps} / {sec_eval}** method-pair evaluations, and beat raw output in **{sec_helps_raw} / {sec_eval}**.",
        "",
        "## Fitted Source Shrinkage Coefficients (Abundance Anchor)",
        "",
        "| Method | C2 alpha | C3 alpha | C8 alpha | C4 alpha (ref) | C5 alpha (ref) |",
        "|---|---:|---:|---:|---:|---:|",
    ]
    for m in C.SC.ENTRANTS:
        vals = []
        for ds in ("C2", "C3", "C8", "C4", "C5"):
            r = source_fits[ds]["methods"][m]
            vals.append(f"{r['alpha_full']:.3f}" if r["evaluated"] else "—")
        lines.append(f"| {m} | " + " | ".join(vals) + " |")

    def add_pair_section(title, pairs):
        lines.extend(["", f"## {title}", ""])
        lines.append("| Pair | Eval | Helps vs Abund (CI>0) | Positive Point vs Abund | Helps vs Raw (CI>0) | Median Gain vs Abund | Median Gain vs Raw |")
        lines.append("|---|---:|---:|---:|---:|---:|---:|")
        for k, p in pairs.items():
            lines.append(
                f"| {k} | {p['n_evaluated']} | {p['n_helps_vs_abundance']} | {p['n_positive_vs_abundance']} | "
                f"{p['n_helps_vs_raw']} | {p['median_gain_vs_abundance']:+.4f} | {p['median_gain_vs_raw']:+.4f} |"
            )
        lines.extend(["", "### Per-Method Detail", ""])
        lines.append("| Pair | Method | alpha_src | Gain vs Abund [95% CI] | Helps? | Gain vs Raw [95% CI] | Within-Cohort OOF Gain vs Abund [95% CI] |")
        lines.append("|---|---|---:|---|---|---|")
        for k, p in pairs.items():
            for m, r in p["methods"].items():
                if not r["evaluated"]:
                    lines.append(f"| {k} | {m} | — | not evaluated | no | — | — |")
                    continue
                ga = r["gain_vs_abundance"]
                gr = r["gain_vs_raw"]
                go = r["oof_upper_ref_vs_abundance"]
                lines.append(
                    f"| {k} | {m} | {r['alpha_source']:.3f} | "
                    f"{ga['point']:+.4f} [{ga['ci95'][0]:+.4f}, {ga['ci95'][1]:+.4f}] | "
                    f"{'yes' if ga['helps'] else 'no'} | "
                    f"{gr['point']:+.4f} [{gr['ci95'][0]:+.4f}, {gr['ci95'][1]:+.4f}] | "
                    f"{go['point']:+.4f} [{go['ci95'][0]:+.4f}, {go['ci95'][1]:+.4f}] |"
                )

    add_pair_section("Primary Pairs: Cross-Laboratory Haematopoiesis (C2, C3, C8)", primary_pairs)
    add_pair_section("Secondary Pairs: Cross-System Targets (C2/C3/C8 -> C4, C5)", secondary_pairs)
    lines.extend(["", "## Deviations & Pending", "- None. Completed on the frozen 12,000-cell open split; will be cross-checked against A2 seed-0 outputs once A2 finishes."])
    (OUT / "REPORT.md").write_text("\n".join(lines) + "\n")
    print(f"Wrote {out_json} and {OUT / 'REPORT.md'}")
    print(json.dumps(res["summary"], indent=2))


if __name__ == "__main__":
    main()
