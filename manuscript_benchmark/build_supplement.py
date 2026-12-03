"""Build the concise scRL2 review supplement and the complete machine-readable Figshare archive."""

import argparse
import csv
import hashlib
import json
import math
import sys
import zipfile
from pathlib import Path
from statistics import median

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
REVIEW = HERE / "reviews/round3_2026_12_02"
FIG_DIR = HERE / "figures"
sys.path.insert(0, str(ROOT / "benchmark/beside"))
import constant
import cytokine
from stats import t_test

BENCH = ROOT / "results/benchmark"
TABLES = BENCH / "confirm/tables"
REPORTED = BENCH / "beside/report"
COHORTS = ("C2", "C3", "C4", "C5", "C8")
NAMES = {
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
COHORT_LABELS = {
    "C2": "Cytokine (C2)",
    "C3": "CellTag LSK (C3)",
    "C4": "CellTag iEP (C4)",
    "C5": "CREST (C5)",
    "C8": "Cord blood (C8)",
}
SUPP_FIGURES = (
    ("S1", "FigS1_accuracy_sensitivities", "Per-method 95% intervals at 12,000 cells, matched-versus-native preprocessing, and clone-depth sensitivity (≥2 vs ≥5 descendants)."),
    ("S2", "FigS2_perturbation_heatmaps", "Scaled probability changes across all eight perturbations, eleven cohorts, and evaluable methods."),
    ("S3", "FigS3_commitment_cytokine_detail", "Commitment-timing simulation seeds (D and E) and cytokine paired-medium response slopes and coverage."),
)


def records(file):
    with file.open() as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def table(headings, rows):
    def cell(value):
        return str(value).replace("|", "&#124;").replace("\n", " ") if value != "" else "—"

    return [
        "| " + " | ".join(map(cell, row)) + " |"
        for row in (headings, ["---"] * len(headings), *rows)
    ]


def signed(x, digits=3):
    return f"{x:+.{digits}f}".replace("-", "−")


def estimate(x, interval):
    return f"{signed(x)} [{signed(interval[0])}, {signed(interval[1])}]"


def companion(output):
    """Archive all full numeric tables, protocols, JSON records, and figure provenance TSVs."""
    inputs = {
        "S1": [TABLES / "T14.tsv"],
        "S2": [
            TABLES / "T1.tsv",
            *sorted(TABLES.glob("T2*.tsv")),
            TABLES / "T3.tsv",
            *sorted(TABLES.glob("T4*.tsv")),
            TABLES / "T11.tsv",
        ],
        "S3": [TABLES / "T5.tsv", TABLES / "T5b.tsv"],
        "S4": [TABLES / x for x in ("T6.tsv", "T7.tsv", "T8.tsv")]
        + sorted(TABLES.glob("T9*.tsv"))
        + [BENCH / "confirm/decision.json", BENCH / "beside/timing/scores/summary.md"],
        "S5": [TABLES / "T10.tsv"],
        "S6": sorted(TABLES.glob("T13*.tsv")),
        "S7": [REPORTED / x for x in ("T2-beside.tsv", "S-flags-coverage.tsv", "S-flags-not-probabilities.tsv")]
        + [
            p
            for name in ("lineageot_fair", "horizons")
            for p in sorted((BENCH / "beside/round2" / name).glob("*.json"))
        ]
        + [BENCH / "beside/constant/summary.md", BENCH / "beside/references/summary.md", BENCH / "beside/references/flags.json"],
        "S8": [REPORTED / "S-sizes.tsv", BENCH / "beside/sizes/summary.md", BENCH / "beside/truesize/scores/summary.md", REVIEW / "size_medians.json", REVIEW / "size_medians.py"]
        + [p for subdir in ("beside/sizes", "beside/truesize/scores") for p in sorted((BENCH / subdir).glob("C*.json"))],
        "S9": [BENCH / "beside/round2/cytokine" / x for x in ("C2.json", "table.tsv", "summary.md")] + [ROOT / "benchmark/beside/constant.py"],
        "S10": [REVIEW / "median_sensitivity.json", REVIEW / "median_sensitivity.py"],
        "S11": [REVIEW / "calibration.json", REVIEW / "calibration.py"],
        "Protocol": [ROOT / "notes/benchmark" / x for x in ("PROTOCOL.md", "DEVIATIONS.md", "BESIDE_2026-12-01.md", "BESIDE_ROUND2_2026-12-01.md")],
        "Supplement": [HERE / "SUPPLEMENT.md", HERE / "build_supplement.py"],
        "Provenance": [
            BENCH / (f + ".provenance.tsv")
            for f in (
                "beside/report/F2b",
                "beside/round2/cytokine/F-cytokine",
                "confirm/figures/F3",
                "confirm/figures/F5",
                "confirm/figures/F6",
                "beside/report/FS-sizes",
                "beside/report/F1b",
                "confirm/figures/F2",
                "beside/report/F4b",
            )
        ]
        + [REPORTED / "figures.md", REPORTED / "manifest.json", TABLES / "manifest.json", TABLES / "provenance.tsv.gz", TABLES / "T12.tsv"]
        + sorted(FIG_DIR.glob("*.provenance.tsv")),
    }

    def add(archive, name, data):
        info = zipfile.ZipInfo(name, (2026, 12, 2, 0, 0, 0))
        archive.writestr(info, data, compress_type=zipfile.ZIP_DEFLATED)

    index = ["item\tarchive_path\tbytes\tsha256"]
    with zipfile.ZipFile(output, "w") as archive:
        for item, paths in inputs.items():
            for p in paths:
                name = f"{item}/{p.relative_to(ROOT)}"
                data = p.read_bytes()
                add(archive, name, data)
                index.append(f"{item}\t{name}\t{len(data)}\t{hashlib.sha256(data).hexdigest()}")
        add(archive, "CONTENTS.tsv", ("\n".join(index) + "\n").encode())


def main():
    medians = json.loads((REVIEW / "median_sensitivity.json").read_text())
    comparison = json.loads((REVIEW / "size_medians.json").read_text())
    calibration = json.loads((REVIEW / "calibration.json").read_text())
    dec = json.loads((BENCH / "confirm/decision.json").read_text())["without_watermelon"]
    across = dec["claim1"]["across"]["sources_test"]
    case = json.loads((BENCH / "beside/round2/cytokine/C2.json").read_text())

    lines = [
        "# Supplement to the scRL2 clonal benchmark",
        "",
        "## Supplementary Note 1. Prespecified protocol and deviations",
        "",
        "All confirmation rules were locked before confirmation scoring on 26 November. "
        "The protocol fixes cohort inclusion, the 25% reserved clone split, shared 12,000-cell inputs, noise-corrected Brier skill, simulator checks, and Holm adjustment across the three formal claims. "
        "Two minor implementation deviations left all hypotheses, rules, and primary cohorts unchanged; full records live in `Protocol/` inside `scRL2-source-tables.zip`.",
        "",
        "## Supplementary Note 2. Post hoc and sensitivity analyses",
        "",
        "All post hoc evaluations—the common-eight summary, clone-mean constant, equal-training LineageOT comparison, forecast horizons, matched larger snapshots, rank bounds, clone-held-out calibration, and 2-D PCA/20-draw embedding checks—used analysed clones or simulations outside the reserved quarter. "
        "They are descriptive sensitivities and do not alter the locked claim tests.",
        "",
        "## Supplementary figures",
        "",
        "| Figure | Scope | Provenance file (in archive) |",
        "|---|---|---|",
    ]
    for fid, stem, desc in SUPP_FIGURES:
        lines.append(f"| {fid} | {desc} | `manuscript_benchmark/figures/{stem}.provenance.tsv` |")
    lines += [
        "",
        "Complete vector SVGs for Figures 1–6 and S1–S3 are bundled in the self-contained HTML viewer `scRL2-figures.html` (GitHub and Zenodo code archive).",
        "",
    ]
    for fid, stem, desc in SUPP_FIGURES:
        lines += [f"### Figure {fid}. {desc}", "", f"![Figure {fid}](figures/{stem}.png)", ""]

    # Table S1: Excluded candidate tools
    lines += [
        "## Supplementary Table S1. Candidate tools excluded before scoring",
        "",
        "Twelve public methods failed the fixed installation or resource screen prior to confirmation scoring (`S1/results/benchmark/confirm/tables/T14.tsv`). Included tools appear in main Table 2.",
        "",
    ]
    lines += table(
        ["Tool", "Stage stopped", "Recorded reason"],
        [(r["tool"], r["stage at which it stopped"], r["reason"]) for r in records(TABLES / "T14.tsv")],
    )

    # Table S2: Cohort median skill panels + larger-snapshot rank bounds
    lines += [
        "",
        "## Supplementary Table S2. Cohort median skill across method panels and larger snapshots",
        "",
        "Panel medians compare Common-8, All-available, and ≥90%-coverage sets at 12,000 cells (2,000 paired clone resamples). "
        "Full four-arm per-method tables (`T1.tsv`–`T4.tsv`, `T11.tsv`) and per-method size rows (`S-sizes.tsv`) are archived in `scRL2-source-tables.zip` on Figshare and plotted in main Figs 2–3.",
        "",
    ]
    panel_rows = []
    for ds, row in medians["datasets"].items():
        panel_rows.append([
            COHORT_LABELS[ds],
            estimate(row["common_method_median"], row["common_method_clone_ci95"]),
            f"{row['n_methods']}: {estimate(row['matched_median'], row['median_clone_ci95'])}",
            f"{row['high_coverage_n']}: {signed(row['high_coverage_median'])}",
        ])
    lines += table(["Cohort (12k cap)", "Common-8 median [95% CI]", "All available: median [95% CI]", "≥90% cov.: median"], panel_rows)
    lines += ["", "Dropping any single available method kept every cohort median negative; placing the three missing CREST methods at extreme ranks bounded CREST’s 11-method median between −1.986 and −0.409.", ""]

    size_rows = []
    for row in comparison["comparisons"]:
        lo, hi = row["larger_eight_rank_bounds"]
        u95 = row["upper_rank_bound_clone_u95"]
        bounds = f"{signed(lo)} to {signed(hi)}" if lo is not None else "Unbounded"
        size_rows.append([
            COHORT_LABELS[row["dataset"]],
            f"{row['cells']:,}",
            f"{row['n_paired']}/8",
            signed(row["paired_median_capped"]) if row["n_paired"] else "—",
            signed(row["paired_median_larger"]) if row["n_paired"] else "—",
            bounds,
            signed(u95) if u95 is not None else "—",
        ])
    lines += table(
        ["Larger snapshot", "Cells", "Paired", "Cap median", "Larger median", "Eight-method rank bounds", "95% UL on UB"],
        size_rows,
    )
    lines += ["", "Rank bounds place all missing common-8 methods worst then best; the last column gives the one-sided 95% clone-bootstrap upper limit on the best-case bound (2,000 draws). CellTag iEP has no larger matched snapshot.", ""]

    # Table S3: Prespecified claim verdicts and study-level embedding sensitivity
    sources, log_ratios = across["sources"], across["means"]
    study_names = {
        "Weinreb": "Weinreb (C2)",
        "Jindal": "Jindal (C3, C4)",
        "Gao and Barile": "Gao & Barile (C8)",
        "setty": "Setty (T1)",
        "lung": "Strunz (T4)",
        "hemato": "Poscablo (T5)",
    }
    res = t_test(log_ratios)
    assert math.isclose(res["p_greater"], across["p"])
    lo, hi = map(math.exp, res["ci95"])
    lines += [
        "## Supplementary Table S3. Claim verdicts and study-level embedding sensitivity",
        "",
        f"Across the three Holm-adjusted protocol claims: (1) 90% subsampling increased scaled change 2.8-fold on 2-D UMAP versus 50 PCs (mean L = 1.04, 95% CI 0.77–1.30; Holm P = 1.2×10⁻⁴); "
        f"(2) commitment timing was unresolved because the early clone reference failed the simulation check (7/30 usable seeds); "
        f"(3) 0 of 6 snapshot methods satisfied both simulator criteria (Holm P = 1.2×10⁻⁴). "
        f"Weighting the six studies equally gives fold change {math.exp(res['mu']):.2f} (95% t interval {lo:.2f}–{hi:.2f}, df = {res['df']}).",
        "",
    ]
    lines += table(
        ["Study source", "Mean log ratio (L)", "Fold change (exp L)", "Fold change without study"],
        [
            [
                study_names[src],
                f"{val:.3f}",
                f"{math.exp(val):.2f}",
                f"{math.exp(sum(log_ratios[:i] + log_ratios[i + 1 :]) / (len(log_ratios) - 1)):.2f}",
            ]
            for i, (src, val) in enumerate(zip(sources, log_ratios))
        ],
    )

    # Table S4: Fair LineageOT comparator and forecast horizons
    lines += [
        "",
        "## Supplementary Table S4. Equal-training LineageOT comparator, forecast horizons, and output flags",
        "",
        "LineageOT and an equal-training 15-kNN model were fitted on identical development clones and evaluated on the remaining non-reserved test clones. Across all 12k-cap runs, 22 had row sums differing from one and four PBA runs contained negative values; FateCompass covered 6% of scored cells on cytokine.",
        "",
    ]
    fair = []
    for ds in COHORTS:
        row = json.loads((BENCH / "beside/round2/lineageot_fair" / (ds + ".json")).read_text())
        gap = row["lineageot_minus_fair_reference"]
        fair.append([
            COHORT_LABELS[ds],
            row["development"]["clones"],
            row["held_out"]["clones"],
            signed(row["lineageot"]["skill"]),
            signed(row["fair_reference"]["skill"]),
            estimate(gap["difference"], gap["ci95"]),
            signed(row["cross_fitted_reference_frozen"]["skill"]),
        ])
    lines += table(["Cohort", "Train clones", "Test clones", "LineageOT", "Equal-train kNN", "LineageOT − equal kNN [95% CI]", "Cross-fit kNN"], fair)
    lines += [""]
    horizons = []
    for ds in ("C2", "C4", "C8"):
        r = json.loads((BENCH / "beside/round2/horizons" / (ds + ".json")).read_text())["entrants"]["moscot"]
        gap = r["last_minus_pooled"]
        horizons.append([COHORT_LABELS[ds], r["clones"], signed(r["pooled"]["skill"]), signed(r["last_time"]["skill"]), estimate(gap["difference"], gap["ci95"])])
    lines += table(["moscot horizon comparison", "Paired clones", "Pooled skill", "Last-time skill", "Gain [95% CI]"], horizons)

    # Table S5: Worked cytokine example & Clone-held-out calibration
    lines += [
        "",
        "## Supplementary Table S5. Worked cytokine example and clone-held-out calibration",
        "",
        "Each cytokine medium uses its own snapshot, abundance floor, and five-fold clone constant. Epo (47 clones) and SCF (33 clones) fell below the 50-clone minimum; full per-method values live in `S9/results/benchmark/beside/round2/cytokine/table.tsv`.",
        "",
    ]
    cyto_rows = []
    for medium in case["block"]["media_in"]:
        meta = case["media"][medium]
        row = meta["entrants"]["cellrank"]
        context = cytokine.medium_context(medium)
        truth = context["t"]
        prediction, _, _ = constant.constant_shares(truth, truth)
        comparator = context["acc"].score(prediction)
        neu = row["levels"]["Neu"]
        cyto_rows.append([
            medium,
            f"{meta['scored_cells']} / {meta['scored_clones']}",
            f"{neu['truth']:.3f} -> {neu['share']:.3f} (floor {meta['floor']['Neu']:.3f})",
            estimate(row["skill"], row["skill_ci95"]),
            estimate(comparator["skill"], comparator["skill_ci95"]),
            f"{row['calibration_slope']:.3f}",
        ])
    lines += table(["Medium", "Cells / clones", "Neu obs. -> CellRank (floor)", "CellRank skill [95% CI]", "Clone constant [95% CI]", "Slope"], cyto_rows)
    lines += ["", "Calibration mixes each method’s prediction linearly toward the training clones’ mean composition to minimise raw Brier error (`S11/reviews/round3_2026_12_02/calibration.json`). Overall, 50/52 pairs beat the uncalibrated prediction, 39/52 beat the clone constant (33 across all 21 fold assignments), 8 tied, and 5 worsened. Replacing covered forecasts with training-fold mean forecasts beat that control in 40/52 pairs (seed 0) and 39/52 on all assignments.", ""]
    cal_rows = []
    for ds, row in calibration["datasets"].items():
        cal_rows.append([
            COHORT_LABELS[ds],
            row["n_evaluated"],
            row["gain_over_original_positive"],
            row["gain_over_constant_positive"],
            row["gain_over_constant_tied"],
            f"{row['median_gain_over_constant']:.5f}",
            row["positive_in_all_21"],
        ])
    lines += table(["Cohort", "Pairs", "Beat raw", "Beat constant", "Tied", "Median gain over constant", "Beat on all 21 splits"], cal_rows)

    # Table S6: Settings range, perturbations & cost summary
    lines += [
        "",
        "## Supplementary Table S6. Settings range, perturbation medians, and 12k resource summary",
        "",
        "Isolated 12,000-cell median wall time (s) and max peak memory (GiB) come from `T13.tsv`; settings skill ranges come from `T10.tsv`; cohort perturbation medians come from `T5.tsv`.",
        "",
    ]
    timing = records(TABLES / "T13.tsv")
    drivers = {r["entrant"]: r["environment (its driver)"] for r in records(TABLES / "T13b.tsv")}
    grid = {(r["entrant"], r["dataset"]): r["range"] for r in records(TABLES / "T10.tsv") if r["part"] == "range"}
    cost_rows = []
    for key, name in NAMES.items():
        runs = [r for r in timing if r["entrant"] == key and r["cells"] == "12000" and r["alone"] == "1" and r["verdict"] == "finished"]
        elapsed = [sum(float(part) * 60**power for power, part in enumerate(reversed(r["elapsed"].split(":")))) for r in runs]
        cost_rows.append([
            name,
            len(runs),
            f"{median(elapsed):.1f}" if runs else "—",
            f"{max(int(r['max_rss_kb']) for r in runs)/2**20:.2f}" if runs else "—",
            f"{grid[(key, 'C2')]} / {grid[(key, 'C3')]} / {grid[(key, 'C5')]}",
            drivers[key],
        ])
    lines += table(["Method", "12k runs", "Time (s)", "Max GiB", "Settings skill range (C2/C3/C5)", "Environment"], cost_rows)
    lines += [""]
    perturb = [r for r in records(TABLES / "T5.tsv") if r["entrant"] == "all" and r["dataset"] in COHORTS]
    changes = {(r["source"], r["dataset"]): r["median"] for r in perturb}
    lines += table(
        ["Perturbation (all-method median)", *COHORTS],
        [[which, *[changes.get((which, ds), "") for ds in COHORTS]] for which in dict.fromkeys(r["source"] for r in perturb)],
    )

    # Table S7: Source-data archive index
    lines += [
        "",
        "## Supplementary Table S7. Source-data archive index (`scRL2-source-tables.zip`)",
        "",
        "All raw multi-page tables, frozen protocol logs, and exact figure-panel values are archived inside `scRL2-source-tables.zip` (embedded in this PDF and deposited on Figshare with `Supplementary_Source_Data.xlsx` at [doi:10.6084/m9.figshare.35203654](https://doi.org/10.6084/m9.figshare.35203654)) alongside SHA-256 checksums in `CONTENTS.tsv`.",
        "",
    ]
    lines += table(
        ["Archive folder", "Contents archived for source verification", "Corresponding figure or table"],
        [
            ["`S1/`, `S5/`, `S6/`", "Excluded tool screen (`T14.tsv`), full settings grid (`T10.tsv`), per-run runtime/memory logs (`T13*.tsv`)", "Table S1, Table S6, Fig. 6a–b"],
            ["`S2/`", "Full 12-cohort × 11-method matched & native accuracy tables (`T1–T4.tsv`, `T11.tsv`)", "Fig. 2a, Fig. S1a–c, Table S2"],
            ["`S3/`", "Full perturbation shifts by method and dataset (`T5.tsv`, `T5b.tsv`)", "Fig. 4a–d, Fig. S2, Table S6"],
            ["`S4/`", "Per-draw embedding, timing & simulation claims (`T6–T9*.tsv`, `decision.json`)", "Fig. 4c, Fig. 5a–d, Table S3"],
            ["`S7/`, `S8/`, `S9/`", "LineageOT, horizons, validity flags, 40+ matched-size rows (`S-sizes.tsv`), and full cytokine `table.tsv`", "Fig. 3a–b, Fig. 6c–d, Tables S2–S5"],
            ["`S10/`, `S11/`", "Sensitivity panel medians (`median_sensitivity.json`), rank bounds (`size_medians.json`), 21-split `calibration.json`", "Fig. 2b, Fig. 3b–c, Tables S2, S5"],
            ["`Protocol/`, `Provenance/`", "Locked `PROTOCOL.md`, `DEVIATIONS.md`, post hoc plans, and mark-level `*.provenance.tsv` for Figs 2–6 & S1–S3", "Note 1–2, Figs 2–6, S1–S3"],
        ],
    )
    lines += [
        "",
        "## Reproduction",
        "",
        "Run the commands below from the repository root (`scrl2-clonal-benchmark`) to verify byte-identical reproduction of `SUPPLEMENT.md`, the review JSONs, and `scRL2-source-tables.zip`:",
        "",
        "```sh",
        "python3 manuscript_benchmark/verify_numbers.py",
        "python3 manuscript_benchmark/build_supplement.py > /tmp/scrl2-supplement.md && cmp manuscript_benchmark/SUPPLEMENT.md /tmp/scrl2-supplement.md",
        "python3 manuscript_benchmark/build_supplement.py --companion /tmp/scRL2-source-tables.zip",
        "python3 manuscript_benchmark/build_latex.py",
        "```",
    ]
    print("\n".join(lines))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--companion", type=Path, help="write the full source-table archive to this path")
    args = parser.parse_args()
    if args.companion:
        companion(args.companion)
    else:
        main()
