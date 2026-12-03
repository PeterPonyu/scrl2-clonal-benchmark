"""Build the review supplement or its complete, machine-readable companion tables."""

import argparse
import csv
import hashlib
import json
import math
import sys
import zipfile
from pathlib import Path
from statistics import mean, median

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
REVIEW = HERE / "reviews/round3_2026_12_02"
sys.path.insert(0, str(ROOT / "benchmark/beside"))
import constant
import cytokine
from stats import t_test


BENCH = ROOT / "results/benchmark"
TABLES = BENCH / "confirm/tables"
REPORTED = BENCH / "beside/report"
COHORTS = ("C2", "C3", "C4", "C5", "C8")
NAMES = {"cellrank": "CellRank", "palantir": "Palantir", "pba": "PBA", "fatecompass": "FateCompass",
         "statot": "StationaryOT", "stemnet": "STEMNET", "slingshot": "Slingshot", "scrl": "scRL",
         "moscot": "moscot", "wot": "Waddington-OT", "prescient": "PRESCIENT"}
SUPP_FIGURES = ("beside/report/F2b", "beside/round2/cytokine/F-cytokine", "confirm/figures/F3",
                "confirm/figures/F5", "confirm/figures/F6", "beside/report/FS-sizes")


def records(file):
    with file.open() as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def table(headings, rows):
    def cell(value):
        return str(value).replace("|", "&#124;").replace("\n", " ") if value != "" else "—"

    return ["| " + " | ".join(map(cell, row)) + " |"
            for row in (headings, ["---"] * len(headings), *rows)]


def companion(output):
    """Archive all source columns and rows for S1–S11, plus the protocols and figure data."""
    inputs = {
        "S1": [TABLES / "T14.tsv"],
        "S2": [TABLES / "T1.tsv", *sorted(TABLES.glob("T2*.tsv")), TABLES / "T3.tsv",
               *sorted(TABLES.glob("T4*.tsv")), TABLES / "T11.tsv"],
        "S3": [TABLES / "T5.tsv", TABLES / "T5b.tsv"],
        "S4": [TABLES / x for x in ("T6.tsv", "T7.tsv", "T8.tsv")] + sorted(TABLES.glob("T9*.tsv")) +
              [BENCH / "confirm/decision.json", BENCH / "beside/timing/scores/summary.md"],
        "S5": [TABLES / "T10.tsv"],
        "S6": sorted(TABLES.glob("T13*.tsv")),
        "S7": [REPORTED / x for x in ("T2-beside.tsv", "S-flags-coverage.tsv", "S-flags-not-probabilities.tsv")] +
              [p for name in ("lineageot_fair", "horizons") for p in sorted((BENCH / "beside/round2" / name).glob("*.json"))] +
              [BENCH / "beside/constant/summary.md", BENCH / "beside/references/summary.md", BENCH / "beside/references/flags.json"],
        "S8": [REPORTED / "S-sizes.tsv", BENCH / "beside/sizes/summary.md", BENCH / "beside/truesize/scores/summary.md",
               REVIEW / "size_medians.json", REVIEW / "size_medians.py"] +
              [p for subdir in ("beside/sizes", "beside/truesize/scores") for p in sorted((BENCH / subdir).glob("C*.json"))],
        "S9": [BENCH / "beside/round2/cytokine" / x for x in ("C2.json", "table.tsv", "summary.md")] +
              [ROOT / "benchmark/beside/constant.py"],
        "S10": [REVIEW / "median_sensitivity.json", REVIEW / "median_sensitivity.py"],
        "S11": [REVIEW / "calibration.json", REVIEW / "calibration.py"],
        "Protocol": [ROOT / "notes/benchmark" / x for x in
                     ("PROTOCOL.md", "DEVIATIONS.md", "BESIDE_2026-12-01.md", "BESIDE_ROUND2_2026-12-01.md")],
        "Supplement": [HERE / "SUPPLEMENT.md", HERE / "build_supplement.py"],
        "Provenance": [BENCH / (f + ".provenance.tsv") for f in (*SUPP_FIGURES, "beside/report/F1b",
                                                                  "confirm/figures/F2", "beside/report/F4b")] +
                      [REPORTED / "figures.md", REPORTED / "manifest.json", TABLES / "manifest.json",
                       TABLES / "provenance.tsv.gz", TABLES / "T12.tsv"],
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


def review_tables():
    lines = ["## Supplementary Table S1. Method eligibility", "",
             "Twelve exclusion entries from the method screen. The eleven included entrants appear in main Table 2.", ""]
    lines += table(["Tool", "Stage", "Recorded reason"],
                   [(r["tool"], r["stage at which it stopped"], r["reason"]) for r in records(TABLES / "T14.tsv")])
    lines += ["", "## Supplementary Table S2. Accuracy of the eleven entrants", "",
              "Corrected skill relative to abundance. The reviewed columns below give every entrant for the five "
              "eligible longitudinal cohorts at both clone-depth minima. Seven entrants had separate native runs. "
              "A dash means the scorer returned no skill. The companion includes all "
              "cohorts, intervals, coverage and reference rows, including same-harvest results.", ""]
    for filename, minlabel, label in (("T2.tsv", "min2", "Matched inputs, two descendants"),
                                      ("T2.tsv", "min5", "Matched inputs, five descendants"),
                                      ("T3.tsv", "min2", "Distinct native workflows, two descendants"),
                                      ("T3.tsv", "min5", "Distinct native workflows, five descendants")):
        skills = {(r["entrant"], r["dataset"]): r["row.skill"] for r in records(TABLES / filename)
                  if r["minimum"] == minlabel}
        methods = [key for key in NAMES if (key, COHORTS[0]) in skills]
        assert len(methods) == (11 if filename == "T2.tsv" else 7)
        lines += ["### " + label, ""]
        if filename == "T3.tsv" and minlabel == "min2":
            lines += ["Slingshot, moscot, Waddington-OT and PRESCIENT used the same inputs in both arms and were run once. "
                      "Their values are in the matched table.", ""]
        lines += table(["Method", *COHORTS],
                       [[NAMES[key], *[skills[(key, ds)] for ds in COHORTS]] for key in methods]) + [""]
    lines += ["## Supplementary Table S3. Stability by perturbation", "",
              "Median scaled change across entrants for each longitudinal cohort. Higher values mean a larger "
              "change in the prediction. An unreported median is shown as a dash.", ""]
    perturb = [r for r in records(TABLES / "T5.tsv") if r["entrant"] == "all" and r["dataset"] in COHORTS]
    changes = {(r["source"], r["dataset"]): r["median"] for r in perturb}
    lines += table(["Perturbation", *COHORTS], [[which, *[changes.get((which, ds), "") for ds in COHORTS]]
                   for which in dict.fromkeys(r["source"] for r in perturb)])
    dec = json.loads((BENCH / "confirm/decision.json").read_text())["without_watermelon"]
    across = dec["claim1"]["across"]["sources_test"]
    sources, log_ratios = across["sources"], across["means"]
    study_names = {"Weinreb": "Weinreb (C2)", "Jindal": "Jindal (C3 and C4)", "Gao and Barile": "Gao and Barile (C8)",
                   "setty": "Setty (T1)", "lung": "Strunz (T4)", "hemato": "Poscablo (T5)"}
    # Use the same Student procedure that supplied the recorded source-level P value.
    result = t_test(log_ratios)
    assert math.isclose(result["p_greater"], across["p"])
    lines += ["", "## Supplementary Table S4. Decisions and study-level embedding sensitivity", "",
              "The locked three-claim family used Holm adjustment. The seven-cohort embedding effect was "
              "2.8-fold (95% interval 2.2–3.7). Commitment timing had no verdict because the early reference "
              "failed the simulation requirement. None of six evaluable snapshot methods met both simulation "
              "criteria for abundance and propensity. Embedding and the simulation result each had adjusted "
              "P = 1.2 × 10⁻⁴. The source-by-source table averages the eligible log ratios within studies. "
              "The last column gives the geometric mean across the five remaining studies. The two Jindal "
              "cohorts contribute one study mean.", ""]
    lo, hi = map(math.exp, result["ci95"])
    lines += table(["Study source", "Mean log ratio", "Fold change", "Fold change with study omitted"],
                   [[study_names[source], f"{value:.3f}", f"{math.exp(value):.2f}", f"{math.exp(mean(log_ratios[:i]+log_ratios[i+1:])):.2f}"]
                    for i, (source, value) in enumerate(zip(sources, log_ratios))])
    lines += ["", f"The six equally weighted sources give a fold change of {math.exp(result['mu']):.2f} "
              f"(two-sided 95% t interval {lo:.2f}–{hi:.2f}, df = {result['df']}). Study omissions assess "
              "sensitivity to each source. The machine-readable S4 records supply the per-cohort, per-entrant, "
              "per-generator and per-seed estimates.", "", "## Supplementary Table S5. Settings sensitivity", "",
              "Range of skill across the tested settings on each confirmation cohort with a grid. Tuning was "
              "performed on development data. A dash means that no tested setting returned a skill. "
              "The complete grid includes the settings, scores and run outcomes.", ""]
    grid = {(r["entrant"], r["dataset"]): r["range"] for r in records(TABLES / "T10.tsv") if r["part"] == "range"}
    lines += table(["Entrant", "C2 range", "C3 range", "C5 range"], [[label, *[grid[(method, ds)] for ds in ("C2","C3","C5")]]
                   for method, label in NAMES.items()])
    lines += ["", "## Supplementary Table S6. Cost and environments", "",
              "Isolated, finished runs at exactly 12,000 cells, pooled across input arms and recorded remedies "
              "in the default-run series. Time is median wall-clock seconds. "
              "Here the peak is the largest recorded process RSS in GiB across the included runs. Failed, "
              "shared and larger runs retain their individual receipts in the companion.", ""]
    timing = records(TABLES / "T13.tsv")
    drivers = {r["entrant"]: r["environment (its driver)"] for r in records(TABLES / "T13b.tsv")}
    time_rows = []
    for key, name in NAMES.items():
        runs = [r for r in timing if r["entrant"] == key and r["cells"] == "12000" and r["alone"] == "1"
                and r["verdict"] == "finished"]
        elapsed = [sum(float(part) * 60**power for power, part in enumerate(reversed(r["elapsed"].split(":")))) for r in runs]
        time_rows.append([name, len(runs), f"{median(elapsed):.1f}" if runs else "",
                          f"{max(int(r['max_rss_kb']) for r in runs)/2**20:.2f}" if runs else "", drivers[key]])
    lines += table(["Method", "Isolated runs", "Median time, s", "Max RSS, GiB", "Environment"], time_rows)
    lines += ["", "## Supplementary Table S7. Fair comparator and forecast horizon", "",
              "All three estimates below use identical test cells within each cohort. The green star in main "
              "Figure 1 represents kNN trained on the same clones as LineageOT. The final column restricts "
              "the original cross-fitted reference to these test cells.", ""]
    fair = []
    for ds in COHORTS:
        row = json.loads((BENCH / "beside/round2/lineageot_fair" / (ds + ".json")).read_text())
        gap = row["lineageot_minus_fair_reference"]
        fair.append([ds, row["development"]["clones"], row["held_out"]["clones"], signed(row["lineageot"]["skill"]),
                     signed(row["fair_reference"]["skill"]), estimate(gap["difference"], gap["ci95"]),
                     signed(row["cross_fitted_reference_frozen"]["skill"])])
    lines += table(["Cohort", "Train clones", "Test clones", "LineageOT", "Equal-training kNN", "Paired difference [95%]", "Cross-fitted kNN"], fair)
    lines += ["", "For moscot the pooled and last-time targets use the same clones within each row.", ""]
    horizons = []
    for ds in ("C2","C4","C8"):
        r = json.loads((BENCH / "beside/round2/horizons" / (ds + ".json")).read_text())["entrants"]["moscot"]
        gap = r["last_minus_pooled"]
        horizons.append([ds, r["clones"], signed(r["pooled"]["skill"]), signed(r["last_time"]["skill"]), estimate(gap["difference"],gap["ci95"])])
    lines += table(["Cohort", "Paired clones", "Pooled skill", "Last time", "Gain [95%]"], horizons)
    lines += ["", "Across reported runs, 22 had probability rows whose sums differed from one and four PBA "
              "runs had negative entries. Their individual flags, coverage and baseline comparisons are in S7.", "",
              "## Supplementary Table S8. Matched size comparisons", "",
              "**Eight-method panel.** For each size pair, the two medians use only the methods that returned a "
              "score at both sizes. The target panel comprises the same eight methods as main Table 3. Its bounds "
              "average ranks four and five after placing every missing larger-size score first at the bottom, then "
              "at the top. A wholly missing method occupies an unknown rank. A missing cell prediction within a "
              "scorable method receives its abundance baseline under the original scoring rule.", ""]
    comparison = json.loads((REVIEW / "size_medians.json").read_text())
    summary_rows = []
    for row in comparison["comparisons"]:
        lo, hi = row["larger_eight_rank_bounds"]
        u95 = row["upper_rank_bound_clone_u95"]
        bounds = f"{signed(lo) if lo is not None else '−∞'} to {signed(hi) if hi is not None else '+∞'}"
        summary_rows.append([row["dataset"], f"{row['cells']:,}", f"{row['n_paired']}/8",
                             signed(row["paired_median_capped"]) if row["n_paired"] else "—",
                             signed(row["paired_median_larger"]) if row["n_paired"] else "—",
                             bounds, signed(u95) if u95 is not None else "—"])
    lines += table(["Cohort", "Larger cells", "Paired methods", "Paired median at cap", "Paired median at size",
                    "Eight-method rank bounds", "Upper bound, 95% limit"], summary_rows)
    lines += ["", "Rank bounds describe missing scores at the observed point estimates. For the last column we "
              "resampled clones 2,000 times within each cohort, carrying the same draws through every available "
              "method and the common denominator. The entry is the one-sided 95th percentile of the upper rank "
              "bound, conditional on the snapshots and methods available in that comparison. It is pointwise. "
              "With four of eight methods missing in full-size C2, ranks alone give no finite endpoint. "
              "C4 (iEP) has no matched larger-size record. The two C2 rows use the same scored clones. "
              "[Panel membership, missing methods and full-precision bounds](reviews/round3_2026_12_02/size_medians.json)", "",
              "**Individual methods.** Each row compares the same scored cells and capped fates. Blank scores "
              "denote unavailable estimates. The source files give run status, cell coverage and changes in fate support.", ""]
    size = records(REPORTED / "S-sizes.tsv")
    lines += table(["Cohort", "Larger cell count", "Method", "Capped skill", "Larger skill", "Paired gain", "95% interval"],
                   [[r["dataset"], r["larger"].split("(")[1].split(" cells)")[0], NAMES[r["entrant"]],
                     r["skill_L"], r["skill_larger"], r["larger_minus_L"], r["larger_minus_L_ci95"]] for r in size])
    return lines


def signed(x, digits=3):
    return f"{x:+.{digits}f}".replace("-", "−")


def estimate(x, interval):
    return f"{signed(x)} [{signed(interval[0])}, {signed(interval[1])}]"


def main():
    medians = json.loads((REVIEW / "median_sensitivity.json").read_text())
    calibration = json.loads((REVIEW / "calibration.json").read_text())
    base = ROOT / "results/benchmark/beside/round2/cytokine"
    case = json.loads((base / "C2.json").read_text())
    names = {"C2": "Cytokine", "C3": "CellTag LSK", "C4": "CellTag iEP", "C5": "CREST", "C8": "Cord blood"}
    lines = ["""# Supplement to the scRL2 clonal benchmark

## Supplementary Note 1. Prespecified analysis

The protocol specifies cohort eligibility, reserved clones, preprocessing, scores, simulator checks and the three decision rules. The deviation record dates changes relative to scoring. [Protocol](../notes/benchmark/PROTOCOL.md) · [Deviations](../notes/benchmark/DEVIATIONS.md) · [Decision record](../results/benchmark/confirm/decision.json)

## Supplementary Note 2. Post hoc analyses

The additional references, horizons, cost and size studies, matched embedding draws and state-only controls use the analysed clones or simulations. Tables S9–S11 report the worked example and within-cohort sensitivity analyses. The reserved quarter of clones was excluded before selection of the LineageOT training half, median estimation and the calibration folds. [First additions](../notes/benchmark/BESIDE_2026-12-01.md) · [Second additions](../notes/benchmark/BESIDE_ROUND2_2026-12-01.md)

## Supplementary figures

| Figure | Reading | Figure and mark-level provenance |
|---|---|---|
| S1 | Embedding sensitivity. (a) Two-dimensional PCA and UMAP on the same subsamples relative to 50 components. (b) Ten versus twenty draws. | [Figure](../results/benchmark/beside/report/F2b.pdf) · [Marks](../results/benchmark/beside/report/F2b.provenance.tsv) |
| S2 | Cytokine. (a) Paired response slopes. Dotted ends indicate unbounded intervals. (b–e) Per-medium coverage, skill, calibration slope and differences between predicted and observed shares. Grey media fell below the clone minimum. | [Figure](../results/benchmark/beside/round2/cytokine/F-cytokine.pdf) · [Marks](../results/benchmark/beside/round2/cytokine/F-cytokine.provenance.tsv) |
| S3 | Commitment timing. Matched and native estimates of D and E appear above the simulation results. Crosses indicate undefined seeds. The early reference failed the simulation check. | [Figure](../results/benchmark/confirm/figures/F3.pdf) · [Marks](../results/benchmark/confirm/figures/F3.provenance.tsv) |
| S4 | Sources of instability. The heat map gives scaled changes by perturbation, cohort and entrant. | [Figure](../results/benchmark/confirm/figures/F5.pdf) · [Marks](../results/benchmark/confirm/figures/F5.provenance.tsv) |
| S5 | Computational cost. Elapsed time and peak memory by cell count. Crosses indicate unsuccessful attempts. Colour gives the recorded isolation status. | [Figure](../results/benchmark/confirm/figures/F6.pdf) · [Marks](../results/benchmark/confirm/figures/F6.provenance.tsv) |
| S6 | Snapshot size. Open and filled points compare 12,000 cells with a larger snapshot on the same scored cells and fates. Rings indicate coverage below half. Crosses indicate missing scores. | [Figure](../results/benchmark/beside/report/FS-sizes.pdf) · [Marks](../results/benchmark/beside/report/FS-sizes.provenance.tsv) |

The review copy includes Figures S1–S6. The numbered tables below contain the data needed to read each comparison. The full source columns and rows, protocols and mark provenance accompany the review PDF in an attached ZIP. Its contents index gives every file’s size and SHA-256 hash.

"""]
    figure_notes = (
        "Two-dimensional PCA, UMAP and the effect of additional draws.",
        "Cytokine responses and calibration within each medium.",
        "Commitment timing and its simulation check.",
        "Scaled changes under each perturbation.",
        "Wall time and memory across the tested sizes.",
        "Paired skill at the benchmark cap and larger sizes.",
    )
    for number, (basepath, note) in enumerate(zip(SUPP_FIGURES, figure_notes), 1):
        lines += [f"### Figure S{number}. {note}", "", f"![Figure S{number}](../results/benchmark/{basepath}.png)", ""]
    lines += review_tables()
    lines += ["",
        """## Supplementary Table S9. Read a cytokine comparison

CellRank illustrates the calculation. Each medium has its own snapshot, abundance baseline, scored clones and clone-weighted observed composition. The constant predicts the mean composition of the training clones in that medium using five-fold cross-fitting (seed 0). Both skills use that medium’s abundance baseline as zero. Calibration slopes pool fates within medium. [All entrants, media, fates and paired slopes](../results/benchmark/beside/round2/cytokine/table.tsv) · [Medium records](../results/benchmark/beside/round2/cytokine/C2.json) · [Constant fit](../benchmark/beside/constant.py)

| Medium | Scored cells / clones | CellRank coverage | Observed Neu | Predicted Neu | Abundance Neu | CellRank skill [95% interval] | Constant skill [95% interval] | Pooled slope |
|---|---:|---:|---:|---:|---:|---:|---:|---:|"""]
    for medium in case["block"]["media_in"]:
        meta = case["media"][medium]
        row = meta["entrants"]["cellrank"]
        context = cytokine.medium_context(medium)
        truth = context["t"]
        prediction, _, _ = constant.constant_shares(truth, truth)
        comparator = context["acc"].score(prediction)
        neu = row["levels"]["Neu"]
        lines.append(f"| {medium} | {meta['scored_cells']} / {meta['scored_clones']} | {row['coverage']:.0%} | "
                     f"{neu['truth']:.3f} | {neu['share']:.3f} | {meta['floor']['Neu']:.3f} | "
                     f"{estimate(row['skill'], row['skill_ci95'])} | "
                     f"{estimate(comparator['skill'], comparator['skill_ci95'])} | {row['calibration_slope']:.3f} |")
    lines += ["""
Full cocktail and G-CSF share 21 eligible early cells from 12 clones. The paired CellRank response slope is 0.046. A bootstrap draw with a nonpositive corrected denominator contributes to both infinite tails. Fifty of 2,000 draws lacked a slope for CellRank. All seven entrant intervals for this pair were unbounded. Epo and SCF had 47 and 33 analysed clones, respectively, below the minimum of 50. The per-medium summaries and paired slopes use different cells. [Pair definitions and estimates](../results/benchmark/beside/round2/cytokine/summary.md)

## Supplementary Table S10. Median skill by method panel

The common-eight panel is the main descriptive accuracy comparison at the 12,000-cell cap. It was selected after completion status was known. All available entrants and methods covering at least 90% of scored cells give sensitivity panels. Positive skill means lower corrected Brier error than abundance. Each method and the denominator use the same 2,000 clone resamples (seed 0). Intervals are pointwise and conditional on the cohort, snapshot and selected panel. The common eight are CellRank, moscot, PBA, PRESCIENT, scRL, StationaryOT, STEMNET and Waddington-OT. [Analysis](reviews/round3_2026_12_02/median_sensitivity.py) · [Full estimates and hashes](reviews/round3_2026_12_02/median_sensitivity.json)

| Cohort | Common-eight median [95% interval] | Available | Available median [95% interval] | ≥90% coverage, n | ≥90% median |
|---|---:|---:|---:|---:|---:|"""]
    for ds, row in medians["datasets"].items():
        lines.append(f"| {names[ds]} | {estimate(row['common_method_median'], row['common_method_clone_ci95'])} | "
                     f"{row['n_methods']} | {estimate(row['matched_median'], row['median_clone_ci95'])} | "
                     f"{row['high_coverage_n']} | {signed(row['high_coverage_median'])} |")
    lines += ["""
Dropping any one available method left each median negative. Allowing the three missing CREST methods any ranks bounded its eleven-method median between −1.986 and −0.409.

## Supplementary Table S11. Clone-held-out calibration

Each training fold fitted a coefficient in [0, 1] to mix the released forecast with the training clones’ mean composition. The coefficient minimised raw multivariate Brier error with equal clone weights. An uncovered cell received the original abundance fill before fitting and scoring. Gains are the comparator’s error minus the calibrated prediction’s error. Absolute differences at most 10⁻¹² count as ties. Counts in columns 3–6 use seed 0. The final column requires a gain over the constant in every one of 21 overlapping five-fold assignments. Each test clone is absent from its training fold. [Analysis](reviews/round3_2026_12_02/calibration.py) · [Method estimates, fold coefficients and seed results](reviews/round3_2026_12_02/calibration.json)

| Cohort | Pairs | Improved over original | Improved over constant | Tied with constant | Median gain over constant | Improved on all 21 |
|---|---:|---:|---:|---:|---:|---:|"""]
    for ds, row in calibration["datasets"].items():
        lines.append(f"| {names[ds]} | {row['n_evaluated']} | {row['gain_over_original_positive']} | "
                     f"{row['gain_over_constant_positive']} | {row['gain_over_constant_tied']} | "
                     f"{row['median_gain_over_constant']:.5f} | {row['positive_in_all_21']} |")
    lines += ["""
In total, 50/52 pairs improved over the original forecast. Against the equally trained constant, 39 improved, eight tied and five worsened. Thirty-three improved on all assignments. A further control retained coverage and the fitted coefficient while replacing covered cells’ forecasts with the training-fold mean emitted forecast. Individual forecasts improved on this control in 40/52 pairs on seed 0 and 39/52 on every assignment. Independent cohorts with comparable outcomes are needed to test transfer.

## Reproduction

From the project root, run the following commands. The companion archive contains every source table used by S1–S11 and each figure’s numerical provenance. The review scripts reproduce the capped medians, calibration contrasts and matched-size analysis. The supplement also computes the within-medium constant from the original scored rows. Figure 1 is F1b in the figure manifest. [Figure 1 provenance](../results/benchmark/beside/report/F1b.provenance.tsv) · [Figure source manifests](../results/benchmark/beside/report/manifest.json)

```sh
env/matrix/bin/python -B manuscript_benchmark/reviews/round3_2026_12_02/median_sensitivity.py > /tmp/scrl2-medians.json
env/matrix/bin/python -B manuscript_benchmark/reviews/round3_2026_12_02/calibration.py > /tmp/scrl2-calibration.json
env/matrix/bin/python -B manuscript_benchmark/reviews/round3_2026_12_02/size_medians.py > /tmp/scrl2-size-medians.json
cmp manuscript_benchmark/reviews/round3_2026_12_02/size_medians.json /tmp/scrl2-size-medians.json
env/matrix/bin/python -I manuscript_benchmark/build_supplement.py > /tmp/scrl2-supplement.md
cmp manuscript_benchmark/SUPPLEMENT.md /tmp/scrl2-supplement.md
env/matrix/bin/python -I manuscript_benchmark/build_supplement.py --companion /tmp/scRL2-source-tables.zip
```"""]
    print("\n".join(lines))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--companion", type=Path, help="write the full source-table archive to this path")
    args = parser.parse_args()
    if args.companion:
        companion(args.companion)
    else:
        main()
