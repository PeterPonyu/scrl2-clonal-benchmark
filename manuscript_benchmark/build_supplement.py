"""Build the concise scRL2 review supplement and the complete machine-readable Figshare archive."""

import argparse
import csv
import hashlib
import json
import math
import re
import zipfile
from pathlib import Path
from statistics import median

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
REVIEW = HERE / "reviews/round3_2026_12_02"
REVIEW4 = HERE / "reviews/round4_2026_12_06"
REVIEW5 = HERE / "reviews/round5_2026_12_06"
REVIEW6 = HERE / "reviews/round6_2026_12_06"
FIG_DIR = HERE / "figures"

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
    ("S1", "FigS1_accuracy_sensitivities", "Accuracy sensitivities. (a) Skill of each method with 95% clone-bootstrap intervals at 12,000 cells and in four snapshots that redraw the unscored background (open dots; triangles mark values beyond the axis); diamonds, post hoc runs with an 8-hour limit; crosses, no estimate. (b) Matched-input against native-preprocessing skill. (c) Skill with at least two against at least five later cells per clone. (d) Common-eight and all-available medians in the analysed draw (open) and the four redrawn snapshots (filled); bars give rank bounds where a draw lacks panel methods; small diamonds, CREST's nine-method median with the post hoc runs. (e) Standard deviation of each method's skill over five server draws divided by its clone-bootstrap standard error in draw 0; digits mark the cohorts (C2–C8)."),
    ("S2", "FigS2_settings_ranking_transfer", "Settings, rank correlation, recalibration carried between cohorts and moscot's forecast horizon. (a) Best minus worst skill over each method's settings grid on cytokine, LSK and CREST; no est., no setting gave a skill. (b) Clone-weighted Spearman correlation of predicted with clonal shares within each fate, averaged over fates, for each method (filled, 95% interval above zero) and the cross-fitted reference (squares with 95% intervals; 2,000 clone resamples). (c) A weight toward abundance fitted on the source cohort's clones and applied unchanged to the same method in the target cohort: methods that beat the target's abundance with a 95% interval above zero, of those evaluated, and in brackets the count with the weight fitted on the target's own clones; colour, median gain over abundance. (d) moscot's skill with forecasts pooled over the later sampling times and to the last time alone, on the clones scored both ways, with the gain and its 95% clone-bootstrap interval."),
    ("S3", "FigS3_perturbation_embedding", "Perturbations and the embedding effect by study. (a) Scaled probability change for eight perturbations, eleven cohorts and the methods that enter claim 1's perturbations (colour, log scale; text, value; k, ×10³); hatched, no estimate; dotted, not applicable (no sampling times, deviation 5); framed, post hoc runs of tier-2 blocks that the protocol did not schedule. (b) Claim 1's fold change by source study (circles) and over the other five studies (diamonds); line and band, the six-study fold change and its two-sided 95% t interval."),
    ("S4", "FigS4_commitment_cytokine_detail", "Commitment timing and the cytokine example. (a, b) Timing statistics D and E on the simulation seeds where they are defined (bars, medians). (c) Skill of the clone-trained reference in the earliest third of pseudotime with later cells sampled at one, four and eight times the calibrated depth, at calibrated and full early signal (means of 20 seeds with 95% t-intervals). (d) Paired-medium response slopes in the cytokine cohort (dotted arrows, unbounded intervals). (e) Per-medium coverage of scored cells."),
    ("S5", "FigS5_growth_kernels_via", "Growth rates, CellRank kernels and VIA (post hoc, beside the panels). (a) moscot, Waddington-OT and PRESCIENT at their defaults (grey), with growth rates from proliferation and apoptosis gene scores (black) and a companion setting (open: unbalanced moscot; three growth iterations in Waddington-OT); rings, coverage below 50%. (b) CellRank's pseudotime kernel (default), its real-time kernel on moscot's couplings, balanced and with growth, and its CytoTRACE kernel by the documented path, on expression imputed with CellMapper (hexagons), all in black; and exploratory settings: the real-time kernel with unbalanced growth and two CytoTRACE-score proxies from neighbour-averaged and raw expression; asterisks, interval above zero where the default's was not. (c) VIA 0.2.4 with 15 neighbours, as in the shared graph (filled), and with its default 30 (open); bars, the all-available median at 12,000 cells; no est., two end populations shared a VIA cluster. Intervals: 95% clone bootstrap."),
)
SHORT = {"C2": "Cytokine", "C3": "LSK", "C4": "iEP", "C5": "CREST", "C8": "Cord blood"}
SERVER_RUNS = ROOT / "results/benchmark/l20-local/return/clean_a1/extracted/results/benchmark/beside/truesize/runs"
POST_HOC = BENCH / "beside/round7"
COMMON8 = ("cellrank", "moscot", "pba", "prescient", "scrl", "statot", "stemnet", "wot")
REGISTER = FIG_DIR / "absent_values.tsv"
PROSE = {"C2": "cytokine", "C3": "LSK", "C4": "iEP", "C5": "CREST", "C8": "cord blood"}
WORDS = dict(enumerate("zero one two three four five six seven eight nine ten eleven".split()))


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


def sci(x):
    mantissa, exponent = f"{x:.1e}".split("e")
    return f"{mantissa}×10" + str(int(exponent)).translate(str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹"))


def estimate(x, interval):
    return f"{signed(x)} [{signed(interval[0])}, {signed(interval[1])}]"


ARCHIVE_FROZEN_PREFIXES = (
    "results/benchmark/confirm/",
    "notes/benchmark/PROTOCOL.md",
)
ARCHIVE_TEXT_SUFFIXES = {".md", ".txt", ".py", ".R", ".json", ".tsv", ".csv"}
REDACTIONS_FILE = HERE / "archive_redactions.tsv"
ARCHIVE_REDACTIONS = tuple(
    (re.compile(pat.encode()), rep.encode())
    for pat, rep in (
        ln.split("\t")
        for ln in (REDACTIONS_FILE.read_text().splitlines() if REDACTIONS_FILE.exists() else [])
        if ln and not ln.startswith("#")
    )
)


def archive_is_frozen(rel_posix: str) -> bool:
    return any(rel_posix.startswith(p) for p in ARCHIVE_FROZEN_PREFIXES)


def archive_bytes(path: Path) -> bytes:
    data = path.read_bytes()
    rel_posix = path.relative_to(ROOT).as_posix()
    if archive_is_frozen(rel_posix) or path.suffix not in ARCHIVE_TEXT_SUFFIXES:
        return data
    for pat, repl in ARCHIVE_REDACTIONS:
        data = pat.sub(repl, data)
    return data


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
            *(BENCH / "confirm/scores" / f"{ds}.json" for ds in ("C2", "C3", "C4", "C5", "C8", "T1", "T4", "T5")),
        ],
        "S3": [TABLES / "T5.tsv", TABLES / "T5b.tsv"],
        "S4": [TABLES / x for x in ("T6.tsv", "T7.tsv", "T8.tsv")]
        + sorted(TABLES.glob("T9*.tsv"))
        + [BENCH / "confirm/decision.json", BENCH / "beside/timing/scores/summary.md"]
        + [BENCH / "beside/claim1/scores" / f"pca2_{ds}.json" for ds in ("C2", "C3", "C4", "C8", "T1", "T4", "T5")]
        + [BENCH / "beside/claim1/scores" / f"more_{ds}.json" for ds in ("C4", "T4", "T5")]
        + [BENCH / "beside/round2/state_only/state_only.json"],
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
        "S9": [BENCH / "beside/round2/cytokine" / x for x in ("C2.json", "table.tsv", "summary.md")] + [ROOT / "benchmark/beside/constant.py"]
        + [BENCH / "confirm/inputs" / f"C2_{medium}_12000" / name for medium in ("full_cocktail", "G-csf") for name in ("obs.csv", "pca50.npy", "dpt.npy", "manifest.json")],
        "S10": [REVIEW / "median_sensitivity.json", REVIEW / "median_sensitivity.py"],
        "S11": [REVIEW / "calibration.json", REVIEW / "calibration.py"],
        "S12": [REVIEW4 / f"{stem}.{ext}" for stem in ("a1_outside_snapshot", "a2_claim1", "a3_claim3_lineagesim") for ext in ("json", "py")]
        + [REVIEW5 / f"a5_discrimination.{ext}" for ext in ("json", "py")],
        "S13": [BENCH / "beside/redraws" / x for x in ("scores.json", "PLAN.md", "DEVIATIONS.md", "seed0_check.json")]
        + [REVIEW6 / f"a6_redraws.{ext}" for ext in ("json", "py")]
        + [BENCH / "beside/calibration_transfer" / x for x in ("calibration_transfer.json", "PLAN.md")]
        + [BENCH / "beside/reserved_test_selftest/selftest_result.json"]
        + [BENCH / "beside/timing_depth" / x for x in ("gate_scores.json", "PLAN.md")]
        + sorted(SERVER_RUNS.glob("C*/*/run_status.json")),
        "Post_hoc": [POST_HOC / "fills/PLAN.md"]
        + [POST_HOC / "fills" / part / name for part in ("timeouts_8h", "memory_200g", "cellrank_solvers", "tier2_stability")
           for name in ("analysis.json", "PLAN.md", "setting.json", "RUNS.tsv", "RUNS_remote.tsv", "F5.provenance.tsv")
           if (POST_HOC / "fills" / part / name).exists()]
        + [POST_HOC / "growth" / name for name in ("analysis.json", "PLAN.md", "setting.json", "RUNS.tsv", "growth_scores/summary.json")]
        + [POST_HOC / "via" / name for name in ("analysis.json", "PLAN.md", "setting.json", "RUNS.tsv", "pip-freeze.txt", "conda-explicit.txt")]
        + [POST_HOC.parent / "round8/cytotrace_doc" / name for name in ("analysis.json", "PLAN.md", "REPORT.md", "RUNS.tsv", "pip-freeze.txt")]
        + [ROUND8 / d / name for d in ROUND8_DIRS for name in ("analysis.json", "PLAN.md", "REPORT.md")]
        + [ROUND8 / "draw0_split" / name for name in ("split.json", "PLAN.md", "REPORT.md")]
        + [ROOT / "benchmark/beside/round8" / f"{d}.py" for d in ROUND8_DIRS]
        + [ROUND8 / d / name for d in ROUND8_RUNS for name in ("analysis.json", "PLAN.md", "REPORT.md")]
        + [ROUND8 / "stemnet_balanced/per_seed.tsv"] + sorted((ROUND8 / "cospar_crossfit/folds").glob("C*.json"))
        + [ROOT / "benchmark/beside/round8" / name for name in ROUND8_RUN_FILES],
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
        + sorted(FIG_DIR.glob("*.provenance.tsv"))
        + [REGISTER],
    }

    def add(archive, name, data):
        info = zipfile.ZipInfo(name, (2026, 12, 2, 0, 0, 0))
        archive.writestr(info, data, compress_type=zipfile.ZIP_DEFLATED)

    index = ["item\tarchive_path\tbytes\tsha256\tsource_sha256"]
    with zipfile.ZipFile(output, "w") as archive:
        for item, paths in inputs.items():
            for p in paths:
                name = f"{item}/{p.relative_to(ROOT)}"
                raw = p.read_bytes()
                data = archive_bytes(p)
                add(archive, name, data)
                src_sha = "" if data == raw else hashlib.sha256(raw).hexdigest()
                index.append(f"{item}\t{name}\t{len(data)}\t{hashlib.sha256(data).hexdigest()}\t{src_sha}")
        add(archive, "CONTENTS.tsv", ("\n".join(index) + "\n").encode())


def post_hoc_records():
    """Round-7 post hoc records: fills with longer limits, CellRank's solvers, growth rates and kernels, and VIA."""
    runs = {}
    for part in ("timeouts_8h", "memory_200g"):
        runs.update(json.loads((POST_HOC / "fills" / part / "analysis.json").read_text())["runs"])
    growth = json.loads((POST_HOC / "growth/analysis.json").read_text())
    via = json.loads((POST_HOC / "via/analysis.json").read_text())
    ctk = json.loads((POST_HOC.parent / "round8/cytotrace_doc/analysis.json").read_text())
    solvers = json.loads((POST_HOC / "fills/cellrank_solvers/analysis.json").read_text())
    assert growth["post_hoc_outside_protocol"] and via["post_hoc_outside_protocol"]
    return runs, growth, via, solvers, ctk


ROUND8 = BENCH / "beside/round8"
ROUND8_DIRS = ("estimand_presence", "cap_composition", "recalibration_temperature", "claim2_reference_diagnosis")


def round8_text():
    """Post hoc analyses of stored outputs answering review round 8: the target scored as presence and damped counts,
    the cap's make-up, recalibration weights and a temperature-and-bias alternative, and claim 2's reference in the
    stored timing simulation. Every number is read from the records here."""
    est, cap, cal, c2 = (json.loads((ROUND8 / d / "analysis.json").read_text()) for d in ROUND8_DIRS)
    for rec in (est, cap, cal):
        assert rec["post_hoc_outside_protocol"] and rec["reserved_clones_read"] is False
    assert c2["post_hoc_outside_protocol"] and c2["real_data_read"] is False and c2["summary"]["members_checked"] == 240
    co = {r["dataset"]: r for r in est["cohorts"]}
    damped = ("T1", "T2", "T3")
    below = {t: [d for d in COHORTS if co[d]["truths"][t]["median_common_eight"]["below_zero"]] for t in damped}
    assert all(below[t] == ["C3", "C4", "C5", "C8"] for t in damped), below
    c2_med = [co["C2"]["truths"][t]["median_common_eight"]["median"] for t in damped]
    assert not any(co["C2"]["truths"][t]["median_common_eight"][k] for t in damped for k in ("above_zero", "below_zero"))
    s = est["summary"]["by_truth"]
    assert all(s[t]["all_available_point_below_zero"] == 5 for t in ("T0",) + damped)
    estimand = (
        "- Clonal output as the target: the same 52 runs scored, without the noise correction, against three further "
        "truths built from each clone's later counts n over the fates, each normalised over the fates: log(1 + n), fate "
        "presence 1[n ≥ 1], and n divided by each fate's mean count among the clones that reached it. Under every truth "
        "the common-eight median stayed below zero with an interval below zero on LSK, iEP, CREST and cord blood (cytokine "
        f"{signed(min(c2_med))} to {signed(max(c2_med))}, intervals spanning zero) and the all-available median was "
        f"negative in all five cohorts; {s['T1']['pairs_above_zero']}, {s['T2']['pairs_above_zero']} and "
        f"{s['T3']['pairs_above_zero']} of 52 runs had intervals above zero ({s['T0']['pairs_above_zero']} for the "
        f"composition scored the same way) and {s['T1']['pairs_above_constant']} beat the cross-fitted constant on each "
        f"truth. {est['summary']['presence_auroc_above_half']} of the 52 runs ranked clones by whether they reached each "
        "fate above chance (macro AUROC interval above 0.5).")
    sm = cap["summary"]
    sh = {d: cap["cohorts"][d]["at_12000"]["scored_share_of_time_point"] for d in COHORTS}
    f_sc = sorted(sm["scored_share_factor"].values())
    f_early = sorted(sm["early_share_factor"].values())
    fs, al = sm["full_size"], sm["all_larger"]
    cap_txt = (
        "The cap keeps every scored cell, which raised the scored cells' share of their time point "
        + ", ".join(f"from {sh[d]['before']:.3f} to {sh[d]['after']:.3f} on {PROSE[d]}" for d in COHORTS[:-1])
        + f" and from {sh[COHORTS[-1]]['before']:.3f} to {sh[COHORTS[-1]]['after']:.3f} on {PROSE[COHORTS[-1]]}"
        + f" ({f_sc[0]:.1f}- to {f_sc[-1]:.1f}-fold), the early time point's share of all cells {f_early[0]:.2f}- to "
          f"{f_early[-1]:.2f}-fold, and end-population shares by at most {max(sm['max_end_share_change'].values()):.3f}. "
          "In the full-size snapshots, which keep every cell, moscot, Waddington-OT and PRESCIENT gained (interval above "
          f"zero) in {fs['time_series']['gain']} of {fs['time_series']['scored']} comparisons and lost in "
          f"{fs['time_series']['loss']}, against {fs['snapshot_methods']['gain']} and {fs['snapshot_methods']['loss']} of "
          f"{fs['snapshot_methods']['scored']} for the snapshot methods; over all six larger snapshots, "
          f"{al['time_series']['gain']} and {al['time_series']['loss']} of {al['time_series']['scored']}, against "
          f"{al['snapshot_methods']['gain']} and {al['snapshot_methods']['loss']} of {al['snapshot_methods']['scored']}. ")
    w, tot = cal["weights"], cal["totals"]
    gain = lambda x: f"{x:.5f}" if abs(x) < 0.001 else f"{x:.4f}"   # noqa: E731
    med = {d: (v["median_linear_gain_seed0"], v["median_temperature_gain_seed0"]) for d, v in cal["datasets"].items()}
    assert all(t > l for l, t in med.values())
    cal_txt = (
        f" The fitted weight on the method's prediction had a median of {w['linear_fold_median']:.2f} (quartiles "
        f"{w['linear_fold_quartiles'][0]:.2f} and {w['linear_fold_quartiles'][1]:.2f}) over the {w['linear_fold_fits']} "
        f"fold fits at seed 0 and was 0 in {w['linear_fold_zero']} of them; on the held-out quarter its median was "
        f"{w['selftest_median']:.2f}. A temperature-and-bias recalibration, q ∝ exp(β log p + b), fitted on the same folds "
        f"(median β {w['temperature_beta_pair_median']:.2f}; below 1, which softens predictions, in "
        f"{w['temperature_beta_pairs_below_1']} of 52 pairs) beat the constant in {tot['temperature_positive_seed0']} "
        f"pairs at seed 0 and in {tot['temperature_positive_all_21']} on all 21 assignments (linear mix: "
        f"{tot['linear_positive_seed0']} and {tot['linear_positive_all_21']}), beat the linear mix in "
        f"{tot['temperature_beats_linear_seed0']}, and raised every cohort's median gain ("
        + ", ".join(f"{PROSE[d]} {gain(med[d][0])} to {gain(med[d][1])}" for d in COHORTS) + ").")
    cs = c2["summary"]
    rng = lambda k: f"{signed(cs[k][0], 2)} to {signed(cs[k][1], 2)}"   # noqa: E731
    c2_txt = (
        " In the stored timing simulation (240 members), the reference's earliest-third skill ranged from "
        f"{rng('reference_range')} by setting; the simulated cells' true fate probabilities scored {rng('oracle_p_true_range')} "
        f"there and explained {signed(100 * cs['p_true_share_of_signal_variance_explained'][0], 0)}% to "
        f"{signed(100 * cs['p_true_share_of_signal_variance_explained'][1], 0)}% of the variance of their clones' later "
        f"composition, whereas that composition predicted the readout almost exactly (skill {rng('oracle_expected_range')}). "
        f"The reference with noise-free neighbour labels ({rng('knn_noise_free_range')}) and a ridge reference "
        f"({rng('ridge_range')}) also lacked skill, and the sampling noise carried by the 15-neighbour average "
        f"({cs['label_noise_range'][0]:.3f} to {cs['label_noise_range'][1]:.3f}) was small beside that variance "
        f"({cs['signal_variance_range'][0]:.2f} to {cs['signal_variance_range'][1]:.2f}): a clone's later output was "
        "decided mostly after the early sample.")
    return dict(estimand=estimand, cap=cap_txt, cal=cal_txt, c2=c2_txt)


ROUND8_RUNS = ("cospar_state", "cospar_crossfit", "stemnet_balanced")
ROUND8_RUN_FILES = ("score_cospar_state.py", "cospar_crossfit_folds.py", "score_cospar_crossfit.py", "score_stemnet_balanced.py")


def round8_runs_text():
    """Post hoc runs beside the panels: CoSpar without clonal labels, CoSpar trained on the reference's clones in its
    five folds, and STEMNET with balanced classes on claim 3's triplets. Every number is read from the records here."""
    cs, cx, st = (json.loads((ROUND8 / d / "analysis.json").read_text()) for d in ROUND8_RUNS)
    assert cs["post_hoc"] and cs["outside_protocol"] and cs["reserved_clones_read"] is False
    assert cx["post_hoc"] and cx["reserved_clones_read"] is False and st["post_hoc"]
    sc = {d: cs["cohorts"][d]["cospar"] for d in COHORTS}
    xf = {d: cx["cohorts"][d] for d in COHORTS}
    assert all(sc[d] and xf[d]["cospar"] for d in COHORTS)
    assert all(f["verdict"] == "finished" for d in COHORTS for f in xf[d]["folds"].values())
    ordinal = dict(enumerate("first second third fourth fifth sixth seventh eighth ninth tenth eleventh twelfth".split(), 1))
    above = [PROSE[d] for d in COHORTS if sc[d]["above_zero"]]
    under = [d for d in COHORTS if sc[d]["minus_reference"]["below_zero"]]
    of = [sc[d]["rank_among_entrants"]["of"] for d in COHORTS]
    ranks = [f"{ordinal[sc[d]['rank_among_entrants']['rank']]} on {PROSE[d]} of the {n} methods with an estimate "
             "(CoSpar included)" if i == 0 else
             f"{ordinal[sc[d]['rank_among_entrants']['rank']]}{f' of {n}' if n != of[0] else ''} on {PROSE[d]}"
             for i, (d, n) in enumerate(zip(COHORTS, of))]
    x_not_above = [PROSE[d] for d in COHORTS if not xf[d]["cospar"]["above_zero"]]
    x_under = [PROSE[d] for d in COHORTS if xf[d]["cospar"]["minus_reference"]["below_zero"]]
    x_span = [PROSE[d] for d in COHORTS if not (xf[d]["cospar"]["minus_reference"]["below_zero"]
                                                 or xf[d]["cospar"]["minus_reference"]["above_zero"])]
    assert len(under) == len(COHORTS) and len(x_under) + len(x_span) == len(COHORTS)
    assert 0 < len(x_not_above) < len(COHORTS)
    ns = {d: cs["cohorts"][d]["norm_sum"] for d in COHORTS}
    assert not any(ns[d]["above_zero"] for d in COHORTS)
    cospar = (
        "- CoSpar: CoSpar 0.6.0 without clonal labels, its state-only map from every earlier day to the last, with fate "
        "probabilities summed over each end population and renormalised, scored "
        + ", ".join(f"{PROSE[d]} {estimate(sc[d]['skill'], sc[d]['skill_ci95'])}" for d in COHORTS[:-1])
        + f" and {PROSE[COHORTS[-1]]} {estimate(sc[COHORTS[-1]]['skill'], sc[COHORTS[-1]]['skill_ci95'])}. "
        f"It was above abundance on {' and '.join(above)} only and below the reference trained on clones in every "
        f"cohort, and ranked {', '.join(ranks[:-1])} and {ranks[-1]}. With CoSpar's default read-out, which first "
        "normalises each fate over the earlier cells, it was above abundance in no cohort ("
        f"{PROSE[COHORTS[0]]} {estimate(ns[COHORTS[0]]['skill'], ns[COHORTS[0]]['skill_ci95'])}). Trained on the "
        "reference's training clones in its five folds and read on the held-out clones, CoSpar scored "
        + ", ".join(f"{PROSE[d]} {signed(xf[d]['cospar']['skill'])}" for d in COHORTS[:-1])
        + f" and {PROSE[COHORTS[-1]]} {signed(xf[COHORTS[-1]]['cospar']['skill'])} (intervals above zero except on "
        f"{' and '.join(x_not_above)}), against the reference's "
        + ", ".join(signed(xf[d]["reference"]["skill"]) for d in COHORTS[:-1])
        + f" and {signed(xf[COHORTS[-1]]['reference']['skill'])}; the paired interval lay below zero on "
        + ", ".join(x_under[:-1]) + f" and {x_under[-1]} and spanned zero on {' and '.join(x_span)}.")
    g = st["generators"]
    wf, ls = g["wf"]["variants"], g["lineagesim"]["variants"]
    assert all(v[k]["evaluated"] == 45 for v in (wf, ls) for k in ("default", "balanced"))
    steady = [v["balanced"]["mean_abs_R_B"] <= 0.2 for v in (wf, ls)]
    responsive = [v["balanced"]["mean_R_P"] >= 0.5 for v in (wf, ls)]
    assert steady == [True, True] and responsive == [False, True], (steady, responsive)
    stem = (
        " STEMNET refitted with balanced class weights, each end population given equal total weight in its glmnet fits, "
        f"had a mean absolute thinning response of {wf['balanced']['mean_abs_R_B']:.2f} in Wright–Fisher and "
        f"{ls['balanced']['mean_abs_R_B']:.2f} in LineageSim (default {wf['default']['mean_abs_R_B']:.2f} and "
        f"{ls['default']['mean_abs_R_B']:.2f}) and a mean propensity response of {wf['balanced']['mean_R_P']:.2f} and "
        f"{ls['balanced']['mean_R_P']:.2f} (default {wf['default']['mean_R_P']:.2f} and {ls['default']['mean_R_P']:.2f}): "
        "steady in both generators but responsive in LineageSim only, with an absolute thinning response above 0.2 on "
        f"{wf['balanced']['seeds_abs_R_B_above_0_2']} and {ls['balanced']['seeds_abs_R_B_above_0_2']} of the 45 seeds.")
    return dict(cospar=cospar, stemnet=stem)


def filled(r, larger=False):
    return r.get("status") == "filled" and r.get("skill_larger" if larger else "skill") is not None


def minutes(elapsed):
    return sum(float(p) * 60**i for i, p in enumerate(reversed(elapsed.split(":")))) / 60


def post_hoc_medians(runs):
    """Common-eight medians of the larger snapshots with the post hoc fills added; protocol values stay as they are."""
    larger = {}
    for c in json.loads((REVIEW / "size_medians.json").read_text())["comparisons"]:
        ent = json.loads((ROOT / c["source"]).read_text())["entrants"]          # full precision
        larger[(c["dataset"], c["cells"])] = {m: float(ent[m]["skill_larger"]) for m in c["paired_methods"]}
        assert all(m in COMMON8 for m in c["paired_methods"])
    added = {}
    for key, r in runs.items():
        ds, size, m = key.split("_", 2)
        if ds in COHORTS and m in COMMON8 and size.isdigit() and size != "12000" and filled(r, larger=True):
            pts = larger.setdefault((ds, int(size)), {})
            assert m not in pts, key
            pts[m] = float(r["skill_larger"])
            added.setdefault((ds, int(size)), []).append(m)
    rows = []
    for (ds, cells), ms in sorted(added.items(), key=lambda kv: (COHORTS.index(kv[0][0]), kv[0][1])):
        vals = list(larger[(ds, cells)].values())
        miss = 8 - len(vals)
        lo, hi = (median(vals + [t] * miss) for t in (-math.inf, math.inf))
        rows.append(dict(dataset=ds, cells=cells, n=len(vals), added=sorted(ms), median=median(vals), lo=lo, hi=hi))
    return rows


def register_table():
    """Absent positions by cause (rows) and figure (columns), from the figures' provenance and Table 1."""
    rows = records(REGISTER)
    causes = {"not applicable": "Not applicable (no sampling times; no clones)", "error": "Run failed",
              "time limit": "Time limit", "memory limit": "Memory limit (32 GiB)",
              "no estimate": "No estimate", "not run": "Not run"}
    assert {r["cause"] for r in rows} <= set(causes), {r["cause"] for r in rows}
    figs = []
    for r in rows:
        if r["figure"] not in figs:
            figs.append(r["figure"])
    figs.sort(key=lambda f: (f.startswith("Fig. S"), int(f.split()[-1].lstrip("S"))))
    letters = {f: "–".join(sorted({r["panel"].split()[0] for r in rows if r["figure"] == f})) for f in figs}
    t1 = {"not applicable": 4 * 5}      # Table 1: four tier-2 datasets x five clone columns (no clones)
    out, total = [], 0
    for cause, label in causes.items():
        per = [sum(r["cause"] == cause and r["figure"] == f for r in rows) for f in figs] + [t1.get(cause, 0)]
        if sum(per):
            out.append([label, *per, sum(per)])
            total += sum(per)
    out.append(["All causes", *[sum(r["figure"] == f for r in rows) for f in figs], sum(t1.values()), total])
    head = ["Cause", *[f"{f}{letters[f]}" for f in figs], "Table 1", "All"]
    return head, out, total


def main():
    calibration = json.loads((REVIEW / "calibration.json").read_text())
    claim3 = json.loads((REVIEW4 / "a3_claim3_lineagesim.json").read_text())
    draws = json.loads((REVIEW6 / "a6_redraws.json").read_text())
    held_out = json.loads((BENCH / "beside/reserved_test_selftest/selftest_result.json").read_text())
    assert held_out["reserved_clones_read"] is False and held_out["mode"] == "OPEN_CLONES_ONLY_SELF_TEST"
    held = held_out["summary"]
    depth = json.loads((BENCH / "beside/timing_depth/gate_scores.json").read_text())
    assert depth["any_depth_passed"] is False and len(depth["cells"]) == 12
    server = {p.parent.relative_to(SERVER_RUNS).as_posix(): json.loads(p.read_text()) for p in sorted(SERVER_RUNS.glob("C*/*/run_status.json"))}
    assert server and not any("memory" in r["verdict"] or "OOM" in r["verdict"] for r in server.values())
    pba_run = server["C2/pba"]
    pba_limit = int(pba_run["verdict"].split()[1])
    assert pba_run["verdict"] == f"exceeded {pba_limit} s (the time limit)" and server["C2/slingshot"]["verdict"] == "exceeded 30 minutes"
    pba_peak = pba_run["scope_memory_peak"].replace("G", " GiB")
    on_server = {}
    for r in records(REPORTED / "S-sizes.tsv"):
        if r["machine"] == "box":
            on_server.setdefault(r["dataset"], []).append(NAMES[r["entrant"]])
    assert sorted(on_server) == ["C2", "C8"], on_server
    assert sum(d["n_evaluated"] for d in calibration["datasets"].values()) == 52
    rerun = draws["rerun_of_draw0"]
    big = rerun["largest"][0]
    no_rerun = [f"{NAMES[d['method']]} on {PROSE[d['dataset']]}" for d in rerun["no_estimate_on_server"]]

    # Post hoc runs (records read afresh at every build)
    runs, growth, via, solvers, ctk = post_hoc_records()
    sl12, sl_b6 = runs["C5_12000_slingshot"], runs["B6_12000_slingshot"]
    assert filled(sl12) and not filled(sl_b6) and "28800 s" in sl_b6["verdict"]
    stemnet_b6, stemnet_c3 = runs["B6_12000_stemnet"], runs["C3_49116_stemnet"]
    assert filled(stemnet_b6) and filled(stemnet_c3, larger=True)
    stot_keys = [k for k in ("C2_49116_statot", "C3_49116_statot", "C4_49116_statot", "C5_47893_statot") if filled(runs[k], larger=True)]
    stot = [r for k, r in runs.items() if k.endswith("_statot") and r.get("elapsed")]
    assert all(r["verdict"] == "finished" for r in stot) and len(stot_keys) == 4
    sling_larger = [k for k in ("C2_49116_slingshot", "C2_65075_slingshot", "C3_49116_slingshot", "C4_49116_slingshot", "C5_47893_slingshot")
                    if filled(runs[k], larger=True)]
    pba = {k: r for k, r in runs.items() if k.endswith("_pba") and r.get("elapsed")}
    assert pba and not any(filled(r, larger=True) for r in pba.values())
    for k in pba:
        log = (POST_HOC / "fills/memory_200g/runs" / k / "pba/run.log").read_text()
        assert "compute_Linv.py exit -11" in log, k          # signal 11: segmentation fault in the pseudo-inverse step
    peaks = sorted(float(r["scope_memory_peak"].rstrip("G")) for r in pba.values())
    pba_cells = min(int(k.split("_")[1]) for k in pba)
    unreachable = {ds: d["I_minus_Q_structurally_singular"] for ds, d in solvers["diagnostics"].items()}
    assert unreachable == {"B6": True, "B9": True}, unreachable
    n_solvers = len({k for d in solvers["solvers"].values() for k in d})
    assert all(v["verdict"] != "finished" for d in solvers["solvers"].values() for v in d.values())
    iep = {k.split("_", 2)[2]: r for k, r in runs.items() if k.startswith("C4_49116_")}
    iep_done = sorted(m for m, r in iep.items() if filled(r, larger=True))
    iep_not_run = sorted(NAMES[m] for m, r in iep.items() if r.get("verdict") == "not started")
    assert len(iep_done) + len(iep_not_run) == len(NAMES), (iep_done, iep_not_run)
    ph = post_hoc_medians(runs)
    resc = growth["rescue_summary"]
    assert not any(growth["cohorts"][r["cohort"]]["variants"][r["variant"]]["primary"] for r in resc)
    c2_sub = growth["cohorts"]["C2"]["variants"]["cellrank_cytotrace_knn15"]["panel_median_if_replaced"]["median"]
    c2_default = growth["cohorts"]["C2"]["all_available_default"]["median"]
    resc_by = {}
    for r in resc:
        resc_by.setdefault(r["variant"], []).append(r["cohort"])
    assert resc_by == {"cellrank_cytotrace_knn15": ["C2", "C4"], "cellrank_cytotrace_X": ["C2", "C4"],
                       "cellrank_rtk_growth_unbalanced": ["C4", "C8"]}, resc_by
    assert ctk["post_hoc_outside_protocol"] and all(ctk["cohorts"][d]["verdict"] == "finished" for d in COHORTS)
    for d in COHORTS:   # the round-8 rebuild of CellRank's default matches the round-7 record
        assert abs(ctk["cohorts"][d]["default"]["skill"] - growth["cohorts"][d]["defaults"]["cellrank"]["skill"]) < 1e-12, d
    ctk_resc = [d for d in COHORTS if ctk["cohorts"][d]["rescues"]]
    assert ctk_resc == ["C2", "C4"], ctk_resc
    ctk_resc_txt = " and ".join(f"{PROSE[d]} ({signed(ctk['cohorts'][d]['skill'])}, interval {signed(ctk['cohorts'][d]['ci95'][0])} to {signed(ctk['cohorts'][d]['ci95'][1])})" for d in ctk_resc)
    ctk_c2_sub = ctk["cohorts"]["C2"]["panel_median_if_replaced"]["median"]
    resc_txt = (f"both CytoTRACE proxies on {' and '.join(PROSE[d] for d in resc_by['cellrank_cytotrace_X'])} and the real-time "
                f"kernel with unbalanced growth on {' and '.join(PROSE[d] for d in resc_by['cellrank_rtk_growth_unbalanced'])}")
    via15 = {ds: via["cohorts"][ds]["variants"]["via"] for ds in COHORTS}
    via30 = {ds: via["cohorts"][ds]["variants"]["via_knn30"] for ds in COHORTS}
    via_none = [PROSE[ds] for ds in COHORTS if via15[ds]["skill"] is None]
    via_vals = ", ".join(f"{PROSE[ds]} {signed(v['skill'])}" for ds, v in via15.items() if v["skill"] is not None)
    via30_none = [PROSE[ds] for ds in COHORTS if via30[ds]["skill"] is None]
    for ds in COHORTS:
        for v in (via15[ds], via30[ds]):
            assert v["skill"] is not None or v["settings"]["fate_cluster_collisions"], ds
    med_txt = "; ".join(f"{PROSE[r['dataset']]} at {r['cells']:,} cells {signed(r['median'])}"
                        + (f" ({r['n']} of 8; bounds {signed(r['lo'])} to {signed(r['hi'])})" if r["n"] < 8 else " (8 of 8)")
                        for r in ph)
    stot_txt = ", ".join(f"{PROSE[k.split('_')[0]]} {signed(runs[k]['skill_larger'])}" for k in stot_keys)
    r8 = round8_text()
    r8r = round8_runs_text()
    split = json.loads((ROUND8 / "draw0_split/split.json").read_text())
    assert split["compared"] == rerun["compared"] and split["compared"] - split["moved"] == rerun["within_0_01"]
    assert sum(split["by_cause"].values()) == split["moved"]

    lines = [
        "# Supplementary Material",
        "",
        "## Supplementary Note 1. Protocol and deviations",
        "",
        "The protocol (`Protocol/PROTOCOL.md` in `scRL2-source-tables.zip`) was fixed on two development datasets before any confirmation dataset was scored. "
        "It fixes cohort eligibility, the reserved quarter of clones, the shared 12,000-cell inputs, the noise-corrected Brier skill, the simulator checks and one Holm procedure over the three claims. "
        "Eight deviations from its rules were decided before the values they affect existed (`Protocol/DEVIATIONS.md`); only deviation 7 changed a scored estimate.",
        "",
        "| No. | Protocol section | Change | Effect on results |",
        "|---|---|---|---|",
        "| 1 | 8.3 | Runs identified after the initial compute batch were completed in a further batch under the same resource caps | None |",
        "| 2 | 2.5 | Files whose stored values the storage rule did not foresee were classified from their values before any run | Inputs of C5, C8 (one logarithm) and B1 (one total) |",
        "| 3 | 2.8, 3.2 | Time-tier methods received the simulator's samples as time points (LineageSim: depths 0–6 early, 7–17 later) | Time-tier runs on LineageSim; no claim verdict |",
        "| 4 | 8.3 | Perturbed runs could precede the default run; if the default failed they were set aside unread | None |",
        "| 5 | 2.2, 6 | The time tier ran on tier-2 data only where sampling times exist (lung) | No time-tier runs on T1, T2, T5 |",
        "| 6 | 6.3 | The mixing-ratio comparison was redefined for C1, whose scored cells come from one starting population | Mixing ratio on C1 only |",
        "| 7 | 3.7, 5.4 | An output row that is zero for every fate counts as no estimate | Palantir has no estimate on C5 (900 of 900 rows zero), which removed it from the common-eight panel |",
        "| 8 | 6.3 | A cell whose baseline share lies outside [0, 1] has no reference in the depletion response index | Such cells are not covered in that index |",
        "",
        "Scoring details. A sampling stratum with one cell takes the clone's pooled correction (main text, Scores); this applied to 758 of the 933 scored cells on cytokine, 300 of 668 on iEP, 60 of 395 on LSK, 25 of 81 on cord blood and none on CREST. "
        "Of the 52 runs scored on the eligible cohorts, five had rows whose sums departed from one by more than 10⁻⁶ (sums 0.983 to 1.000; Palantir on cytokine and LSK, CellRank on LSK, iEP and cord blood) and none had an entry below −10⁻⁶.",
        "",
    ]

    # Table S1: Excluded candidate tools (display fixes only; T14.tsv stays as frozen)
    stage_text = {
        "Assessed on paper and excluded by the inclusion rule": "assessed on paper; excluded by the inclusion rule",
        "assessed as references and not installed": "assessed as clone-trained references; not installed",
    }
    reason_text = {
        "DestinyNet and Deep Lineage": "use clone labels",
    }
    t14 = records(TABLES / "T14.tsv")
    assert any(r["tool"].startswith("VIA") for r in t14)
    lines += [
        "## Supplementary Table S1. Candidate tools excluded before scoring",
        "",
        "Candidates that failed the installation or resource screen on the smallest development dataset, or that the inclusion rule excluded on paper, with the recorded reason (`T14.tsv`). VIA was run post hoc in an environment with scipy 1.12 (Supplementary Fig. S5c). CoSpar was run post hoc without clonal labels, and trained on the reference's clones (Supplementary Note 2).",
        "",
    ]
    lines += table(
        ["Tool", "Stage stopped", "Recorded reason"],
        [
            (r["tool"], stage_text.get(r["stage at which it stopped"], r["stage at which it stopped"]), reason_text.get(r["tool"], r["reason"]))
            for r in t14
        ],
    )

    lines += [
        "",
        "## Supplementary Note 2. Post hoc analyses",
        "",
        "These analyses were specified after confirmation results were known, except LineageOT, which the protocol specified but which ran only after the first reading. They use analysed clones or simulations, never the reserved quarter, and stay outside the Holm procedure.",
        "",
        "- Accuracy: the common-eight and ≥90%-coverage panels; the clone-mean constant; LineageOT and an equal-training nearest-neighbour model on a development half of the clones; outcomes rebuilt from descendants outside the input snapshot (Fig. 2b–c); moscot's forecast horizon (Supplementary Fig. S2d). Dropping any single available method kept every cohort median negative, and placing the three missing CREST methods at extreme ranks bounded CREST's 11-method median between −1.986 and −0.409. With CellRank's documented CytoTRACE kernel in place of its pseudotime kernel the cytokine all-available median would be +0.004 (Supplementary Fig. S5).",
        r8["estimand"],
        f"- Size and draw: matched larger snapshots up to 65,075 cells and rank bounds of the eight-method median (Fig. 3a–b). "
        "From 12,000 to 49,116 cells on cytokine, CellRank gained 0.11 and STEMNET lost 0.14. At CREST's full size (47,893 cells) CellRank lost 2.69 while scRL gained 1.72. On full cord blood (24,885 cells) PBA lost 0.80 and Palantir 0.16 while scRL gained 0.39 and moscot 0.38, with other methods within 0.13. On full cytokine (65,075 cells) Palantir gained 0.54 but stayed below abundance (−0.14) after excluding the quarter of its mass assigned to two fates present only at full size. PRESCIENT rose there from −0.316 to −0.131 (gain 0.185; 95% interval 0.104 to 0.267). "
        + r8["cap"] +
        f"Full cytokine ran {', '.join(on_server['C2'][:-1])} and {on_server['C2'][-1]}, and full cord blood {' and '.join(on_server['C8'])}, on the server (`run_status.json` in folder `S13/`), where PBA on full cytokine stopped at its {pba_limit:,} s limit (peak {pba_peak}) and Slingshot at 30 minutes. "
        f"Four further 12,000-cell snapshots redrew the unscored background with the same scored cells, clones and fates (Supplementary Fig. S1a, d–e); run again on the server, the analysed draw reproduced its skill within 0.01 in {rerun['within_0_01']} of {rerun['compared']} method–cohort pairs (largest change {signed(big['change'], 2)}, {NAMES[big['method']]} on {PROSE[big['dataset']]}), and {' and '.join(no_rerun)} gave no estimate in that run. "
        f"Of the other {split['moved']} pairs, {split['by_cause']['PCA or graph inputs']} moved with the server's slightly different principal components, which changed a few neighbour edges, and {split['by_cause']['stochastic method']} with PRESCIENT's own random draws.",
        f"- Longer limits: runs stopped at 30 minutes were repeated with an 8-hour limit, and runs of PBA and StationaryOT stopped at 32 GiB with a 200-GiB cap, mostly on the server beside other runs (Figs 2a, 3a–b, 6a–b; Supplementary Fig. S1). "
        f"Slingshot finished on CREST at 12,000 cells ({estimate(sl12['skill'], sl12['skill_ci95'])}) and {'in all five' if len(sling_larger) == 5 else f'in {WORDS[len(sling_larger)]} of the five'} larger snapshots of cytokine, LSK, iEP and CREST, and stopped at 8 hours on scGESTALT; STEMNET finished on scGESTALT ({signed(stemnet_b6['skill'])}) and on LSK at 49,116 cells ({signed(stemnet_c3['skill_larger'])}); "
        f"StationaryOT finished on all {WORDS[len(stot)]} snapshots of about 49,000 cells in {min(minutes(r['elapsed']) for r in stot):.0f}–{max(minutes(r['elapsed']) for r in stot):.0f} minutes with peaks of {min(float(r['scope_memory_peak'].rstrip('G')) for r in stot):.0f}–{max(float(r['scope_memory_peak'].rstrip('G')) for r in stot):.0f} GiB ({stot_txt}). "
        f"PBA's pseudo-inverse step stopped with a segmentation fault in all {WORDS[len(pba)]} snapshots of {pba_cells:,} to {max(int(k.split('_')[1]) for k in pba):,} cells (peaks {peaks[0]:.0f}–{peaks[-1]:.0f} GiB). "
        f"CellRank's absorption stayed undefined on scGESTALT and TREX, where states unreachable from the end populations leave I − Q singular and {WORDS[n_solvers]} iterative solvers failed.",
        f"- Larger snapshots with these runs (Fig. 3a–b): Slingshot gave the scored cells the same shares at both sizes on LSK, iEP and CREST, and an iEP snapshot of 49,116 cells gave estimates for {WORDS[len(iep_done)]} of the 11 methods ({' and '.join(iep_not_run)} not run). "
        f"With the post hoc runs added, the common-eight medians were {med_txt}.",
        "- Calibration and ranking: linear recalibration toward the training clones' mean composition over 21 fold assignments, with a control that replaces each covered prediction by the training fold's mean prediction (recalibration beat it in 40 of 52 pairs at seed 0 and 39 on all assignments; Fig. 3c); within-fate rank correlations of the 52 default runs with clonal composition, and skill after projecting each output onto the probability simplex (Supplementary Fig. S2b); "
        f"a mixing weight toward abundance fitted on one cohort's clones and applied to another cohort (Supplementary Fig. S2c); and recalibration fitted on three quarters of the analysed clones and scored on the fourth, which beat the clone constant with an interval above zero in {held['n_ci95_above_zero']} of {held['n_evaluated_pairs']} pairs ({held['n_holm_confirmed']} after Holm adjustment)." + r8["cal"],
        "- Embedding: graphs and pseudotime rebuilt on two principal components; 20 instead of 10 subsamples; ratios without spread scaling and after projecting outputs onto the probability simplex; equal weights for the six source studies (Supplementary Fig. S3b); and stability blocks on tier-2 datasets that the protocol did not schedule (Supplementary Fig. S3a). In 173 of the 688 runs that claim 1 reads some predictions lay off the probability simplex, by at most 0.034 in row sum except in four Palantir runs on iEP, one of which (on the two-dimensional UMAP) had row sums from 0.02 to 21.0 over all 516 scored cells. CellRank ran on the principal components but failed on the UMAP of iEP, CREST, cord blood and bone marrow, and PBA on that of CREST; the protocol leaves such a method out of the dataset's median, which makes the claim-1 test conservative.",
        "- Commitment timing: simulations with later cells sampled at one, four and eight times the calibrated depth, at calibrated and full early signal, in both generators (20 new seeds per setting, with equal numbers of scored clones across depths; the seven snapshot methods of claim 2). A criterion fixed beforehand for testing deeper sampling on real data (reference interval above zero in at least 16 of 20 seeds and at least 80% of readings readable) was met in no setting, so no real-data test was run (Supplementary Fig. S4c)." + r8["c2"],
        f"- Propensity: LineageSim responses divided by the generative rather than the realised change (family P {sci(claim3['b_lineagesim_family_p_generative'])}, against {sci(claim3['b_lineagesim_family_p_realised'])})." + r8r["stemnet"],
        "- Growth rates, CellRank kernels and VIA (Supplementary Fig. S5): growth rates from proliferation and apoptosis gene scores entered moscot, Waddington-OT and PRESCIENT, and CellRank's real-time kernel ran on moscot's couplings, balanced and with growth. "
        f"CellRank's CytoTRACE kernel ran by its documented path, on expression imputed with CellMapper 0.3.0 from the shared principal components, in a copy of the CellRank environment with that one package added; two proxies without CellMapper ran as exploratory settings. Its velocity kernel needs spliced and unspliced counts, which no clonal cohort stores. "
        f"No growth-informed or real-time setting gave an interval above zero where the default's was not. The documented CytoTRACE kernel did, on {ctk_resc_txt}, and exploratory settings did ({resc_txt}); with the documented CytoTRACE kernel in CellRank's place the cytokine all-available median would move from {signed(c2_default)} to {signed(ctk_c2_sub)}. "
        f"VIA 0.2.4 with 15 neighbours, as in the shared graph, scored {via_vals} and gave no estimate on {' and '.join(via_none)}, where two end populations shared a VIA cluster ({' and '.join(via30_none)} also with its default 30 neighbours).",
        r8r["cospar"],
        "",
        "## Supplementary figures",
        "",
    ]
    for fid, stem, desc in SUPP_FIGURES:
        lines += [f"### Figure {fid}. {desc}", "", f"![Figure {fid}](figures/{stem}.png)", ""]

    # Note 3 with Table S2 (absent values) and Table S3 (archive index)
    head, reg_rows, n_absent = register_table()
    lines += [
        "## Supplementary Note 3. Absent values and source data",
        "",
        f"Figures and Table 1 show {n_absent} positions without a value. Supplementary Table S2 counts them by cause, and `Provenance/absent_values.tsv` lists each figure position with the verdict and record behind it. "
        "Values from post hoc runs carry their own mark in the figures, stay outside every protocol count and are not counted as absent.",
        "",
        "## Supplementary Table S2. Absent values by cause",
        "",
        "Positions shown without a value in each figure panel and in Table 1. Time limits: 30 minutes, 5.8 hours for PBA on full cytokine, and 8 hours for Slingshot on scGESTALT in a post hoc run; no estimate covers all-zero or empty outputs, undefined statistics and outputs without a value at a position; not run, post hoc snapshot positions without a run.",
        "",
    ]
    lines += table(head, reg_rows)
    lines += [
        "",
        "## Supplementary Table S3. Source-data archive index (`scRL2-source-tables.zip`)",
        "",
        "Folders of `scRL2-source-tables.zip` (embedded in this PDF and deposited on Figshare with `Supplementary_Source_Data.xlsx`, [doi:10.6084/m9.figshare.35203654](https://doi.org/10.6084/m9.figshare.35203654)); `CONTENTS.tsv` lists every file with its SHA-256 checksum.",
        "",
    ]
    lines += table(
        ["Archive folder", "Contents", "Figure or table"],
        [
            ["`S1/`, `S5/`, `S6/`", "Excluded tool screen (`T14.tsv`), full settings grid (`T10.tsv`), per-run runtime and memory logs with each method's environment (`T13*.tsv`)", "Table S1, Fig. 6a–b, Fig. S2a"],
            ["`S2/`", "Matched and native accuracy tables for 12 cohorts and 11 methods (`T1–T4.tsv`, `T11.tsv`) and per-cohort score records (`confirm/scores/*.json`)", "Fig. 2, Fig. S1a–c"],
            ["`S3/`", "Full perturbation shifts by method and dataset (`T5.tsv`, `T5b.tsv`)", "Fig. 4a–d, Fig. S3a"],
            ["`S4/`", "Per-draw embedding, timing and simulation claims (`T6–T9*.tsv`, `decision.json`), two-component and 20-subsample claim-1 scores, simulator references (`state_only.json`)", "Figs 4–5, Fig. S3b"],
            ["`S7/`, `S8/`, `S9/`", "LineageOT, horizons, validity flags, matched-size rows (`S-sizes.tsv`), the cytokine `table.tsv` and the two media's 12,000-cell inputs", "Fig. 2c, Fig. 3a–b, Fig. 6c–d, Fig. S2d"],
            ["`S10/`, `S11/`", "Sensitivity panel medians (`median_sensitivity.json`), rank bounds (`size_medians.json`), 21-split `calibration.json`", "Fig. 2b, Fig. 3b–c"],
            ["`S12/`", "Outside-snapshot outcomes, claim-1 raw and simplex-projected ratios, LineageSim generative denominators, rank discrimination and simplex projection of the default runs (`a1`–`a3`, `a5` JSON and scripts)", "Fig. 2b, Figs S2b, S3b"],
            ["`S13/`", "Redraw scores with the draw summary (`a6_redraws`), recalibration carried between cohorts, recalibration scored on a held-out quarter of the analysed clones, deeper-sampling simulations and their criterion, and the server records of the full-size runs", "Fig. 3a–b, Fig. 6a–b, Figs S1a, d–e, S2c, S4c"],
            ["`Post_hoc/`", "Runs with longer limits (8 hours; 200 GiB on the server), tier-2 stability blocks, CellRank's solvers, growth rates and kernels (CytoTRACE by its documented path included), VIA, CoSpar without clonal labels and trained on clones, STEMNET with balanced classes, and the scoring of fate presence, the cap's make-up, recalibration weights and claim 2's reference (`analysis.json` with the plan of each)", "Figs 2a, 3a–b, 6a–b, S1a, d, S3a, S5; Note 2"],
            ["`Protocol/`, `Provenance/`", "Locked `PROTOCOL.md`, `DEVIATIONS.md`, post hoc plans, mark-level `*.provenance.tsv` for every figure and `absent_values.tsv`", "Notes 1–3, all figures, Table S2"],
        ],
    )
    lines += [
        "",
        "The scripts that regenerate every table, figure and this supplement from the archived results are in the code archive (`manuscript_benchmark/`).",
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
