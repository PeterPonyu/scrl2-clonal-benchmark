#!/usr/bin/env python3
"""Programmatic mathematical and numerical verification of all numbers quoted in the scRL2 paper.

Reads raw source JSON/TSV files directly from disk, recomputes summary statistics
independently (t-tests, Holm step-down, study-level geometric means, medians, counts,
within-medium cytokine constant), and asserts agreement to printed manuscript precision.
"""

from __future__ import annotations

import csv
import hashlib
import json
import math
import sys
from pathlib import Path
from statistics import mean, median

import numpy as np
from scipy import stats

ROOT = Path(__file__).resolve().parent.parent
BENCH = ROOT / "results/benchmark"
TABLES = BENCH / "confirm/tables"
REPORTED = BENCH / "beside/report"
REVIEW = ROOT / "manuscript_benchmark/reviews/round3_2026_12_02"
FROZEN_DECISION_SHA256 = "40230091a7c375e70d4c7223ced1517da52a629559b64892a4bff44ef91d153d"

ELIGIBLE_COHORTS = ("C2", "C3", "C4", "C5", "C8")
METHOD_KEYS = (
    "cellrank", "palantir", "pba", "fatecompass", "statot",
    "stemnet", "slingshot", "scrl", "moscot", "wot", "prescient",
)

checks_passed: list[str] = []


def ok(name: str, detail: str = "") -> None:
    checks_passed.append(f"PASS  {name}" + (f" ({detail})" if detail else ""))


GEO_INPUTS = {
    "GSM4185644_stateFate_cytokinePerturbation_metadata.txt.gz": "c91681cd71163b485ce3f740004b06972478a104319240200c990dc2feceba33",
    "GSM4185644_stateFate_cytokinePerturbation_clone_matrix.mtx.gz": "e6adb5ca1d5ba90b5ac73bc140a47a3dbda420a4a6387b508012af43be4f4e68",
}


def _geo_root() -> Path:
    sys.path.insert(0, str(ROOT / "benchmark/gate1b"))
    import structure_check

    return Path(structure_check.DATA)


def load_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def one_sample_t(vals: list[float]) -> dict[str, float | list[float]]:
    arr = np.asarray(vals, dtype=float)
    k = len(arr)
    mu = float(arr.mean())
    se = float(arr.std(ddof=1) / math.sqrt(k))
    df = k - 1
    t_val = mu / se
    half = float(stats.t.ppf(0.975, df) * se)
    return {
        "k": k,
        "df": df,
        "mu": mu,
        "se": se,
        "t": t_val,
        "p_greater": float(stats.t.sf(t_val, df)),
        "ci95": [mu - half, mu + half],
    }


def holm_stepdown(pvals: list[float]) -> list[float]:
    m = len(pvals)
    order = sorted(range(m), key=lambda i: pvals[i])
    adj = [0.0] * m
    running = 0.0
    for rank, idx in enumerate(order):
        running = max(running, min(1.0, (m - rank) * pvals[idx]))
        adj[idx] = running
    return adj


def verify_frozen_hash() -> dict:
    dec_path = BENCH / "confirm/decision.json"
    digest = hashlib.sha256(dec_path.read_bytes()).hexdigest()
    assert digest == FROZEN_DECISION_SHA256, f"decision.json hash mismatch: {digest}"
    ok("Frozen decision.json SHA-256", digest[:16] + "...")
    return json.loads(dec_path.read_text())


def verify_accuracy_and_medians() -> None:
    med = json.loads((REVIEW / "median_sensitivity.json").read_text())
    expected_c8 = {
        "C2": (0.014, -0.055, 0.078),
        "C3": (-0.475, -0.741, -0.266),
        "C4": (-0.266, -0.418, -0.078),
        "C5": (-1.107, -1.298, -0.967),
        "C8": (-0.488, -0.605, -0.236),
    }
    expected_avail = {
        "C2": (-0.086, -0.126, -0.014, 11),
        "C3": (-0.557, -0.976, -0.331, 11),
        "C4": (-0.115, -0.298, -0.032, 11),
        "C5": (-1.107, -1.298, -0.967, 8),
        "C8": (-0.306, -0.471, -0.204, 11),
    }
    expected_cov90 = {
        "C2": (10, -0.041),
        "C3": (10, -0.547),
        "C4": (10, -0.088),
        "C5": (7, -0.479),
        "C8": (10, -0.296),
    }
    common8 = med["common_methods"]
    assert len(common8) == 8
    for ds in ELIGIBLE_COHORTS:
        row = med["datasets"][ds]
        # Independent recomputation of point medians
        c8_vals = [row["points"][m] for m in common8]
        all_vals = list(row["points"].values())
        cov90_vals = [v for m, v in row["points"].items() if row["covered_fraction"][m] >= 0.9]
        assert math.isclose(median(c8_vals), row["common_method_median"], rel_tol=1e-12)
        assert math.isclose(median(all_vals), row["matched_median"], rel_tol=1e-12)
        assert math.isclose(median(cov90_vals), row["high_coverage_median"], rel_tol=1e-12)

        exp_m, exp_lo, exp_hi = expected_c8[ds]
        assert round(row["common_method_median"], 3) == exp_m
        assert round(row["common_method_clone_ci95"][0], 3) == exp_lo
        assert round(row["common_method_clone_ci95"][1], 3) == exp_hi

        am, alo, ahi, an = expected_avail[ds]
        assert row["n_methods"] == an
        assert round(row["matched_median"], 3) == am
        assert round(row["median_clone_ci95"][0], 3) == alo
        assert round(row["median_clone_ci95"][1], 3) == ahi

        cn, cm = expected_cov90[ds]
        assert row["high_coverage_n"] == cn
        assert round(row["high_coverage_median"], 3) == cm
        assert row["leave_one_method_range"][1] < 0
    # CREST 11-method bounds
    c5_b = med["datasets"]["C5"]["all11_logical_bounds"]
    assert round(c5_b[0], 3) == -1.986 and round(c5_b[1], 3) == -0.409
    ok("Common-8, available, and >=90% medians + CIs", "all 5 eligible cohorts + CREST 11-method bounds")

    # Individual pair counts from T2.tsv and T2-beside.tsv
    t2 = load_tsv(TABLES / "T2.tsv")
    el_rows = [
        r for r in t2
        if r["dataset"] in ELIGIBLE_COHORTS
        and r["minimum"] == "min2"
        and r["entrant"] in METHOD_KEYS
        and r["row.skill"] not in ("", "—")
    ]
    assert len(el_rows) == 52, f"Expected 52 pairs, got {len(el_rows)}"
    gt0 = [r for r in el_rows if float(r["row.skill"]) > 0]
    assert len(gt0) == 14, f"Expected 14/52 > 0, got {len(gt0)}"
    ci_gt0 = []
    for r in el_rows:
        lo, hi = map(float, r["row.skill_ci95"].split(" to "))
        if lo > 0:
            ci_gt0.append((r["dataset"], r["entrant"]))
    assert len(ci_gt0) == 11, f"Expected 11/52 CI > 0, got {len(ci_gt0)}"
    counts_by_method: dict[str, int] = {}
    for _, m in ci_gt0:
        counts_by_method[m] = counts_by_method.get(m, 0) + 1
    assert counts_by_method == {"statot": 4, "wot": 2, "scrl": 2, "stemnet": 1, "palantir": 1, "pba": 1}

    # Comparison vs clone-mean constant in T2-beside.tsv
    t2b = load_tsv(REPORTED / "T2-beside.tsv")
    gt_const = []
    const_skills = {}
    ref_minus_const = {}
    centroid_lt0 = 0
    centroid_total = 0
    undir_gt0 = {}
    for r in t2b:
        ds, row_name, kind = r["dataset"], r["row"], r["kind"]
        if ds in ELIGIBLE_COHORTS and kind.startswith("entrant") and " to " in r["minus_constant_ci95"]:
            lo, _ = map(float, r["minus_constant_ci95"].split(" to "))
            if lo > 0:
                gt_const.append((ds, row_name))
        if ds in ELIGIBLE_COHORTS and row_name == "clone-mean constant":
            const_skills[ds] = float(r["skill"])
        if ds in ELIGIBLE_COHORTS and row_name == "reference trained on clones" and r["minus_constant"] not in ("", "—"):
            ref_minus_const[ds] = float(r["minus_constant"])
        if row_name == "nearest centroid" and r["skill"] not in ("", "—"):
            centroid_total += 1
            if float(r["skill"]) < 0:
                centroid_lt0 += 1
        if row_name == "undirected absorption" and r["skill"] not in ("", "—"):
            if float(r["skill"]) > 0 and ds in ELIGIBLE_COHORTS:
                undir_gt0[ds] = float(r["skill"])

    assert len(gt_const) == 6, f"Expected 6/52 CI > constant, got {len(gt_const)}: {gt_const}"
    assert set(gt_const) == {
        ("C2", "wot"), ("C4", "stemnet"), ("C4", "scrl"),
        ("C8", "palantir"), ("C8", "pba"), ("C8", "statot"),
    }
    assert round(min(const_skills.values()), 2) == -0.03
    assert round(max(const_skills.values()), 2) == 0.14
    assert round(min(ref_minus_const.values()), 2) == 0.16
    assert round(max(ref_minus_const.values()), 2) == 0.77
    assert centroid_total == 12 and centroid_lt0 == 11
    assert set(undir_gt0.keys()) == {"C2", "C4"}
    assert round(undir_gt0["C2"], 2) == 0.06 and round(undir_gt0["C4"], 2) == 0.33
    ok("Accuracy counts & reference baselines", "14/52 > 0, 11/52 CI > 0, 6/52 CI > constant, 11/12 centroid < 0")

    # T1 reference skills & C1 exclusion (full precision from confirm/scores/<ds>.json)
    t1 = {r["dataset"]: r for r in load_tsv(TABLES / "T1.tsv")}
    assert round(float(t1["C1"]["inclusion.skill"]), 3) == 0.039
    assert t1["C1"]["inclusion.condition_met"] == "no"
    ref_el = [json.loads((BENCH / "confirm/scores" / f"{ds}.json").read_text())["inclusion"]["skill"] for ds in ELIGIBLE_COHORTS]
    assert round(min(ref_el), 2) == 0.16 and round(max(ref_el), 2) == 0.74

    # LineageOT fair comparison
    lot_diffs = []
    for ds in ELIGIBLE_COHORTS:
        lf = json.loads((BENCH / "beside/round2/lineageot_fair" / f"{ds}.json").read_text())
        gap = lf["lineageot_minus_fair_reference"]
        assert gap["below_zero"] is True
        lot_diffs.append(-gap["difference"])
        if ds == "C3":
            assert lf["development"]["clones"] == 160 and lf["held_out"]["clones"] == 177
            assert round(lf["lineageot"]["skill"], 3) == -0.126
            assert round(lf["fair_reference"]["skill"], 3) == 0.141
            assert round(lf["cross_fitted_reference_frozen"]["skill"], 3) == 0.175
    assert round(min(lot_diffs), 2) == 0.20 and round(max(lot_diffs), 2) == 0.81

    # Horizons
    h2 = json.loads((BENCH / "beside/round2/horizons/C2.json").read_text())["entrants"]["moscot"]
    h4 = json.loads((BENCH / "beside/round2/horizons/C4.json").read_text())["entrants"]
    h8 = json.loads((BENCH / "beside/round2/horizons/C8.json").read_text())["entrants"]["moscot"]
    assert h2["clones"] == 457
    assert round(h2["pooled"]["skill"], 3) == -0.788 and round(h2["last_time"]["skill"], 3) == -0.748
    assert round(h2["last_minus_pooled"]["difference"], 3) == 0.040
    assert round(h2["last_minus_pooled"]["ci95"][0], 3) == 0.005
    assert round(h2["last_minus_pooled"]["ci95"][1], 3) == 0.074
    assert round(h4["moscot"]["last_time"]["skill"], 2) == -0.52
    assert round(h8["last_time"]["skill"], 2) == -0.83
    assert round(h4["pba"]["last_minus_pooled"]["difference"], 2) == 0.12

    # Output flags & native contrast
    not_prob = load_tsv(REPORTED / "S-flags-not-probabilities.tsv")
    sum_off = [r for r in not_prob if int(r["rows_sum_off_1"]) > 0]
    neg_pba = [r for r in not_prob if int(r["rows_with_value_below_0"]) > 0]
    assert len(sum_off) == 22, f"Expected 22 sum-off-1 runs, got {len(sum_off)}"
    assert len(neg_pba) == 4 and all("pba" in r["run"] for r in neg_pba)
    t3 = {(r["dataset"], r["entrant"]): r["row.skill"] for r in load_tsv(TABLES / "T3.tsv") if r["minimum"] == "min2"}
    t2_map = {(r["dataset"], r["entrant"]): r for r in t2 if r["minimum"] == "min2"}
    assert round(float(t2_map[("C4", "scrl")]["row.skill"]), 2) == 0.40
    assert round(float(t3[("C4", "scrl")]), 2) == -2.09
    assert round(float(t2_map[("C2", "fatecompass")]["row.coverage"]), 2) == 0.06
    assert round(float(t2_map[("C2", "fatecompass")]["row.skill"]), 2) == -0.09
    assert round(float(t2_map[("C2", "fatecompass")]["row.skill_covered"]), 2) == -1.41
    ok("LineageOT, horizons, native contrast & validity flags", "22 sum!=1, 4 negative PBA, C4 scRL +0.40 vs -2.09")


def verify_calibration() -> None:
    cal = json.loads((REVIEW / "calibration.json").read_text())
    tot_eval = tot_imp_orig = tot_imp_const = tot_tied = tot_worse = tot_all21 = tot_ctrl0 = tot_ctrl21 = 0
    med_gains = {}
    for ds in ELIGIBLE_COHORTS:
        d = cal["datasets"][ds]
        tot_eval += d["n_evaluated"]
        tot_imp_orig += d["gain_over_original_positive"]
        tot_imp_const += d["gain_over_constant_positive"]
        tot_tied += d["gain_over_constant_tied"]
        tot_all21 += d["positive_in_all_21"]
        med_gains[ds] = d["median_gain_over_constant"]
        for m, mv in d["methods"].items():
            if not mv.get("evaluated"):
                continue
            g = mv["raw_brier_constant"] - mv["raw_brier_calibrated"]
            if g < -1e-12:
                tot_worse += 1
            if mv["gain_over_level_only"] > 1e-12:
                tot_ctrl0 += 1
            if all(x > 1e-12 for x in mv["gain_over_level_only_by_seed"]):
                tot_ctrl21 += 1

    assert tot_eval == 52
    assert tot_imp_orig == 50
    assert (tot_imp_const, tot_tied, tot_worse) == (39, 8, 5)
    assert tot_all21 == 33
    assert tot_ctrl0 == 40
    assert tot_ctrl21 == 39
    assert round(med_gains["C5"], 5) == 0.00002
    assert round(med_gains["C2"], 4) == 0.0533
    ok("Clone-held-out calibration", "50/52 vs orig, 39/8/5 vs constant, 33 all-21, 40/39 vs control")


def verify_claim1_embedding(dec: dict) -> None:
    ww = dec["without_watermelon"]
    c1 = ww["claim1"]
    elig = c1["eligible"]
    assert len(elig) == 7
    L_vals = [c1["datasets"][d]["L"] for d in elig]
    assert round(min(L_vals), 2) == 0.60 and round(max(L_vals), 2) == 1.42
    t_res = one_sample_t(L_vals)
    assert math.isclose(t_res["mu"], c1["across"]["t_test"]["mu"], rel_tol=1e-12)
    assert math.isclose(t_res["p_greater"], c1["across"]["t_test"]["p_greater"], rel_tol=1e-12)
    assert round(t_res["mu"], 2) == 1.04
    assert round(t_res["ci95"][0], 2) == 0.77 and round(t_res["ci95"][1], 2) == 1.30
    assert round(math.exp(t_res["mu"]), 1) == 2.8
    assert round(math.exp(t_res["ci95"][0]), 1) == 2.2 and round(math.exp(t_res["ci95"][1]), 1) == 3.7

    # Holm across 3 claims
    p1 = c1["across"]["p_supported"]
    p2 = ww["claim2"]["across"]["p_supported"]  # None -> 1.0
    p3 = ww["claim3"]["verdict"]["p_supported"]
    adj = holm_stepdown([p1, 1.0 if p2 is None else p2, p3])
    assert round(p1 * 1e5, 1) == 4.0 and round(p3 * 1e5, 1) == 4.0
    assert round(adj[0] * 1e4, 1) == 1.2 and round(adj[2] * 1e4, 1) == 1.2

    # Study-level 6-source sensitivity
    src = c1["across"]["sources_test"]
    src_t = one_sample_t(src["means"])
    assert src_t["df"] == 5
    assert math.isclose(src_t["p_greater"], src["p"], rel_tol=1e-12)
    assert round(math.exp(src_t["mu"]), 2) == 2.87
    assert round(math.exp(src_t["ci95"][0]), 2) == 2.11 and round(math.exp(src_t["ci95"][1]), 2) == 3.90
    assert round(src_t["p_greater"] * 1e4, 1) == 1.6
    omits = [math.exp(mean(src["means"][:i] + src["means"][i + 1:])) for i in range(len(src["means"]))]
    assert round(min(omits), 2) == 2.67 and round(max(omits), 2) == 3.14

    # LineageSim & 3-D UMAP & 2-D PCA & 20 draws
    ls = c1["simulations"]["lineagesim"]
    assert ls["n"] == 24 and ls["seeds"] == 30 and round(ls["mean"], 2) == 1.44
    assert 2.5e-14 < ls["p"] < 4.0e-14
    f2_rows = load_tsv(BENCH / "confirm/figures/F2.provenance.tsv")
    u3_elig = [float(r["y"]) for r in f2_rows if r["series"] == "3-D UMAP" and r["item"] in elig and r["y"] not in ("", "None")]
    assert len(u3_elig) == 4 and round(min(u3_elig), 2) == 0.53 and round(max(u3_elig), 2) == 1.97

    # 2-D PCA & 20 draws from F2b.provenance.tsv and raw claim1 JSONs
    f2b = load_tsv(REPORTED / "F2b.provenance.tsv")
    pca2_L = {r["item"]: float(r["y"]) for r in f2b if r["panel"] == "a" and r["series"] == "2-D PCA (beside)" and r["kind"] == "point"}
    qual6 = [d for d in pca2_L if d != "C8"]
    assert len(qual6) == 6
    assert round(min(pca2_L[d] for d in qual6), 2) == -0.60 and round(max(pca2_L[d] for d in qual6), 2) == 0.12

    paired_diffs = {}
    for ds in ("C2", "C3", "C4", "C8", "T1", "T4", "T5"):
        u_ent = json.loads((BENCH / f"confirm/scores/{ds}.json").read_text())["claim1"]["entrants"]
        pj = json.loads((BENCH / f"beside/claim1/scores/pca2_{ds}.json").read_text())["pca2"]
        p_ent = pj["entrants"]
        common_m = [m for m in c1["datasets"][ds]["entrants"] if m in pj["decision"]["entrants"]]
        d_vals = []
        for d in range(10):
            pairs = [(u_ent[m]["ratio_per_draw"][d], p_ent[m]["ratio_per_draw"][d]) for m in common_m
                     if u_ent[m]["ratio_per_draw"][d] is not None and p_ent[m]["ratio_per_draw"][d] is not None]
            if len(pairs) == len(common_m):
                d_vals.append(median(math.log(a) for a, _ in pairs) - median(math.log(b) for _, b in pairs))
        paired_diffs[ds] = mean(d_vals)
    assert round(min(paired_diffs[d] for d in qual6), 2) == 0.67
    assert round(max(paired_diffs[d] for d in qual6), 2) == 2.52
    assert round(paired_diffs["C8"], 2) == 0.96

    more20 = {}
    more20_n = {}
    for d in ("C4", "T4", "T5"):
        mj = json.loads((BENCH / f"beside/claim1/scores/more_{d}.json").read_text())["umap2"]["decision"]
        more20[d] = mj["L"]
        more20_n[d] = mj["defined"]
    assert (round(more20["C4"], 2), round(more20["T4"], 2), round(more20["T5"], 2)) == (1.59, 1.30, 1.07)
    assert (more20_n["C4"], more20_n["T4"], more20_n["T5"]) == (11, 14, 15)

    # Perturbation budget medians across eligible 5 cohorts (T5.tsv)
    t5 = load_tsv(TABLES / "T5.tsv")
    p_meds = {}
    for src_name in ("keep 0.9 @pca", "keep 0.9 @umap2", "UMAP seeds @umap2", "root", "method seeds"):
        vals = [float(r["median"]) for r in t5 if r["entrant"] == "all" and r["source"] == src_name and r["dataset"] in ELIGIBLE_COHORTS]
        p_meds[src_name] = median(vals)
    assert round(p_meds["keep 0.9 @pca"], 2) == 0.27
    assert round(p_meds["keep 0.9 @umap2"], 2) == 0.82
    assert round(p_meds["UMAP seeds @umap2"], 2) == 0.51
    assert round(p_meds["root"], 2) == 0.75
    assert round(p_meds["method seeds"], 2) == 0.32
    ok("Claim 1 embedding stability & perturbation budget", "L=1.04 (2.8x), 6-study 2.87x [2.11-3.90], Holm 1.2e-4")


def verify_claim2_and_claim3(dec: dict) -> None:
    ww = dec["without_watermelon"]
    # Claim 2
    c2 = ww["claim2"]
    d_vals = [c2["datasets"][d]["D"] for d in c2["eligible"]]
    e_vals = [c2["datasets"][d]["E"] for d in c2["eligible"]]
    td, te = one_sample_t(d_vals), one_sample_t(e_vals)
    assert round(td["mu"], 2) == 0.37 and round(td["ci95"][0], 2) == -0.38 and round(td["ci95"][1], 2) == 1.13
    assert round(te["mu"], 2) == 0.21 and round(te["ci95"][0], 2) == -0.67 and round(te["ci95"][1], 2) == 1.10
    assert round(c2["datasets"]["C5"]["D"], 2) == 0.99 and round(c2["datasets"]["C3"]["D"], 2) == -0.16
    assert c2["across"]["simulations"]["D"]["wf"]["n"] == 7
    assert c2["across"]["simulations"]["D"]["diffusion"]["n"] == 7
    ok("Claim 2 commitment timing", "D=0.37 [-0.38, 1.13], E=0.21 [-0.67, 1.10], 7/30 sim seeds")

    # Claim 3
    c3v = ww["claim3"]["verdict"]
    eval_m = c3v["E"]
    assert len(eval_m) == 6
    wf_rb = [c3v["per_family"]["wf"][m]["mean_abs_R_B"] for m in eval_m]
    ls_rb = [c3v["per_family"]["lineagesim"][m]["mean_abs_R_B"] for m in eval_m]
    assert round(min(wf_rb), 2) == 0.46 and round(max(wf_rb), 2) == 1.84
    assert round(min(ls_rb), 2) == 0.57 and round(max(ls_rb), 2) == 1.40
    assert round(c3v["per_family"]["wf"]["stemnet"]["mean_abs_R_B"], 2) == 0.46
    assert round(c3v["per_family"]["wf"]["stemnet"]["mean_R_P"], 2) == 0.69
    states = {m: v["state"] for m, v in ww["claim3"]["check"]["states"].items()}
    assert sum(s == "bounded" for s in states.values()) == 3
    assert sum(s == "neither" for s in states.values()) == 4
    assert sum(s == "departs" for s in states.values()) == 0

    so = json.loads((BENCH / "beside/round2/state_only/state_only.json").read_text())
    wf_r = so["families"]["wf"]["references"]["reader of the truth (ridge on the base progenitors)"]
    ls_r = so["families"]["lineagesim"]["references"]["reader of the truth (ridge on the base progenitors)"]
    assert wf_r["mean_abs_R_B"] == 0.0 and round(wf_r["mean_R_P"], 2) == 0.65
    assert ls_r["mean_abs_R_B"] == 0.0 and round(ls_r["mean_R_P"], 2) == 1.56

    # Worked cytokine example (including independent constant recomputation)
    sys.path.insert(0, str(ROOT / "benchmark/beside"))
    import constant as const_mod
    import cytokine as cyto_mod

    # The medium truths are rebuilt from two public GEO files outside the repository (GSM4185644), read from the folder
    # benchmark/gate1b/structure_check.py names as DATA; the media's run folders only need to exist.
    geo = _geo_root()
    for name, digest in GEO_INPUTS.items():
        f = geo / "weinreb2020_cytokine_geo" / name
        if not f.exists():
            raise SystemExit(
                f"Missing external input {f}: download {name} from GEO accession GSM4185644 "
                f"(https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM4185644), SHA-256 {digest}, "
                "and place it there or edit DATA in benchmark/gate1b/structure_check.py."
            )
        assert hashlib.sha256(f.read_bytes()).hexdigest() == digest, f"{f} differs from the GEO file used"
    for medium in ("full_cocktail", "G-csf"):
        (BENCH / "staged/real/C2" / f"medium_{medium}").mkdir(parents=True, exist_ok=True)

    c2j = json.loads((BENCH / "beside/round2/cytokine/C2.json").read_text())
    expected_cyto = {
        "full cocktail": (292, 203, 0.158, 0.155, 0.174, -0.214, 0.603, 0.044),
        "G-csf": (211, 142, 0.540, 0.392, 0.429, 0.066, 0.665, 0.031),
    }
    for medium, exp in expected_cyto.items():
        meta = c2j["media"][medium]
        cr = meta["entrants"]["cellrank"]
        neu = cr["levels"]["Neu"]
        ctx = cyto_mod.medium_context(medium)
        pred, _, _ = const_mod.constant_shares(ctx["t"], ctx["t"])
        cscore = ctx["acc"].score(pred)
        got = (
            meta["scored_cells"], meta["scored_clones"],
            round(neu["truth"], 3), round(neu["share"], 3), round(meta["floor"]["Neu"], 3),
            round(cr["skill"], 3), round(cr["calibration_slope"], 3), round(cscore["skill"], 3),
        )
        assert got == exp, f"Cytokine {medium} mismatch: {got} vs {exp}"
    pair = c2j["block"]["entrants"]["cellrank"]["pairs"]["full cocktail | G-csf"]
    assert pair["cells"] == 21 and pair["clones"] == 12 and round(pair["slope"], 3) == 0.046
    ok("Claim 3 abundance vs propensity & cytokine worked example", "0/6 met criteria, WF/LS bounds, CellRank Neu 0.158->0.540")


def verify_scaling_and_cost() -> None:
    # 12k isolated median wall times
    t13 = load_tsv(TABLES / "T13.tsv")
    med_t = {}
    for m in METHOD_KEYS:
        runs = [r for r in t13 if r["entrant"] == m and r["cells"] == "12000" and r["alone"] == "1" and r["verdict"] == "finished"]
        el = [sum(float(p) * 60**pw for pw, p in enumerate(reversed(r["elapsed"].split(":")))) for r in runs]
        med_t[m] = median(el)
    assert round(med_t["cellrank"]) == 11 and round(med_t["pba"]) == 279

    # Larger-snapshot rank bounds
    sm = json.loads((REVIEW / "size_medians.json").read_text())
    by_key = {(r["dataset"], r["cells"]): r for r in sm["comparisons"]}
    assert round(by_key[("C3", 49116)]["larger_eight_rank_bounds"][1], 3) == -0.387
    assert round(by_key[("C3", 49116)]["upper_rank_bound_clone_u95"], 3) == -0.231
    assert round(by_key[("C5", 47893)]["larger_eight_rank_bounds"][1], 3) == -1.466
    assert round(by_key[("C5", 47893)]["upper_rank_bound_clone_u95"], 3) == -1.322
    c8 = by_key[("C8", 24885)]                      # round 6: all eight scored once PBA and StationaryOT ran on the server
    assert c8["n_paired"] == 8 and round(c8["paired_median_larger"], 3) == -0.363
    assert [round(x, 3) for x in c8["larger_eight_rank_bounds"]] == [-0.363, -0.363]
    assert round(c8["upper_rank_bound_clone_u95"], 3) == -0.155
    assert round(by_key[("C2", 49116)]["larger_eight_rank_bounds"][0], 3) == -0.102
    assert round(by_key[("C2", 49116)]["larger_eight_rank_bounds"][1], 3) == 0.050
    c2 = by_key[("C2", 65075)]
    assert c2["n_paired"] == 7 and [round(x, 3) for x in c2["larger_eight_rank_bounds"]] == [-0.002, 0.025]
    assert round(c2["upper_rank_bound_clone_u95"], 3) == 0.078

    # Individual size deltas quoted in main text
    s_sizes = {(r["dataset"], r["larger"].split("(")[1].split(" cells)")[0], r["entrant"]): r for r in load_tsv(REPORTED / "S-sizes.tsv")}
    assert round(float(s_sizes[("C2", "49,116", "cellrank")]["larger_minus_L"]), 2) == 0.11
    assert round(float(s_sizes[("C2", "49,116", "stemnet")]["larger_minus_L"]), 2) == -0.14
    assert round(float(s_sizes[("C5", "47,893", "cellrank")]["larger_minus_L"]), 2) == -2.69
    assert round(float(s_sizes[("C5", "47,893", "scrl")]["larger_minus_L"]), 2) == 1.72
    assert round(float(s_sizes[("C8", "24,885", "scrl")]["larger_minus_L"]), 2) == 0.39
    assert round(float(s_sizes[("C8", "24,885", "moscot")]["larger_minus_L"]), 2) == 0.38
    assert round(float(s_sizes[("C8", "24,885", "palantir")]["larger_minus_L"]), 2) == -0.16
    assert round(float(s_sizes[("C8", "24,885", "pba")]["larger_minus_L"]), 2) == -0.80
    quoted = {"scrl", "moscot", "palantir", "pba"}
    rest = [abs(float(r["larger_minus_L"])) for (ds, size, m), r in s_sizes.items() if (ds, size) == ("C8", "24,885") and m not in quoted]
    assert len(rest) == 7 and round(max(rest), 2) == 0.13
    assert all(r["verdict_larger"] == "finished" for (ds, size, _), r in s_sizes.items() if (ds, size) == ("C8", "24,885"))
    assert round(float(s_sizes[("C2", "65,075", "palantir")]["larger_minus_L"]), 2) == 0.54
    assert round(float(s_sizes[("C2", "65,075", "palantir")]["skill_larger"]), 2) == -0.14
    assert round(float(s_sizes[("C2", "65,075", "cellrank")]["larger_minus_L"]), 2) == 0.08
    pres = s_sizes[("C2", "65,075", "prescient")]
    assert round(float(pres["skill_L"]), 3) == -0.316
    assert round(float(pres["skill_larger"]), 3) == -0.131
    assert round(float(pres["larger_minus_L"]), 3) == 0.185
    lo, hi = map(float, pres["larger_minus_L_ci95"].split(" to "))
    assert round(lo, 3) == 0.104 and round(hi, 3) == 0.267
    ok("Cost and larger-snapshot rank bounds & deltas", "11s-279s, LSK/CREST/Cord ULs < 0, all quoted deltas exact")


def verify_round4_sensitivities() -> None:
    """Outside-snapshot outcomes, claim-1 scaling and simplex checks, LineageSim denominators, native and depth-5 medians."""
    r4 = ROOT / "manuscript_benchmark/reviews/round4_2026_12_06"
    a1 = json.loads((r4 / "a1_outside_snapshot.json").read_text())["datasets"]
    assert (a1["C8"]["a_later_end_state_cells_of_scored_clones"]["total"], a1["C8"]["a_later_end_state_cells_of_scored_clones"]["also_in_snapshot"]) == (641, 310)
    expected = {"C2": 0.023, "C3": -0.539, "C4": -0.305, "C5": -1.131, "C8": -0.523}
    for ds, med in expected.items():
        out = a1[ds]["outside_snapshot_outcome_on_retained"]
        assert round(out["common_median"], 3) == med, (ds, out["common_median"])
        assert out["invalid_draws"] == 0
        same = a1[ds]["original_outcome_on_retained"]["common_median"]
        assert abs(out["common_median"] - same) < 0.04, (ds, out["common_median"], same)
        if ds != "C2":
            assert out["common_ci95"][1] < 0, ds
    assert [round(x, 3) for x in a1["C2"]["outside_snapshot_outcome_on_retained"]["common_ci95"]] == [-0.051, 0.091]
    pooled = {ds: (a1[ds]["d_one_cell_stratum_substitution"]["frozen_outcome"]["cells"], a1[ds]["d_one_cell_stratum_substitution"]["frozen_outcome"]["of_cells"]) for ds in expected}
    assert pooled == {"C2": (758, 933), "C3": (60, 395), "C4": (300, 668), "C5": (0, 900), "C8": (25, 81)}, pooled

    a2 = json.loads((r4 / "a2_claim1.json").read_text())
    fold = a2["seven_dataset_fold"]
    assert abs(fold["rebuilt"]["fold"] - fold["frozen"]["fold"]) < 1e-12 and round(fold["frozen"]["fold"], 1) == 2.8
    assert round(fold["raw_rule"]["fold"], 1) == 2.6 and round(fold["projected_rule"]["fold"], 1) == 2.8
    runs = a2["off_simplex_runs"]
    assert (len(runs), a2["runs_scanned"]) == (173, 688)
    assert all(r["min_entry"] >= -1e-6 for r in runs)
    big = [r for r in runs if r["max_abs_sum_deviation"] > 0.034]
    assert all(r["dataset"] == "C4" and r["run"].startswith("palantir") for r in big) and len(big) <= 4
    worst = max(runs, key=lambda r: r["max_row_sum"])
    assert (worst["dataset"], worst["off_simplex_rows"], worst["finite_scored_rows"]) == ("C4", 516, 516)
    assert round(worst["min_row_sum"], 2) == 0.02 and round(worst["max_row_sum"], 1) == 21.0

    a3 = json.loads((r4 / "a3_claim3_lineagesim.json").read_text())
    ch = a3["a_lineagesim_true_change"]
    assert (round(ch["min"], 3), round(ch["max"], 3), ch["seeds"]) == (0.175, 0.300, 45)
    gen = [a3["b_lineagesim_generative_denominator"][m]["generative"] for m in a3["b_evaluable"]]
    assert all(g["fails_steadiness_cutoff"] for g in gen)
    assert (round(min(g["mean_abs_R_B"] for g in gen), 2), round(max(g["mean_abs_R_B"] for g in gen), 2)) == (0.57, 1.43)
    assert a3["c_reader_of_the_truth"]["lineagesim"]["R_B_frozen_all_zero"] and a3["c_reader_of_the_truth"]["wf"]["R_B_frozen_all_zero"]

    t2 = load_tsv(TABLES / "T2.tsv")
    t3 = load_tsv(TABLES / "T3.tsv")
    common8 = ["cellrank", "moscot", "pba", "prescient", "scrl", "statot", "stemnet", "wot"]
    native = ["cellrank", "palantir", "pba", "fatecompass", "statot", "stemnet", "scrl"]

    def skill(rows, ds, minimum):
        out = {}
        for r in rows:
            if r["dataset"] == ds and r["minimum"] == minimum:
                try:
                    out[r["entrant"]] = float(r["row.skill"])
                except ValueError:
                    pass
        return out

    nat, deep = {}, {}
    for ds in ("C2", "C3", "C4", "C5", "C8"):
        m2, n2, m5 = skill(t2, ds, "min2"), skill(t3, ds, "min2"), skill(t2, ds, "min5")
        both = [m for m in native if m in m2 and m in n2]
        nat[ds] = median(n2[m] for m in both)
        deep[ds] = median(m5[m] for m in common8)
    assert all(v < 0 for v in nat.values()) and (round(min(nat.values()), 2), round(max(nat.values()), 2)) == (-0.54, -0.24)
    assert round(deep["C2"], 3) == 0.060
    others = [deep[ds] for ds in ("C3", "C4", "C5", "C8")]
    assert all(v < 0 for v in others) and (round(min(others), 2), round(max(others), 2)) == (-1.33, -0.43)
    ok("Outside-snapshot outcomes, claim-1 raw and simplex ratios, LineageSim denominators, native and depth-5 medians",
       "C8 310/641; medians +0.023..-1.131; 2.6x/2.8x; 173/688 off simplex; |R_B| 0.57-1.43; native -0.54..-0.24")


def verify_round5_rank_settings() -> None:
    """Rank discrimination and output validity of the 52 default runs, settings ranges, scRL's subsampling change,
    moscot horizons, the recalibration control, and the cord-blood clone count."""
    r5 = ROOT / "manuscript_benchmark/reviews/round5_2026_12_06"
    a5 = json.loads((r5 / "a5_discrimination.json").read_text())
    pairs = [(ds, m, v) for ds, d in a5["datasets"].items() for m, v in d["methods"].items()]
    assert len(pairs) == 52
    neg = [v for _, _, v in pairs if v["skill"] < 0]
    assert sum(v["above_zero"] for _, _, v in pairs) == 40 and len(neg) == 38 and sum(v["above_zero"] for v in neg) == 26
    for ds, m, v in pairs:                                   # skills equal the frozen table (three significant figures)
        frozen = [float(r["row.skill"]) for r in load_tsv(TABLES / "T2.tsv")
                  if r["dataset"] == ds and r["entrant"] == m and r["minimum"] == "min2"]
        assert len(frozen) == 1 and float(f"{v['skill']:.3g}") == frozen[0], (ds, m, frozen, v["skill"])
    ref = {ds: d["reference"]["rho"] for ds, d in a5["datasets"].items()}
    assert (round(min(ref.values()), 2), round(max(ref.values()), 2)) == (0.27, 0.63)
    assert [(ds, m) for ds, m, v in pairs if v["rho"] > ref[ds]] == [("C8", "statot")]
    flat = sorted((ds, m) for ds, m, v in pairs if v["constant_row"] is not None and v["coverage"] == 1.0)
    assert flat == [("C2", "slingshot"), ("C3", "slingshot"), ("C4", "slingshot"), ("C5", "scrl"), ("C8", "slingshot")], flat
    fc = {ds: v for ds, m, v in pairs if m == "fatecompass"}
    assert (round(100 * min(v["coverage"] for v in fc.values())), round(100 * max(v["coverage"] for v in fc.values()))) == (6, 64)
    assert sorted(ds for ds, v in fc.items() if v["constant_row"] is not None) == ["C4", "C8"]
    for ds, m, v in pairs:
        row = v["constant_row"]
        if row is None:
            continue
        if m == "fatecompass":
            assert sorted(row) == [0.0] * (len(row) - 1) + [1.0], (ds, row)   # one fate for every covered cell
            continue
        assert v["rho"] == 0.0 and v["ci95"] == [0.0, 0.0], (ds, m)
        if m == "slingshot":
            assert np.allclose(row, 1 / len(row)), (ds, row)            # equal shares
        else:
            assert sorted(row) == [0.0] * (len(row) - 1) + [1.0], (ds, row)   # one fate
    off = sorted(f"{ds}/{m}" for ds, m, v in pairs if v["validity"]["rows_off_simplex"])
    assert off == ["C2/palantir", "C3/cellrank", "C3/palantir", "C4/cellrank", "C8/cellrank"], off
    assert all(v["validity"]["rows_negative"] == 0 for _, _, v in pairs)
    sums = [x for _, _, v in pairs if v["validity"]["rows_off_simplex"] for x in v["validity"]["row_sum_range"]]
    assert (round(min(sums), 3), round(max(sums), 3)) == (0.983, 1.0)
    assert max(abs(v["skill_change_projected"]) for _, _, v in pairs) < 3e-5
    assert a5["summary"]["medians_projected_sign_change"] == []
    assert (a5["datasets"]["C8"]["scored_clones"], a5["datasets"]["C8"]["scored_cells"]) == (66, 81)

    grid = [r for r in load_tsv(TABLES / "T10.tsv") if r["part"] == "range" and r["range"] not in ("", "\u2014")]
    ranges = [float(r["range"]) for r in grid]
    assert len(ranges) == 30 and max(ranges) == 2.97 and round(median(ranges), 2) == 0.28, (len(ranges), median(ranges))
    best_lsk = [float(r["high"].split(";")[1]) for r in grid if r["dataset"] == "C3"]
    assert len(best_lsk) == 11 and max(best_lsk) < 0

    s2 = [r for r in load_tsv(ROOT / "manuscript_benchmark/figures/FigS3_perturbation_embedding.provenance.tsv")
          if r["panel"] == "keep 0.9 @pca" and r["series"] == "scaled_change" and r["item"].endswith(":scrl")]
    vals = [float(r["value"]) for r in s2]
    assert len(vals) == 6 and (round(min(vals), 2), round(max(vals), 2)) == (0.67, 2.39), vals

    gains = [json.loads((BENCH / "beside/round2/horizons" / f"{ds}.json").read_text())["entrants"]["moscot"]["last_minus_pooled"]["difference"]
             for ds in ("C2", "C4", "C8")]
    assert round(max(gains), 2) == 0.10, gains

    cal = json.loads((REVIEW / "calibration.json").read_text())
    runs = [r for d in cal["datasets"].values() for r in d["methods"].values() if r.get("evaluated")]
    assert len(runs) == 52
    assert sum(r["gain_over_level_only"] > 1e-12 for r in runs) == 40
    assert sum(all(x > 1e-12 for x in r["gain_over_level_only_by_seed"]) for r in runs) == 39
    ok("Rank discrimination, output validity, settings ranges, scRL subsampling, moscot horizons, calibration control",
       "rho>0 in 40/52, 26 of 38 negative; reference 0.27-0.63; 5 runs off simplex; settings 0.28/2.97; scRL 0.67-2.39")


R6 = ROOT / "manuscript_benchmark/reviews/round6_2026_12_06"
SERVER_RUNS = BENCH / "l20-local/return/clean_a1/extracted/results/benchmark/beside/truesize/runs"


def _elapsed_s(text: str) -> float:
    return sum(float(p) * 60**pw for pw, p in enumerate(reversed(text.split(":"))))


def verify_round6_server_cost() -> None:
    """A1: the server runs behind full cytokine and full cord blood, and the workstation limits on ~48,000 cells."""
    runs = {p.parent.relative_to(SERVER_RUNS).as_posix(): json.loads(p.read_text()) for p in SERVER_RUNS.glob("C*/*/run_status.json")}
    assert len(runs) == 10 and not any("memory" in r["verdict"] or "OOM" in r["verdict"] for r in runs.values())
    pba = runs["C2/pba"]
    assert pba["verdict"] == "exceeded 20952 s (the time limit)" and pba["scope_memory_peak"] == "157.1G"
    assert round(_elapsed_s(pba["elapsed"]) / 3600, 1) == 5.8 and round(20952 / 3600, 1) == 5.8
    assert runs["C2/slingshot"]["verdict"] == "exceeded 30 minutes"
    assert runs["C2/statot"]["verdict"] == "finished" and runs["C2/statot"]["scope_memory_peak"] == "157.9G"
    assert runs["C2/moscot"]["verdict"] == "finished" and round(_elapsed_s(runs["C2/moscot"]["elapsed"]) / 60) == 81
    assert runs["C8/pba"]["verdict"] == "finished" and round(_elapsed_s(runs["C8/pba"]["elapsed"]) / 60) == 22 and runs["C8/pba"]["scope_memory_peak"] == "44.5G"
    assert runs["C8/statot"]["verdict"] == "finished" and round(_elapsed_s(runs["C8/statot"]["elapsed"]) / 60, 1) == 1.4 and runs["C8/statot"]["scope_memory_peak"] == "23.3G"
    assert all(r["threads"] == 8 and r["alone"] == 1 for r in runs.values())
    laptop_moscot = json.loads((BENCH / "beside/truesize/runs/C2/moscot/run_status.json").read_text())
    assert laptop_moscot["verdict"] == "exceeded 30 minutes" and laptop_moscot["alone"] == 1
    box = {(r["dataset"], r["entrant"]) for r in load_tsv(REPORTED / "S-sizes.tsv") if r["machine"] == "box"}
    assert box == {("C2", m) for m in ("pba", "statot", "slingshot", "moscot", "wot")} | {("C8", "pba"), ("C8", "statot")}, box

    t13 = [r for r in load_tsv(TABLES / "T13.tsv") if r["dataset"] in ("C2", "C3", "C5") and r["part"] == "at 49,116 cells"]
    verdict = {(r["dataset"], r["run"]): r["verdict"] for r in t13}
    for ds in ("C2", "C3", "C5"):
        assert verdict[(ds, "pba")].startswith("killed by the memory limit") and verdict[(ds, "statot")].startswith("killed by the memory limit")
        assert verdict[(ds, "slingshot")] == "exceeded 30 minutes" and verdict[(ds, "cellrank")] == "failed (exit 1)"
    assert [ds for ds in ("C2", "C3", "C5") if verdict[(ds, "stemnet")] != "finished"] == ["C3"]
    assert {int(r["cells"]) for r in t13} == {47893, 49116}
    ok("Round 6 server runs and workstation limits (A1)",
       "PBA 20,952 s / 157.1G, no OOM; StOT 157.9G; moscot 81 min; cord blood PBA 22 min 44.5G, StOT 1.4 min 23.3G; C8 PBA -0.80; C2 65k 7/8 [-0.002, +0.025], u95 +0.078; C8 8/8 -0.363, u95 -0.155")


def verify_round6_redraws() -> None:
    """A2: five 12,000-cell draws; a6_redraws.json recomputed from the redraw scores and the frozen panel."""
    sys.path.insert(0, str(R6))
    import a6_redraws
    fresh = a6_redraws.main()
    stored = json.loads((R6 / "a6_redraws.json").read_text())
    assert json.dumps(fresh, sort_keys=True) == json.dumps(stored, sort_keys=True), "a6_redraws.json is stale"
    below = {ds: c["draws_below_zero"] for ds, c in stored["cohorts"].items()}
    assert {ds: b["common_eight"] for ds, b in below.items()} == {"C2": 2, "C3": 5, "C4": 4, "C5": 5, "C8": 5}
    assert sum(b["all_available"] for b in below.values()) == 25
    c2 = [stored["cohorts"]["C2"]["draws"][k]["common_eight"]["median"] for k in "01234"]
    assert (round(min(c2), 3), round(max(c2), 3)) == (-0.064, 0.019)
    d2 = stored["cohorts"]["C4"]["draws"]["2"]["common_eight"]
    assert d2["missing"] == ["cellrank"] and round(d2["rank_bounds"][1], 3) == 0.023
    rerun = stored["rerun_of_draw0"]
    assert (rerun["compared"], rerun["within_0_01"]) == (51, 38)
    top = rerun["largest"][0]
    assert (top["dataset"], top["method"], round(top["change"], 2)) == ("C8", "scrl", 0.28)
    assert [(d["dataset"], d["method"]) for d in rerun["no_estimate_on_server"]] == [("C5", "cellrank")]

    red = json.loads((BENCH / "beside/redraws/scores.json").read_text())
    flagged, pairs = [], 0
    for ds, c in red["cohorts"].items():
        for m in c["by_seed"]["0"]["entrants"]:
            vals = [c["by_seed"][k]["entrants"].get(m, {}).get("skill") for k in "01234"]
            vals = [v for v in vals if v is not None]
            se0 = c["by_seed"]["0"]["entrants"][m].get("se_boot_ddof1")
            if c["by_seed"]["0"]["entrants"][m].get("skill") is None or se0 is None or len(vals) < 2:
                continue
            pairs += 1
            if np.std(vals, ddof=1) > se0:
                flagged.append((ds, m, float(np.std(vals, ddof=1))))
    assert (len(flagged), pairs) == (20, 51), (len(flagged), pairs)
    assert sorted((d["cohort"], d["entrant"]) for d in red["draw_sensitive_pairs"]) == sorted((ds, m) for ds, m, _ in flagged)
    sd = {(ds, m): v for ds, m, v in flagged}
    assert round(sd[("C3", "palantir")], 2) == 1.32 and round(sd[("C5", "scrl")], 2) == 0.80
    assert max(sd.values()) == sd[("C3", "palantir")]
    ok("Round 6 redrawn snapshots (A2)",
       "a6 recomputed; all-available below zero 25/25; common eight 2/5/4/5/5; draw-sensitive 20/51 (Palantir LSK 1.32, scRL CREST 0.80); rerun 38/51 within 0.01")


def verify_round6_transfer() -> None:
    """A3: recalibration carried between cohorts, and the held-out-quarter check on analysed clones."""
    tr = json.loads((BENCH / "beside/calibration_transfer/calibration_transfer.json").read_text())
    groups = {"primary_haematopoiesis": tr["primary_pairs"], "secondary_cross_system": tr["secondary_pairs"]}
    counts = {}
    for key, pairs in groups.items():
        used = [(p["target"], m) for p in pairs.values() for m in p["methods"].values() if m["evaluated"]]
        for _, m in used:                      # the stored flags follow the rule fixed in PLAN.md: interval above zero
            assert m["gain_vs_abundance"]["helps"] == (m["gain_vs_abundance"]["ci95"][0] > 0)
            assert m["gain_vs_raw"]["helps"] == (m["gain_vs_raw"]["ci95"][0] > 0)
            assert m["oof_upper_ref_vs_abundance"]["helps"] == (m["oof_upper_ref_vs_abundance"]["ci95"][0] > 0)
        counts[key] = (len(used), sum(m["gain_vs_abundance"]["helps"] for _, m in used), sum(m["gain_vs_raw"]["helps"] for _, m in used),
                       sum(m["oof_upper_ref_vs_abundance"]["helps"] for _, m in used))
        s = tr["summary"][key]
        assert counts[key][:3] == (s["method_pair_cells"], s["helps_vs_abundance"], s["helps_vs_raw"])
    assert counts == {"primary_haematopoiesis": (66, 24, 48, 28), "secondary_cross_system": (57, 22, 41, 27)}, counts
    into = {k: p["n_helps_vs_abundance"] for k, p in tr["primary_pairs"].items()}
    assert (into["C3->C2"], into["C8->C2"], into["C2->C3"], into["C8->C3"]) == (8, 8, 0, 2)
    assert all(p["n_evaluated"] == 11 for p in tr["primary_pairs"].values())
    assert "reserved" in (BENCH / "beside/calibration_transfer/PLAN.md").read_text()

    held = json.loads((BENCH / "beside/reserved_test_selftest/selftest_result.json").read_text())
    assert held["reserved_clones_read"] is False and held["mode"] == "OPEN_CLONES_ONLY_SELF_TEST"
    rows = [r for r in held["pairs"] if r["evaluated"]]
    assert len(rows) == 52 and sum(r["ci_above_zero"] for r in rows) == 14
    assert all(r["ci_above_zero"] == (r["ci95_over_constant"][0] > 0) for r in rows)
    holm = holm_stepdown([r["p_one_sided"] for r in rows])
    assert sum(p < 0.05 for p in holm) == 7 == sum(r["holm_confirmed"] for r in rows)
    ok("Round 6 recalibration carried between cohorts and held-out quarter (A3)",
       "66 pairs: 24 beat abundance, 48 beat raw, 28 target-fitted; into iEP/CREST 22 and 41 of 57; held-out quarter 14/52, Holm 7; reserved clones unread")


def verify_round6_depth_gate() -> None:
    """A4: deeper later sampling in simulation; the real-data step stayed closed."""
    g = json.loads((BENCH / "beside/timing_depth/gate_scores.json").read_text())
    assert g["any_depth_passed"] is False and g["passing_depths_any"] == [] and g["smallest_passing_depth"] is None
    cells = g["cells"]
    assert len(cells) == 12 and sorted({c["later_scale"] for c in cells}) == [1.0, 4.0, 8.0]
    early = [c["tertile_equal_clones"]["earliest"] for c in cells]
    assert all(e["mean"] < 0 for e in early) and (round(min(e["mean"] for e in early), 3), round(max(e["mean"] for e in early), 3)) == (-0.111, -0.004)
    assert max(e["gt0_seeds_mean"] for e in early) <= 1.0
    assert max(c["readable_share"] for c in cells) <= 0.029 and not any(c["passes_gate"] for c in cells)
    plan = (BENCH / "beside/timing_depth/PLAN.md").read_text()
    assert "at least 16 of 20 seeds" in plan and "At least 80%" in plan and "STOP before Step 2" in plan
    assert not [p.name for p in (BENCH / "beside/timing_depth").rglob("*") if "real" in p.name.lower()]
    ok("Round 6 deeper-sampling simulations (A4)",
       "12 settings, earliest third -0.111..-0.004, at most 1/20 seeds, readable <= 2.9%; no depth passed; no real-data output")


def verify_round6_text() -> None:
    """The round-6 sentences in main.tex quote the verified values, and the untested-transfer wording is gone."""
    tex = (ROOT / "manuscript_benchmark/latex/main.tex").read_text()
    assert "untested" not in tex
    for phrase in ("in 24 of 66", "in 48 of 66 method--transfer combinations", "beat the target's abundance in 24, against 28",
                   "41 of 57 combinations and beat abundance in 22", "(8 of 11 methods from either source)", "LSK (0 and 2)",
                   "in 14 of the 52 pairs (7 after Holm adjustment", "in 20 of 51 method--cohort pairs", "1.32 for Palantir on LSK",
                   "0.80 for scRL on CREST", "within 0.01 in 38 of the 51 pairs", "all 25 cohort draws", "reach $+0.023$",
                   "($-0.064$ to $+0.019$", "$-0.231$, $-1.322$ and $-0.155$", "($-0.002$ to $+0.025$; upper limit $+0.078$)",
                   "($-0.111$ to $-0.004$)", "at most 2.9\\%", "(16 of 20 seeds and 80\\% readable)",
                   "22 and 1.4 minutes; peaks of 44.5 and 23.3~GiB", "in 81 minutes", "peak of 158~GiB", "5.8-hour limit (peak 157~GiB)",
                   "$>$5.8h", "Supplementary Tables~S1--S3"):
        assert phrase in tex, phrase
    ok("Round 6 manuscript sentences", "every quoted round-6 value present; no 'untested' wording left")


def verify_review_answers() -> None:
    """Values added on 7 December 2026 in answer to the simulated review: the pooled noise correction, CellRank's
    pseudotime perturbation, the time-series methods run beside claim 3, and the labelling of the panels."""
    common = {"cellrank", "pba", "statot", "stemnet", "scrl", "moscot", "wot", "prescient"}
    changes, med_all, med_c8 = [], [], []
    for ds in ELIGIBLE_COHORTS:
        ent = json.loads((BENCH / f"confirm/scores/{ds}.json").read_text())["min2"]["entrants"]
        rows = [(m, v["row"]["skill"], v["row"]["skill_pooled_correction"]) for m, v in ent.items()
                if isinstance(v, dict) and v.get("row") and v["row"].get("skill") is not None
                and v["row"].get("skill_pooled_correction") is not None]
        changes += [abs(b - a) for _, a, b in rows]
        med_all.append(abs(median(b for _, _, b in rows) - median(a for _, a, _ in rows)))
        c8 = [r for r in rows if r[0] in common]
        assert len(c8) == 8, (ds, len(c8))
        med_c8.append(abs(median(b for _, _, b in c8) - median(a for _, a, _ in c8)))
    assert len(changes) == 52 and max(changes) < 0.02 and max(med_all + med_c8) < 0.005, (len(changes), max(changes))
    t5 = load_tsv(TABLES / "T5.tsv")
    pt = [float(r["value"]) for r in t5 if r["entrant"] == "cellrank" and r["source"] == "pseudotime_palantir"
          and r["dataset"] in ELIGIBLE_COHORTS]
    assert len(pt) == 5 and round(median(pt), 2) == 0.86, pt
    beside = json.loads((BENCH / "confirm/decision.json").read_text())["without_watermelon"]["beside"]["claim3_time_tier"]
    assert round(beside["wf"]["entrants"]["wot"]["mean_abs_R_B"], 2) == 0.98
    assert round(beside["lineagesim"]["entrants"]["wot"]["mean_abs_R_B"], 2) == 1.05
    assert round(beside["lineagesim"]["entrants"]["moscot"]["mean_abs_R_B"], 2) == 0.59
    assert beside["wf"]["entrants"]["moscot"]["evaluable"] is False and beside["wf"]["entrants"]["moscot"]["seeds"] == 10
    tex = (ROOT / "manuscript_benchmark/latex/main.tex").read_text()
    for phrase in ("no method's skill on the five eligible cohorts by more than 0.02 and no cohort median by more than 0.005",
                   "CellRank's was 0.86 when Palantir's pseudotime replaced the diffusion pseudotime",
                   "Waddington-OT mean $|R_B|$ 0.98 in Wright--Fisher and 1.05 in LineageSim; moscot 0.59 in LineageSim",
                   "Across the eight methods scored in all five (a post hoc panel)",
                   "(the common-eight panel, defined post hoc to compare a fixed method set across cohorts)",
                   "ran with uniform or zero growth", "rather than CellRank's velocity, CytoTRACE or real-time kernels"):
        assert phrase in tex, phrase
    ok("Review answers (7 Dec)", f"pooled correction: 52 skills, max change {max(changes):.4f}, medians <= {max(med_all + med_c8):.4f}; "
       f"CellRank pseudotime median {median(pt):.3f}; beside claim 3 WOT 0.98/1.05, moscot LS 0.59 (WF not evaluable)")


R7 = BENCH / "beside/round7"


def verify_round7_post_hoc() -> None:
    """Round 7: post hoc runs with longer limits, the iEP snapshot, growth rates and kernels, VIA, and the
    absent-value register; protocol values are untouched and every quoted post hoc number is recomputed here."""
    runs = {}
    for part in ("timeouts_8h", "memory_200g"):
        runs.update(json.loads((R7 / "fills" / part / "analysis.json").read_text())["runs"])
    fig = ROOT / "manuscript_benchmark/figures"
    tex = (ROOT / "manuscript_benchmark/latex/main.tex").read_text()
    supp = (ROOT / "manuscript_benchmark/SUPPLEMENT.md").read_text()

    def hours(e: str) -> float:
        return _elapsed_s(e) / 3600

    # Slingshot: five larger snapshots finished under 8 hours; scGESTALT stopped at 8 hours; identical shares
    sl = [runs[k] for k in ("C2_49116_slingshot", "C2_65075_slingshot", "C3_49116_slingshot", "C4_49116_slingshot", "C5_47893_slingshot")]
    assert all(r["status"] == "filled" and r["skill_larger"] is not None for r in sl)
    assert round(max(hours(r["elapsed"]) for r in sl), 1) == 5.9
    b6 = runs["B6_12000_slingshot"]
    assert b6["status"].startswith("still empty") and b6["verdict"] == "slingshot: exceeded 28800 s (the time limit)" and b6["elapsed"] == "8:00:00"
    c5 = runs["C5_12000_slingshot"]
    assert (round(c5["skill"], 3), round(c5["skill_ci95"][0], 3), round(c5["skill_ci95"][1], 3)) == (-0.146, -0.192, -0.104)
    assert c5["skill"] == runs["C5_47893_slingshot"]["skill_larger"]
    assert runs["C3_49116_slingshot"]["skill_larger"] == runs["C3_49116_slingshot"]["skill_L"]
    assert runs["C4_49116_slingshot"]["skill_larger"] == runs["C4_49116_slingshot"]["skill_L"]
    assert (round(runs["B6_12000_stemnet"]["skill"], 2), round(runs["C3_49116_stemnet"]["skill_larger"], 3)) == (-2.16, -0.188)

    # StationaryOT finished on all six ~49,000-cell snapshots; PBA failed (signal 11) on all six it ran on
    stot = {k: r for k, r in runs.items() if k.endswith("_statot") and r.get("elapsed")}
    assert len(stot) == 6 and all(r["verdict"] == "finished" for r in stot.values())
    assert round(max(_elapsed_s(r["elapsed"]) for r in stot.values()) / 60) == 35
    assert round(max(float(r["scope_memory_peak"].rstrip("G")) for r in stot.values())) == 90
    assert round(runs["C4_49116_statot"]["skill_larger"], 3) == 0.129 and runs["C4_49116_statot"]["coverage_larger"] == 1.0
    pba = {k: r for k, r in runs.items() if k.endswith("_pba") and r.get("elapsed")}
    assert len(pba) == 6 and not any(r["status"] == "filled" for r in pba.values())
    for k in pba:
        assert "compute_Linv.py exit -11" in (R7 / "fills/memory_200g/runs" / k / "pba/run.log").read_text(), k
    peaks = [float(r["scope_memory_peak"].rstrip("G")) for r in pba.values()]
    assert (round(min(peaks)), round(max(peaks))) == (86, 158)
    assert (min(int(k.split("_")[1]) for k in pba), max(int(k.split("_")[1]) for k in pba)) == (47893, 65075)
    assert runs["C4_49116_pba"]["verdict"] == "not started" and runs["C4_49116_slingshot"]["status"] == "filled"

    # Common-eight medians with the fills (Note 2, Fig. 3b): recomputed from the size records and the fills
    sm = json.loads((REVIEW / "size_medians.json").read_text())
    common = ("cellrank", "moscot", "pba", "prescient", "scrl", "statot", "stemnet", "wot")
    pts = {}
    for c in sm["comparisons"]:
        ent = json.loads((ROOT / c["source"]).read_text())["entrants"]
        pts[(c["dataset"], c["cells"])] = {m: ent[m]["skill_larger"] for m in c["paired_methods"]}
    for k, r in runs.items():
        ds, size, m = k.split("_", 2)
        if ds in ELIGIBLE_COHORTS and m in common and size.isdigit() and size != "12000" and r["status"] == "filled":
            pts.setdefault((ds, int(size)), {})[m] = r["skill_larger"]
    want = {("C2", 49116): (7, 0.024, -0.031, 0.050), ("C3", 49116): (7, -0.551, -0.651, -0.518),
            ("C4", 49116): (7, -0.054, -0.102, 0.038), ("C5", 47893): (7, -1.673, -1.745, -1.466)}
    prov = {r["item"]: r for r in load_tsv(fig / "Fig3_scaling_calibration.provenance.tsv") if r["series"] == "rank_bounds_8_post_hoc"}
    for key, (n, med, lo, hi) in want.items():
        v = list(pts[key].values())
        b = [median(v + [t] * (8 - len(v))) for t in (-math.inf, math.inf)]
        assert (len(v), round(median(v), 3), round(b[0], 3), round(b[1], 3)) == (n, med, lo, hi), (key, len(v), median(v), b)
        p_lo, p_hi = (float(x) for x in prov[f"{key[0]}_{key[1]}"]["value"].strip("[]").split(", "))
        assert math.isclose(p_lo, b[0]) and math.isclose(p_hi, b[1]), key
    assert want[("C3", 49116)][3] < 0 and want[("C5", 47893)][3] < 0     # upper bounds stay below zero with the fills
    iep = [k for k, r in runs.items() if k.startswith("C4_49116_") and r["status"] == "filled"]
    assert len(iep) == 10

    # Growth rates, kernels and VIA (Supplementary Fig. S5, Note 2)
    g = json.loads((R7 / "growth/analysis.json").read_text())
    assert g["post_hoc_outside_protocol"] and len(g["rescue_summary"]) == 6 and not any(r["primary"] for r in g["rescue_summary"])
    assert all(r["variant_ci95"][0] > 0 and r["default_ci95"][0] <= 0 for r in g["rescue_summary"])
    c2 = g["cohorts"]["C2"]
    assert (round(c2["all_available_default"]["median"], 3), round(c2["variants"]["cellrank_cytotrace_knn15"]["panel_median_if_replaced"]["median"], 3)) == (-0.086, 0.004)
    assert [p["item"] for p in g["pending_items"]] == ["cellrank_cytotrace_cellmapper"] and [p["item"] for p in g["not_run_items"]] == ["cellrank_velocity_kernel"]
    via = json.loads((R7 / "via/analysis.json").read_text())
    assert via["post_hoc_outside_protocol"] and via["core_packages"]["pyVIA"] == "0.2.4" and via["core_packages"]["scipy"].startswith("1.12")
    v15 = {ds: c["variants"]["via"]["skill"] for ds, c in via["cohorts"].items()}
    assert {ds: (None if v is None else round(v, 3)) for ds, v in v15.items()} == {"C2": -0.821, "C3": None, "C4": 0.198, "C5": None, "C8": -1.394}
    assert all(via["cohorts"][ds]["variants"][k]["settings"]["fate_cluster_collisions"]
               for ds, k in (("C3", "via"), ("C5", "via"), ("C5", "via_knn30")))
    assert [ds for ds, c in via["cohorts"].items() if (c["variants"]["via"].get("skill_ci95") or [None])[0] is not None
            and c["variants"]["via"]["skill_ci95"][0] > 0] == ["C4"]          # VIA: an interval above zero only on iEP
    for ds, c in g["cohorts"].items():                                        # primary growth/real-time settings: no rescue
        for k, x in c["variants"].items():
            ci, dci = x.get("skill_ci95"), (c["defaults"].get(x.get("base_method")) or {}).get("skill_ci95")
            if x.get("primary") and ci and ci[0] is not None and ci[0] > 0:
                assert dci and dci[0] > 0, (ds, k)
    assert via["cohorts"]["C3"]["variants"]["via"]["settings"]["knn"] == 15 and via["cohorts"]["C3"]["variants"]["via_knn30"]["settings"]["knn"] == 30

    # Absent-value register: 102 figure positions + 20 tier-2 cells of Table 1 (Supplementary Table S2)
    reg = load_tsv(fig / "absent_values.tsv")
    assert len(reg) == 102 and len(reg) + 4 * 5 == 122
    assert tex.count(r"& --- & --- & --- & --- & --- &") == 4
    assert {r["position"]: r["cause"] for r in reg if r["figure"] == "Fig. 3" and r["position"].startswith("C4_")} == \
        {"C4_49,116:pba": "not run"}
    assert [r["cause"] for r in reg if r["figure"] == "Fig. 2" and r["position"] == "B6:slingshot"] == ["time limit"]

    # The quoted sentences
    for phrase in ("Slingshot finished on cytokine, LSK, iEP and CREST at 47,893 to 65,075 cells in at most 5.9 hours",
                   "StationaryOT on all six snapshots of about 49,000 cells that it ran on in at most 35 minutes (peaks up to 90~GiB)",
                   "PBA stopped with a segmentation fault on all six snapshots of 47,893 to 65,075 cells that it ran on (peaks 86 to 158~GiB",
                   "a 49,116-cell iEP snapshot", "$>$8~h, stopped at 30 minutes and at a post hoc 8-hour limit",
                   "VIA (with scipy 1.12) on iEP", "yielded an interval above zero where the default had none, except in exploratory settings", "(Supplementary Fig.~S5; Supplementary Note~2)",
                   "ran with uniform or zero growth", "rather than CellRank's velocity, CytoTRACE or real-time kernels"):
        assert phrase in tex, phrase
    for phrase in ("(−0.146 [−0.192, −0.104])", "from −0.086 to +0.004", "cytokine −0.821, iEP +0.198, cord blood −1.394",
                   "cytokine at 49,116 cells +0.024 (7 of 8; bounds −0.031 to +0.050)", "CREST at 47,893 cells −1.673 (7 of 8; bounds −1.745 to −1.466)",
                   "| All causes |", "(PBA not run)", "same shares at both sizes on LSK, iEP and CREST", "in 14 of 52 pairs (7 after Holm adjustment)"):
        assert phrase in supp, phrase
    dec = json.loads((BENCH / "confirm/decision.json").read_text())
    assert hashlib.sha256((BENCH / "confirm/decision.json").read_bytes()).hexdigest() == FROZEN_DECISION_SHA256 and dec
    ok("Round 7 post hoc runs, iEP snapshot, growth/kernels/VIA and absent-value register",
       "Slingshot 5/5 larger <= 5.9 h, scGESTALT stopped at 8 h; StOT 6/6 <= 35 min, <= 90 GiB; PBA 6/6 signal 11, 86-158 GiB; "
       "post hoc medians C2 +0.024, C3 -0.551, C4 -0.054, C5 -1.673 (7/8); 6 exploratory rescues, cytokine -0.086 -> +0.004; "
       "VIA -0.821/+0.198/-1.394; register 102 + 20 = 122")


def verify_round8_cytotrace() -> None:
    """Round 8: CellRank's CytoTRACE kernel by its documented CellMapper path, beside the panels."""
    tex = (ROOT / "manuscript_benchmark/latex/main.tex").read_text()
    supp = (ROOT / "manuscript_benchmark/SUPPLEMENT.md").read_text()
    rec = json.loads((BENCH / "beside/round8/cytotrace_doc/analysis.json").read_text())
    g = json.loads((BENCH / "beside/round7/growth/analysis.json").read_text())
    assert rec["post_hoc_outside_protocol"] and rec["variant"] == "cellrank_cytotrace_cellmapper"
    co = rec["cohorts"]
    assert set(co) == {"C2", "C3", "C4", "C5", "C8"} and all(r["verdict"] == "finished" for r in co.values())
    for d, r in co.items():
        assert abs(r["default"]["skill"] - g["cohorts"][d]["defaults"]["cellrank"]["skill"]) < 1e-12, d
        assert r["settings"]["imputation"].startswith("CellMapper(adata).map(layer_key='X', use_rep='X_pca')"), d
        assert r["settings"]["layer"] == "imputed", d
    assert [d for d, r in co.items() if r["rescues"]] == ["C2", "C4"]
    assert all(r["ci95"][0] > 0 for d, r in co.items() if d in ("C2", "C4"))
    assert all(r["default"]["ci95"][0] <= 0 for d, r in co.items() if d in ("C2", "C4"))
    vals = {d: (round(co[d]["skill"], 3), round(co[d]["ci95"][0], 3), round(co[d]["ci95"][1], 3)) for d in ("C2", "C4")}
    assert vals == {"C2": (0.092, 0.035, 0.147), "C4": (0.303, 0.184, 0.415)}, vals
    assert round(co["C2"]["panel_median_if_replaced"]["median"], 3) == 0.004
    assert ("in a post hoc check using its documented CytoTRACE kernel, CellRank scored $+0.092$ on cytokine and $+0.303$ on iEP, "
            "each with an interval above zero, shifting the cytokine all-available median to $+0.004$") in tex
    assert "CellRank's documented CytoTRACE kernel did on cytokine and iEP, VIA (with scipy 1.12) on iEP, and CoSpar (without clonal labels) on cytokine only" in tex
    for phrase in ("The documented CytoTRACE kernel did, on cytokine (+0.092, interval +0.035 to +0.147) and iEP (+0.303, interval +0.184 to +0.415)",
                   "with the documented CytoTRACE kernel in CellRank's place the cytokine all-available median would move from −0.086 to +0.004",
                   "imputed with CellMapper 0.3.0", "CytoTRACE kernel by the documented path"):
        assert phrase in supp, phrase
    ok("Round 8 CellRank CytoTRACE kernel, documented path",
       "5/5 finished; rescues cytokine +0.092 [+0.035, +0.147] and iEP +0.303 [+0.184, +0.415]; defaults rebuilt; "
       "cytokine all-available median -0.086 -> +0.004")


R8 = BENCH / "beside/round8"


def verify_round8_review() -> None:
    """Round 8 review answers (post hoc, stored outputs only): the target scored as fate presence and damped counts, the
    cap's make-up and the time-series methods at full size, recalibration weights and a temperature-and-bias fit, claim
    2's reference in the stored timing simulation, the draw-0 causes, and the moved and new sentences."""
    tex = (ROOT / "manuscript_benchmark/latex/main.tex").read_text()
    supp = (ROOT / "manuscript_benchmark/SUPPLEMENT.md").read_text()

    # Estimand: medians and counts recomputed from the per-method records
    est = json.loads((R8 / "estimand_presence/analysis.json").read_text())
    assert est["post_hoc_outside_protocol"] and est["reserved_clones_read"] is False
    co = {r["dataset"]: r for r in est["cohorts"]}
    assert sum(r["frozen_skills_checked"] for r in co.values()) == 52 and set(co) == set(ELIGIBLE_COHORTS)
    common = ("cellrank", "pba", "statot", "stemnet", "scrl", "moscot", "wot", "prescient")
    for ds, r in co.items():
        for t, b in r["truths"].items():
            pts = [m["skill"] for k, m in b["methods"].items() if k in common]
            if len(pts) == 8:
                assert abs(median(pts) - b["median_common_eight"]["median"]) < 1e-12, (ds, t)
            assert abs(median(m["skill"] for m in b["methods"].values()) - b["median_all_available"]["median"]) < 1e-12
            assert b["median_all_available"]["median"] < 0, (ds, t)
            for m in b["methods"].values():
                assert m["above_zero"] == (m["ci95"][0] > 0)
    for t in ("T1", "T2", "T3"):
        below = [ds for ds in ELIGIBLE_COHORTS if co[ds]["truths"][t]["median_common_eight"]["below_zero"]]
        assert below == ["C3", "C4", "C5", "C8"], (t, below)
        c2 = co["C2"]["truths"][t]["median_common_eight"]
        assert c2["ci95"][0] < 0 < c2["ci95"][1], t
    assert [sum(m["above_zero"] for r in co.values() for m in r["truths"][t]["methods"].values())
            for t in ("T0", "T1", "T2", "T3")] == [11, 10, 7, 9]
    assert all(sum(m["minus_constant"]["above_zero"] for r in co.values() for m in r["truths"][t]["methods"].values()) == 6
               for t in ("T1", "T2", "T3"))
    au = [a for r in co.values() for k, a in r["presence_auroc"].items() if k in METHOD_KEYS and a]
    assert len(au) == 52 and sum(a["ci95"][0] > 0.5 for a in au) == 40

    # Cap make-up, recomputed from the manifests; full-size changes recounted from the size records
    loaders = {r["id"]: r for r in json.loads((BENCH / "confirm/check_loaders_12000.json").read_text())}
    f_sc, f_early = [], []
    for ds in ELIGIBLE_COHORTS:
        man = json.loads((BENCH / f"confirm/inputs/{ds}_12000/manifest.json").read_text())
        sh = man["scored_share_of_time_point"]
        f_sc.append(sh["after"] / sh["before"])
        full = loaders[ds]["checks"]["cells per time point"]["loader"]
        early = [str(float(d)) for d in man["early_days"]]
        e_snap = sum(man["cells_by_day"].get(d, 0) for d in early) / sum(man["cells_by_day"].values())
        f_early.append(e_snap / (sum(full.get(d, 0) for d in early) / sum(full.values())))
    assert (round(min(f_sc), 1), round(max(f_sc), 1)) == (2.0, 17.5) and (round(min(f_early), 2), round(max(f_early), 2)) == (1.02, 1.34)
    cap = json.loads((R8 / "cap_composition/analysis.json").read_text())
    assert round(max(cap["summary"]["max_end_share_change"].values()), 3) == 0.024
    ts = ("moscot", "wot", "prescient")
    snap_m = ("cellrank", "palantir", "pba", "fatecompass", "statot", "stemnet", "slingshot", "scrl")
    tally = {"ts": [0, 0, 0], "sn": [0, 0, 0]}
    biggest = []
    for src in ("beside/truesize/scores/C2.json", "beside/sizes/C5.json", "beside/truesize/scores/C8.json"):
        for m, r in json.loads((BENCH / src).read_text())["entrants"].items():
            lm = r.get("larger_minus_L")
            if not lm:
                continue
            k = "ts" if m in ts else "sn" if m in snap_m else None
            tally[k][0] += 1
            tally[k][1] += lm["above_zero"]
            tally[k][2] += lm["below_zero"]
    for src in ("beside/sizes/C2.json", "beside/sizes/C3.json", "beside/sizes/C5.json", "beside/truesize/scores/C2.json",
                "beside/truesize/scores/C8.json"):
        biggest += [(abs(r["larger_minus_L"]["difference"]), src, m) for m, r in json.loads((BENCH / src).read_text())["entrants"].items()
                    if r.get("larger_minus_L")]
    fills = json.loads((BENCH / "beside/round7/fills/memory_200g/analysis.json").read_text())["runs"]
    biggest += [(abs(r["larger_minus_L"]["difference"]), "C4_49116", r["tool"]) for k, r in fills.items()
                if k.startswith("C4_49116_") and r.get("larger_minus_L")]
    top = max(biggest)
    assert tally == {"ts": [9, 4, 1], "sn": [17, 4, 6]}, tally
    assert round(top[0], 2) == 2.69 and top[2] == "cellrank" and "C5" in top[1], top

    # Recalibration weights (from calibration.json and the open-clone self-test) and the temperature-and-bias fit
    cal = json.loads((REVIEW / "calibration.json").read_text())
    alphas = [a for v in cal["datasets"].values() for m in v["methods"].values() if m.get("evaluated") for a in m["fold_coefficients"]]
    assert len(alphas) == 260 and round(median(alphas), 2) == 0.18 and sum(a <= 1e-12 for a in alphas) == 46
    st = json.loads((BENCH / "beside/reserved_test_selftest/selftest_result.json").read_text())
    assert st["reserved_clones_read"] is False and round(median(p["alpha"] for p in st["pairs"] if p.get("evaluated")), 2) == 0.19
    rt = json.loads((R8 / "recalibration_temperature/analysis.json").read_text())
    assert rt["linear_gains_reproduced"] == 52 and rt["reserved_clones_read"] is False
    tot = rt["totals"]
    recount = sum(m["temperature_gain_over_constant_seed0"] > 1e-12 for v in rt["datasets"].values() for m in v["methods"].values())
    assert recount == tot["temperature_positive_seed0"] == 40 and tot["linear_positive_seed0"] == 39
    assert (tot["temperature_positive_all_21"], tot["linear_positive_all_21"], tot["temperature_beats_linear_seed0"]) == (36, 33, 39)
    for ds, v in rt["datasets"].items():
        gl = median(m["linear_gain_over_constant_seed0"] for m in v["methods"].values())
        gt = median(m["temperature_gain_over_constant_seed0"] for m in v["methods"].values())
        assert gt > gl and abs(gl - cal["datasets"][ds]["median_gain_over_constant"]) < 1e-12, ds

    # Claim 2's reference in the stored timing simulation: ranges recomputed from the per-cell medians
    c2 = json.loads((R8 / "claim2_reference_diagnosis/analysis.json").read_text())
    assert c2["real_data_read"] is False and c2["summary"]["members_checked"] == 240 and len(c2["cells"]) == 24
    def rng(key):
        v = [c["median_skill"][key] for c in c2["cells"]]
        return round(min(v), 2), round(max(v), 2)
    assert rng("reference") == (-0.20, -0.01) and rng("oracle_p_true") == (-0.02, 0.05)
    assert rng("knn_noise_free") == (-0.22, 0.01) and rng("ridge") == (-0.29, 0.01) and rng("oracle_expected") == (0.84, 1.11)
    noise = [c["median_error"]["label_noise"] for c in c2["cells"]]
    sig = [c["median_error"]["signal_variance"] for c in c2["cells"]]
    assert max(noise) < 0.012 and min(sig) > 0.21

    # Draw-0 causes
    split = json.loads((R8 / "draw0_split/split.json").read_text())
    assert (split["compared"], split["moved"], split["by_cause"]["PCA or graph inputs"], split["by_cause"]["stochastic method"]) == (51, 13, 10, 3)

    # Figure 3c's symmetric-log threshold, as the caption states it
    assert 'set_xscale("symlog", linthresh=0.002' in (ROOT / "manuscript_benchmark/figures/make_figures.py").read_text()

    for phrase in ("(14 with held-out intervals above zero)", "and in 14 with intervals above zero on held-out clones",
                   "the common-eight medians stayed below zero, with intervals below zero, on LSK, iEP, CREST and cord blood and compatible with zero on cytokine",
                   "by up to 2.69 (CellRank at CREST's full size",
                   "gained in four of nine comparisons and lost in one, against four and six of 17 for the snapshot methods",
                   "2.0- to 17.5-fold in the eligible cohorts", "had a median of 0.18", "beat the constant in 40 pairs",
                   "scored only $-0.02$ to $+0.05$ there", "the shortfall persisted when outcomes were scored as fate presence",
                   "linear within $\\pm0.002$", "B3--B5, B7, B8, B10, B12, T6", "github.com/AllonKleinLab/PBA",
                   "github.com/sarajimenez/fatecompass", "run again on the server, the analysed draw", "tab:protocol",
                   "Off-simplex rows in 173 of 688 claim-1 runs, row sums up to 21.0 in one",
                   "6 of 52 estimates had an interval above the constant",
                   "Gains over the constant in 39 of 52 pairs, 14 with held-out intervals above zero",
                   "Single skills moved by up to 2.69 between sizes"):
        assert phrase in tex, phrase
    for phrase in ("PBA lost 0.80 and Palantir 0.16", "758 of the 933 scored cells on cytokine", "In 173 of the 688 runs",
                   "row sums from 0.02 to 21.0 over all 516 scored cells", "Of the other 13 pairs, 10 moved",
                   "(2.0- to 17.5-fold)", "10, 7 and 9 of 52 runs had intervals above zero", "40 of the 52 runs ranked clones",
                   "beat the constant in 40 pairs at seed 0 and in 36 on all 21 assignments (linear mix: 39 and 33)",
                   "scored −0.02 to +0.05 there", "CREST 0.00002 to 0.0047"):
        assert phrase in supp, phrase
    assert "same server" not in tex
    ok("Round 8 review answers (post hoc, stored outputs)",
       "presence/damped/reweighted truths: common eight below zero on 4 cohorts, cytokine spans 0; pairs>0 11/10/7/9; AUROC 40/52; "
       f"cap: scored share x{min(f_sc):.1f}-{max(f_sc):.1f}, early share x{min(f_early):.2f}-{max(f_early):.2f}; full size ts 4+/1- of 9, snapshot 4+/6- of 17; "
       "weights median 0.18 (46/260 zero); temperature 40 vs 39 (36 vs 33 all 21); claim-2 p_true -0.02..+0.05; draw-0 10+3")


def verify_round8_runs(dec: dict) -> None:
    """Round 8 post hoc runs beside the panels: CoSpar without clonal labels, CoSpar trained on the reference's clones
    in its five folds, and STEMNET with balanced classes on claim 3's triplets. Ranks are recounted from the frozen
    entrant skills, the reference from the frozen record and STEMNET's means from the per-seed table. The scRL run on
    two principal components stays out of the manuscript."""
    tex = (ROOT / "manuscript_benchmark/latex/main.tex").read_text()
    supp = (ROOT / "manuscript_benchmark/SUPPLEMENT.md").read_text()
    builder = (ROOT / "manuscript_benchmark/build_supplement.py").read_text()
    frozen = {ds: json.loads((BENCH / f"confirm/scores/{ds}.json").read_text()) for ds in ELIGIBLE_COHORTS}

    # CoSpar without clonal labels
    cs = json.loads((R8 / "cospar_state/analysis.json").read_text())
    assert cs["post_hoc"] and cs["outside_protocol"] and cs["reserved_clones_read"] is False
    shown = {}
    for ds in ELIGIBLE_COHORTS:
        c, ref = cs["cohorts"][ds]["cospar"], frozen[ds]["inclusion"]["skill"]
        assert c["above_zero"] == (c["skill_ci95"][0] > 0) and c["below_zero"] == (c["skill_ci95"][1] < 0)
        assert abs(cs["cohorts"][ds]["beside"]["reference"]["skill"] - ref) < 1e-12
        mr = c["minus_reference"]
        assert mr["below_zero"] == (mr["ci95"][1] < 0) and abs(mr["difference"] - (c["skill"] - ref)) < 1e-9, ds
        ent = [v["row"]["skill"] for v in frozen[ds]["min2"]["entrants"].values()
               if isinstance(v, dict) and v.get("row") and v["row"].get("skill") is not None]
        assert c["rank_among_entrants"] == {"rank": 1 + sum(s > c["skill"] for s in ent), "of": len(ent) + 1}, ds
        shown[ds] = (round(c["skill"], 3), round(c["skill_ci95"][0], 3), round(c["skill_ci95"][1], 3),
                     c["rank_among_entrants"]["rank"], c["rank_among_entrants"]["of"])
    assert shown == {"C2": (0.147, 0.069, 0.222, 2, 12), "C3": (-0.760, -1.206, -0.442, 8, 12),
                     "C4": (-0.708, -0.944, -0.471, 11, 12), "C5": (-0.414, -0.518, -0.326, 4, 9),
                     "C8": (-0.021, -0.323, 0.277, 5, 12)}, shown
    assert [ds for ds in ELIGIBLE_COHORTS if cs["cohorts"][ds]["cospar"]["above_zero"]] == ["C2"]
    assert all(cs["cohorts"][ds]["cospar"]["minus_reference"]["below_zero"] for ds in ELIGIBLE_COHORTS)
    ns = {ds: cs["cohorts"][ds]["norm_sum"] for ds in ELIGIBLE_COHORTS}
    assert all(r["above_zero"] == (r["skill_ci95"][0] > 0) and not r["above_zero"] for r in ns.values())
    assert (round(ns["C2"]["skill"], 3), round(ns["C2"]["skill_ci95"][0], 3), round(ns["C2"]["skill_ci95"][1], 3)) == (-0.377, -0.478, -0.286)

    # CoSpar trained on the reference's clones: folds partition the scored cells; the reference is the frozen one
    cx = json.loads((R8 / "cospar_crossfit/analysis.json").read_text())
    assert cx["post_hoc"] and cx["reserved_clones_read"] is False
    xs = {}
    for ds in ELIGIBLE_COHORTS:
        r, fd = cx["cohorts"][ds], json.loads((R8 / f"cospar_crossfit/folds/{ds}.json").read_text())
        c, mr = r["cospar"], r["cospar"]["minus_reference"]
        rows = [i for f in fd["folds"] for i in f["test_rows"]]
        assert fd["reserved_clones_read"] is False and len(rows) == len(set(rows)) == fd["scored_cells"] == cs["cohorts"][ds]["scored_cells"]
        assert sorted(r["folds"]) == ["0", "1", "2", "3", "4"] and all(f["verdict"] == "finished" for f in r["folds"].values())
        got = sum(f["held_out_with_estimate"] for f in r["folds"].values()) / sum(f["held_out_rows"] for f in r["folds"].values())
        assert abs(got - c["coverage"]) < 1e-12 and c["coverage"] > 0.99
        assert abs(r["reference"]["skill"] - frozen[ds]["inclusion"]["skill"]) < 1e-12
        assert c["above_zero"] == (c["skill_ci95"][0] > 0) and abs(mr["difference"] - (c["skill"] - r["reference"]["skill"])) < 1e-9
        assert mr["below_zero"] == (mr["ci95"][1] < 0) and mr["above_zero"] == (mr["ci95"][0] > 0)
        xs[ds] = (round(c["skill"], 3), round(r["reference"]["skill"], 3), c["above_zero"],
                  "below" if mr["below_zero"] else "above" if mr["above_zero"] else "spans")
    assert xs == {"C2": (0.056, 0.377, False, "below"), "C3": (0.180, 0.159, True, "spans"),
                  "C4": (0.155, 0.569, True, "below"), "C5": (0.277, 0.274, True, "spans"),
                  "C8": (0.568, 0.735, True, "below")}, xs

    # STEMNET with balanced classes: means and counts recomputed per seed; the default is claim 3's frozen family value
    st = json.loads((R8 / "stemnet_balanced/analysis.json").read_text())
    assert st["post_hoc"]
    per_seed = load_tsv(R8 / "stemnet_balanced/per_seed.tsv")
    fam = dec["without_watermelon"]["claim3"]["verdict"]["per_family"]
    v = {g: st["generators"][g]["variants"] for g in ("wf", "lineagesim")}
    for g in ("wf", "lineagesim"):
        for var in ("default", "balanced"):
            ev = [r for r in per_seed if r["generator"] == g and r["variant"] == var and r["evaluated"] == "True"]
            assert sorted(int(r["seed"]) for r in ev) == list(range(1001, 1046)), (g, var)
            rb, rp = [abs(float(r["R_B"])) for r in ev], [float(r["R_P"]) for r in ev]
            assert abs(mean(rb) - v[g][var]["mean_abs_R_B"]) < 1e-12 and abs(mean(rp) - v[g][var]["mean_R_P"]) < 1e-12
            assert sum(x > 0.2 for x in rb) == v[g][var]["seeds_abs_R_B_above_0_2"]
        assert abs(v[g]["default"]["mean_abs_R_B"] - fam[g]["stemnet"]["mean_abs_R_B"]) < 1e-9
        assert abs(v[g]["default"]["mean_R_P"] - fam[g]["stemnet"]["mean_R_P"]) < 1e-9
    got = [(round(v[g][k]["mean_abs_R_B"], 2), round(v[g][k]["mean_R_P"], 2)) for k in ("balanced", "default") for g in ("wf", "lineagesim")]
    assert got == [(0.18, 0.43), (0.12, 0.67), (0.46, 0.69), (0.64, 1.23)], got
    assert [v[g]["balanced"]["seeds_abs_R_B_above_0_2"] for g in ("wf", "lineagesim")] == [14, 9]
    assert "steady if its mean $|R_B|$ was at most 0.2 and responsive if its mean $R_P$ was at least 0.5" in tex
    assert [v[g]["balanced"]["mean_abs_R_B"] <= 0.2 for g in ("wf", "lineagesim")] == [True, True]
    assert [v[g]["balanced"]["mean_R_P"] >= 0.5 for g in ("wf", "lineagesim")] == [False, True]

    note2 = supp[supp.index("## Supplementary Note 2. Post hoc analyses"):supp.index("## Supplementary figures")]
    for phrase in ("STEMNET refitted with balanced class weights, each end population given equal total weight in its glmnet fits",
                   "had a mean absolute thinning response of 0.18 in Wright–Fisher and 0.12 in LineageSim (default 0.46 and 0.64) and a mean propensity response of 0.43 and 0.67 (default 0.69 and 1.23): steady in both generators but responsive in LineageSim only, with an absolute thinning response above 0.2 on 14 and 9 of the 45 seeds.",
                   "- CoSpar: CoSpar 0.6.0 without clonal labels",
                   "scored cytokine +0.147 [+0.069, +0.222], LSK −0.760 [−1.206, −0.442], iEP −0.708 [−0.944, −0.471], CREST −0.414 [−0.518, −0.326] and cord blood −0.021 [−0.323, +0.277].",
                   "It was above abundance on cytokine only and below the reference trained on clones in every cohort",
                   "ranked second on cytokine of the 12 methods with an estimate (CoSpar included), eighth on LSK, eleventh on iEP, fourth of 9 on CREST and fifth on cord blood.",
                   "With CoSpar's default read-out, which first normalises each fate over the earlier cells, it was above abundance in no cohort (cytokine −0.377 [−0.478, −0.286]).",
                   "CoSpar scored cytokine +0.056, LSK +0.180, iEP +0.155, CREST +0.277 and cord blood +0.568 (intervals above zero except on cytokine), against the reference's +0.377, +0.159, +0.569, +0.274 and +0.735; the paired interval lay below zero on cytokine, iEP and cord blood and spanned zero on LSK and CREST."):
        assert phrase in note2, phrase
    assert "CoSpar was run post hoc without clonal labels, and trained on the reference's clones (Supplementary Note 2)." in supp
    assert "STEMNET with balanced classes" in supp and "CoSpar without clonal labels and trained on clones" in supp
    assert ("(with balanced class weights it was steady in both simulators but responsive only in LineageSim; post hoc, "
            "Supplementary Note~2)") in tex
    assert all("scrl_pca2" not in text for text in (tex, supp, builder))
    ok("Round 8 post hoc runs (CoSpar, STEMNET with balanced classes)",
       "CoSpar state-only above abundance on cytokine only, below the reference in 5/5, ranks 2/8/11/4/5; trained on "
       "clones: below the reference on 3, spans on 2; balanced STEMNET |R_B| 0.18/0.12, R_P 0.43/0.67 (default "
       "0.46/0.64, 0.69/1.23), 14 and 9 of 45 seeds above 0.2; scRL on two PCs not in the manuscript")


def main() -> None:
    dec = verify_frozen_hash()
    verify_accuracy_and_medians()
    verify_calibration()
    verify_claim1_embedding(dec)
    verify_claim2_and_claim3(dec)
    verify_scaling_and_cost()
    verify_round4_sensitivities()
    verify_round5_rank_settings()
    verify_round6_server_cost()
    verify_round6_redraws()
    verify_round6_transfer()
    verify_round6_depth_gate()
    verify_round6_text()
    verify_review_answers()
    verify_round7_post_hoc()
    verify_round8_cytotrace()
    verify_round8_review()
    verify_round8_runs(dec)
    print(f"ALL {len(checks_passed)} VERIFICATION GROUPS PASSED:")
    for line in checks_passed:
        print(" ", line)


if __name__ == "__main__":
    main()
