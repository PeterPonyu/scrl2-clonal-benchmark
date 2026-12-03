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
    assert round(by_key[("C8", 24885)]["larger_eight_rank_bounds"][1], 3) == -0.363
    assert round(by_key[("C8", 24885)]["upper_rank_bound_clone_u95"], 3) == -0.147
    assert round(by_key[("C2", 49116)]["larger_eight_rank_bounds"][0], 3) == -0.102
    assert round(by_key[("C2", 49116)]["larger_eight_rank_bounds"][1], 3) == 0.050
    assert by_key[("C2", 65075)]["larger_eight_rank_bounds"] == [None, None]
    assert by_key[("C2", 65075)]["n_paired"] == 4

    # Individual size deltas quoted in main text
    s_sizes = {(r["dataset"], r["larger"].split("(")[1].split(" cells)")[0], r["entrant"]): r for r in load_tsv(REPORTED / "S-sizes.tsv")}
    assert round(float(s_sizes[("C2", "49,116", "cellrank")]["larger_minus_L"]), 2) == 0.11
    assert round(float(s_sizes[("C2", "49,116", "stemnet")]["larger_minus_L"]), 2) == -0.14
    assert round(float(s_sizes[("C5", "47,893", "cellrank")]["larger_minus_L"]), 2) == -2.69
    assert round(float(s_sizes[("C5", "47,893", "scrl")]["larger_minus_L"]), 2) == 1.72
    assert round(float(s_sizes[("C8", "24,885", "scrl")]["larger_minus_L"]), 2) == 0.39
    assert round(float(s_sizes[("C8", "24,885", "moscot")]["larger_minus_L"]), 2) == 0.38
    assert round(float(s_sizes[("C8", "24,885", "palantir")]["larger_minus_L"]), 2) == -0.16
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


def main() -> None:
    dec = verify_frozen_hash()
    verify_accuracy_and_medians()
    verify_calibration()
    verify_claim1_embedding(dec)
    verify_claim2_and_claim3(dec)
    verify_scaling_and_cost()
    print(f"ALL {len(checks_passed)} VERIFICATION GROUPS PASSED:")
    for line in checks_passed:
        print(" ", line)


if __name__ == "__main__":
    main()
