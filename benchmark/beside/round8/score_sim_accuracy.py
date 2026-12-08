"""Post hoc audit of the prespecified simulator accuracy runs (PROTOCOL §§2.8 and 4).

Reads the completed confirmation runs for all 11 entrants on the 30 calibrated base seeds
(1001..1030) of each generator in results/benchmark/staged/{sims,runs}/:
  - Wright-Fisher (wf_M100_K3_r1001..1030_base_s039): target = cell latent fate probability (p_true)
  - Branching diffusion (diff_K2_r1001..1030_base_v059): target = cell committor probability (p_true)
  - LineageSim (ls_r1001..1030_base_b040): target = realised descendant fate composition (p_true);
    condition-level generative propensity (p_propensity) is shared across progenitors in a condition.

Writes strict RFC-8259 JSON and a summary TSV under results/benchmark/beside/round8/sim_accuracy/.
Does not modify any frozen confirmation record or read reserved real-data clones.
"""
from __future__ import annotations

import csv
import json
import math
import sys
import time
from pathlib import Path

import numpy as np
from scipy.stats import spearmanr

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "benchmark" / "confirm"))
import score as SC  # noqa: E402

STAGED_SIMS = ROOT / "results/benchmark/staged/sims"
STAGED_RUNS = ROOT / "results/benchmark/staged/runs"
OUT_DIR = ROOT / "results/benchmark/beside/round8/sim_accuracy"

GENERATORS = (
    (
        "wf",
        "Wright-Fisher",
        "wf_M100_K3_r{seed}_base_s039",
        "latent cell commitment probability (martingale p_true)",
        range(1001, 1031),
    ),
    (
        "diffusion",
        "Branching diffusion",
        "diff_K2_r{seed}_base_v059",
        "cell committor probability (p_true)",
        range(1001, 1031),
    ),
    (
        "lineagesim",
        "LineageSim",
        "ls_r{seed}_base_b040",
        "realised descendant fate composition (p_true; p_propensity is constant across progenitors)",
        range(1001, 1031),
    ),
)

ENTRANTS = list(SC.ENTRANTS)


def _spearman_per_fate(P: np.ndarray, Y: np.ndarray) -> float | None:
    vals = []
    for k in range(Y.shape[1]):
        pk, yk = P[:, k], Y[:, k]
        if np.std(pk) <= 1e-15 or np.std(yk) <= 1e-15:
            continue
        r = spearmanr(pk, yk).statistic
        if r is not None and math.isfinite(float(r)):
            vals.append(float(r))
    return float(np.mean(vals)) if vals else None


def _brier_skill(P: np.ndarray, Y: np.ndarray, floor_row: np.ndarray) -> float | None:
    b_m = float(np.mean(((P - Y) ** 2).sum(axis=1)))
    b_a = float(np.mean(((floor_row[None, :] - Y) ** 2).sum(axis=1)))
    if b_a <= 1e-15:
        return None
    return float(1.0 - b_m / b_a)


def _safe(v: float | None) -> float | None:
    if v is None or not math.isfinite(float(v)):
        return None
    return float(v)


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    summary = {
        "generated": time.strftime("%Y-%m-%d %H:%M:%S"),
        "post_hoc_audit_of_prespecified_runs": True,
        "reserved_clones_read": False,
        "protocol_sections": ["2.8", "4"],
        "seeds": "1001..1030 (30 calibrated base seeds per generator)",
        "generators": {},
    }
    tsv_rows = []

    for fam, label, tmpl, target_desc, seeds in GENERATORS:
        per_tool = {
            m: {
                "skills_true": [],
                "skills_clone": [],
                "rhos_true": [],
                "coverages": [],
                "mean_shares": [],
                "mean_truth": [],
                "mean_floor": [],
                "remedied": 0,
                "failed": 0,
                "failure_reasons": {},
            }
            for m in ENTRANTS
        }
        fates_ref = None
        n_scored_cells = []

        for seed in seeds:
            mname = tmpl.format(seed=seed)
            sdir = STAGED_SIMS / fam / mname
            rdir = STAGED_RUNS / mname
            manifest = json.loads((sdir / "manifest.json").read_text())
            ends = list(manifest["ends"])
            if fates_ref is None:
                fates_ref = ends
            assert fates_ref == ends
            obs_end = []
            with (sdir / "obs.csv").open(newline="") as fh:
                for row in csv.DictReader(fh):
                    obs_end.append(row["end"])
            obs_end = np.asarray(obs_end)
            end_counts = np.array([int(np.sum(obs_end == f)) for f in ends], dtype=float)
            floor_row = end_counts / end_counts.sum()

            with np.load(sdir / "truth.npz", allow_pickle=False) as z:
                scored = np.asarray(z["scored"], dtype=int)
                p_true_all = np.asarray(z["p_true"], dtype=float)
                p_true = p_true_all[scored]
                counts = np.asarray(z["counts"], dtype=float)
                y_clone = counts / np.maximum(counts.sum(axis=1, keepdims=True), 1.0)
            n_scored_cells.append(int(len(scored)))

            for m in ENTRANTS:
                chosen = SC.shares_at(str(sdir), str(rdir), m, scored, ends)
                P = chosen["P"]
                rec = per_tool[m]
                if P is None or not np.isfinite(P).all(axis=1).any():
                    rec["failed"] += 1
                    why = str(chosen.get("verdict") or "no estimate")
                    rec["failure_reasons"][why] = rec["failure_reasons"].get(why, 0) + 1
                    continue
                if chosen.get("run") and chosen["run"] != m:
                    rec["remedied"] += 1
                finite = np.isfinite(P).all(axis=1)
                cov = float(finite.mean())
                P_fill = np.where(finite[:, None], P, floor_row[None, :])
                sk_t = _brier_skill(P_fill, p_true, floor_row)
                sk_c = _brier_skill(P_fill, y_clone, floor_row)
                rho_t = _spearman_per_fate(P_fill, p_true)
                if sk_t is not None:
                    rec["skills_true"].append(sk_t)
                if sk_c is not None:
                    rec["skills_clone"].append(sk_c)
                if rho_t is not None:
                    rec["rhos_true"].append(rho_t)
                rec["coverages"].append(cov)
                rec["mean_shares"].append(P_fill.mean(axis=0).tolist())
                rec["mean_truth"].append(p_true.mean(axis=0).tolist())
                rec["mean_floor"].append(floor_row.tolist())

        gen_node = {
            "label": label,
            "target": target_desc,
            "fates": fates_ref,
            "n_seeds_planned": len(list(seeds)),
            "mean_scored_cells_per_seed": float(np.mean(n_scored_cells)),
            "entrants": {},
        }
        med_true_all = []
        for m in ENTRANTS:
            rec = per_tool[m]
            n_ok = len(rec["skills_true"])
            mean_sk_t = _safe(float(np.mean(rec["skills_true"]))) if n_ok else None
            sd_sk_t = _safe(float(np.std(rec["skills_true"], ddof=1))) if n_ok > 1 else None
            med_sk_t = _safe(float(np.median(rec["skills_true"]))) if n_ok else None
            mean_sk_c = _safe(float(np.mean(rec["skills_clone"]))) if rec["skills_clone"] else None
            mean_rho = _safe(float(np.mean(rec["rhos_true"]))) if rec["rhos_true"] else None
            sd_rho = _safe(float(np.std(rec["rhos_true"], ddof=1))) if len(rec["rhos_true"]) > 1 else None
            mean_cov = _safe(float(np.mean(rec["coverages"]))) if rec["coverages"] else None
            mean_sh = np.mean(rec["mean_shares"], axis=0).tolist() if rec["mean_shares"] else None
            mean_tr = np.mean(rec["mean_truth"], axis=0).tolist() if rec["mean_truth"] else None
            mean_fl = np.mean(rec["mean_floor"], axis=0).tolist() if rec["mean_floor"] else None
            if mean_sk_t is not None:
                med_true_all.append(mean_sk_t)
            gen_node["entrants"][m] = {
                "seeds_evaluated": n_ok,
                "seeds_failed": rec["failed"],
                "seeds_remedied": rec["remedied"],
                "failure_reasons": rec["failure_reasons"],
                "mean_coverage": mean_cov,
                "brier_skill_vs_true_mean": mean_sk_t,
                "brier_skill_vs_true_sd": sd_sk_t,
                "brier_skill_vs_true_median": med_sk_t,
                "brier_skill_vs_clone_raw_mean": mean_sk_c,
                "spearman_vs_true_mean": mean_rho,
                "spearman_vs_true_sd": sd_rho,
                "mean_pred_share_by_fate": mean_sh,
                "mean_true_share_by_fate": mean_tr,
                "mean_abundance_by_fate": mean_fl,
            }
            tsv_rows.append(
                [
                    fam,
                    target_desc,
                    m,
                    n_ok,
                    rec["failed"],
                    rec["remedied"],
                    "" if mean_cov is None else f"{mean_cov:.4f}",
                    "" if mean_sk_t is None else f"{mean_sk_t:.4f}",
                    "" if sd_sk_t is None else f"{sd_sk_t:.4f}",
                    "" if mean_sk_c is None else f"{mean_sk_c:.4f}",
                    "" if mean_rho is None else f"{mean_rho:.4f}",
                    "" if mean_sh is None else ";".join(f"{x:.4f}" for x in mean_sh),
                    "" if mean_tr is None else ";".join(f"{x:.4f}" for x in mean_tr),
                ]
            )
        gen_node["median_entrant_skill_vs_true"] = float(np.median(med_true_all)) if med_true_all else None
        gen_node["entrants_positive_vs_true"] = int(sum(x > 0 for x in med_true_all))
        summary["generators"][fam] = gen_node

    (OUT_DIR / "analysis.json").write_text(json.dumps(summary, indent=2, allow_nan=False) + "\n")
    with (OUT_DIR / "sim_accuracy.tsv").open("w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(
            [
                "generator",
                "target",
                "entrant",
                "seeds_evaluated",
                "seeds_failed",
                "seeds_remedied",
                "mean_coverage",
                "brier_skill_vs_true_mean",
                "brier_skill_vs_true_sd",
                "brier_skill_vs_clone_raw_mean",
                "spearman_vs_true_mean",
                "mean_pred_share_by_fate",
                "mean_true_share_by_fate",
            ]
        )
        w.writerows(tsv_rows)

    for fam, g in summary["generators"].items():
        print(f"=== {g['label']} ({g['target']}) | median entrant skill={g['median_entrant_skill_vs_true']:+.4f}, >0: {g['entrants_positive_vs_true']}/11 ===")
        for m in ENTRANTS:
            e = g["entrants"][m]
            sk = f"{e['brier_skill_vs_true_mean']:+.4f}±{e['brier_skill_vs_true_sd']:.4f}" if e["brier_skill_vs_true_mean"] is not None else "n/a"
            rh = f"{e['spearman_vs_true_mean']:+.4f}" if e["spearman_vs_true_mean"] is not None else "n/a"
            print(f"  {m:12s} ok={e['seeds_evaluated']:2d}/30 rem={e['seeds_remedied']:2d} cov={e['mean_coverage'] or 0:.3f} skill_true={sk:16s} rho={rh}")


if __name__ == "__main__":
    main()
