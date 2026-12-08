"""Post hoc fixed-shrinkage baseline beside cross-laboratory calibration transfer.

Compares fixed abundance-anchored shrinkage weights alpha in {0.10, 0.20, 0.30, 0.50}
against the learned cross-laboratory transferred weights from calibration_transfer.json
on the exact same open scored clones and 2,000 paired clone-bootstrap resamples.
"""
from __future__ import annotations

import json
import statistics
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "benchmark" / "beside"))
import calibration_transfer as CT  # noqa: E402

OUT_DIR = ROOT / "results/benchmark/beside/round8/fixed_shrinkage"
ALPHAS = (0.10, 0.20, 0.30, 0.50)


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    ct = json.loads((ROOT / "results/benchmark/beside/calibration_transfer/calibration_transfer.json").read_text())
    cohorts = {ds: CT.load_cohort(ds) for ds in ("C2", "C3", "C8", "C4", "C5")}

    out = {
        "generated": time.strftime("%Y-%m-%d %H:%M:%S"),
        "post_hoc": True,
        "reserved_clones_read": False,
        "alphas": list(ALPHAS),
        "primary_targets": list(CT.PRIMARY_TARGETS),
        "secondary_targets": list(CT.SECONDARY_TARGETS),
        "by_alpha": {},
    }

    for alpha in ALPHAS:
        prim_gains, prim_helps, prim_helps_raw = [], 0, 0
        sec_gains, sec_helps, sec_helps_raw = [], 0, 0
        per_cohort = {}
        for ds in ("C2", "C3", "C8", "C4", "C5"):
            co = cohorts[ds]
            anchor, ba, bidx = co["anchor"], co["brier_abund"], co["bidx"]
            m_res = {}
            for m, md in co["methods"].items():
                if not md["evaluated"]:
                    continue
                pred = anchor + alpha * (md["raw"] - anchor)
                b_new = CT.clone_brier_per_clone(pred, co["acc"])
                g_ab = CT.paired_gain_ci(ba, b_new, bidx)
                g_raw = CT.paired_gain_ci(md["brier_raw"], b_new, bidx)
                m_res[m] = {"vs_abundance": g_ab, "vs_raw": g_raw}
                if ds in CT.PRIMARY_TARGETS:
                    prim_gains.append(g_ab["point"])
                    prim_helps += int(g_ab["helps"])
                    prim_helps_raw += int(g_raw["helps"])
                else:
                    sec_gains.append(g_ab["point"])
                    sec_helps += int(g_ab["helps"])
                    sec_helps_raw += int(g_raw["helps"])
            per_cohort[ds] = m_res
        out["by_alpha"][f"{alpha:.2f}"] = {
            "primary_33": {
                "n": len(prim_gains),
                "helps_vs_abundance": prim_helps,
                "helps_vs_raw": prim_helps_raw,
                "pos": int(sum(g > 1e-12 for g in prim_gains)),
                "neg": int(sum(g < -1e-12 for g in prim_gains)),
                "median_gain": float(statistics.median(prim_gains)),
                "mean_gain": float(statistics.mean(prim_gains)),
                "worst_gain": float(min(prim_gains)),
            },
            "secondary_19": {
                "n": len(sec_gains),
                "helps_vs_abundance": sec_helps,
                "helps_vs_raw": sec_helps_raw,
                "pos": int(sum(g > 1e-12 for g in sec_gains)),
                "neg": int(sum(g < -1e-12 for g in sec_gains)),
                "median_gain": float(statistics.median(sec_gains)),
                "mean_gain": float(statistics.mean(sec_gains)),
                "worst_gain": float(min(sec_gains)),
            },
            "cohorts": per_cohort,
        }

    # Summarize learned transfer distribution alongside
    for label, key in (("learned_primary_66", "primary_pairs"), ("learned_secondary_57", "secondary_pairs")):
        gains = [
            md["gain_vs_abundance"]["point"]
            for pdata in ct[key].values()
            for md in pdata["methods"].values()
            if md.get("evaluated")
        ]
        out[label] = {
            "n": len(gains),
            "pos": int(sum(g > 1e-12 for g in gains)),
            "zero": int(sum(abs(g) <= 1e-12 for g in gains)),
            "neg": int(sum(g < -1e-12 for g in gains)),
            "median_gain": float(statistics.median(gains)),
            "mean_gain": float(statistics.mean(gains)),
            "worst_gain": float(min(gains)),
        }

    (OUT_DIR / "analysis.json").write_text(json.dumps(out, indent=2, allow_nan=False) + "\n")
    print("Learned primary (66):", out["learned_primary_66"])
    for a, v in out["by_alpha"].items():
        print(f"Fixed alpha={a}: primary(33)={v['primary_33']}")
        print(f"                  secondary(19)={v['secondary_19']}")


if __name__ == "__main__":
    main()
