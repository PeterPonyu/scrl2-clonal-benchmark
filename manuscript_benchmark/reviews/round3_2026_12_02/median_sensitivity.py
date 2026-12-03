"""Exploratory sensitivity of the median entrant's skill on the five eligible cohorts.

Run with env/matrix/bin/python -B manuscript_benchmark/reviews/round3_2026_12_02/median_sensitivity.py.
Prints aggregate JSON to stdout. A median >= 0 or an interval crossing 0 changes
how the corresponding dataset can be described. The missing-run bounds range over
all possible orderings of unscored slots. They do not impute a score for any method.
"""
import hashlib
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "benchmark/beside"))
import common as C


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def analyze_dataset(dataset, common_methods):
    ctx = C.setup(dataset)
    acc = ctx["acc"]
    floor_by_clone = C.S.by_clone(acc.sf, acc.clone)[1]
    denominator = floor_by_clone.mean()
    assert denominator > 0
    frozen = C.frozen(dataset)["min2"]["entrants"]
    points, errors, coverages, missing = {}, [], {}, []
    names = list(C.SC.ENTRANTS)
    for name in names:
        chosen = C.SC.shares_at(ctx["inputs"], ctx["timed"], name, ctx["t"]["rows"], ctx["t"]["ends"])
        expected = (frozen[name].get("row") or {}).get("skill")
        if chosen["P"] is None or not np.isfinite(chosen["P"]).all(axis=1).any():
            assert expected is None or not np.isfinite(expected)
            missing.append(name)
            continue
        scores = C.per_row_scores(acc, chosen["P"])
        by_clone = C.S.by_clone(scores["sm"], acc.clone)[1]
        point = 1 - by_clone.mean() / denominator
        np.testing.assert_allclose(point, expected, rtol=0, atol=1e-9)
        points[name] = float(point)
        coverages[name] = float(scores["cov"].mean())
        errors.append(by_clone)
    ranked = np.sort(list(points.values()))
    middle = len(names) // 2
    assert len(names) % 2 == 1 and len(missing) <= middle < len(ranked)
    # Use the same clone resample for the floor and every method, then take the median.
    # The original rule voids an interval if any resampled denominator is nonpositive.
    err = np.stack(errors)
    sampled = {"available": [], "common": []}
    common_indices = [i for i, name in enumerate(points) if name in common_methods]
    invalid = 0
    for idx in np.array_split(acc.boot, 20):
        floor = floor_by_clone[idx].mean(axis=1)
        invalid += int((floor <= 0).sum())
        valid = floor > 0
        draws = 1 - err[:, idx[valid]].mean(axis=2) / floor[valid]
        sampled["available"].extend(np.median(draws, axis=0))
        sampled["common"].extend(np.median(draws[common_indices], axis=0))
    def median_for(methods):
        return float(np.median([points[m] for m in methods]))
    all_methods = list(points)
    high_coverage = [m for m in all_methods if coverages[m] >= 0.9]
    leave_one = [median_for([n for n in all_methods if n != m]) for m in all_methods]
    return dict(
        scored_cells=len(acc.clone), scored_clones=len(acc.ucl), n_methods=len(all_methods),
        missing=missing, matched_median=median_for(all_methods),
        median_clone_ci95=None if invalid else np.quantile(sampled["available"], [0.025, 0.975]).tolist(),
        invalid_bootstrap_draws=invalid, all11_logical_bounds=[ranked[middle-len(missing)], ranked[middle]],
        common_method_median=median_for(common_methods),
        common_method_clone_ci95=None if invalid else np.quantile(sampled["common"], [0.025, 0.975]).tolist(),
        high_coverage_n=len(high_coverage),
        high_coverage_median=median_for(high_coverage), leave_one_method_range=[min(leave_one), max(leave_one)],
        points=points, covered_fraction=coverages,
    )


def main():
    scores = Path(C.SCORES)
    cohorts = [d for d in C.TIER1 if C.frozen(d)["inclusion"]["condition_met"]]
    assert set(cohorts) == {"C2", "C3", "C4", "C5", "C8"}
    eligible = []
    for d in cohorts:
        rows = C.frozen(d)["min2"]["entrants"]
        eligible.append({name for name, row in rows.items()
                         if isinstance((row.get("row") or {}).get("skill"), (int, float))
                         and np.isfinite(row["row"]["skill"])})
    common = sorted(set.intersection(*eligible))
    result = dict(
        label="Exploratory on opened data. Matched-input defaults, minimum two later cells.",
        bootstrap="2,000 clone resamples, seed 0, paired across methods. Conditional on each cohort and available methods.",
        common_methods=common, datasets={d: analyze_dataset(d, common) for d in cohorts},
        score_file_sha256={d: sha(scores / f"{d}.json") for d in cohorts},
    )
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
