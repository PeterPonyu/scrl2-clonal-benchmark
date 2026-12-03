"""Matched-size medians for the common-eight panel. Run with env/matrix/bin/python.

Use --box-return DIR if the larger-size score records include an L20 return.
The JSON on stdout contains descriptive missing-rank bounds and, separately,
a pointwise clone-bootstrap upper limit for each finite upper rank bound.
"""
import argparse
import hashlib
import json
import math
import sys
from pathlib import Path
from statistics import median

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(ROOT / "benchmark/beside"))
import sizes

C = sizes.C
PANEL = HERE / "median_sensitivity.json"
BESIDE = ROOT / "results/benchmark/beside"


def rank_bounds(points, total):
    # Monotonicity of the median puts the two extrema at opposite rank placements.
    missing = total - len(points)
    ends = [median(list(points) + [tail] * missing) for tail in (-math.inf, math.inf)]
    return [value if math.isfinite(value) else None for value in ends]


def largest_median_bootstrap(record, path, methods, panel_size, box_return):
    ds = record["dataset"]
    ctx = C.setup(ds)
    acc = ctx["acc"]
    if path.parent == BESIDE / "sizes":
        inputs = Path(C.SC.PATHS["inputs"]) / f"{ds}_{sizes.LARGER}"
    else:
        inputs = BESIDE / "truesize/inputs" / f"{ds}_{record['cells_larger']}"
    runs = ROOT / record["runs_larger"]
    if any(record["entrants"][m].get("machine_larger") == "box" for m in methods):
        if box_return is None:
            raise ValueError(f"{ds} has returned scores. Supply --box-return for those predictions.")
        sizes.box_snapshot_check(str(inputs), str(box_return / inputs.relative_to(ROOT)))
    ends = record["fates_larger"]
    manifest = C.SC.read_manifest(str(inputs))
    assert list(manifest["ends"]) == ends and manifest["cells"] == record["cells_larger"]
    assert acc.ends == record["fates_L"] and len(acc.ucl) == record["scored_clones"]
    floor = C.S.by_clone(acc.sf, acc.clone)[1]
    losses = []
    for method in methods:
        row = record["entrants"][method]
        source = box_return / runs.relative_to(ROOT) if row.get("machine_larger") == "box" else runs
        chosen = C.SC.shares_at(str(inputs), str(source), method, ctx["t"]["rows"], ends)
        assert chosen["run"] == row["run_larger"] and chosen["kept"].all(), (ds, method)
        common, _ = sizes.common_fates(chosen["P"], ends, acc.ends)
        scored = C.per_row_scores(acc, common)
        by_clone = C.S.by_clone(scored["sm"], acc.clone)[1]
        C.check_skill(f"{ds}/{method} at {record['cells_larger']}", 1 - by_clone.mean() / floor.mean(),
                      row["skill_larger"])
        losses.append(by_clone)

    # No finite upper rank bound when four of eight entries are missing. Still check
    # all available points above. The prespecified bootstrap voids a limit if any
    # sampled abundance denominator is nonpositive.
    if len(methods) <= panel_size // 2:
        return None
    losses = np.asarray(losses)
    upper_bounds = []
    middle = panel_size // 2
    for draw in np.array_split(acc.boot, 20):
        denominator = floor[draw].mean(axis=1)
        if np.any(denominator <= 0):
            return None
        ordered = np.sort(1 - losses[:, draw].mean(axis=2) / denominator, axis=0)
        upper_bounds.extend(ordered[middle - 1:middle + 1].mean(axis=0))
    return float(np.quantile(upper_bounds, 0.95))


def analyze(path, panel, box_return):
    raw = path.read_bytes()
    data = json.loads(raw)
    methods = panel["common_methods"]
    rows = data["entrants"]
    observed, missing = [], {}
    original = panel["datasets"][data["dataset"]]
    for method in methods:
        row = rows[method]
        C.check_skill(f"{data['dataset']}/{method} capped as released", row["skill_L_as_frozen"],
                      original["points"][method])
        if row.get("skill_larger") is None:
            missing[method] = row["verdict_larger"]
        else:
            assert math.isfinite(row["skill_larger"])
            observed.append(method)
    capped = [rows[m]["skill_L"] for m in observed]
    larger = [rows[m]["skill_larger"] for m in observed]
    return dict(dataset=data["dataset"], cells=data["cells_larger"], cells_full=data["cells_full"],
                cells_capped=data["cells_L"], clones=data["scored_clones"], scored_cells=data["scored_cells"],
                source=str(path.relative_to(ROOT)), sha256=hashlib.sha256(raw).hexdigest(),
                paired_methods=observed, missing=missing, n_paired=len(observed),
                paired_median_capped=median(capped) if capped else None,
                paired_median_larger=median(larger) if larger else None,
                larger_eight_rank_bounds=rank_bounds(larger, len(methods)),
                upper_rank_bound_clone_u95=largest_median_bootstrap(data, path, observed, len(methods), box_return))


def main(box_return):
    raw = PANEL.read_bytes()
    panel = json.loads(raw)
    assert len(set(panel["common_methods"])) == len(panel["common_methods"]) == 8
    paths = sorted((BESIDE / "sizes").glob("C*.json")) + sorted((BESIDE / "truesize/scores").glob("C*.json"))
    rows = sorted((analyze(path, panel, box_return) for path in paths),
                  key=lambda row: (row["dataset"], row["cells"]))
    assert len({(r["dataset"], r["cells"]) for r in rows}) == len(rows)
    return dict(analysis="Post hoc, fixed common-eight panel. Each size pair uses capped truth, fates and floor.",
                rank_bounds="Extremes of the larger eight-method point median over unrestricted missing ranks. "
                            "Null endpoints are unbounded by rank alone.",
                sampling="Separate pointwise one-sided 95th percentile of the upper rank bound over the same "
                         "2,000 paired clone resamples for all methods and the abundance floor, seed 0. Conditional "
                         "on cohort, snapshots and run availability. Null for an unbounded upper rank or invalid draw.",
                panel=str(PANEL.relative_to(ROOT)), panel_sha256=hashlib.sha256(raw).hexdigest(),
                common_methods=panel["common_methods"],
                cohorts_without_larger_record=sorted(set(panel["datasets"]) - {r["dataset"] for r in rows}),
                comparisons=rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--box-return", type=Path)
    args = parser.parse_args()
    print(json.dumps(main(args.box_return), indent=2, allow_nan=False))
