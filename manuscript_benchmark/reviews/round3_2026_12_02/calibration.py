"""Exploratory five-fold clone cross-fit of one shrinkage coefficient per entrant.

Run with env/matrix/bin/python -B manuscript_benchmark/reviews/round3_2026_12_02/calibration.py.
An average out-of-fold raw Brier improvement over the equally trained constant
indicates that the method shares can add predictive information in this cohort.
All clones in a fold stay together. Report each method and each qualifying cohort.
"""
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "benchmark/beside"))
import constant

C = constant.C


def score_split(acc, raw, covered, folds, constant_predictions):
    calibrated = np.empty_like(raw)
    level_only = np.empty_like(raw)
    coefficients = []
    for fold in range(5):
        test = folds == fold
        train = ~test
        assert not np.intersect1d(acc.clone[train], acc.clone[test]).size
        anchor = constant_predictions[np.flatnonzero(test)[0]]
        weights = C.S.clone_weights(acc.clone[train])
        weights = weights / weights.sum()
        np.testing.assert_allclose(anchor, weights @ acc.y[train], atol=1e-12)
        direction = raw[train] - anchor
        denominator = weights @ np.square(direction).sum(axis=1)
        numerator = weights @ (direction * (acc.y[train] - anchor)).sum(axis=1)
        alpha = float(np.clip(numerator / denominator, 0, 1)) if denominator > 0 else 0.0
        coefficients.append(alpha)
        calibrated[test] = anchor + alpha * (raw[test] - anchor)
        # Keep the coverage pattern and fitted shrinkage. Remove variation between
        # emitted forecasts using their training-fold, clone-weighted mean.
        emitted = covered[train]
        mean_forecast = (np.average(raw[train][emitted], axis=0, weights=weights[emitted])
                         if emitted.any() else acc.floor_row)
        forecast_levels = np.where(covered[test, None], mean_forecast, acc.floor_row)
        level_only[test] = anchor + alpha * (forecast_levels - anchor)
    def clone_brier(shares):
        return C.S.by_clone(((shares - acc.y) ** 2).sum(axis=1), acc.clone)[1].mean()
    method_brier = clone_brier(raw)
    constant_brier = clone_brier(constant_predictions)
    calibrated_brier = clone_brier(calibrated)
    return dict(raw_brier_original=float(method_brier), raw_brier_constant=float(constant_brier),
                raw_brier_calibrated=float(calibrated_brier), fold_coefficients=coefficients,
                raw_brier_level_only=float(clone_brier(level_only)),
                gain_over_level_only=float(clone_brier(level_only)-calibrated_brier),
                gain_over_constant=float(constant_brier-calibrated_brier),
                gain_over_original=float(method_brier-calibrated_brier))


def compare(ctx, name, splits):
    acc, truth = ctx["acc"], ctx["t"]
    run = C.SC.shares_at(ctx["inputs"], ctx["timed"], name, truth["rows"], truth["ends"])
    if run["P"] is None or not np.isfinite(run["P"]).all(axis=1).any():
        return dict(run=run.get("run"), evaluated=False)
    raw, covered = C.T.fill_missing(run["P"], acc.floor_row)
    fits = [score_split(acc, raw, covered, folds, anchor) for folds, anchor in splits]
    gains = [fit["gain_over_constant"] for fit in fits]
    cell_gains = [fit["gain_over_level_only"] for fit in fits]
    return dict(evaluated=True, run=run.get("run"), coverage=float(covered.mean()), **fits[0],
                gain_over_constant_by_seed=gains, positive_in_all_21=all(g > 1e-12 for g in gains),
                gain_over_level_only_by_seed=cell_gains)


def main():
    datasets = {}
    for ds in C.TIER1:
        if not C.frozen(ds)["inclusion"]["condition_met"]:
            continue
        ctx = C.setup(ds)
        splits = [(C.folds_of(ctx["t"]["clone_of_row"], seed=seed),
                   constant.constant_shares(ctx["tp"], ctx["t"], seed=seed)[0]) for seed in range(21)]
        evaluated = {name: compare(ctx, name, splits) for name in C.SC.ENTRANTS}
        valid = [r for r in evaluated.values() if r["evaluated"]]
        datasets[ds] = dict(n_evaluated=len(valid),
                            gain_over_constant_positive=sum(r["gain_over_constant"] > 1e-12 for r in valid),
                            gain_over_constant_tied=sum(abs(r["gain_over_constant"]) <= 1e-12 for r in valid),
                            gain_over_original_positive=sum(r["gain_over_original"] > 1e-12 for r in valid),
                            median_gain_over_constant=float(np.median([r["gain_over_constant"] for r in valid])),
                            positive_in_all_21=sum(r["positive_in_all_21"] for r in valid),
                            median_gain_by_seed=np.median([r["gain_over_constant_by_seed"] for r in valid],
                                                          axis=0).tolist(),
                            methods=evaluated)
    out = dict(label="Exploratory label-assisted calibration on opened data. Primary seed 0; sensitivity seeds 1 to 20.",
               metric="Raw multivariate Brier, equal clone weight. Positive gain means lower error. Ties within 1e-12.",
               datasets=datasets)
    print(json.dumps(out, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
