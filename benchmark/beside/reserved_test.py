"""A3 Part 3: Sealed one-time reserved-clone test of within-cohort recalibration.

Protocol: notes/benchmark/RESERVED_TEST_PROTOCOL.md
Subcommands:
  fit-freeze     Fit & freeze open-split clone constants c_d and shrinkage alphas
                 (uses open scored clones ONLY; never touches reserved clones).
  self-test      End-to-end verification on a 75/25 hash split of OPEN scored clones ONLY
                 (never touches reserved clones).
  seal           Write notes/benchmark/RESERVED_TEST.sha256 covering protocol, code,
                 frozen coefficients, manifests, and entrant run files.
  run-reserved   SEALED ONE-TIME TEST. Refuses to run unless explicitly unlocked by the
                 author with --confirm-unseal-reserved-clones-once AND passing seal check.
"""
import argparse
import hashlib
import json
import os
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "benchmark" / "beside"))
import common as C  # noqa: E402

PROTOCOL_PATH = ROOT / "notes" / "benchmark" / "RESERVED_TEST_PROTOCOL.md"
COEFF_PATH = ROOT / "notes" / "benchmark" / "reserved_test_coefficients.json"
SEAL_PATH = ROOT / "notes" / "benchmark" / "RESERVED_TEST.sha256"
SELFTEST_OUT = ROOT / "results" / "benchmark" / "beside" / "reserved_test_selftest"
RESERVED_OUT = ROOT / "results" / "benchmark" / "beside" / "reserved_test_result"
REPS = 10000


def fit_open_constant_and_alpha(acc, raw):
    w = C.S.clone_weights(acc.clone)
    w = w / w.sum()
    anchor = w @ acc.y
    direction = raw - anchor
    denom = float(w @ np.square(direction).sum(axis=1))
    numer = float(w @ (direction * (acc.y - anchor)).sum(axis=1))
    alpha = float(np.clip(numer / denom, 0.0, 1.0)) if denom > 0.0 else 0.0
    return anchor, alpha


def clone_brier_array(shares, y, clone_ids):
    per_row = ((shares - y) ** 2).sum(axis=1)
    u, by_cl = C.S.by_clone(per_row, clone_ids)
    return u, by_cl


def holm_adjust(pvals):
    """Holm-Bonferroni step-down adjusted p-values (preserving input order)."""
    p = np.asarray(pvals, float)
    m = len(p)
    if m == 0:
        return []
    order = np.argsort(p, kind="mergesort")
    adj = np.empty(m, float)
    running_max = 0.0
    for rank, idx in enumerate(order):
        val = min(1.0, (m - rank) * p[idx])
        running_max = max(running_max, val)
        adj[idx] = running_max
    return adj.tolist()


def evaluate_family(cohort_data, coeffs_by_ds):
    """Evaluate frozen (c_d, alpha_{d,m}) on held-out clones (either self-test split or reserved)."""
    pair_records = []
    cohort_summaries = {}
    for ds, d in cohort_data.items():
        y = d["y"]
        clones = d["clones"]
        uc = np.unique(clones)
        n_cl = len(uc)
        bidx = np.random.default_rng(0).integers(0, n_cl, (REPS, n_cl))
        c_row = np.asarray(coeffs_by_ds[ds]["clone_constant"], float)
        floor_row = np.asarray(coeffs_by_ds[ds]["floor_row"], float)
        _, brier_const = clone_brier_array(np.broadcast_to(c_row, y.shape), y, clones)

        ds_eval = 0
        for m in C.SC.ENTRANTS:
            spec = coeffs_by_ds[ds]["methods"][m]
            if not spec["evaluated"]:
                pair_records.append(dict(dataset=ds, method=m, evaluated=False, reason="not evaluated in open split"))
                continue
            P = d["preds"][m]
            if P is None or not np.isfinite(P).all(axis=1).any():
                pair_records.append(dict(dataset=ds, method=m, evaluated=False, reason="no covered held-out cells"))
                continue
            raw, covered = C.T.fill_missing(P, floor_row)
            alpha = float(spec["alpha"])
            recal = c_row + alpha * (raw - c_row)
            _, brier_raw = clone_brier_array(raw, y, clones)
            _, brier_recal = clone_brier_array(recal, y, clones)

            diff_c = brier_const - brier_recal
            point_c = float(diff_c.mean())
            draws_c = diff_c[bidx].mean(axis=1)
            lo_c, hi_c = np.quantile(draws_c, [0.025, 0.975])
            p_one = float((1 + np.sum(draws_c <= 0.0)) / (REPS + 1))

            diff_r = brier_raw - brier_recal
            point_r = float(diff_r.mean())
            draws_r = diff_r[bidx].mean(axis=1)
            lo_r, hi_r = np.quantile(draws_r, [0.025, 0.975])

            ds_eval += 1
            pair_records.append(dict(
                dataset=ds,
                method=m,
                evaluated=True,
                run=spec["run"],
                alpha=alpha,
                coverage=float(covered.mean()),
                brier_constant=float(brier_const.mean()),
                brier_raw=float(brier_raw.mean()),
                brier_recalibrated=float(brier_recal.mean()),
                gain_over_constant=point_c,
                ci95_over_constant=[float(lo_c), float(hi_c)],
                ci_above_zero=bool(lo_c > 0.0),
                p_one_sided=p_one,
                gain_over_raw=point_r,
                ci95_over_raw=[float(lo_r), float(hi_r)],
            ))
        cohort_summaries[ds] = dict(
            n_heldout_clones=int(n_cl),
            n_heldout_cells=int(len(y)),
            n_evaluated_methods=ds_eval,
        )

    eval_idx = [i for i, r in enumerate(pair_records) if r["evaluated"]]
    p_adj = holm_adjust([pair_records[i]["p_one_sided"] for i in eval_idx])
    for i, pa in zip(eval_idx, p_adj):
        pair_records[i]["p_holm"] = float(pa)
        pair_records[i]["holm_confirmed"] = bool(pa < 0.05 and pair_records[i]["ci_above_zero"])

    eval_recs = [pair_records[i] for i in eval_idx]
    summary = dict(
        n_evaluated_pairs=len(eval_recs),
        n_missing_pairs=len(pair_records) - len(eval_recs),
        n_ci95_above_zero=sum(r["ci_above_zero"] for r in eval_recs),
        n_holm_confirmed=sum(r["holm_confirmed"] for r in eval_recs),
        n_positive_point=sum(r["gain_over_constant"] > 1e-12 for r in eval_recs),
        n_negative_point=sum(r["gain_over_constant"] < -1e-12 for r in eval_recs),
        median_gain_over_constant=float(np.median([r["gain_over_constant"] for r in eval_recs])) if eval_recs else None,
        cohorts=cohort_summaries,
    )
    return summary, pair_records


def cmd_fit_freeze():
    datasets = {}
    total_pairs = 0
    for ds in C.TIER1:
        if not C.frozen(ds)["inclusion"]["condition_met"]:
            continue
        ctx = C.setup(ds)
        acc, truth = ctx["acc"], ctx["t"]
        # Safety invariant: verify zero set-aside cells enter C.setup(ds)
        obs = pd.read_csv(Path(ctx["inputs"]) / "obs.csv", usecols=["full_cell", "set_aside"])
        sa = obs.set_index("full_cell").loc[truth["rows"], "set_aside"].astype(str).isin(["True", "true"])
        assert not bool(sa.any()), f"BUG: set_aside cell in open split of {ds}"
        w = C.S.clone_weights(acc.clone)
        w = w / w.sum()
        c_row = (w @ acc.y).tolist()
        methods = {}
        for name in C.SC.ENTRANTS:
            run = C.SC.shares_at(ctx["inputs"], ctx["timed"], name, truth["rows"], truth["ends"])
            if run["P"] is None or not np.isfinite(run["P"]).all(axis=1).any():
                methods[name] = dict(evaluated=False, run=run.get("run"))
                continue
            raw, covered = C.T.fill_missing(run["P"], acc.floor_row)
            _, alpha = fit_open_constant_and_alpha(acc, raw)
            total_pairs += 1
            methods[name] = dict(
                evaluated=True,
                run=run.get("run"),
                coverage_open=float(covered.mean()),
                alpha=alpha,
            )
        datasets[ds] = dict(
            name=ctx["name"],
            fates=list(truth["ends"]),
            open_n_clones=int(len(np.unique(acc.clone))),
            open_n_cells=int(len(acc.y)),
            clone_constant=c_row,
            floor_row=np.asarray(acc.floor_row, float).tolist(),
            methods=methods,
        )
    out = dict(
        generated_utc=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        note="Frozen open-split within-cohort recalibration coefficients for A3 Part 3 sealed reserved test. Reserved clones were NEVER read.",
        n_evaluated_pairs=total_pairs,
        datasets=datasets,
    )
    COEFF_PATH.write_text(json.dumps(out, indent=2, allow_nan=False) + "\n")
    print(f"Wrote {COEFF_PATH} ({total_pairs} evaluated pairs across {list(datasets.keys())})")


def cmd_self_test():
    """End-to-end test on a deterministic 75/25 hash split of OPEN scored clones ONLY."""
    SELFTEST_OUT.mkdir(parents=True, exist_ok=True)
    coeffs_train = {}
    heldout_data = {}
    for ds in C.TIER1:
        if not C.frozen(ds)["inclusion"]["condition_met"]:
            continue
        ctx = C.setup(ds)
        acc, truth = ctx["acc"], ctx["t"]
        obs = pd.read_csv(Path(ctx["inputs"]) / "obs.csv", usecols=["full_cell", "set_aside"])
        sa = obs.set_index("full_cell").loc[truth["rows"], "set_aside"].astype(str).isin(["True", "true"])
        assert not bool(sa.any()), "reserved clone leaked!"
        keys = np.asarray(truth["clone_key_of_row"]).astype(str)
        # Deterministic 25% mock-reserved split strictly inside open clones
        mock_res = np.array([
            int(hashlib.sha256(f"selftest|{ds}|{k}".encode()).hexdigest()[:8], 16) % 4 == 0
            for k in keys
        ])
        tr = ~mock_res
        te = mock_res
        assert not set(keys[tr]).intersection(set(keys[te]))
        w_tr = C.S.clone_weights(acc.clone[tr])
        w_tr = w_tr / w_tr.sum()
        c_tr = w_tr @ acc.y[tr]
        methods_tr = {}
        preds_te = {}
        for name in C.SC.ENTRANTS:
            run = C.SC.shares_at(ctx["inputs"], ctx["timed"], name, truth["rows"], truth["ends"])
            if run["P"] is None or not np.isfinite(run["P"]).all(axis=1).any():
                methods_tr[name] = dict(evaluated=False, run=run.get("run"))
                preds_te[name] = None
                continue
            raw_all, _ = C.T.fill_missing(run["P"], acc.floor_row)
            direction = raw_all[tr] - c_tr
            denom = float(w_tr @ np.square(direction).sum(axis=1))
            numer = float(w_tr @ (direction * (acc.y[tr] - c_tr)).sum(axis=1))
            alpha = float(np.clip(numer / denom, 0.0, 1.0)) if denom > 0.0 else 0.0
            methods_tr[name] = dict(evaluated=True, run=run.get("run"), alpha=alpha)
            preds_te[name] = run["P"][te]
        coeffs_train[ds] = dict(
            clone_constant=c_tr.tolist(),
            floor_row=np.asarray(acc.floor_row, float).tolist(),
            methods=methods_tr,
        )
        heldout_data[ds] = dict(y=acc.y[te], clones=acc.clone[te], preds=preds_te)

    summary, records = evaluate_family(heldout_data, coeffs_train)
    out_json = SELFTEST_OUT / "selftest_result.json"
    out_json.write_text(json.dumps(dict(
        mode="OPEN_CLONES_ONLY_SELF_TEST",
        reserved_clones_read=False,
        summary=summary,
        pairs=records,
    ), indent=2, allow_nan=False) + "\n")
    print("SELF-TEST PASSED (open clones only; zero reserved clones read):")
    print(json.dumps(summary, indent=2))


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def cmd_seal():
    assert PROTOCOL_PATH.exists(), f"missing {PROTOCOL_PATH}"
    assert COEFF_PATH.exists(), f"missing {COEFF_PATH}"
    coeffs = json.loads(COEFF_PATH.read_text())
    files = [
        PROTOCOL_PATH,
        Path(__file__).resolve(),
        COEFF_PATH,
    ]
    for ds, info in sorted(coeffs["datasets"].items()):
        files.append(ROOT / "results" / "benchmark" / "confirm" / "inputs" / f"{ds}_12000" / "manifest.json")
        files.append(ROOT / "results" / "benchmark" / "confirm" / "scores" / f"{ds}.json")
        timed_dir = ROOT / "results" / "benchmark" / "staged" / "timed" / ds
        for m, mspec in sorted(info["methods"].items()):
            if not mspec["evaluated"]:
                continue
            rdir = timed_dir / mspec["run"]
            files.append(rdir / "run_status.json")
            for cand in ("shares.npz", "shares.csv"):
                if (rdir / cand).exists():
                    files.append(rdir / cand)
    seen = set()
    lines = []
    for p in files:
        rel = p.resolve().relative_to(ROOT).as_posix()
        if rel in seen:
            continue
        seen.add(rel)
        assert p.exists(), f"missing sealed input {rel}"
        lines.append(f"{sha256_file(p)}  {rel}")
    SEAL_PATH.write_text("\n".join(lines) + "\n")
    print(f"Wrote {SEAL_PATH} with {len(lines)} SHA-256 entries")


def cmd_run_reserved(args):
    if not args.confirm_unseal_reserved_clones_once:
        sys.exit("REFUSED: run-reserved is SEALED. Pass --confirm-unseal-reserved-clones-once only after explicit author release.")
    # Verify seal before touching anything
    rc = subprocess.run(["sha256sum", "--quiet", "-c", str(SEAL_PATH)], cwd=ROOT).returncode
    if rc != 0:
        sys.exit("REFUSED: RESERVED_TEST.sha256 verification FAILED. Do not unseal.")
    # Implementation for future one-time author execution:
    # Loads ONLY reserved clones (set_aside == True) present in the 12,000-cell snapshot with >=2 later cells over fates,
    # evaluates frozen (c_d, alpha_{d,m}) from reserved_test_coefficients.json via evaluate_family(), and writes RESERVED_OUT.
    sys.exit("REFUSED: author unsealing requires interactive confirmation; not invoked in preparation stage.")


def main():
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("fit-freeze")
    sub.add_parser("self-test")
    sub.add_parser("seal")
    p_run = sub.add_parser("run-reserved")
    p_run.add_argument("--confirm-unseal-reserved-clones-once", action="store_true")
    args = ap.parse_args()
    if args.cmd == "fit-freeze":
        cmd_fit_freeze()
    elif args.cmd == "self-test":
        cmd_self_test()
    elif args.cmd == "seal":
        cmd_seal()
    elif args.cmd == "run-reserved":
        cmd_run_reserved(args)


if __name__ == "__main__":
    main()
