"""A5 Part 2: VIA 0.2.4 runner beside the other entrants (post hoc, outside protocol).

Runs in env/bench-via-scipy112 (scipy < 1.13). Reads the matched inputs through shared.py:
  - 50 PCs (S.pca())
  - shared partition built from the 15-NN graph (S.partition())
  - shared root cell (S.obs()['is_root'])
  - cohort end populations (S.FATES)
Uses one fixed seed (random_seed=42), bounded num_threads, and defaults otherwise:
  - via:       knn=15 (matching the 15-neighbour graph)
  - via_knn30: knn=30 (VIA 0.2.4 built-in default, matching benchmark/stageb/include/via/run.py)

Maps VIA terminal clusters to S.FATES via VIA's own user-defined modal cluster assignment
(mode(v0.labels[group == f]) matching VIA._get_terminal_clusters_user_defined_), preserving
Gate-2 Rule 3 (missing or colliding fate stays NaN, never silently 0) and recording both
the user-defined mode mapping and the majority-label diagnostic mapping in summary.json.
"""
import argparse
from collections import Counter
import os
import sys

ROOT = '.'
sys.path.insert(0, os.path.join(ROOT, 'benchmark', 'stageb', 'include'))
import shared as S  # noqa: E402

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import scipy  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--cohort', required=True)
    ap.add_argument('--variant', required=True, choices=['via', 'via_knn30'])
    ap.add_argument('--knn', type=int, required=True)
    ap.add_argument('--num-threads', type=int, default=6)
    ap.add_argument('--seed', type=int, default=42)
    args = ap.parse_args()

    out = S.out_dir(args.variant)
    os.chdir(out)
    from pyVIA.core import VIA

    o = S.obs()
    group = S.partition()
    root = int(np.flatnonzero(o['is_root'])[0])
    pca = S.pca()
    fates = list(S.FATES)
    S.stamp(args.cohort, args.variant, 'cells', len(group), '; root', root,
            '; fates', len(fates), '; knn', args.knn, '; scipy', scipy.__version__)

    v0 = VIA(
        data=pca,
        true_label=list(group),
        root_user=[root],
        user_defined_terminal_group=fates,
        knn=args.knn,
        random_seed=args.seed,
        num_threads=args.num_threads,
        do_compute_embedding=False,
    )
    v0.run_VIA()

    bp = np.asarray(v0.single_cell_bp_rownormed, dtype=float)
    term = [int(c) for c in v0.terminal_clusters]
    labels = np.asarray(v0.labels)

    # 1. Exact user-defined modal cluster assignment (matching VIA._get_terminal_clusters_user_defined_)
    mode_cluster_of_fate = {}
    cluster_to_fates = {}
    for f in fates:
        idx = np.flatnonzero(group == f)
        cnt = Counter(labels[idx].tolist())
        # func_mode in pyVIA uses Counter.most_common(1)[0][0]
        c_mode = int(cnt.most_common(1)[0][0])
        mode_cluster_of_fate[f] = c_mode
        cluster_to_fates.setdefault(c_mode, []).append(f)

    # 2. Majority-label diagnostic (benchmark/stageb/include/via/run.py)
    maj_names = []
    for c in term:
        vals, counts = np.unique(group[labels == c], return_counts=True)
        maj_names.append(str(vals[counts.argmax()]))

    collisions = {str(c): fl for c, fl in cluster_to_fates.items() if len(fl) > 1}
    not_in_term = [f for f in fates if mode_cluster_of_fate[f] not in term]
    unique_fates = [f for f in fates if len(cluster_to_fates[mode_cluster_of_fate[f]]) == 1 and mode_cluster_of_fate[f] in term]
    missing_or_collided = [f for f in fates if f not in unique_fates]

    S.stamp('terminal clusters:', term, '; maj_names:', maj_names)
    S.stamp('mode_cluster_of_fate:', mode_cluster_of_fate, '; collisions:', collisions, '; not_in_term:', not_in_term)

    n = len(group)
    P = np.full((n, len(fates)), np.nan, dtype=float)
    for j, f in enumerate(fates):
        if f in unique_fates:
            col_idx = term.index(mode_cluster_of_fate[f])
            P[:, j] = bp[:, col_idx]

    # Gate-2 Rule 3: if any fate lacks a unique terminal cluster, rows stay NaN (never silently 0)
    if missing_or_collided:
        shares = np.full((n, len(fates)), np.nan, dtype=float)
    else:
        shares = S.renorm(P)

    # Also build majority-label diagnostic shares (if all fates uniquely appear in maj_names)
    P_maj = np.full((n, len(fates)), np.nan, dtype=float)
    for j, f in enumerate(fates):
        cols = [i for i, nm in enumerate(maj_names) if nm == f]
        if cols:
            P_maj[:, j] = bp[:, cols].sum(1)
    maj_missing = [f for f in fates if f not in maj_names]
    shares_maj = np.full((n, len(fates)), np.nan, dtype=float) if maj_missing else S.renorm(P_maj)

    S.save_shares(
        args.variant,
        shares,
        note=(
            f'A5 Part 2 ({args.variant}, post hoc outside protocol, reported beside panels never inside): '
            'VIA 0.2.4 single_cell_bp_rownormed mapped via user-defined modal terminal cluster per end population '
            'and renormalised over S.FATES (missing/collided fate -> NaN per Gate-2 Rule 3)'
        ),
        versions=dict(pyVIA='0.2.4', numpy=np.__version__, scipy=scipy.__version__, pandas=pd.__version__),
        settings=dict(
            post_hoc_outside_protocol=True,
            variant=args.variant,
            knn=args.knn,
            random_seed=args.seed,
            num_threads=args.num_threads,
            defaults_otherwise=True,
            root_user=[root],
            user_defined_terminal_group=fates,
            n_via_clusters=int(len(set(labels.tolist()))),
            terminal_clusters=term,
            terminal_cluster_majority_labels=maj_names,
            mode_cluster_of_fate=mode_cluster_of_fate,
            fate_cluster_collisions=collisions,
            fates_not_in_terminal_clusters=not_in_term,
            fates_missing_or_collided=missing_or_collided,
            majority_mapping_missing_fates=maj_missing,
        ),
        raw=dict(
            single_cell_bp_rownormed=bp,
            terminal_clusters=np.asarray(term, dtype=np.int32),
            via_labels=labels.astype(np.int32),
            shares_majority_mapping=shares_maj,
        ),
    )


if __name__ == '__main__':
    main()
