"""Stage B, include-tool check: VIA (pyVIA 0.2.4), its terminal groups set to the end populations
(notes/benchmark/B0_SOFTWARE.md). Feasibility only: no truth is read and no score is computed.

The documented path (VIA's tutorials), every other parameter at its default:
  v0 = VIA(data=the shared 50 PCs, true_label=the shared partition, root_user=[the shared root cell],
           user_defined_terminal_group=['Reprogrammed', 'Failed'])
       # knn 30, too_big_factor 0.4, resolution_parameter 1, edge and cluster-graph pruning 0.15, random_seed 42,
       # 1,300 Markov simulations, do_compute_embedding False (so s_gd2 is not called; B0_SOFTWARE.md)
  v0.run_VIA()
  v0.single_cell_bp_rownormed: cells x VIA's terminal clusters, rows summing to 1
Each terminal cluster is named by the end population most of its cells belong to; terminal clusters of one end are
summed. Output: shares over the two ends (results/benchmark/stageb/include/via/).
Usage  bash benchmark/stageb/run_capped.sh via -- env/bench-via/bin/python -I benchmark/stageb/include/via/run.py
       The run outside the stated effort (plan, section 18; env/bench-via_outside, scipy pinned to 1.14.1) writes under
       its own name: bash benchmark/stageb/run_capped.sh via_outside -- env/bench-via_outside/bin/python -I \
           benchmark/stageb/include/via/run.py via_outside
"""
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
import shared as S  # noqa: E402

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402


TOOL = sys.argv[1] if len(sys.argv) > 1 else 'via'


def main():
    os.chdir(S.out_dir(TOOL))                            # anything VIA writes stays with the run's outputs
    from pyVIA.core import VIA
    o = S.obs()
    group = S.partition()
    root = int(np.flatnonzero(o['is_root'])[0])
    S.stamp('cells', len(group), '; root', root)
    v0 = VIA(data=S.pca(), true_label=list(group), root_user=[root], user_defined_terminal_group=list(S.FATES))
    v0.run_VIA()
    bp = np.asarray(v0.single_cell_bp_rownormed, dtype=float)
    term = list(v0.terminal_clusters)
    labels = np.asarray(v0.labels)
    names = []
    for c in term:
        vals, counts = np.unique(group[labels == c], return_counts=True)
        names.append(str(vals[counts.argmax()]))
    S.stamp('terminal clusters', term, '->', names, '; bp', bp.shape)
    P = np.full((len(group), 2), 0.0)
    for j, f in enumerate(S.FATES):
        cols = [i for i, nm in enumerate(names) if nm == f]
        if cols:
            P[:, j] = bp[:, cols].sum(1)
    missing = [f for f in S.FATES if f not in names]
    P = S.renorm(P) if not missing else np.full_like(P, np.nan)
    import scipy
    S.save_shares(TOOL, P, note='VIA single_cell_bp_rownormed, terminal clusters named by their majority end '
                                 'population and summed per end; renormalised over the two ends',
                  versions=dict(pyVIA='0.2.4', numpy=np.__version__, scipy=scipy.__version__, pandas=pd.__version__),
                  settings=dict(defaults=True, root_user=[root], user_defined_terminal_group=list(S.FATES),
                                terminal_clusters=[int(c) for c in term], terminal_cluster_ends=names,
                                ends_without_a_terminal_cluster=missing,
                                other_terminal_mass_mean=float(bp[:, [i for i, nm in enumerate(names)
                                                                       if nm not in S.FATES]].sum(1).mean())
                                if any(nm not in S.FATES for nm in names) else 0.0))


if __name__ == '__main__':
    main()
