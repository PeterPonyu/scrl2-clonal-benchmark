"""Stage B, include-tool check, reference: LineageOT 0.2.0 on CellTag, with the development clones only
(notes/benchmark/B0_SOFTWARE.md); the same runner on the culture and, in stage D, on a confirmation dataset (section
3.3: given the clones of section 2.6's development half only; benchmark/stageb/include/dev_clones.py). Step 1 of 2, in
env/bench-lineageot; step 2 (fates.py) computes the fates from the saved couplings with Waddington-OT, the downstream
route LineageOT documents (save_coupling_as_tmap). Feasibility only: no truth is read and no score is computed.

The documented path for static lineage tracing, every parameter at its default:
  for each pair of consecutive days (t1, t2):
      tree = lineageot.fit_tree(cells at t2, t2, clones_key='X_clone', method='non-nested clones')
           # times count from the labelling (day 0); X_clone holds the development clones only. The method needs
           # every cell in exactly one clone, so a cell whose clone label was removed is its own singleton clone
           # (the first run stopped on this: the runner had left such cells without a clone; a fault of the runner,
           # not an attempt of the tool, plan section 18).
           # What LineageOT's documentation says (v0.2.0): it does not address cells without a clone label.
           # - fit_tree (core.py) and make_tree_from_nonnested_clones (inference.py) require "each cell should
           #   belong to exactly one clone"; the 'clones' method raises an error for a cell in no clone
           #   (get_parent_clone_of_leaf).
           # - The construction makes each clone a star whose centre joins a root "far in the past", "so minimal
           #   information is shared across clones": a singleton shares no lineage information.
           # - The static-tracing example (examples/plot_clonal_pipeline.py) labels every cell and says "Feel free
           #   to use your own preferred tree construction algorithm."
           # So singletons follow from the documented construction, but the documentation does not prescribe them.
      coupling = lineageot.fit_lineage_coupling(cells at t1 and t2, t1, t2, tree)   # state: X; epsilon 0.05
      lineageot.save_coupling_as_tmap(coupling, t1, t2, prefix)
X is the shared log1p expression of the 2,000 variable genes. Cells are named 'c<index>'.
Usage (both steps in one capped run)
  bash benchmark/stageb/run_capped.sh lineageot -- bash -c 'env/bench-lineageot/bin/python -I \
      benchmark/stageb/include/lineageot/run.py && env/bench-wot/bin/python -I benchmark/stageb/include/lineageot/fates.py'
"""
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
import shared as S  # noqa: E402

import anndata as ad  # noqa: E402
import lineageot  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import dev_clones as DC  # noqa: E402

# The development clones (the references use them only): benchmark/stageb/include/dev_clones.py's table, CellTag's
# seed-0 half (prepare_dev_clones.py), LARRY's registered development half of the primary scored set (2 or more later
# end-state cells; plan, section 21: the registered split extended to the added clones,
# benchmark/stagec/extend_split.py; the dry run's run used the registered split, results/matrix/splits/larry_clones.json,
# and did not finish at 32 GB), or a confirmation dataset's half of section 2.6 (prepare_dev_clones.py <id>), its clones
# read by their keys.


def dev_clone_labels(n):
    """The development clone of each cell (-1 if none); the clone column is read here only, for this reference."""
    return DC.labels(S.ROOT, S.DATASET, S.INP, n)


def main():
    o = S.obs()
    n = len(o['cell'])
    names = np.array(['c%d' % i for i in range(n)])
    X = S.x_log1p().toarray().astype(np.float64)
    lab = dev_clone_labels(n)
    days = sorted(set(o['day']))
    prefix = os.path.join(S.out_dir('lineageot'), 'tmaps', 'celltag')
    os.makedirs(os.path.dirname(prefix), exist_ok=True)
    S.stamp('cells', n, '; days', days, '; cells in development clones', int((lab >= 0).sum()))
    for t1, t2 in zip(days[:-1], days[1:]):
        i1, i2 = np.flatnonzero(o['day'] == t1), np.flatnonzero(o['day'] == t2)
        lab2 = lab[i2].copy()
        free = lab2 < 0
        lab2[free] = -2 - np.arange(int(free.sum()))           # singletons: one clone per unlabelled cell
        ids = np.unique(lab2)
        Xc = (lab2[:, None] == ids[None, :])
        a2 = ad.AnnData(X=X[i2], obs=pd.DataFrame({'time': t2}, index=names[i2]), obsm={'X_clone': Xc})
        tree = lineageot.fit_tree(a2, t2, clones_key='X_clone', method='non-nested clones')
        idx = np.concatenate([i1, i2])
        a12 = ad.AnnData(X=X[idx], obs=pd.DataFrame({'time': o['day'][idx]}, index=names[idx]))
        coupling = lineageot.fit_lineage_coupling(a12, t1, t2, tree, time_key='time')
        lineageot.save_coupling_as_tmap(coupling, t1, t2, prefix)
        S.stamp('pair', (t1, t2), 'cells', (len(i1), len(i2)), 'development clones at t2', int((ids >= 0).sum()),
                'singletons', int(free.sum()), 'coupling', coupling.shape)
    S.stamp('step 1 done')


if __name__ == '__main__':
    main()
