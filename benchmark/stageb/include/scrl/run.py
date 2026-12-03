"""Stage B, include-tool check: scRL 2.0.0 as released, on the shared 2-D UMAP (notes/benchmark/B0_SOFTWARE.md).
Feasibility only: no truth is read and no score is computed.

The documented path (the package's docstrings), every parameter at its default except the seed:
  gres = scRL.grids_from_embedding(umap)                   # n None: 50 grid points in 2-D; 'scan'
  scRL.project_cluster(gres, clusters=partition)            # the shared partition (start, ends, Leiden others)
  scRL.align_pseudotime(gres, 'start', seed=0)             # its docstring: give seed to make it reproducible
  scRL.fate_probabilities(gres, {'Reprogrammed': 'Reprogrammed', 'Failed': 'Failed'})   # forward 0.25, 5,000 steps
The package brings the lineage values back to its cells (gres.embedding['fate_<lineage>'], clipped, not renormalised)
with the share of arriving walks ('fate_reached') and 'none' where fewer than half arrive ('fate_top'). The shares
are those values divided by their sum, as project_cells documents for cells; a cell whose walks reach neither end
has no estimate. The cells marked 'none' are counted beside.
Usage  bash benchmark/stageb/run_capped.sh scrl -- env/bench-main/bin/python -I benchmark/stageb/include/scrl/run.py
"""
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
import shared as S  # noqa: E402

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import scRL  # noqa: E402

# The settings grid (notes/benchmark/SETTINGS_GRID.md, scRL 2.0.0), copied from that file: setting 1, the defaults,
# then one argument changed at a time. BENCH_SETTING=<id> writes to scrl_<id>.
SETTINGS = {
    'SCRL-1': {},
    'SCRL-2': {'fate_probabilities': {'forward': 1}},
    'SCRL-3': {'fate_probabilities': {'forward': 0}},
    'SCRL-4': {'grids_from_embedding': {'method': 'occupancy'}},
    'SCRL-5': {'align_pseudotime': {'boundary': False}},
}


def main():
    S.setting(SETTINGS)
    seed = int(os.environ.get('BENCH_SEED') or 0)  # BENCH_SEED: a stability source, the method's own seed
    calls = dict(grids_from_embedding=S.call('grids_from_embedding'),
                 align_pseudotime=S.call('align_pseudotime', {'seed': seed}),
                 fate_probabilities=S.call('fate_probabilities'))
    S.plan()
    group = S.partition()
    Y = S.umap()
    S.stamp('cells', len(group), '; scRL', scRL.__version__)
    gres = scRL.grids_from_embedding(Y, **calls['grids_from_embedding'])
    scRL.project_cluster(gres, clusters=pd.Series(pd.Categorical(group)))
    scRL.align_pseudotime(gres, 'start', **calls['align_pseudotime'])
    scRL.fate_probabilities(gres, {f: f for f in S.FATES}, **calls['fate_probabilities'])
    emb = gres.embedding
    V = np.column_stack([np.asarray(emb['fate_' + f], dtype=float) for f in S.FATES])
    assert V.shape[0] == len(group), (V.shape, len(group))
    reached = np.asarray(emb['fate_reached'], dtype=float)
    top = np.asarray(emb['fate_top']).astype(str)
    S.stamp('grid points kept', len(gres.grids['mapped_grids']), '; cells reaching neither end',
            int((V.sum(1) == 0).sum()), "; cells marked 'none'", int((top == 'none').sum()))
    S.save_shares('scrl', S.renorm(V),
                  note="scRL's cell values divided by their sum; 'none' (fewer than half the walks arrive) counted "
                       'beside', versions=dict(scRL=scRL.__version__, numpy=np.__version__),
                  settings=dict(grids='defaults', start=f"'start' cluster, seed {seed}",
                                fate_probabilities='defaults (forward 0.25, steps 5000, min_reached 0.5)',
                                cells_marked_none=int((top == 'none').sum()),
                                cells_reaching_neither_end=int((V.sum(1) == 0).sum()),
                                reached_median=float(np.median(reached))),
                  raw=dict(values=V, reached=reached))


if __name__ == '__main__':
    main()
