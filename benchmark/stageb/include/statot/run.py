"""Stage B, include-tool check: StationaryOT 0.0.14, sinks on the end cells, in its own environment with the shared
inputs as plain files (notes/benchmark/B0_SOFTWARE.md; plan, section 17). Feasibility only: no truth is read and no
score is computed.

The function has no defaults for eps, the growth rates or dt, so the values of the package's documented example
(examples/arabidopsis_analysis.ipynb) are used:
  sinks = the end cells; sources = every other cell (the README: "typically the complement of the sink vector")
  C = squared Euclidean distances in PCA space (the shared 50 PCs)
  g = 1 for every cell (no measured growth rate), 0 for the sinks
  gamma, mu, nu = statot(x, C=C, eps=0.025 * mean(C), method='ent', g=g, dt=0.25, maxiter=5000, tol=1e-9)
  P = row_normalise(gamma, sink_idx=sinks)
  B = compute_fate_probs_lineages(P, sinks, labels)      # labels: the end population of each sink
Output: B over the two ends (results/benchmark/stageb/include/statot/).
Usage  bash benchmark/stageb/run_capped.sh statot -- env/bench-statot/bin/python -I \
           benchmark/stageb/include/statot/run.py
"""
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
import shared as S  # noqa: E402

import numpy as np  # noqa: E402
import ot  # noqa: E402
import statot  # noqa: E402
import statot.inference as I  # noqa: E402
from sklearn.metrics.pairwise import euclidean_distances  # noqa: E402


NATIVE = os.environ.get('BENCH_STATOT_NATIVE', '') == '1'
NAME = 'statot_native' if NATIVE else 'statot'
# The settings grid (notes/benchmark/SETTINGS_GRID.md, StationaryOT 0.0.14), copied from that file: setting 1, the
# defaults (the example's eps and dt where the function has none), then one argument changed at a time; STOT-A1 and
# STOT-A2 are reading A's halved and doubled eps (its factor of mean(C)). BENCH_SETTING=<id> writes to statot_<id>.
SETTINGS = {
    'STOT-1': {},
    'STOT-2': {'statot': {'method': 'quad'}},
    'STOT-3': {'cost': {'squared': False}},
    'STOT-A1': {'eps': {'factor': 0.0125}},
    'STOT-A2': {'eps': {'factor': 0.05}},
}


def native_pcs():
    """The native arm (BENCH_STATOT_NATIVE=1; plan, section 22): the documented example's coordinates,
    scanpy.pp.pca(adata, use_highly_variable=False) at its defaults (50 components), on the expression of every gene
    expressed in at least one cell; the example's input matrix is prepared by no stated rule, so the shared
    transformation, log1p of the values as stored, is used (section 22, line 5). Everything after it is this runner's
    (the example's values where the function has no default: eps 0.025 x mean(C), dt 0.25; sinks the end populations)."""
    import anndata
    import scanpy as sc
    X, genes = S.full_expression()
    a = anndata.AnnData(X=X)
    a.X.data = np.log1p(a.X.data)
    sc.pp.pca(a, use_highly_variable=False)
    return np.asarray(a.obsm['X_pca'], dtype=np.float64)


def main():
    S.setting(SETTINGS)
    calls = dict(cost=S.call('cost', {'squared': True}), eps=S.call('eps', {'factor': 0.025}),
                 statot=S.call('statot', dict(method='ent', dt=0.25, maxiter=5000, tol=1e-9)))
    S.plan()
    o = S.obs()
    x = native_pcs() if NATIVE else S.pca().astype(np.float64)
    sink = np.isin(o['end'], S.FATES)
    labels = np.where(sink, o['end'], '').astype(str)
    S.stamp('cells', len(x), '; sinks', int(sink.sum()), '; POT', ot.__version__)
    C = euclidean_distances(x, x)
    if calls['cost']['squared']:
        C = np.square(C)
    eps = calls['eps']['factor'] * np.mean(C)
    g = np.ones(len(x))
    g[sink] = 0.0
    S.stamp('cost matrix', C.shape, '; eps', eps)
    gamma, mu, nu = I.statot(x, C=C, eps=eps, g=g, **calls['statot'])
    del C
    S.stamp('coupling done; marginal errors', float(np.abs(gamma.sum(1) - mu).max()), float(np.abs(gamma.sum(0) - nu).max()))
    P = I.row_normalise(gamma, sink_idx=sink)
    del gamma
    res = I.compute_fate_probs_lineages(P, sink, labels)
    B, lin = (res if isinstance(res, tuple) else (res, sorted(set(labels[sink]))))
    lin = [str(v) for v in lin]
    S.stamp('fate probabilities', np.shape(B), lin)
    B = np.asarray(B, dtype=float)
    Q = np.column_stack([B[:, lin.index(f)] for f in S.FATES])
    S.save_shares(NAME, S.renorm(Q), note='StationaryOT fate probabilities by lineage over the given ends',
                  versions=dict(statot='0.0.14', POT=ot.__version__, numpy=np.__version__),
                  settings=dict(source='the complement of the sinks', sinks='the end cells',
                                cost=('squared ' if calls['cost']['squared'] else '') + 'Euclidean on the shared 50 PCs',
                                eps='%g * mean(C)' % calls['eps']['factor'], eps_value=eps,
                                growth='1, sinks 0', **calls['statot'],
                                row_sum_before_renorm_min=float(Q.sum(1).min())))


if __name__ == '__main__':
    main()
