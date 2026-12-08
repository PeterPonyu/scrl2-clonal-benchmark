"""Round 8: CellRank 2.4.0 CytoTRACEKernel by its documented path (cellmapper imputation; post hoc, outside protocol).

Runs in env/bench-cellrank-ctk (frozen env/bench-main plus cellmapper 0.3.0 only; bench-main itself unchanged).
Imputation follows the CytoTRACEKernel docstring of CellRank 2.4.0:
  adata.layers['imputed'] = CellMapper(adata).map(layer_key='X', use_rep='X_pca').query_imputed.X
with X_pca = the shared 50 principal components of the frozen inputs. See results/benchmark/beside/round8/cytotrace_doc/PLAN.md.
"""
import argparse
import os
import sys

ROOT = '.'
sys.path.insert(0, os.path.join(ROOT, 'benchmark', 'stageb', 'include'))
import shared as S  # noqa: E402

import anndata as ad  # noqa: E402
import cellrank as cr  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import scanpy as sc  # noqa: E402
import scipy.sparse as sp  # noqa: E402


def fate_columns(fp, fates):
    names = [str(x) for x in fp.names]
    if set(names) != set(fates) or len(names) != len(fates):
        raise SystemExit(f"the fate probabilities' columns {names} are not the ends {list(fates)}")
    return np.asarray(fp.X)[:, [names.index(f) for f in fates]]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--cohort', required=True)
    ap.add_argument('--variant', default='cellrank_cytotrace_cellmapper', choices=['cellrank_cytotrace_cellmapper'])
    args = ap.parse_args()

    o = S.obs()
    man = S.manifest()
    conn, dist = S.graph()
    Xe, genes_e = S.full_expression(expressed_only=True)
    n = len(o['cell'])
    names = np.array([str(i) for i in range(n)])

    a = ad.AnnData(
        X=Xe.copy(),
        obs=pd.DataFrame(index=names),
        var=pd.DataFrame(index=genes_e),
        obsp={'connectivities': conn, 'distances': dist},
    )
    if man['storage']['case'] == 'counts':
        sc.pp.normalize_total(a)
    sc.pp.log1p(a)

    S.stamp(args.cohort, args.variant, 'cells', n, 'genes', a.n_vars, '; cellrank', cr.__version__)
    from cellmapper import CellMapper
    import importlib.metadata as md
    a.obsm['X_pca'] = np.asarray(S.pca(), dtype=np.float32)
    assert a.obsm['X_pca'].shape[0] == n
    a.layers['imputed'] = CellMapper(a).map(layer_key='X', use_rep='X_pca').query_imputed.X.copy()
    if sp.issparse(a.layers['imputed']):
        a.layers['imputed'] = a.layers['imputed'].toarray()
    layer = 'imputed'
    S.stamp('cellmapper imputed layer:', a.layers['imputed'].shape)

    ctk = cr.kernels.CytoTRACEKernel(a)
    ctk.compute_cytotrace(layer=layer)
    ctk.compute_transition_matrix(show_progress_bar=False)
    S.stamp('CytoTRACEKernel transition matrix done')

    est = cr.estimators.GPCCA(ctk)
    est.set_terminal_states({f: list(names[o['end'] == f]) for f in S.FATES})

    solver_used = 'gmres (default, tol=1e-6)'
    gmres_error = None
    try:
        est.compute_fate_probabilities(show_progress_bar=False)
    except Exception as exc:
        gmres_error = f'{type(exc).__name__}: {exc}'
        S.stamp('gmres failed, applying Rule-1 direct remedy:', gmres_error)
        solver_used = "direct, use_petsc=False (Rule-1 remedy)"
        est.compute_fate_probabilities(solver='direct', use_petsc=False, show_progress_bar=False)

    fp = est.fate_probabilities
    S.stamp('fate probabilities', fp.shape, list(fp.names), 'solver:', solver_used)
    P = fate_columns(fp, S.FATES)
    S.save_shares(
        args.variant,
        P,
        note=(
            f'Round 8 ({args.variant}, post hoc outside protocol, documented CellMapper path): '
            f'CellRank 2.4.0 CytoTRACEKernel on X_expressed_stored log1p (layer={layer}) + GPCCA'
        ),
        versions=dict(cellrank=cr.__version__, scanpy=md.version('scanpy'), anndata=ad.__version__, numpy=np.__version__, cellmapper=md.version('cellmapper')),
        settings=dict(
            post_hoc_outside_protocol=True,
            variant=args.variant,
            imputation="CellMapper(adata).map(layer_key='X', use_rep='X_pca').query_imputed.X (CellRank 2.4.0 docstring)",
            use_rep='shared pca50.npy',
            n_expressed_genes=int(a.n_vars),
            layer=layer,
            terminal_states='all end cells',
            solver_used=solver_used,
            gmres_error=gmres_error,
        ),
    )


if __name__ == '__main__':
    main()
