"""A5 Part 1: CellRank 2.4.0 CytoTRACEKernel snapshot-only proxy runner (post hoc, outside protocol).

Runs in frozen env/bench-main (CellRank 2.4.0, scanpy 1.12.6, no cellmapper/scvelo installed).
The exact documented CellRank 2.4.0 CellMapper path is recorded as PENDING in PLAN.md/REPORT.md.
This script evaluates two snapshot-only proxies built purely from frozen snapshot files:
  - cellrank_cytotrace_knn15: full expressed log1p matrix (X_expressed_stored.npz) smoothed by
      row-normalised (I + knn15_connectivities) stored as adata.layers['imputed'] (1st-order
      15-NN moment smoothing, equivalent to scvelo.pp.moments on the shared 15-NN graph).
  - cellrank_cytotrace_X: full expressed log1p matrix passed directly with CellRank's built-in
      unimputed option compute_cytotrace(layer='X').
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
    ap.add_argument('--variant', required=True, choices=['cellrank_cytotrace_knn15', 'cellrank_cytotrace_X'])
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
    if args.variant == 'cellrank_cytotrace_knn15':
        # 1st-order 15-NN connectivity smoothing: row-normalised (I + connectivities) @ X
        C_self = (conn.astype(np.float32) + sp.eye(n, format='csr', dtype=np.float32)).tocsr()
        row_sums = np.asarray(C_self.sum(axis=1)).ravel()
        W = sp.diags(1.0 / row_sums, format='csr', dtype=np.float32) @ C_self
        a.layers['imputed'] = (W @ a.X).toarray().astype(np.float32)
        layer = 'imputed'
        S.stamp('built 15-NN smoothed imputed layer:', a.layers['imputed'].shape)
    else:
        layer = 'X'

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
            f'A5 Part 1 ({args.variant}, post hoc outside protocol, snapshot-only proxy — CellMapper path PENDING): '
            f'CellRank 2.4.0 CytoTRACEKernel on X_expressed_stored log1p (layer={layer}) + GPCCA'
        ),
        versions=dict(cellrank=cr.__version__, scanpy=sc.__version__, anndata=ad.__version__, numpy=np.__version__),
        settings=dict(
            post_hoc_outside_protocol=True,
            variant=args.variant,
            proxy_note='CellRank 2.4.0 documented CellMapper imputer is absent from frozen env/bench-main (PENDING)',
            n_expressed_genes=int(a.n_vars),
            layer=layer,
            smoothing='row-normalised (I + knn15_connectivities) @ X_log1p' if layer == 'imputed' else 'none (layer=X)',
            terminal_states='all end cells',
            solver_used=solver_used,
            gmres_error=gmres_error,
        ),
    )


if __name__ == '__main__':
    main()
