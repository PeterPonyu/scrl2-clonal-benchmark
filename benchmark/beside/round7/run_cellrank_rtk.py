"""A5 Part 1: CellRank 2.4.0 RealTimeKernel on moscot couplings (post hoc, outside protocol).

Runs in env/bench-moscot (which holds moscot 0.5.2 and cellrank 2.4.0 together).
Variants:
  - cellrank_rtk_balanced:          moscot default balanced problem (uniform marginals, eps=1e-3, tau_a=tau_b=1.0)
  - cellrank_rtk_growth:            growth-informed moscot problem (birth-death marginals, eps=1e-3, tau_a=tau_b=1.0)
  - cellrank_rtk_growth_unbalanced: growth-informed unbalanced moscot (birth-death marginals, eps=1e-3, tau_a=tau_b=0.95)

Attaches shared pca50 to tp.adata.obsm['X_pca'] STRICTLY AFTER tp.solve() so moscot couplings
match the moscot runner bit-for-bit, while RealTimeKernel's self_transitions='connectivities'
computes the 15-NN connectivity graph on the shared 50 PCs. Terminal states and GPCCA fate
probabilities follow benchmark/stageb/include/cellrank/run.py (gmres default, Rule-1 direct
fallback if CellRank's own check stops gmres).
"""
import argparse
import os
import sys

ROOT = '.'
sys.path.insert(0, os.path.join(ROOT, 'benchmark', 'stageb', 'include'))
import shared as S  # noqa: E402

import anndata as ad  # noqa: E402
import cellrank as cr  # noqa: E402
import moscot  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from moscot.problems.time import TemporalProblem  # noqa: E402

VARIANTS = {
    'cellrank_rtk_balanced': dict(use_growth=False, solve=dict(epsilon=1e-3, tau_a=1.0, tau_b=1.0, scale_cost='mean')),
    'cellrank_rtk_growth': dict(use_growth=True, solve=dict(epsilon=1e-3, tau_a=1.0, tau_b=1.0, scale_cost='mean')),
    'cellrank_rtk_growth_unbalanced': dict(use_growth=True, solve=dict(epsilon=1e-3, tau_a=0.95, tau_b=0.95, scale_cost='mean')),
}


def fate_columns(fp, fates):
    names = [str(x) for x in fp.names]
    if set(names) != set(fates) or len(names) != len(fates):
        raise SystemExit(f"the fate probabilities' columns {names} are not the ends {list(fates)}")
    return np.asarray(fp.X)[:, [names.index(f) for f in fates]]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--cohort', required=True)
    ap.add_argument('--variant', required=True, choices=list(VARIANTS))
    ap.add_argument('--growth-npz', default='')
    args = ap.parse_args()

    cfg = VARIANTS[args.variant]
    o = S.obs()
    day = S.time_tier_days(o)
    n = len(o['cell'])
    names = np.array([str(i) for i in range(n)])
    days = sorted(float(d) for d in set(day))
    day_cat = pd.Categorical(day, categories=days, ordered=True)
    end = pd.Categorical(np.where(np.isin(o['end'], S.FATES), o['end'], np.nan), categories=list(S.FATES))

    obs_df = pd.DataFrame({'day': day_cat, 'end': end}, index=names)
    if cfg['use_growth']:
        g = np.load(args.growth_npz)
        obs_df['proliferation'] = np.asarray(g['proliferation'], dtype=np.float64)
        obs_df['apoptosis'] = np.asarray(g['apoptosis'], dtype=np.float64)

    a = ad.AnnData(X=S.x_log1p().astype(np.float32), obs=obs_df)
    S.stamp(args.cohort, args.variant, 'cells', n, '; days', days,
            '; moscot', moscot.__version__, '; cellrank', cr.__version__)

    tp = TemporalProblem(a)
    if cfg['use_growth']:
        tp.proliferation_key = 'proliferation'
        tp.apoptosis_key = 'apoptosis'
    tp = tp.prepare(time_key='day')
    tp = tp.solve(**cfg['solve'])
    converged = {f'{k[0]}->{k[1]}': bool(sol.converged) for k, sol in tp.solutions.items()}
    S.stamp('moscot solved; converged:', converged)

    # Cross-check balanced problem against stored frozen moscot shares
    stored_moscot_diff = None
    if not cfg['use_growth']:
        stored_p = os.path.join(ROOT, 'results', 'benchmark', 'staged', 'timed', args.cohort, 'moscot', 'shares.npz')
        if os.path.exists(stored_p):
            M = np.full((n, len(S.FATES)), np.nan)
            for j, f in enumerate(S.FATES):
                res = tp.pull(source=days[0], target=days[-1], data='end', subset=f, return_all=True, key_added=None)
                for t in days[:-1]:
                    idx = np.flatnonzero(day == t)
                    M[idx, j] = np.asarray(res[t], dtype=float).ravel()
            P_chk = S.renorm(M)
            P_ref = np.load(stored_p)['shares']
            fin = np.isfinite(P_chk) & np.isfinite(P_ref)
            stored_moscot_diff = float(np.max(np.abs(P_chk[fin] - P_ref[fin]))) if fin.any() else None
            S.stamp('balanced moscot pull max_abs_diff vs stored default:', stored_moscot_diff)

    # Attach shared 50 PCs strictly AFTER moscot solve for RealTimeKernel last-day connectivities
    tp.adata.obsm['X_pca'] = S.pca().astype(np.float64)
    rtk = cr.kernels.RealTimeKernel.from_moscot(tp)
    conn_kwargs = dict(use_rep='X_pca', n_neighbors=15, random_state=0)
    rtk.compute_transition_matrix(
        threshold='auto',
        self_transitions='connectivities',
        conn_kwargs=conn_kwargs,
    )
    S.stamp('RealTimeKernel transition matrix done')

    est = cr.estimators.GPCCA(rtk)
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
        note=f'A5 Part 1 ({args.variant}, post hoc outside protocol): CellRank 2.4.0 RealTimeKernel on moscot couplings + GPCCA',
        versions=dict(cellrank=cr.__version__, moscot=moscot.__version__, anndata=ad.__version__, numpy=np.__version__),
        settings=dict(
            post_hoc_outside_protocol=True,
            variant=args.variant,
            moscot_use_growth=cfg['use_growth'],
            moscot_solve=cfg['solve'],
            moscot_converged=converged,
            balanced_moscot_max_abs_diff_vs_stored=stored_moscot_diff,
            rtk_compute_transition_matrix=dict(threshold='auto', self_transitions='connectivities', conn_kwargs=conn_kwargs),
            terminal_states='all end cells',
            solver_used=solver_used,
            gmres_error=gmres_error,
        ),
    )


if __name__ == '__main__':
    main()
