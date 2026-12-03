"""Stage B, include-tool check: Palantir 1.4.6 on the shared PCs, with the shared root as its early cell
(notes/benchmark/B0_SOFTWARE.md). Feasibility only: no truth is read and no score is computed.

The documented path (Palantir's tutorial for AnnData), every parameter at its default:
  ad.obsm['X_pca'] = the shared 50 PCs
  palantir.utils.run_diffusion_maps(ad)                    # n_components 10, knn 30, seed 0
  palantir.utils.determine_multiscale_space(ad)
  terminal = palantir.utils.find_terminal_states(ad, ['Reprogrammed', 'Failed'], celltype_column='group')
       # the package's helper: one terminal cell per given end population (the end populations are given alike)
  palantir.core.run_palantir(ad, early_cell=root, terminal_states=terminal)   # knn 30, 1,200 waypoints, seed 20
  ad.obsm['palantir_fate_probabilities']
Output: the fate probabilities over the two ends, rows as returned (results/benchmark/stageb/include/palantir/).
Usage  bash benchmark/stageb/run_capped.sh palantir -- env/bench-main/bin/python -I \
           benchmark/stageb/include/palantir/run.py
"""
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
import shared as S  # noqa: E402

import anndata as ad  # noqa: E402
import numpy as np  # noqa: E402
import palantir  # noqa: E402
import pandas as pd  # noqa: E402

# The settings grid (notes/benchmark/SETTINGS_GRID.md, Palantir 1.4.6), copied from that file: setting 1, the defaults,
# then one argument changed at a time. BENCH_SETTING=<id> writes to palantir_<id> (palantir_fallback_<id> with rule 3).
SETTINGS = {
    'PAL-1': {},
    'PAL-2': {'run_diffusion_maps': {'n_components': 5}},
    'PAL-3': {'run_palantir': {'num_waypoints': 500}},
    'PAL-4': {'run_palantir': {'use_early_cell_as_start': True}},
    'PAL-5': {'run_palantir': {'scale_components': False}},
}


def main():
    S.setting(SETTINGS)
    # BENCH_PALANTIR_FALLBACK=1: the helper's documented fallback for an end whose diffusion components have no
    # extreme cell of that end ("specify a 'fallback_seed'", named in its own message), with the benchmark's fixed
    # seed 0 (gate-2 proposal, rule 3). Without it, such an end gets no terminal state.
    fallback = os.environ.get('BENCH_PALANTIR_FALLBACK', '') == '1'
    # BENCH_SEED (a stability source, the method's own seed): run_palantir's seed (waypoint sampling); its default, 20,
    # when unset.
    seed = int(os.environ['BENCH_SEED']) if os.environ.get('BENCH_SEED') else 20
    calls = dict(run_diffusion_maps=S.call('run_diffusion_maps'),
                 find_terminal_states=S.call('find_terminal_states', {'fallback_seed': 0} if fallback else {}),
                 run_palantir=S.call('run_palantir', {'seed': seed}))
    S.plan()
    o = S.obs()
    n = len(o['cell'])
    names = np.array([str(i) for i in range(n)])
    group = S.partition()
    a = ad.AnnData(obs=pd.DataFrame({'group': pd.Categorical(group)}, index=names), obsm={'X_pca': S.pca()})
    root = names[o['is_root']][0]
    S.stamp('cells', n, '; palantir', palantir.__version__, '; root', root)
    palantir.utils.run_diffusion_maps(a, **calls['run_diffusion_maps'])
    palantir.utils.determine_multiscale_space(a)
    term = palantir.utils.find_terminal_states(a, list(S.FATES), celltype_column='group',
                                               **calls['find_terminal_states'])
    S.stamp('terminal states', dict(term) if hasattr(term, 'items') else term)
    palantir.core.run_palantir(a, root, terminal_states=term, **calls['run_palantir'])
    fp = a.obsm['palantir_fate_probabilities']
    fp = fp if isinstance(fp, pd.DataFrame) else pd.DataFrame(fp, index=names, columns=a.uns.get(
        'palantir_fate_probabilities_columns'))
    S.stamp('fate probabilities', fp.shape, list(fp.columns))
    # An end for which find_terminal_states finds no terminal cell (it warns, e.g. for rare ends at the default 10
    # diffusion components) has no column: Palantir did not estimate that fate. It is written as NaN, never as a
    # share of 0, so every row is incomplete and counts as a cell without an estimate (gate-2 proposal, rule 3).
    missing = [f for f in S.FATES if f not in fp.columns]
    P = np.column_stack([fp[f].to_numpy(float) if f in fp.columns else np.full(len(fp), np.nan) for f in S.FATES])
    S.save_shares('palantir_fallback' if fallback else 'palantir', P, note='Palantir branch probabilities over the given end populations, rows as returned',
                  versions=dict(palantir=palantir.__version__, anndata=ad.__version__, numpy=np.__version__),
                  settings=dict(diffusion_maps='defaults (10 components, knn 30)', early_cell=root,
                                terminal_states={str(k): str(v) for k, v in dict(term).items()},
                                ends_without_a_terminal_state=missing, fallback_seed=0 if fallback else None,
                                run_palantir=f'defaults (knn 30, 1,200 waypoints), seed {seed}'))


if __name__ == '__main__':
    main()
