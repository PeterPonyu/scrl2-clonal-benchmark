"""The native arm: Palantir 1.4.6 in its own pipeline (plan, section 22): the steps of its documented workflow (Palantir
Basic Tutorial, https://palantir.readthedocs.io/en/latest/notebooks/Palantir_sample_notebook.html, documentation of
version 1.4.4), every argument at the released function's default. The tutorial's own values (1,500 cell_ranger genes,
5 diffusion components, 500 waypoints) do not replace the defaults; a first native run used them and is kept as
palantir_native_run<k>_tutorial_values.
  sc.pp.normalize_per_cell(ad)                                               # default: each cell to the median total
  palantir.preprocess.log_transform(ad)                                      # default pseudo-count 0.1
  sc.pp.highly_variable_genes(ad)                                            # defaults: 'seurat' thresholds
  sc.pp.pca(ad)                                                              # defaults: 50 components on those genes
  palantir.utils.run_diffusion_maps(ad)                                      # defaults: 10 components, knn 30, seed 0
  palantir.utils.determine_multiscale_space(ad)
  palantir.core.run_palantir(ad, start_cell, terminal_states=terminal_states)   # defaults: knn 30, 1,200 waypoints
The tutorial names its start cell and one terminal cell per fate by hand. The start: every entrant that takes a start
cell receives the same one, the shared inputs' root (the start cell nearest the start cells' centroid on the shared
principal components), as Palantir's matched-input run does; a pipeline does not choose the cell a run starts from.
(A second run took the start from palantir.utils.early_cell, the helper for a cell type; with the tutorial's 5
diffusion components it found no start cell on CellTag. It is kept as a superseded choice of route.) The ends: the
benchmark gives them as populations, so the terminal cells come from the documentation's helper for cell types,
palantir.utils.find_terminal_states(ad, ends, column), each the cell of the population at an extreme of a diffusion
component. An end for which no component has an extreme cell gets no terminal state and no share (missing, never 0).
The remedy Palantir's own message names that needs no value from us is fallback_seed (seed 0): BENCH_PALANTIR_FALLBACK=1.

Input: the expression matrix as stored in the dataset's file, every gene (shared.full_expression; the discovery files
store normalised expression, so normalize_per_cell changes only its scale), the start cells and the end populations
of obs.csv. MAGIC imputation, which the tutorial runs for gene trends, plays no part in fate probabilities and is not
run. Output: the fate probabilities over the ends, rows as returned, in $BENCH_OUT/palantir_native (or
palantir_native_fallback).
Usage  BENCH_DATASET=<celltag|larry> BENCH_OUT=<folder> BENCH_RUN_DIR=<folder> BENCH_HEAVY=0 \
         bash benchmark/stageb/run_capped.sh palantir_native -- env/bench-main/bin/python -I benchmark/stagec/native/palantir/run.py
"""
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', '..', 'stageb', 'include'))
import shared as S  # noqa: E402

import anndata as ad  # noqa: E402
import numpy as np  # noqa: E402
import palantir  # noqa: E402
import pandas as pd  # noqa: E402
import scanpy as sc  # noqa: E402


def main():
    fallback = os.environ.get('BENCH_PALANTIR_FALLBACK', '') == '1'
    seed = {'fallback_seed': 0} if fallback else {}
    name = 'palantir_native_fallback' if fallback else 'palantir_native'
    o = S.obs()
    X, genes = S.full_expression()
    cells = ['c%d' % i for i in o['cell']]
    group = np.where(o['is_start'], 'start', np.where(o['end'] != '', o['end'], 'other'))
    a = ad.AnnData(X=X, obs=pd.DataFrame({'group': pd.Categorical(group)}, index=cells),
                   var=pd.DataFrame(index=genes))
    a.var_names_make_unique()
    S.stamp('cells', a.n_obs, 'genes', a.n_vars, '; palantir', palantir.__version__, '; scanpy', sc.__version__)
    sc.pp.normalize_per_cell(a)
    palantir.preprocess.log_transform(a)
    sc.pp.highly_variable_genes(a)
    sc.pp.pca(a)
    S.stamp('PCA', a.obsm['X_pca'].shape)
    palantir.utils.run_diffusion_maps(a)
    palantir.utils.determine_multiscale_space(a)
    S.stamp('diffusion maps and multiscale space done')
    start_cell = cells[int(np.flatnonzero(o['is_root'])[0])]          # the shared root
    term = palantir.utils.find_terminal_states(a, list(S.FATES), 'group', **seed)
    S.stamp('start cell', start_cell, '; terminal states', dict(term))
    palantir.core.run_palantir(a, start_cell, terminal_states=term)
    fp = a.obsm['palantir_fate_probabilities']
    missing = [f for f in S.FATES if f not in fp.columns]
    P = np.column_stack([fp[f].to_numpy(float) if f in fp.columns else np.full(len(fp), np.nan) for f in S.FATES])
    S.save_shares(name, P,
                  note='Palantir fate probabilities in its own pipeline, over the given ends; an end without a '
                       'terminal state is missing',
                  versions=dict(palantir=palantir.__version__, scanpy=sc.__version__, anndata=ad.__version__,
                                numpy=np.__version__),
                  settings=dict(pipeline="the Basic Tutorial's steps at the functions' defaults: normalize_per_cell, "
                                         "log_transform, HVG ('seurat' thresholds), PCA 50, 10 diffusion components, "
                                         "multiscale space, 1,200 waypoints",
                                start_cell=str(start_cell), terminal_states={str(k): str(v) for k, v in term.items()},
                                ends_without_a_terminal_state=missing, fallback_seed=0 if fallback else None,
                                genes=int(a.n_vars), hvg=int(a.var['highly_variable'].sum())))


if __name__ == '__main__':
    main()
