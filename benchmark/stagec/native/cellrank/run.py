"""The native arm: CellRank 2.4.0 in its own pipeline (plan, section 22): the steps of its documented workflow, every
argument at the released function's default; a tutorial's own value does not replace a default. A first native run used
the tutorial's values (min_cells 5, target_sum 1e4, 3,000 genes) and is kept as cellrank_native_run<k>_tutorial_values.

Sources: Getting Started (https://cellrank.readthedocs.io/en/stable/notebooks/tutorials/general/100_getting_started.html,
built from v2.4.0), the only tutorial that goes from expression to fate probabilities with the pseudotime kernel; the
pseudotime-kernel tutorial (…/kernels/300_pseudotime.html) for the pseudotime; the API reference of
GPCCA.set_terminal_states for ends given as cell sets.
  sc.pp.filter_genes(ad, min_cells=5)          # no default; 5 is the example's value, the shared value applies:
                                               # the genes expressed in at least one cell (shared.full_expression)
  sc.pp.normalize_total(ad); sc.pp.log1p(ad)    # default target_sum: each cell to the median total
  sc.pp.highly_variable_genes(ad)               # defaults: flavour 'seurat', its thresholds
  sc.tl.pca(ad, random_state=0); sc.pp.neighbors(ad, random_state=0)      # 50 PCs; 15 neighbours (defaults)
  sc.tl.diffmap(ad); sc.tl.dpt(ad)                              # the pseudotime tutorial's DPT, rooted at the start
  pk = PseudotimeKernel(ad, time_key='dpt_pseudotime').compute_transition_matrix()        # defaults
  g = GPCCA(pk); g.set_terminal_states({end: cells}); g.compute_fate_probabilities()      # defaults
Under the benchmark's rule for the native arm (a value the documentation reads off its own data takes the shared
input): Getting Started's pseudotime is Palantir's, precomputed with a hand-picked start, so the documentation's own
CellRank pseudotime (DPT) is used, rooted at the shared root; Getting Started picks terminal states from macrostates
whose number it reads off its spectrum plot, so the ends enter as cell sets, the end populations, by the documented
set_terminal_states (every given cell used). The tutorial's 0.8/0.2 combination with a connectivity kernel is not used
by its estimator and is not run.
Rule 1's remedy (BENCH_REMEDY=direct): solver='direct' with use_petsc=False and the progress bar off, as in the
matched runner (benchmark/stageb/include/cellrank/run.py, which gives the reasons).
Input: the expression as stored (every gene expressed in at least one cell; shared.full_expression), the shared root
and the end populations of obs.csv. Output: $BENCH_OUT/cellrank_native (or cellrank_native_remedy_direct).
"""
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', '..', 'stageb', 'include'))
import shared as S  # noqa: E402

import anndata as ad  # noqa: E402
import cellrank as cr  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import scanpy as sc  # noqa: E402


def fate_columns(fp, fates):
    """The fate probabilities' columns for the ends, in the manifest's order, each found by its exact name in fp.names
    (correction C10; the matched-input runner's function of the same name). CellRank's Lineage indexing by name reads
    a name that holds a comma as a mixture of lineages, so that this arm's remedied run on B6 stopped with 'Found
    overlapping keys' after its solve had finished. The names are compared as sets first: an end without a column, or a
    column that is no end, stops the run."""
    names = [str(x) for x in fp.names]
    if set(names) != set(fates) or len(names) != len(fates):
        raise SystemExit(f"the fate probabilities' columns {names} are not the ends {list(fates)}")
    return np.asarray(fp.X)[:, [names.index(f) for f in fates]]


def main():
    remedy = os.environ.get('BENCH_REMEDY', '') == 'direct'
    o = S.obs()
    X, genes = S.full_expression()
    cells = np.array(['c%d' % i for i in o['cell']])
    a = ad.AnnData(X=X, obs=pd.DataFrame(index=cells), var=pd.DataFrame(index=genes))
    a.var_names_make_unique()
    S.stamp('cells', a.n_obs, 'genes', a.n_vars, '; cellrank', cr.__version__, '; scanpy', sc.__version__)
    sc.pp.normalize_total(a)
    sc.pp.log1p(a)
    sc.pp.highly_variable_genes(a)
    sc.tl.pca(a, random_state=0)
    sc.pp.neighbors(a, random_state=0)
    sc.tl.diffmap(a)
    a.uns['iroot'] = int(np.flatnonzero(o['is_root'])[0])
    sc.tl.dpt(a)
    S.stamp('preprocessing, graph and DPT done; genes', a.n_vars)
    pk = cr.kernels.PseudotimeKernel(a, time_key='dpt_pseudotime').compute_transition_matrix(
        **({'show_progress_bar': False} if remedy else {}))
    g = cr.estimators.GPCCA(pk)
    g.set_terminal_states({f: list(cells[o['end'] == f]) for f in S.FATES})
    if remedy:
        g.compute_fate_probabilities(solver='direct', use_petsc=False, show_progress_bar=False)
    else:
        g.compute_fate_probabilities()
    P = fate_columns(g.fate_probabilities, S.FATES)   # by exact name in fp.names: a comma is no mixture (C10)
    S.save_shares('cellrank_native_remedy_direct' if remedy else 'cellrank_native', P,
                  note='CellRank fate probabilities in its own pipeline, over the given end populations',
                  versions=dict(cellrank=cr.__version__, scanpy=sc.__version__, anndata=ad.__version__,
                                numpy=np.__version__),
                  settings=dict(pipeline="Getting Started's steps at the functions' defaults: normalize_total, log1p, "
                                         "HVG ('seurat' thresholds), PCA, neighbours; DPT from the shared root; "
                                         'PseudotimeKernel and GPCCA at their defaults; ends as cell sets',
                                fate_probabilities="solver='direct', use_petsc=False" if remedy else
                                'defaults (gmres, tol 1e-6)', genes=int(a.n_vars)))


if __name__ == '__main__':
    main()
