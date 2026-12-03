"""The native arm's all-gene inputs for the tools that read plain files (the R tools): the expression as stored in the
dataset's file, every gene expressed in at least one cell (shared.full_expression), as stored and as log1p of the
stored values, cells in the shared inputs' order. The log1p form is the shared pipeline's transformation, used where a
tool's documentation asks for normalised expression and leaves the transformation to the user.
Writes results/benchmark/stagec/native_inputs/<dataset>/X_expressed_stored.npz, X_expressed_log1p.npz (CSR, cells x
genes, float32, the layout of the shared X_hvg_* files), genes_expressed.txt and inputs.txt (the inputs folder they were
exported from, relative to the repository; benchmark/staged/run_real.sh checks it). Run under the run lock, so it never
overlaps a measured run:
  flock results/benchmark/gate1b/.run.lock env BENCH_DATASET=<dataset> env/bench-main/bin/python -I \
      benchmark/stagec/native/export_genes.py
"""
import os
import sys

import numpy as np
import scipy.sparse as sp

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'stageb', 'include'))
import shared as S  # noqa: E402


def main():
    X, genes = S.full_expression()
    out = os.path.join(S.ROOT, 'results', 'benchmark', 'stagec', 'native_inputs', S.DATASET)
    os.makedirs(out, exist_ok=True)
    X = sp.csr_matrix(X, dtype=np.float32)
    sp.save_npz(os.path.join(out, 'X_expressed_stored.npz'), X)
    L = X.copy()
    L.data = np.log1p(L.data)
    sp.save_npz(os.path.join(out, 'X_expressed_log1p.npz'), L)
    np.savetxt(os.path.join(out, 'genes_expressed.txt'), genes, fmt='%s')
    with open(os.path.join(out, 'inputs.txt'), 'w') as fh:
        fh.write(os.path.relpath(os.path.abspath(S.INP), S.ROOT) + '\n')
    S.stamp(S.DATASET, X.shape, 'written to', out)


if __name__ == '__main__':
    main()
