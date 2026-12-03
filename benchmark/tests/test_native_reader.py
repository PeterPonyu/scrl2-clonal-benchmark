"""The native arm's reader of the expression as stored (benchmark/stageb/include/shared.py, full_expression):
- a confirmation snapshot holds the matrix itself (benchmark/confirm/inputs.py: X_expressed_stored.npz with
  genes_expressed.txt, the expression as section 2.5 hands it on, every gene expressed in at least one of its cells, in
  the order of its cells): it is read as it is, whatever its manifest's 'source' says (a snapshot's files may be
  several, as CREST's two, or need a step of the rule); a matrix that does not match obs.csv stops the run;
- an input without it (a discovery dataset's, a perturbed input's): the source file's rows by full_cell, the genes
  expressed in at least one of them, as before;
- with --real: on the cytokine experiment's snapshot at L, the matrix as stored there; on the culture's snapshot at L,
  the source file's rows exactly as the reader gave them before.
Usage  env/matrix/bin/python -I -W ignore benchmark/tests/test_native_reader.py [--real]
"""
import json
import os
import subprocess
import sys
import tempfile

import numpy as np
import pandas as pd
import scipy.sparse as sp

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
INCLUDE = os.path.join(ROOT, 'benchmark', 'stageb', 'include')


def read(folder, out):
    """shared.full_expression() in a fresh interpreter on the folder, saved to out (X.npz, genes.txt); the error's last
    line where it stops, else None."""
    code = (f'import sys; sys.path.insert(0, {INCLUDE!r}); import shared as S, scipy.sparse as sp, numpy as np; '
            f'X, g = S.full_expression(); sp.save_npz({out!r} + "/X.npz", X); '
            f'open({out!r} + "/genes.txt", "w").write("\\n".join(g) + "\\n"); print(X.dtype, type(X).__name__)')
    env = dict(os.environ, BENCH_DATASET='C2', BENCH_INPUTS_DIR=folder)
    r = subprocess.run([sys.executable, '-I', '-c', code], env=env, capture_output=True, text=True)
    return None if r.returncode == 0 else r.stderr.strip().splitlines()[-1]


def loaded(out):
    return sp.load_npz(os.path.join(out, 'X.npz')), [g.rstrip('\n') for g in open(os.path.join(out, 'genes.txt'))]


def obs_csv(folder, full_cell):
    n = len(full_cell)
    pd.DataFrame(dict(cell=np.arange(n), full_cell=full_cell, day=2.0, is_start=False, end='', is_root=False)).to_csv(
        os.path.join(folder, 'obs.csv'), index=False)


def test_snapshot_and_source():
    import anndata as ad
    rng = np.random.default_rng(0)
    with tempfile.TemporaryDirectory() as tmp:
        # a confirmation snapshot: the stored matrix itself, the manifest's source naming two files
        c = os.path.join(tmp, 'C5')
        os.makedirs(c)
        X = sp.csr_matrix(rng.poisson(1.0, size=(5, 4)).astype(np.float32))
        X[:, 2] = 1.5
        sp.save_npz(os.path.join(c, 'X_expressed_stored.npz'), X)
        open(os.path.join(c, 'genes_expressed.txt'), 'w').write('Gm1\nA b\nSox2\nPax6\n')
        obs_csv(c, [9, 3, 4, 7, 0])
        json.dump(dict(ends=['E'], source='a.h5ad, then b.h5ad', cells=5, cells_full=10),
                  open(os.path.join(c, 'manifest.json'), 'w'))
        o = os.path.join(tmp, 'o1')
        os.makedirs(o)
        assert read(c, o) is None
        Y, g = loaded(o)
        assert g == ['Gm1', 'A b', 'Sox2', 'Pax6'] and Y.dtype == np.float32
        assert np.array_equal(Y.toarray(), X.toarray())
        # a matrix that does not match obs.csv stops the run
        obs_csv(c, [9, 3, 4, 7])
        assert 'does not match' in (read(c, o) or ''), read(c, o)
        # an input without the matrix: the source file's rows by full_cell, the genes expressed in them, as before
        d = os.path.join(tmp, 'disc')
        os.makedirs(d)
        F = rng.poisson(1.0, size=(10, 6)).astype(np.float32)
        F[:, 4] = 0
        F[[2, 8], 1] = 3.0
        F[[0, 1, 3, 4, 5, 6, 7, 9], 1] = 0
        a = ad.AnnData(sp.csr_matrix(F))
        a.var_names = [f'g{i}' for i in range(6)]
        a.write_h5ad(os.path.join(d, 'src.h5ad'))
        rows = [5, 0, 3, 7]
        obs_csv(d, rows)
        json.dump(dict(ends=['E'], source=os.path.join(d, 'src.h5ad'), cells=4, cells_full=10),
                  open(os.path.join(d, 'manifest.json'), 'w'))
        o2 = os.path.join(tmp, 'o2')
        os.makedirs(o2)
        assert read(d, o2) is None
        Y, g = loaded(o2)
        keep = F[rows].sum(0) > 0
        assert g == [f'g{i}' for i in range(6) if keep[i]] and np.array_equal(Y.toarray(), F[rows][:, keep])
        assert 'g4' not in g and 'g1' not in g


def test_real():
    import anndata as ad
    with tempfile.TemporaryDirectory() as tmp:
        c2 = os.path.join(ROOT, 'results', 'benchmark', 'confirm', 'inputs', 'C2_12000')
        o = os.path.join(tmp, 'c2')
        os.makedirs(o)
        assert read(c2, o) is None
        Y, g = loaded(o)
        ref = sp.load_npz(os.path.join(c2, 'X_expressed_stored.npz'))
        man = json.load(open(os.path.join(c2, 'manifest.json')))
        assert Y.shape == (man['cells'], man['genes_expressed']) and (Y != ref).nnz == 0
        larry = os.path.join(ROOT, 'results', 'benchmark', 'stageb', 'perturbed', 'larry', 'limit_12000_0@pca')
        o = os.path.join(tmp, 'larry')
        os.makedirs(o)
        assert read(larry, o) is None
        Y, g = loaded(o)
        man = json.load(open(os.path.join(larry, 'manifest.json')))
        rows = pd.read_csv(os.path.join(larry, 'obs.csv'))['full_cell'].to_numpy()
        a = ad.read_h5ad(man['source'])
        X = sp.csr_matrix(a.X, dtype=np.float32)[rows]
        keep = np.asarray((X > 0).sum(0)).ravel() > 0
        assert g == list(np.asarray(a.var_names).astype(str)[keep]) and (Y != X[:, keep]).nnz == 0


if __name__ == '__main__':
    test_snapshot_and_source()
    print('ok  test_snapshot_and_source', flush=True)
    if '--real' in sys.argv:
        test_real()
        print('ok  test_real (the cytokine experiment\'s snapshot; the culture\'s snapshot as before)')
