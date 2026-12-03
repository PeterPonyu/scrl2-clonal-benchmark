"""Section 2.5's cases in the confirmation loader (benchmark/confirm/inputs.py; notes/benchmark/DEVIATIONS.md,
deviation 2), on synthetic matrices and small h5ad files: the three cases (integer counts; linear normalised values;
log1p of normalised values), the fourth case ruled for Rodriguez (cells at or below one total), the fifth
ruled for the in vivo experiment (a few totals, each held by at least 100 cells) and the tolerance; a matrix fitting none of them, or a file with only centred or scaled
matrices, stops the loader; the slot (the matrix over the most genes that is not centred or scaled, counts before
linear before log1p); log1p values handed on as their expm1, whose log1p gives the stored values back; files joined on
their common genes, or normalised to different totals, brought to one total by normalize_total.

Usage  env/matrix/bin/python -I benchmark/tests/test_confirm_storage.py
       env/matrix/bin/python -I -m pytest -q benchmark/tests/test_confirm_storage.py
"""
import os
import sys
import tempfile

import numpy as np
import scipy.sparse as sp

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'benchmark', 'confirm'))
import inputs as I  # noqa: E402

RNG = np.random.default_rng(0)


def counts(n=300, g=60, scale=1.0):
    return sp.csr_matrix(RNG.poisson(RNG.gamma(2.0, scale, size=(n, g))).astype(np.float32))


def linear(C, total=1e4):
    s = np.asarray(C.sum(1), dtype=np.float64).ravel()
    s[s == 0] = 1
    return sp.csr_matrix(sp.diags(total / s) @ C, dtype=np.float32)


def logged(C, total=1e4):
    L = linear(C, total)
    L.data = np.log1p(L.data)
    return L


def stats(M):
    return I.stats_of([M[i:i + 50] for i in range(0, M.shape[0], 50)])


def test_three_cases_and_tolerance():
    C = counts()
    assert I.case_of(stats(C)) == ('counts', None)
    case, k = I.case_of(stats(linear(C)))
    assert case == 'linear normalised' and abs(k - 1e4) < 1, (case, k)
    case, k = I.case_of(stats(logged(C)))
    assert case == 'log1p of normalised' and abs(k - 1e4) < 1, (case, k)
    # none of the three: non-integer values whose totals vary, and whose expm1 totals vary too
    V = sp.csr_matrix(RNG.uniform(0.1, 3.0, size=(200, 40)).astype(np.float32))
    assert I.case_of(stats(V)) == (None, None)
    # a centred or scaled matrix
    Z = sp.csr_matrix(RNG.normal(size=(100, 30)).astype(np.float32))
    assert I.case_of(stats(Z))[0] == 'centred or scaled'
    # the tolerance: one cell's total off by 0.05% still fits, off by 0.2% does not
    for off, fits in ((1.0005, True), (1.002, False)):
        M = linear(C).tolil()
        M[0, :] = M[0, :] * off
        assert (I.case_of(stats(sp.csr_matrix(M)))[0] == 'linear normalised') == fits, off


def test_slot_rule_and_stops():
    C = counts(g=50)
    genes = [f'g{i}' for i in range(50)]
    scaled_subset = sp.csr_matrix(RNG.normal(size=(300, 20)).astype(np.float32))
    # cord blood's shape: a scaled matrix of a gene subset in X, the log1p expression of every gene in raw
    slot, case, k, rec = I.choose_slot([('X', genes[:20], stats(scaled_subset)), ('raw.X', genes, stats(logged(C)))])
    assert (slot, case) == ('raw.X', 'log1p of normalised') and rec[0]['case'] == 'centred or scaled'
    # equal genes: counts before linear before log1p
    slot, case, _, _ = I.choose_slot([('X', genes, stats(logged(C))), ('layers/counts', genes, stats(C)),
                                      ('layers/norm', genes, stats(linear(C)))])
    assert (slot, case) == ('layers/counts', 'counts')
    # a non-negative matrix over a gene subset of another is derived, whatever its case
    slot, _, _, rec = I.choose_slot([('X', genes[:30], stats(C[:, :30])), ('raw.X', genes, stats(linear(C)))])
    assert slot == 'raw.X' and rec[0].get('derived')
    # only centred or scaled matrices, or the expression fitting no case: the loader stops
    for cands in ([('X', genes[:20], stats(scaled_subset))],
                  [('X', genes[:40], stats(sp.csr_matrix(RNG.uniform(0.1, 3, size=(200, 40)).astype(np.float32))))]):
        try:
            I.choose_slot(cands)
        except I.StorageError:
            pass
        else:
            raise AssertionError('the loader must stop')


def test_x_among_level_counts():
    """Deviation 2, 2026-11-27: among several matrices of counts over the same genes, the file's X is the expression,
    whatever the order the file lists them in (a counts layer listed before X)."""
    C, D = counts(), counts()
    genes = [f'g{i}' for i in range(C.shape[1])]
    for cands in ([('layers/spliced', genes, stats(C)), ('X', genes, stats(D)), ('layers/unspliced', genes, stats(C))],
                  [('X', genes, stats(D)), ('layers/spliced', genes, stats(C))],
                  [('raw.X', genes, stats(C)), ('layers/counts', genes, stats(C)), ('X', genes, stats(D))]):
        assert I.choose_slot(cands)[0] == 'X', [c[0] for c in cands]
    # the most genes still comes first: a counts layer over more genes than X is taken over X
    more = [f'g{i}' for i in range(C.shape[1] + 5)]
    wide = sp.hstack([C, counts(C.shape[0], 5)]).tocsr()
    assert I.choose_slot([('X', genes, stats(D)), ('layers/spliced', more, stats(wide))])[0] == 'layers/spliced'


def below(C, total, share, rng, low=0.002, high=0.015):
    """Linear normalised to one total, then a share of the cells scaled down by 0.2% to 1.5% (Rodriguez's batches)."""
    L = linear(C, total).tolil()
    for i in rng.choice(C.shape[0], int(share * C.shape[0]), replace=False):
        L[i, :] = L[i, :] * (1 - rng.uniform(low, high))
    return sp.csr_matrix(L, dtype=np.float32)


def test_fourth_case():
    rng = np.random.default_rng(1)
    C = counts(400, 60)
    M = below(C, 1739.0, 0.3, rng)
    case, k = I.case_of(stats(M))
    assert case == I.BELOW and abs(k - 1739.0) < 0.5, (case, k)
    assert I.one_constant(stats(M)['sums']) is None            # the three cases' tolerance is unchanged
    # fewer than half of the cells at the maximum: none of the four cases, the loader stops
    assert I.case_of(stats(below(C, 1739.0, 0.65, rng))) == (None, None)
    # a cell above the others' total: the maximum is that cell, which fewer than half reach
    A = linear(C, 1739.0).tolil()
    A[0, :] = A[0, :] * 1.02
    assert I.case_of(stats(sp.csr_matrix(A, dtype=np.float32))) == (None, None)
    # handed on only through the common-total rule, never as stored, even as one file over all its genes
    import anndata as ad  # noqa: F401
    import scanpy as sc
    with tempfile.TemporaryDirectory() as tmp:
        data0, files0 = I.DATA, dict(I.FILES)
        try:
            I.DATA = tmp
            g = [f'g{i}' for i in range(60)]
            _write(os.path.join(tmp, 'b.h5ad'), M, g)
            I.FILES['toyb'] = [('h5ad', 'b.h5ad')]
            X, genes, is_counts, rec = I.expression('toyb', np.arange(400), 400)
            assert rec['case'] == I.BELOW and rec['target_total'] and not is_counts and genes == g
            b = ad.AnnData(M.copy())
            sc.pp.normalize_total(b)
            assert np.allclose(X.toarray(), sp.csr_matrix(b.X).toarray(), rtol=1e-5, atol=1e-4)
            s = np.asarray(X.sum(1)).ravel()
            assert np.allclose(s, s[0], rtol=1e-4)
        finally:
            I.DATA = data0
            I.FILES.clear()
            I.FILES.update(files0)


def few(sizes, totals, rng):
    """Linear normalised values, each group of cells normalised to its own total (the in vivo experiment's day-2 and
    later cells)."""
    blocks = [linear(counts(n, 60), t) for n, t in zip(sizes, totals)]
    M = sp.vstack(blocks).tocsr()
    return M[rng.permutation(M.shape[0])]


def test_fifth_case():
    rng = np.random.default_rng(2)
    # a two-total file passes: every cell within 1e-3 of 2,363.81 or 4,948.60, each group at least 100 cells
    M = few((300, 150), (2363.81, 4948.60), rng)
    case, groups = I.case_of(stats(M))
    assert case == I.FEW, case
    assert [(round(g['total'], 1), g['cells']) for g in groups] == [(2363.8, 300), (4948.6, 150)], groups
    # a cell between the totals stops the loader (it would be a group of one)
    B = sp.vstack([M, linear(counts(1, 60), 3500.0)]).tocsr()
    assert I.case_of(stats(B)) == (None, None)
    # a group of fewer than 100 cells stops it
    assert I.case_of(stats(few((300, 99), (2363.81, 4948.60), rng))) == (None, None)
    # more than five groups stop it
    assert I.case_of(stats(few((100,) * 6, (1000.0, 2000.0, 3000.0, 4000.0, 5000.0, 6000.0), rng))) == (None, None)
    # handed on only through the common-total rule: one total, the snapshot's median (the majority's), so the
    # minority group is scaled by about 2,363.81 / 4,948.60
    import anndata as ad  # noqa: F401
    import scanpy as sc
    with tempfile.TemporaryDirectory() as tmp:
        data0, files0 = I.DATA, dict(I.FILES)
        try:
            I.DATA = tmp
            g = [f'g{i}' for i in range(60)]
            _write(os.path.join(tmp, 'v.h5ad'), M, g)
            I.FILES['toyv'] = [('h5ad', 'v.h5ad')]
            X, genes, is_counts, rec = I.expression('toyv', np.arange(450), 450)
            assert rec['case'] == I.FEW and not is_counts and len(rec['totals_found']) == 2
            assert abs(rec['target_total'] - 2363.81) < 1.0, rec['target_total']
            assert abs(rec['scale_by_total']['4948.60'] - 2363.81 / 4948.60) < 1e-3, rec['scale_by_total']
            assert sorted(set(rec['_cell_groups'].tolist())) == [0, 1]
            b = ad.AnnData(M.copy())
            sc.pp.normalize_total(b)
            assert np.allclose(X.toarray(), sp.csr_matrix(b.X).toarray(), rtol=1e-5, atol=1e-4)
        finally:
            I.DATA = data0
            I.FILES.clear()
            I.FILES.update(files0)


def _write(path, X, genes, raw=None, raw_genes=None):
    import anndata as ad
    a = ad.AnnData(X)
    a.var_names = genes
    if raw is not None:
        r = ad.AnnData(raw)
        r.var_names = raw_genes
        a.raw = r
    a.write_h5ad(path)


def _csc(path):
    import h5py
    f = h5py.File(path, 'r')
    return (f['X'],)


def test_expression_handed_on():
    import anndata as ad  # noqa: F401
    import scanpy as sc
    with tempfile.TemporaryDirectory() as tmp:
        data0, files0 = I.DATA, dict(I.FILES)
        try:
            I.DATA = tmp
            g = [f'g{i}' for i in range(40)]
            # CREST's case: two files of log1p of counts per 10,000 over the same genes
            A, B = counts(120, 40), counts(80, 40, 2.0)
            _write(os.path.join(tmp, 'a.h5ad'), logged(A), g)
            _write(os.path.join(tmp, 'b.h5ad'), logged(B), g)
            I.FILES['toy'] = [('h5ad', 'a.h5ad'), ('h5ad', 'b.h5ad')]
            rows = np.array([150, 3, 119, 120, 0])
            X, genes, is_counts, rec = I.expression('toy', rows, 200)
            assert genes == g and not is_counts and rec['case'] == 'log1p of normalised' and not rec['target_total']
            stored = sp.vstack([logged(A), logged(B)]).tocsr()[rows].toarray()
            assert np.allclose(np.log1p(X.toarray()), stored, atol=1e-5, rtol=1e-6)    # 3.6's log1p gives them back
            assert np.allclose(np.asarray(X.sum(1)).ravel(), 1e4, rtol=1e-4)
            # Rodriguez's case: files over different genes, each normalised to its own total
            C1, C2 = counts(60, 40), counts(50, 40)
            _write(os.path.join(tmp, 'c.h5ad'), linear(C1, 1739.0), g)
            g2 = g[5:] + ['h1', 'h2']
            _write(os.path.join(tmp, 'd.h5ad'), linear(sp.hstack([C2[:, 5:], counts(50, 2)]).tocsr(), 6388.0), g2)
            I.FILES['toy2'] = [('h5ad', 'c.h5ad'), ('h5ad', 'd.h5ad')]
            rows = np.arange(110)
            X, genes, is_counts, rec = I.expression('toy2', rows, 110)
            assert genes == g[5:] and rec['joined_on_common_genes'] and len(rec['totals_found']) == 2
            s = np.asarray(X.sum(1)).ravel()
            assert np.allclose(s, s[0], rtol=1e-4) and abs(s[0] - rec['target_total']) < 1e-2 * s[0]
            # the same as normalize_total at its default on the joined, common-gene values
            J = sp.vstack([linear(C1, 1739.0)[:, 5:], linear(sp.hstack([C2[:, 5:], counts(50, 2)]).tocsr(),
                                                             6388.0)[:, :35]]).tocsr()
            b = ad.AnnData(J)
            sc.pp.normalize_total(b)
            assert np.allclose(X.toarray(), sp.csr_matrix(b.X).toarray(), rtol=1e-5, atol=1e-4)
            # cord blood's case: scaled values of a gene subset in X, the log1p expression in raw
            D = counts(70, 40)
            _write(os.path.join(tmp, 'e.h5ad'), RNG.normal(size=(70, 12)).astype(np.float32), g[:12],
                   raw=logged(D), raw_genes=g)
            I.FILES['toy3'] = [('h5ad', 'e.h5ad')]
            X, genes, _, rec = I.expression('toy3', np.arange(70), 70)
            assert rec['files'][0]['slot'] == 'raw.X' and genes == g and rec['case'] == 'log1p of normalised'
            assert np.allclose(X.toarray(), linear(D).toarray(), rtol=1e-4, atol=1e-3)
            # a file stored column-compressed (C4's X) reads as the same file stored by rows
            K = counts(90, 40)
            _write(os.path.join(tmp, 'k.h5ad'), sp.csc_matrix(K), g)
            _write(os.path.join(tmp, 'kr.h5ad'), sp.csr_matrix(K), g)
            I.FILES['toyc'] = [('h5ad', 'k.h5ad')]
            I.FILES['toyr'] = [('h5ad', 'kr.h5ad')]
            rows = np.array([77, 2, 40, 41, 0, 89])
            Xc, gc, cc, rc = I.expression('toyc', rows, 90)
            Xr, gr, cr, rr = I.expression('toyr', rows, 90)
            assert gc == gr and cc and cr and np.array_equal(Xc.toarray(), Xr.toarray())
            assert rc['case'] == rr['case'] == 'counts'
            assert np.array_equal(I._csc_stats(*_csc(os.path.join(tmp, 'k.h5ad')), 90)['sums'],
                                  np.asarray(K.sum(1)).ravel())
            # counts are handed on as stored
            _write(os.path.join(tmp, 'f.h5ad'), counts(30, 40), g)
            I.FILES['toy4'] = [('h5ad', 'f.h5ad')]
            X, _, is_counts, rec = I.expression('toy4', np.arange(30), 30)
            assert is_counts and rec['handed_on'] == 'counts as stored'
        finally:
            I.DATA = data0
            I.FILES.clear()
            I.FILES.update(files0)


if __name__ == '__main__':
    for t in (test_three_cases_and_tolerance, test_slot_rule_and_stops, test_x_among_level_counts,
              test_expression_handed_on, test_fourth_case, test_fifth_case):
        t()
        print('ok ', t.__name__)
