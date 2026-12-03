"""The loader of a confirmation dataset (notes/benchmark/PROTOCOL.md, sections 2.5 to 2.7, 3.6 and 14; plan, section
36): its snapshot, limited to L cells, with the shared inputs of the matched-input arm, in the layout of the discovery
data's inputs (benchmark/stageb/data/prepare_larry.py), so that every runner reads it as it reads theirs.

The snapshot (benchmark/confirm/snapshot.py, the protocol's rules as code): the per-cell metadata of section 14
(benchmark/confirm/meta.py); the set-aside of section 2.6; the scored cells at the primary minimum of 2 later end-state
cells (every end state counting); where they exceed half of L, at most m scored cells per clone (section 2.7); every
scored cell kept and the other cells drawn at random with seed 0 to L cells; the fates read off the drawn snapshot (an
end state with at least 30 cells). L is 12,000 (section 2.7), or 49,116 for the runs beside the limit; a dataset no
larger than L keeps every cell.

The expression as stored (section 2.5, with its extensions to cases it did not foresee: notes/benchmark/DEVIATIONS.md,
deviation 2): the slot of each file (the matrix over the most genes that is not centred or scaled), its case decided
over all its cells (counts; linear normalised values; log1p of normalised values, handed on as their expm1), and a
dataset normalised to more than one total or joined on a subset of genes brought to one total; a file that fits none of
the cases stops the loader. Counts are scaled to the median total by section 3.6. The loader records all of it in
manifest.json ('storage', 'expression').

The shared inputs (section 3.6), the steps of prepare_larry.py: log1p; 2,000 variable genes (scanpy, Seurat flavour);
50 principal components (ARPACK, seed 0); a 15-nearest-neighbour graph on them (seed 0); the start cells (the start
population: the cells annotated with a progenitor state, at any time point); the root (the start cell nearest the start
cells' centroid in PC space); a diffusion map (15 components) and DPT from the root; UMAP in 2-D (seed 0) and in 3-D
(minimum distance 0.5, seed 0); Leiden (resolution 1, seed 0) for the cells in neither the start nor an end population,
groups of fewer than 50 such cells left unclustered (benchmark/stageb/data/merge_small_groups.py), the start population
and each end population (each fate) groups of their own. Built on 8 cores (section 8.3).

obs.csv holds, per cell: cell, full_cell (its row in the source, in the file order of meta.py), state (the annotation),
day, clone (the clone key cohort|label, '' for none; read by the truth code only), cohort, is_start, end (the fate, ''
for a cell of no fate), is_root, scored, set_aside. The truth is never read by a runner (shared.py keeps cell, day,
is_start, end and is_root).
Usage  env/matrix/bin/python -I benchmark/confirm/inputs.py <dataset> <L> <out folder>
       env/matrix/bin/python -I benchmark/confirm/inputs.py cytokine@<medium> <L> <out folder>   (one medium's
           snapshot, section 2.5: the day-2 cells and the medium's later cells, the dataset's set-aside)
       env/matrix/bin/python -I benchmark/confirm/inputs.py --check-larry <out folder>   (the pipeline on the culture,
           compared with prepare.py's build of it on 8 cores, results/benchmark/stageb/perturbed/larry/full@pca; run it
           in an 8-core slot, benchmark/stageb/slot.sh)
"""
import gzip
import json
import os
import sys

import numpy as np
import pandas as pd
import scipy.sparse as sp

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(ROOT, 'benchmark', 'stageb', 'data'))
import meta as META  # noqa: E402
import snapshot as SNAP  # noqa: E402

DATA = META.DATA


# ---------------------------------------------------------------------------------------------- the expression as stored
# Section 2.5 with its extensions (notes/benchmark/DEVIATIONS.md, deviation 2; the coordinating session's rulings of
# 2026-11-26), decided from each file's stored values alone, over all cells of the file:
#   - The slot. Of a file's matrices (X, raw.X, each layer), a centred or scaled one (a negative value, or a gene subset
#     of another matrix in the same file) is a derived product, never the expression; of the others, the one over the
#     most genes, and among those integer counts before linear normalised values before log1p of normalised values.
#   - The case, with TOL written before it was applied: counts, where every stored value is an integer; log1p of
#     normalised values, where expm1 of every cell's values sums to one constant within TOL (relative, every cell with
#     any expression); linear normalised values, where every cell's values sum to one constant within TOL; and a fourth
#     case, ruled for Rodriguez (B1) on 2026-11-26, linear normalised values whose cell totals have one maximum that at
#     least half of the cells reach within TOL, some below it (BELOW), handed on only through the common-total rule. A
#     matrix that fits none of the four, or two of them, stops the loader (StorageError): no other transformation is
#     guessed.
#   - What the loader hands on. Counts as stored (section 3.6 scales each cell to the median total, then log1p); linear
#     normalised values as stored; log1p of normalised values as their expm1, linear normalised values from there on (so
#     section 3.6's log1p gives back the stored values, and the native arm's steps run on normalised values); and where
#     a dataset's cells are normalised to more than one total, or its files are joined on a subset of genes, every cell
#     of the snapshot brought to one total by section 2.5's rule for counts (scanpy's normalize_total at its default,
#     the median total over the snapshot's cells).
TOL = 1e-3       # relative: 25 times the float32 rounding seen in the culture's normalised file (4e-5), far below the
                 # spread of cells' totals in any file of counts
CHUNK = 4000


class StorageError(RuntimeError):
    """A file whose expression fits none of section 2.5's cases: the loader stops, and the coordinating session is
    asked before anything is done (ruling of 2026-11-26)."""


def stats_of(chunks):
    """Over every cell of a matrix given as row chunks: negatives, all integer, maximum, and per cell the sum of the
    values and the sum of their expm1 (the latter only for a matrix with no negative value)."""
    neg, integer, vmax, S, E, genes = 0, True, 0.0, [], [], None
    for C in chunks:
        C = sp.csr_matrix(C, dtype=np.float64)
        genes = C.shape[1]
        d = C.data
        if len(d):
            neg += int((d < 0).sum())
            vmax = max(vmax, float(d.max()))
            if integer and not np.all(np.mod(d, 1) == 0):
                integer = False
        S.append(np.asarray(C.sum(1)).ravel())
        if not neg:
            C.data = np.expm1(np.minimum(d, 700.0))      # no overflow; such values are not log-scale anyway
            E.append(np.asarray(C.sum(1)).ravel())
    S = np.concatenate(S) if S else np.zeros(0)
    return dict(cells=int(len(S)), genes=genes, negatives=neg, integer=bool(integer), max=vmax, sums=S,
                expm1_sums=np.concatenate(E) if (E and not neg) else None)


def one_constant(x, tol=TOL):
    """The median of the positive sums where every one lies within tol of it (relative), else None."""
    x = x[x > 0]
    if not len(x):
        return None
    med = float(np.median(x))
    return med if np.all(np.abs(x / med - 1) <= tol) else None


BELOW = 'linear normalised, cells at or below one total'


def one_maximum(x, tol=TOL):
    """The fourth case's total (ruled for Rodriguez, B1, on 2026-11-26): the largest positive sum where at least half of
    the cells reach it within tol (relative), none lying above it by construction; else None."""
    x = x[x > 0]
    if not len(x):
        return None
    top = float(x.max())
    return top if np.mean(np.abs(x / top - 1) <= tol) >= 0.5 else None


FEW = 'linear normalised at a few totals'
MAX_GROUPS, MIN_GROUP = 5, 100     # the fifth case's "a few" and "held by many", fixed before it was applied


def groups_of(x, tol=TOL):
    """The fifth case's totals (ruled for the in vivo experiment, C1, on 2026-11-26): the cells' totals sorted and
    grouped where consecutive ones lie within tol (relative), every cell with any expression in a group and within tol of
    its group's total (the group's median). Returns (totals, cells per group, each cell's group or -1 for a cell
    without expression), or None where a cell lies off its group's total."""
    idx = np.flatnonzero(x > 0)
    if not len(idx):
        return None
    order = idx[np.argsort(x[idx], kind='stable')]
    v = x[order]
    cuts = np.flatnonzero(v[1:] / v[:-1] - 1 > tol) + 1
    labels = np.full(len(x), -1)
    totals, cells = [], []
    for k, (a, b) in enumerate(zip(np.r_[0, cuts], np.r_[cuts, len(v)])):
        t = float(np.median(v[a:b]))
        if np.any(np.abs(v[a:b] / t - 1) > tol):
            return None
        labels[order[a:b]] = k
        totals.append(t)
        cells.append(int(b - a))
    return totals, cells, labels


def case_of(st, tol=TOL):
    """(case, constant): 'counts', 'linear normalised', 'log1p of normalised', or the fourth case, BELOW: values
    non-negative and not integers, expm1 sums not one constant, and cell totals with one maximum that at least half of
    the cells reach within tol (each batch of Rodriguez's normalised to one total, some cells below it, none above);
    such a matrix is handed on only through the common-total rule, never as stored; or the fifth case, FEW: values
    non-negative and not integers, expm1 sums not one constant, and every cell's total within tol of one of two to
    MAX_GROUPS totals, each held by at least MIN_GROUP cells (the in vivo experiment's day-2 cells and later cells),
    likewise handed on only through the common-total rule (its constant: the groups' totals and cells). The fourth and
    fifth cases lead to the same hand-on; a matrix fitting both is the fourth's. ('centred or scaled', None) where a
    value is negative; (None, None) where the matrix fits none of the cases, or both linear and log1p: the loader
    stops."""
    if st['negatives']:
        return 'centred or scaled', None
    if st['integer']:
        return 'counts', None
    e, s = one_constant(st['expm1_sums'], tol), one_constant(st['sums'], tol)
    if e is not None and s is None:
        return 'log1p of normalised', e
    if s is not None and e is None:
        return 'linear normalised', s
    if e is None and s is None:
        top = one_maximum(st['sums'], tol)
        if top is not None:
            return BELOW, top
        g = groups_of(st['sums'], tol)
        if g is not None and 1 < len(g[0]) <= MAX_GROUPS and min(g[1]) >= MIN_GROUP:
            return FEW, [dict(total=t, cells=c) for t, c in zip(g[0], g[1])]
    return None, None


ORDER = {'counts': 0, 'linear normalised': 1, BELOW: 1.5, FEW: 1.5, 'log1p of normalised': 2}


def choose_slot(cands):
    """cands: [(slot, genes, stats)]. The section 2.5 slot (see above); a StorageError where none qualifies or the
    chosen one fits no case. Returns (slot, case, constant, record of every candidate)."""
    rec, ok = [], []
    for slot, genes, st in cands:
        case, const = case_of(st)
        rec.append(dict(slot=slot, genes=len(genes), cells=st['cells'], case=case, constant=const, max=st['max'],
                        negatives=st['negatives'],
                        cells_without_expression=int((st['sums'] == 0).sum())))
        ok.append(case != 'centred or scaled')
    names = [set(g) for _, g, _ in cands]
    for i in range(len(cands)):                       # a gene subset of another matrix in the same file is derived
        if ok[i] and any(j != i and names[i] < names[j] for j in range(len(cands))):
            ok[i] = False
            rec[i]['derived'] = 'a gene subset of another matrix in the file'
    usable = [i for i in range(len(cands)) if ok[i]]
    if not usable:
        raise StorageError(f'no matrix that is not centred or scaled: {rec}')
    # the most genes, then counts before linear before log1p; among matrices still level (counts over the same genes),
    # the file's X (deviation 2, 2026-11-27: the record's own matrix; layers are products beside it), whatever the order
    best = max(usable, key=lambda i: (len(cands[i][1]), -ORDER.get(rec[i]['case'], 9), cands[i][0] == 'X'))
    if rec[best]['case'] not in ORDER:
        raise StorageError(f'the expression ({rec[best]["slot"]}) fits none of the three cases: {rec[best]}')
    return cands[best][0], rec[best]['case'], rec[best]['constant'], rec


def _csc_group(path, slot):
    """(file, group) of a slot stored column-compressed (csc_matrix), else (None, None). A row of such a matrix touches
    every column, so it is read column block by column block (C4's X: 740 million entries)."""
    import h5py
    f = h5py.File(path, 'r')
    g = f[{'X': 'X', 'raw.X': 'raw/X'}.get(slot, slot)]
    enc = g.attrs.get('encoding-type', '') if isinstance(g, h5py.Group) else ''
    if (enc.decode() if isinstance(enc, bytes) else str(enc)) == 'csc_matrix':
        return f, g
    f.close()
    return None, None


def _csc_stats(g, n, block=500):
    """stats_of's statistics of a column-compressed matrix, read column block by column block."""
    indptr = g['indptr'][:]
    S, E, neg, integer, vmax = np.zeros(n), np.zeros(n), 0, True, 0.0
    for c0 in range(0, len(indptr) - 1, block):
        c1 = min(len(indptr) - 1, c0 + block)
        p0, p1 = int(indptr[c0]), int(indptr[c1])
        if p1 == p0:
            continue
        d = g['data'][p0:p1].astype(np.float64)
        r = g['indices'][p0:p1]
        neg += int((d < 0).sum())
        vmax = max(vmax, float(d.max()))
        if integer and not np.all(np.mod(d, 1) == 0):
            integer = False
        S += np.bincount(r, weights=d, minlength=n)
        if not neg:
            E += np.bincount(r, weights=np.expm1(np.minimum(d, 700.0)), minlength=n)
    return dict(cells=n, genes=len(indptr) - 1, negatives=neg, integer=bool(integer), max=vmax, sums=S,
                expm1_sums=None if neg else E)


def _csc_rows(g, n, rows, block=500):
    """The given rows, in that order, of a column-compressed matrix, as CSR float32."""
    indptr = g['indptr'][:]
    ncols = len(indptr) - 1
    pos = np.full(n, -1, np.int64)
    pos[rows] = np.arange(len(rows))
    R, C, V = [], [], []
    for c0 in range(0, ncols, block):
        c1 = min(ncols, c0 + block)
        p0, p1 = int(indptr[c0]), int(indptr[c1])
        if p1 == p0:
            continue
        r = g['indices'][p0:p1]
        keep = pos[r] >= 0
        if keep.any():
            cols = np.repeat(np.arange(c0, c1), np.diff(indptr[c0:c1 + 1]))
            R.append(pos[r[keep]])
            C.append(cols[keep])
            V.append(g['data'][p0:p1][keep])
    cat = (lambda x, t: np.concatenate(x) if x else np.zeros(0, t))
    return sp.csr_matrix((cat(V, np.float32).astype(np.float32), (cat(R, np.int64), cat(C, np.int64))),
                         shape=(len(rows), ncols))


def _h5ad_candidates(path):
    """A file's matrices with their genes and their statistics over all its cells."""
    import anndata as ad
    import h5py
    a = ad.read_h5ad(path, backed='r')
    n = a.n_obs
    with h5py.File(path, 'r') as f:
        layers = list(f['layers'].keys()) if 'layers' in f else []
    slots = [('X', list(a.var_names))]
    if a.raw is not None:
        slots.append(('raw.X', list(a.raw.var_names)))
    slots += [(f'layers/{k}', list(a.var_names)) for k in layers]
    out = []
    for slot, genes in slots:
        f, g = _csc_group(path, slot)
        if g is not None:
            st = _csc_stats(g, n)
            f.close()
        elif slot == 'X':
            st = stats_of(a.X[i:i + CHUNK] for i in range(0, n, CHUNK))
        elif slot == 'raw.X':
            st = stats_of(a.raw.X[i:i + CHUNK] for i in range(0, n, CHUNK))
        else:
            L = sp.csr_matrix(a.layers[slot.split('/', 1)[1]][:])
            st = stats_of(L[i:i + CHUNK] for i in range(0, n, CHUNK))
        out.append((slot, genes, st))
    a.file.close()
    return out


def _h5ad_rows(path, rows, slot='X'):
    """Rows of one matrix of an h5ad file as CSR float32, in the order asked for, with its gene names."""
    import anndata as ad
    a = ad.read_h5ad(path, backed='r')
    rows = np.asarray(rows, dtype=np.int64)
    genes = list(a.raw.var_names) if slot == 'raw.X' else list(a.var_names)
    f, g = _csc_group(path, slot)
    if g is not None:
        X = _csc_rows(g, a.n_obs, rows)
        f.close()
        a.file.close()
        return X, genes
    if slot == 'X':
        M = a.X
    elif slot == 'raw.X':
        M = a.raw.X
    else:
        M = sp.csr_matrix(a.layers[slot.split('/', 1)[1]][:])
    X = M[np.sort(rows)] if len(rows) else M[:0]
    X = sp.csr_matrix(X, dtype=np.float32)[np.argsort(np.argsort(rows))]
    a.file.close()
    return X, genes


def _geo(stem):
    """A GEO matrix of Weinreb et al. (one matrix, cells x genes, normed counts) and its gene names."""
    import scipy.io
    d = os.path.join(DATA, stem)
    with gzip.open(d + '_normed_counts.mtx.gz', 'rb') as fh:
        X = sp.csr_matrix(scipy.io.mmread(fh), dtype=np.float32)
    with gzip.open(d + '_gene_names.txt.gz', 'rt') as fh:
        genes = [g.strip() for g in fh if g.strip()]
    assert X.shape[1] == len(genes), (X.shape, len(genes))
    return X, genes


def _mtx10x(folder):
    """A 10x-style GEO record of counts (GSE255019: matrix.mtx.gz, genes x barcodes; barcodes.tsv.gz; features.tsv.gz)
    with its metadata table: the counts of the annotated cells, in the metadata table's order (meta.py's), cells x genes
    as CSR float32, and the gene names (the features' second column). Parsed once and kept, as stored, in
    results/benchmark/confirm/cache/ under the four files' sizes."""
    d = folder if os.path.isabs(folder) else os.path.join(DATA, folder)
    stem = os.path.join(d, 'GSE255019_')
    names = ('matrix.mtx.gz', 'barcodes.tsv.gz', 'features.tsv.gz', 'meta_aging_final_annotation.csv.gz')
    key = '_'.join(str(os.path.getsize(stem + f)) for f in names)
    cache = os.path.join(ROOT, 'results', 'benchmark', 'confirm', 'cache', f'GSE255019_{key}.npz')
    with gzip.open(stem + 'features.tsv.gz', 'rt') as fh:
        genes = [line.rstrip('\n').split('\t')[1] for line in fh]
    with gzip.open(stem + 'barcodes.tsv.gz', 'rt') as fh:
        bc = [line.rstrip('\n').split('\t')[0] for line in fh]
    keys = pd.read_csv(stem + 'meta_aging_final_annotation.csv.gz', usecols=[0]).iloc[:, 0].astype(str)
    # one cell per barcode and one barcode per cell: a barcode listed twice, or a metadata key given twice or not
    # among the barcodes, stops the reader (each annotated cell must be exactly one column of the counts)
    if len(set(bc)) != len(bc):
        raise StorageError(f'{d}: a barcode listed more than once in barcodes.tsv.gz')
    if keys.duplicated().any():
        raise StorageError(f'{d}: a barcode annotated more than once in the metadata table: {list(keys[keys.duplicated()][:3])}')
    col = {b: i for i, b in enumerate(bc)}
    missing = [k for k in keys if k not in col]
    if missing:
        raise StorageError(f'{d}: metadata keys not among the barcodes: {missing[:3]}')
    if os.path.exists(cache):
        X = sp.load_npz(cache).tocsr()
    else:
        order = np.array([col[k] for k in keys])
        with gzip.open(stem + 'matrix.mtx.gz', 'rt') as fh:
            head = fh.readline()
            assert head.startswith('%%MatrixMarket matrix coordinate'), head
            line = fh.readline()
            while line.startswith('%'):
                line = fh.readline()
            n_genes, n_bc, nnz = (int(x) for x in line.split())
            T = pd.read_csv(fh, sep=' ', header=None, names=['g', 'c', 'v'],
                            dtype={'g': np.int32, 'c': np.int32, 'v': np.float32})
        assert n_genes == len(genes) and n_bc == len(bc) and len(T) == nnz, (n_genes, n_bc, nnz, len(T))
        X = sp.csr_matrix((T['v'].to_numpy(), (T['c'].to_numpy() - 1, T['g'].to_numpy() - 1)), shape=(n_bc, n_genes),
                          dtype=np.float32)
        del T
        X = X[order]
        os.makedirs(os.path.dirname(cache), exist_ok=True)
        tmp = cache[:-4] + '.part.npz'
        sp.save_npz(tmp, X, compressed=False)
        os.rename(tmp, cache)
    assert X.shape == (len(keys), len(genes)), (X.shape, len(keys), len(genes))
    return X, genes


# Each dataset's files, in meta.py's order of its cells: ('geo', stem), ('mtx10x', folder) or ('h5ad', path), under DATA.
FILES = dict(
    cytokine=[('geo', 'weinreb2020_cytokine_geo/GSM4185644_stateFate_cytokinePerturbation')],
    invivo=[('geo', 'weinreb2020_invivo_geo/GSM4185643_stateFate_inVivo')],
    ctm_lsk=[('h5ad', 'jindal2023_celltagmulti_lsk_scltdb/Jindal_2023_NatureBiotechnology_LSK_RNA.h5ad')],
    ctm_iep=[('h5ad', 'jindal2023_celltagmulti_iep_scltdb/Jindal_2023_NatureBiotechnology_iEP_RNA.h5ad')],
    crest=[('h5ad', 'xie2023_crest_scltdb/Xie_2023_NatureMethods_E11_pandaCREST.h5ad'),
           ('h5ad', 'xie2023_crest_scltdb/Xie_2023_NatureMethods_Organoid.h5ad')],
    cordblood=[('h5ad', 'cordblood2025_clades_figshare/extracted/CordBlood_Refine/adata_update.h5ad')],
    watermelon=[('h5ad', 'oren2021_watermelon_scltdb/Oren_2021_Nature.h5ad')],
    rodriguez=[('h5ad', f'rodriguezfraticelli2020_scltdb/Rodriguez-Fraticelli_2020_Nature_batch{b}.h5ad')
               for b in range(3)],
    darlin=[('h5ad', 'li2023_darlin_scltdb/Li_2023_Cell.h5ad')],
    scgestalt=[('h5ad', 'raj2018_scgestalt_scltdb/Raj_2018_NatureBiotechnology.h5ad')],
    trex=[('h5ad', 'ratz2022_trex_scltdb/extracted/Ratz_2022_NatureNeuroscience_RNA.h5ad')],
    itracer=[('h5ad', 'he2022_itracer_scltdb/extracted/He_2022_NatureMethods_WholeOrgan.h5ad')],
    # tier 2's public records (absolute paths): CellRank's files, and GEO GSE255019's counts read by _mtx10x
    setty=[('h5ad', os.path.join(META.PUB, 'T1_setty', 'setty_bone_marrow.h5ad'))],
    pancreas=[('h5ad', os.path.join(META.PUB, 'T2_pancreas', 'endocrinogenesis_day15.5.h5ad'))],
    lung=[('h5ad', os.path.join(META.PUB, 'T4_lung', 'lung_regeneration_after_bleo.h5ad'))],
    hemato=[('mtx10x', os.path.join(META.PUB, 'T5_hemato'))],
)
TIER2 = ('setty', 'pancreas', 'lung', 'hemato')


def to_one_total(X):
    """Every cell brought to one total, by section 2.5's rule for counts: normalize_total at its default, the median
    total over the cells given. Returns (X as CSR float32, that total)."""
    import anndata as ad
    import scanpy as sc
    b = ad.AnnData(X)
    sc.pp.normalize_total(b)                          # at its default: the median total over the cells given
    X = sp.csr_matrix(b.X, dtype=np.float32)
    return X, float(np.median(np.asarray(X.sum(1)).ravel()))


def expression(dataset, rows, n_cells, rescale=True):
    """The snapshot's rows of the dataset's expression as section 2.5 (with its extensions) hands it on. Returns
    (X as CSR float32, genes, counts: whether X holds counts, record for the manifest).
    rescale=False (benchmark/confirm/perturb.py): where the rule brings every cell to one total, X is returned before
    that step and record['_rescale_pending'] says so; to_one_total on any subset of the rows then gives exactly what
    expression() gives for that subset, since every other step acts on each cell alone."""
    rows = np.asarray(rows, dtype=np.int64)
    parts, files, groups, start = [], [], [], 0
    for kind, rel in FILES[dataset]:
        if kind == 'geo':
            Xall, genes = _geo(rel)
            cands = [('normed_counts', genes, stats_of(Xall[i:i + CHUNK] for i in range(0, Xall.shape[0], CHUNK)))]
            slot, case, const, rec = choose_slot(cands)
            n = Xall.shape[0]
            sel = np.flatnonzero((rows >= start) & (rows < start + n))
            Xp = Xall[rows[sel] - start]
            del Xall
        elif kind == 'mtx10x':
            Xall, genes = _mtx10x(rel)
            cands = [('matrix.mtx', genes, stats_of(Xall[i:i + CHUNK] for i in range(0, Xall.shape[0], CHUNK)))]
            slot, case, const, rec = choose_slot(cands)
            n = Xall.shape[0]
            sel = np.flatnonzero((rows >= start) & (rows < start + n))
            Xp = Xall[rows[sel] - start]
            del Xall
        else:
            path = os.path.join(DATA, rel)
            cands = _h5ad_candidates(path)
            slot, case, const, rec = choose_slot(cands)
            n = rec[0]['cells']
            sel = np.flatnonzero((rows >= start) & (rows < start + n))
            Xp, genes = _h5ad_rows(path, rows[sel] - start, slot)
        st = {c[0]: c[2] for c in cands}[slot]
        # the fifth case: each cell's group (its total), for the record of what separates the totals
        if case == FEW:                               # group numbers run on across the files
            lab = groups_of(st['sums'])[2]
            groups.append(np.where(lab >= 0, lab + sum(len(f['constant']) for f in files if f['case'] == FEW), -1))
        else:
            groups.append(np.full(n, -1))
        files.append(dict(file=rel, cells=n, slot=slot, case=case, constant=const, genes=len(genes),
                          max_stored=max(r['max'] for r in rec if r['slot'] == slot), candidates=rec))
        parts.append((sel, Xp, genes))
        start += n
    assert start == n_cells, (dataset, start, n_cells)    # the files hold the dataset's cells, in meta.py's order
    cases = {f['case'] for f in files}
    if len(cases) > 1:
        raise StorageError(f'{dataset}: its files hold different cases: {[(f["file"], f["case"]) for f in files]}')
    case = cases.pop()
    gene_lists = [g for _, _, g in parts]
    if all(g == gene_lists[0] for g in gene_lists):
        genes, subset = gene_lists[0], False
    else:
        common = set(gene_lists[0]).intersection(*gene_lists[1:])
        genes, subset = [g for g in gene_lists[0] if g in common], True
    blocks = []
    for sel, Xp, g in parts:
        if subset:
            idx = {x: i for i, x in enumerate(g)}
            Xp = Xp[:, [idx[x] for x in genes]]
        if case == 'log1p of normalised':
            Xp = Xp.copy()
            Xp.data = np.expm1(Xp.data.astype(np.float64)).astype(np.float32)
        blocks.append((sel, Xp))
    X = sp.vstack([b for _, b in blocks]).tocsr()
    X = X[np.argsort(np.concatenate([s for s, _ in blocks]))]
    totals = []                                       # the files' constants, equal within TOL counted once
    found = [g['total'] for f in files if f['case'] == FEW for g in f['constant']]
    found += [f['constant'] for f in files if f['case'] != FEW and f['constant'] is not None]
    for c in sorted(found):
        if not totals or abs(c / totals[-1] - 1) > TOL:
            totals.append(c)
    rescaled = case != 'counts' and (subset or len(totals) > 1 or case in (BELOW, FEW))   # never as stored
    target = None
    if rescaled and rescale:                          # one total for every cell, by 2.5's rule for counts
        X, target = to_one_total(X)                   # the median total over the snapshot's cells
    if case == 'counts':
        handed = 'counts as stored'
    elif rescaled:
        handed = ('each cell brought to one total (normalize_total at its default: the median total over the '
                  "snapshot's cells)" + (', after expm1 of the stored values' if case == 'log1p of normalised' else ''))
    elif case == 'log1p of normalised':
        handed = 'expm1 of the stored values: linear normalised values'
    else:
        handed = 'linear normalised values as stored'
    record = dict(rule='PROTOCOL.md section 2.5 with deviation 2 (notes/benchmark/DEVIATIONS.md)', tolerance=TOL,
                  case=case, files=files, genes=len(genes), joined_on_common_genes=subset,
                  totals_found=totals, handed_on=handed, target_total=target,
                  scale_by_total={f'{t:.2f}': target / t for t in totals} if target is not None and totals else None)
    record['_cell_groups'] = np.concatenate(groups)   # popped by build(): not part of the manifest
    if not rescale:
        record['_rescale_pending'] = rescaled          # popped by perturb.py, which brings its cells to one total
    return X, genes, case == 'counts', record


READERS = {k: getattr(META, k) for k in FILES}
SOURCES = {k: ', then '.join(rel for _, rel in v) for k, v in FILES.items()}
ID = META.RECORD                                    # the datasets' identifiers (section 2.4)


def stores_counts(X):
    """Integer values: counts (section 2.5). Used by the check on the culture."""
    d = X.data[: min(len(X.data), 2_000_000)]
    return bool(len(d)) and bool(np.all(np.mod(d, 1) == 0))


# ---------------------------------------------------------------------------------------------- the shared pipeline
def shared_pipeline(stored, genes, start, counts):
    """Section 3.6 on `stored` (cells x genes, as stored): prepare_larry.py's steps, after normalize_total where the
    file stores counts. Returns the arrays the layout holds."""
    import anndata as ad
    import scanpy as sc
    a = ad.AnnData(stored.copy())
    a.var_names = list(genes)
    if counts:
        sc.pp.normalize_total(a)
    sc.pp.log1p(a)
    sc.pp.highly_variable_genes(a, n_top_genes=2000, flavor='seurat')
    hv = a.var['highly_variable'].to_numpy()
    a = a[:, hv].copy()
    sc.pp.pca(a, n_comps=50, svd_solver='arpack', random_state=0)
    a.obs_names = [f'c{i}' for i in range(a.n_obs)]
    sc.pp.neighbors(a, n_neighbors=15, n_pcs=50, use_rep='X_pca', random_state=0)
    pcs = np.ascontiguousarray(np.asarray(a.obsm['X_pca'], np.float64))
    st = np.flatnonzero(start)
    root = int(st[np.argmin(((pcs[st] - pcs[st].mean(0)) ** 2).sum(1))])
    sc.tl.diffmap(a, n_comps=15)
    a.uns['iroot'] = root
    sc.tl.dpt(a)
    dpt = a.obs['dpt_pseudotime'].to_numpy(float).copy()
    fin = np.isfinite(dpt)
    dpt[~fin] = dpt[fin].max()
    sc.tl.umap(a, n_components=2, random_state=0)
    u2 = np.ascontiguousarray(np.asarray(a.obsm['X_umap'], np.float32))
    sc.tl.umap(a, n_components=3, min_dist=0.5, random_state=0)
    u3 = np.ascontiguousarray(np.asarray(a.obsm['X_umap'], np.float32))
    sc.tl.leiden(a, resolution=1.0, random_state=0, key_added='leiden')
    return dict(X=sp.csr_matrix(a.X, dtype=np.float32), hv=hv, genes=list(a.var_names), pcs=pcs, root=root, dpt=dpt,
                dpt_finite=float(fin.mean()), u2=u2, u3=u3, leiden=a.obs['leiden'].astype(str).to_numpy(),
                conn=sp.csr_matrix(a.obsp['connectivities']), dist=sp.csr_matrix(a.obsp['distances']))


def write_layout(out, P, stored, obs, man):
    """The files of the discovery layout (prepare_larry.py), then the partition's small groups merged."""
    import anndata as ad
    import scanpy as sc
    os.makedirs(out, exist_ok=True)
    n = len(obs)
    group = np.where(obs['is_start'].to_numpy(), 'start',
                     np.where(obs['end'].to_numpy() != '', obs['end'].to_numpy(), np.char.add('c', P['leiden'])))
    obs.to_csv(os.path.join(out, 'obs.csv'), index=False)
    pd.DataFrame(dict(cell=np.arange(n), leiden=P['leiden'], group=group)).to_csv(os.path.join(out, 'partition.csv'),
                                                                                    index=False)
    sp.save_npz(os.path.join(out, 'X_hvg_log1p.npz'), P['X'])
    sp.save_npz(os.path.join(out, 'X_hvg_stored.npz'), sp.csr_matrix(stored[:, P['hv']], dtype=np.float32))
    np.savetxt(os.path.join(out, 'genes_hvg.txt'), np.asarray(P['genes']), fmt='%s')
    np.save(os.path.join(out, 'pca50.npy'), P['pcs'].astype(np.float32))
    sp.save_npz(os.path.join(out, 'knn15_connectivities.npz'), P['conn'])
    sp.save_npz(os.path.join(out, 'knn15_distances.npz'), P['dist'])
    np.save(os.path.join(out, 'dpt.npy'), P['dpt'])
    np.save(os.path.join(out, 'umap2d.npy'), P['u2'])
    np.save(os.path.join(out, 'umap3d.npy'), P['u3'])
    keep_cols = ['cell', 'state', 'day', 'is_start', 'end', 'is_root']
    b = ad.AnnData(P['X'], obs=obs[keep_cols].set_index(pd.Index([f'c{i}' for i in range(n)])))
    b.var_names = P['genes']
    b.layers['stored'] = sp.csr_matrix(stored[:, P['hv']], dtype=np.float32)
    b.obsm['X_pca'] = P['pcs'].astype(np.float32)
    b.obsm['X_umap'] = P['u2']
    b.obsm['X_umap3d'] = P['u3']
    b.obsp['connectivities'] = P['conn']
    b.obsp['distances'] = P['dist']
    b.obs['dpt'] = P['dpt']
    for c in ('state', 'end'):
        b.obs[c] = b.obs[c].astype(str)
    b.write_h5ad(os.path.join(out, 'inputs.h5ad'))
    man = dict(man, leiden_clusters=int(len(np.unique(P['leiden']))), dpt_finite=P['dpt_finite'], root=P['root'],
               genes_hvg=int(P['hv'].sum()),
               versions=dict(scanpy=sc.__version__, anndata=ad.__version__, numpy=np.__version__,
                             python=sys.version.split()[0]))
    with open(os.path.join(out, 'manifest.json'), 'w') as fh:
        json.dump(man, fh, indent=1)
    import merge_small_groups
    merge_small_groups.main(out)
    return man


# ---------------------------------------------------------------------------------------------- one dataset
class SnapshotError(RuntimeError):
    """A snapshot whose scored clones, chosen at the primary minimum over every end state, fall below it when only the
    fates are counted: the two readings differ, and the loader stops (the coordinating session's requirement of
    2026-11-26)."""


def scored_below_over_fates(m, scored, fates, minimum=2):
    """Section 2.5 counts a later cell in an end state that is not a fate neither towards a clone's composition nor
    towards the minimum. Returns (the analysed clones counted over the fates only, the scored clones below the minimum
    there, sorted)."""
    over = SNAP.analysed_clones(m, minimum, list(fates))
    scored_keys = set(SNAP.clone_key(m)[scored]) - {''}
    return over, sorted(scored_keys - over)


def medium_slug(medium):
    """A medium's name in a folder's name ('full cocktail' -> 'full_cocktail')."""
    return medium.replace(' ', '_')


def build(dataset, L, out, medium=None):
    """One snapshot; with medium (the cytokine experiment only, section 2.5), that medium's: the day-2 cells and the
    medium's later cells (meta.cytokine(medium)), the rules applied to them, the dataset's set-aside (decided once on
    the whole file), full_cell the cell's row in the file."""
    if medium is not None and dataset != 'cytokine':
        raise ValueError('only the cytokine experiment has media')
    whole = READERS[dataset]()
    m = whole if medium is None else META.cytokine(medium)
    held = SNAP.dataset_set_aside(whole)
    scored, clones, _ = SNAP.scored_mask(m, 2, held=held)
    scored_c, cap = SNAP.cap_scored_per_clone(m, scored, L)
    keep = SNAP.limit_keep(scored_c, L, seed=0)
    fates, counts_all = SNAP.fates(m, keep)
    over_fates, short = scored_below_over_fates(m, scored_c, fates)
    try:                                               # section 2.5: the named media's clones left unscored, as drawn
        scored_c, unscored = SNAP.unscore_below_over_fates(m, scored_c, fates)
    except SNAP.BelowOverFates as e:
        raise SnapshotError(f'{dataset}{"@" + medium if medium else ""} at L = {L}: {e}') from None
    rows = np.flatnonzero(keep)                        # in the reading's numbering
    frow = rows if medium is None else m['file_row'][rows]  # in the file's
    stored, genes, counts, storage = expression(dataset, frow, int(whole['cells']))
    assert stored.shape[0] == len(rows)
    cell_groups = storage.pop('_cell_groups')
    if storage['case'] == FEW:                        # what separates the totals: the cells per time point and cohort
        tot = dict(enumerate(f"{g['total']:.2f}" for f in storage['files'] for g in f['constant']))
        storage['totals_by'] = {
            field: {tot[k]: {str(v): int(c) for v, c in zip(*np.unique(np.asarray(m[field])[cell_groups == k],
                                                                         return_counts=True))}
                    for k in sorted(tot)} for field in ('day', 'cohort')}
        storage['cells_in_no_group'] = int((cell_groups < 0).sum())   # cells without expression; any other cell
                                                                       # off the totals stops the loader
    key = SNAP.clone_key(m)
    end_all = m['end_of'](m['label'])
    end = np.where(np.isin(end_all, fates), end_all, '').astype(object)
    start = np.isin(m['label'], m['start_states'])
    P = shared_pipeline(stored, genes, start[rows], counts)
    obs = pd.DataFrame(dict(cell=np.arange(len(rows)), full_cell=frow, state=m['label'][rows], day=m['day'][rows],
                            clone=key[rows], cohort=m['cohort'][rows], is_start=start[rows], end=end[rows],
                            is_root=np.arange(len(rows)) == P['root'], scored=scored_c[rows],
                            set_aside=np.isin(key[rows], list(held))))
    if m.get('medium') is not None:
        obs['medium'] = m['medium']
    if dataset == 'cytokine':
        # each later cell's medium, for the media of section 2.5 (the day-2 cells are the full cocktail's)
        d = os.path.join(DATA, 'weinreb2020_cytokine_geo', 'GSM4185644_stateFate_cytokinePerturbation')
        mm = pd.read_csv(d + '_metadata.txt.gz', sep='\t')
        obs['condition'] = mm['Cytokine condition'].astype(str).to_numpy()[frow]
    early = np.isin(m['day'], m['early_days']) if m['early_days'] else np.ones(len(keep), bool)
    man = dict(dataset=dataset, short=m['short'], tier=m['tier'], source=SOURCES[dataset], order=m['order'],
               cells=int(len(rows)), cells_full=int(m['cells']), limit=int(L),
               **({} if medium is None else dict(medium=medium, cells_file=int(whole['cells']),
                                                 medium_reading="the day-2 cells (the full cocktail's) and the medium's "
                                                                'later cells, meta.cytokine(medium); the set-aside is '
                                                                "the dataset's")),
               expression=storage['handed_on'] + ('; section 3.6: each cell scaled to the median total '
                                                  '(normalize_total), then log1p' if counts else '; section 3.6: log1p'),
               storage=storage,
               ends=list(fates), end_counts_as_drawn=counts_all,
               not_fates=[e for e in m['end_states'] if e not in fates],
               start=f"progenitor states {m['start_states']}", start_cells=int(start[rows].sum()),
               early_days=m['early_days'], later_days=m['later_days'],
               days=sorted(float(x) for x in np.unique(m['day'][rows])),
               end_cells={e: int((end[rows] == e).sum()) for e in fates},
               scored_cells=int(scored_c.sum()), scored_cells_before_cap=int(scored.sum()), cap_per_clone=cap,
               scored_share_of_time_point=dict(before=float(scored_c.sum()) / max(1, int(early.sum())),
                                               after=float(scored_c.sum()) / max(1, int((early & keep).sum()))),
               analysed_clones_all_ends=len(clones), analysed_clones_over_fates=len(over_fates),
               scored_clones=len(set(key[scored_c]) - {''}),
               **({} if not unscored else dict(unscored_below_minimum_over_fates=dict(
                   clones=unscored, day2_cells_unscored=int(np.isin(key[rows], unscored).sum()),
                   why="section 2.5 (the coordinating session's ruling of 2026-11-27): these scored clones fall below "
                       'the minimum of 2 later cells once only the fates count; their day-2 cells stay in the snapshot '
                       'as drawn, unscored'))),
               set_aside_clones=len(held),
               analysed_clones_kept=len(clones - held),
               cells_by_day={str(k): int(v) for k, v in zip(*np.unique(m['day'][rows], return_counts=True))})
    man = write_layout(out, P, stored, obs, man)
    # the native arm's input (shared.full_expression): the snapshot's expression as section 2.5 hands it on, every gene
    # expressed in at least one of its cells, in the file's gene order
    expressed = np.asarray((stored > 0).sum(0)).ravel() > 0
    sp.save_npz(os.path.join(out, 'X_expressed_stored.npz'), sp.csr_matrix(stored[:, expressed], dtype=np.float32))
    np.savetxt(os.path.join(out, 'genes_expressed.txt'), np.asarray(genes)[expressed], fmt='%s')
    man['genes_expressed'] = int(expressed.sum())
    with open(os.path.join(out, 'manifest.json'), 'w') as fh:
        json.dump(man, fh, indent=1)
    return man


def build_tier2(dataset, L, out):
    """Tier 2 (no clones; section 2.5: the scored cells are the start population's): the snapshot at L keeps every
    start cell and draws the others at random with seed 0 (section 2.7), the fates read off the drawn snapshot (at least
    30 cells), the expression by section 2.5's rule with deviation 2, the shared pipeline of section 3.6. The time tier's
    status from the record (deviation 5): lung's days as recorded; elsewhere a single day and "not run"."""
    m = READERS[dataset]()
    assert m['tier'] == '2', (dataset, m['tier'])
    start = np.isin(m['label'], m['start_states'])
    keep = SNAP.limit_keep(start, L, seed=0)
    fates, counts_all = SNAP.fates(m, keep)
    rows = np.flatnonzero(keep)
    stored, genes, counts, storage = expression(dataset, rows, int(m['cells']))
    assert stored.shape[0] == len(rows)
    storage.pop('_cell_groups')
    end_all = m['end_of'](m['label'])
    end = np.where(np.isin(end_all, fates), end_all, '').astype(object)
    P = shared_pipeline(stored, genes, start[rows], counts)
    n = len(rows)
    obs = pd.DataFrame(dict(cell=np.arange(n), full_cell=rows, state=m['label'][rows], day=m['day'][rows],
                            clone=np.full(n, '', dtype=object), cohort=np.full(n, '', dtype=object), is_start=start[rows],
                            end=end[rows], is_root=np.arange(n) == P['root'], scored=start[rows],
                            set_aside=np.zeros(n, bool)))
    days = sorted(float(x) for x in np.unique(m['day'][rows]))
    tt = (dict(status='run on the record\'s days (deviation 5)', days=days) if m['sampling_times'] else
          dict(status='not run: no sampling times (deviation 5)', days=days))
    man = dict(dataset=dataset, short=m['short'], tier='2', source=SOURCES[dataset], order=m['order'],
               cells=int(n), cells_full=int(m['cells']), limit=int(L),
               expression=storage['handed_on'] + ('; section 3.6: each cell scaled to the median total '
                                                  '(normalize_total), then log1p' if counts else '; section 3.6: log1p'),
               storage=storage, ends=list(fates), end_counts_as_drawn=counts_all,
               not_fates=[e for e in m['end_states'] if e not in fates],
               start=f"start states {m['start_states']}", start_cells=int(start[rows].sum()),
               start_cells_in_file=int(start.sum()), early_days=None, later_days=None, days=days,
               end_cells={e: int((end[rows] == e).sum()) for e in fates},
               scored_cells=int(start[rows].sum()), scored_rule='tier 2: the start population (section 2.5)',
               cap_per_clone=None, set_aside_clones=0, time_tier=tt,
               cells_by_day={str(k): int(v) for k, v in zip(*np.unique(m['day'][rows], return_counts=True))})
    return write_layout(out, P, stored, obs, man)


# ---------------------------------------------------------------------------------------------- the check on the culture
def check_larry(out):
    """The pipeline on the culture (its source file and start population, as prepare_larry.py reads them), compared
    with prepare.py's build of the culture on all its cells in an 8-core slot (perturbed/larry/full@pca): every array
    equal, the partition the same. (The committed discovery inputs, stageb/inputs/larry, were built before the slots, at
    another thread count, and differ from both in the same places: PCA by 4e-4 and what rests on it.)"""
    import anndata as ad
    src = os.path.join(DATA, 'larry_invitro_cospar', 'LARRY_adata_preprocessed.h5ad')
    a0 = ad.read_h5ad(src)
    stored = sp.csr_matrix(a0.X, dtype=np.float32)
    start = a0.obs['state_info'].astype(str).to_numpy() == 'undiff'
    P = shared_pipeline(stored, list(a0.var_names), start, stores_counts(stored))
    ref = os.path.join(ROOT, 'results', 'benchmark', 'stageb', 'perturbed', 'larry', 'full@pca')
    res = dict(counts=stores_counts(stored), root=(P['root'], json.load(open(os.path.join(ref, 'manifest.json')))['root']))
    for name, arr in (('pca50.npy', P['pcs'].astype(np.float32)), ('dpt.npy', P['dpt']), ('umap2d.npy', P['u2']),
                      ('umap3d.npy', P['u3'])):
        r = np.load(os.path.join(ref, name))
        res[name] = float(np.abs(arr.astype(float) - r.astype(float)).max())
    for name, M in (('knn15_connectivities.npz', P['conn']), ('knn15_distances.npz', P['dist']),
                    ('X_hvg_log1p.npz', P['X'])):
        R = sp.load_npz(os.path.join(ref, name))
        D = (M - R)
        res[name] = float(abs(D).max()) if D.nnz else 0.0
    part = pd.read_csv(os.path.join(ref, 'partition.csv'))
    res['leiden_equal'] = bool(np.array_equal(P['leiden'], part['leiden'].astype(str).to_numpy()))
    res['genes_equal'] = P['genes'] == [g.strip() for g in open(os.path.join(ref, 'genes_hvg.txt'))]
    os.makedirs(out, exist_ok=True)
    with open(os.path.join(out, 'check_larry.json'), 'w') as fh:
        json.dump(res, fh, indent=1)
    print(json.dumps(res, indent=1))
    return res


if __name__ == '__main__':
    a = sys.argv[1:]
    if a[0] == '--check-larry':
        check_larry(a[1])
    elif a[0] in TIER2:
        man = build_tier2(a[0], int(a[1]), a[2])
        print(json.dumps({k: man[k] for k in ('dataset', 'cells', 'cells_full', 'limit', 'expression', 'ends',
                                               'not_fates', 'scored_cells', 'time_tier')}, indent=1))
    else:
        ds, _, med = a[0].partition('@')               # cytokine@<medium>: one medium's snapshot (section 2.5)
        man = build(ds, int(a[1]), a[2], med or None)
        print(json.dumps({k: man[k] for k in ('dataset', 'cells', 'cells_full', 'limit', 'expression', 'ends',
                                               'not_fates', 'scored_cells', 'cap_per_clone', 'analysed_clones_kept',
                                               'set_aside_clones')}, indent=1))
