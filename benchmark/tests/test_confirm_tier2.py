"""Tier 2's loader (benchmark/confirm/inputs.py, build_tier2 and _mtx10x; benchmark/confirm/meta.py's tier-2 readers),
on synthetic data only:
- a 10x-style GEO record (matrix.mtx.gz genes x barcodes, barcodes, features, a metadata table in another order with
  fewer cells): the counts of the annotated cells in the metadata table's order, the features' second column as the
  genes, the values as stored; kept once in the cache and read back the same;
- the snapshot of a tier-2 record (no clones): every start cell kept and scored, the other cells drawn with seed 0 up to
  L (section 2.7), the fates the ends with at least 30 cells in the snapshot, no clone and no set-aside, one cohort; a
  record without sampling times keeps its single day and its manifest says the time tier is not run (deviation 5); one
  with sampling times keeps its days.

Usage  env/matrix/bin/python -I -W ignore benchmark/tests/test_confirm_tier2.py
"""
import gzip
import json
import os
import sys
import tempfile

import numpy as np
import pandas as pd
import scipy.sparse as sp

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'benchmark', 'confirm'))
sys.path.insert(0, HERE)
import inputs as I  # noqa: E402
import meta as M  # noqa: E402
import test_confirm_storage as TS  # noqa: E402

RNG = np.random.default_rng(3)


def write_10x(d, C, bc, genes, meta_keys):
    """C: barcodes x genes counts; written as GSE255019's four files."""
    os.makedirs(d, exist_ok=True)
    G = sp.coo_matrix(C.T)                             # genes x barcodes, one-based
    with gzip.open(os.path.join(d, 'GSE255019_matrix.mtx.gz'), 'wt') as fh:
        fh.write('%%MatrixMarket matrix coordinate real general\n%\n')
        fh.write(f'{G.shape[0]} {G.shape[1]} {G.nnz}\n')
        for r, c, v in zip(G.row, G.col, G.data):
            fh.write(f'{r + 1} {c + 1} {v:g}\n')
    with gzip.open(os.path.join(d, 'GSE255019_barcodes.tsv.gz'), 'wt') as fh:
        fh.write(''.join(b + '\n' for b in bc))
    with gzip.open(os.path.join(d, 'GSE255019_features.tsv.gz'), 'wt') as fh:
        fh.write(''.join(f'ENSG{i:05d}\t{g}\tGene Expression\n' for i, g in enumerate(genes)))
    pd.DataFrame({'Unnamed: 0': meta_keys, 'Cell type': 'x'}).rename(columns={'Unnamed: 0': ''}).to_csv(
        os.path.join(d, 'GSE255019_meta_aging_final_annotation.csv.gz'), index=False)


def test_mtx10x():
    with tempfile.TemporaryDirectory() as tmp:
        root0 = I.ROOT
        try:
            I.ROOT = tmp
            C = sp.csr_matrix(RNG.poisson(0.7, size=(9, 6)).astype(np.float32))
            bc = [f'A1_{i}' for i in range(9)]
            genes = ['Gata1', 'Klf1', 'Mpo', 'Elane', 'Gata1', 'Cd34']        # a repeated symbol, as stored
            keys = ['A1_7', 'A1_0', 'A1_3', 'A1_8', 'A1_1']                   # another order, four barcodes unannotated
            write_10x(os.path.join(tmp, 'T5'), C, bc, genes, keys)
            X, g = I._mtx10x(os.path.join(tmp, 'T5'))
            assert g == genes and X.dtype == np.float32
            assert np.array_equal(X.toarray(), C.toarray()[[7, 0, 3, 8, 1]])
            cache = os.listdir(os.path.join(tmp, 'results', 'benchmark', 'confirm', 'cache'))
            assert len(cache) == 1 and cache[0].startswith('GSE255019_') and cache[0].endswith('.npz')
            X2, _ = I._mtx10x(os.path.join(tmp, 'T5'))                        # read back from the cache
            assert (X2 != X).nnz == 0
        finally:
            I.ROOT = root0


def test_mtx10x_stops_on_duplicates():
    """One cell per barcode and one barcode per cell: a barcode listed twice, a barcode annotated twice in the metadata,
    or a metadata key that is no barcode stops the reader (the coordinating session's test of 2026-11-27)."""
    C = sp.csr_matrix(RNG.poisson(0.7, size=(6, 4)).astype(np.float32))
    genes = ['a', 'b', 'c', 'd']
    cases = (('a barcode listed twice', [f'B_{i}' for i in range(5)] + ['B_0'], ['B_1', 'B_2']),
             ('a barcode annotated twice', [f'B_{i}' for i in range(6)], ['B_1', 'B_2', 'B_1']),
             ('a key that is no barcode', [f'B_{i}' for i in range(6)], ['B_1', 'B_9']))
    with tempfile.TemporaryDirectory() as tmp:
        root0 = I.ROOT
        try:
            I.ROOT = tmp
            for k, (why, bc, keys) in enumerate(cases):
                d = os.path.join(tmp, f'case{k}')
                write_10x(d, C, bc, genes, keys)
                try:
                    I._mtx10x(d)
                except I.StorageError:
                    continue
                raise AssertionError(f'the reader went on: {why}')
        finally:
            I.ROOT = root0


def toy_record(n, label, day, sampling_times):
    return M._tier2('toy2', day, np.array(label, dtype=object), ['S'], ['E1', 'E2', 'E3'], 'h5ad obs order',
                    sampling_times)


def test_build_tier2():
    with tempfile.TemporaryDirectory() as tmp:
        data0, files0, readers0 = I.DATA, dict(I.FILES), dict(I.READERS)
        try:
            I.DATA = tmp
            n, g = 400, 2500
            lam = RNG.gamma(0.6, 1.0, size=(1, g)) * RNG.gamma(4.0, 0.25, size=(n, 1))
            X = sp.csr_matrix(RNG.poisson(lam).astype(np.float32))
            TS._write(os.path.join(tmp, 'toy2.h5ad'), X, [f'g{i}' for i in range(g)])
            I.FILES['toy2'] = [('h5ad', 'toy2.h5ad')]
            I.SOURCES['toy2'] = 'toy2.h5ad'
            label = ['S'] * 60 + ['E1'] * 120 + ['E2'] * 100 + ['E3'] * 40 + ['X'] * 80
            for sampling_times, day in ((False, np.zeros(n)), (True, np.repeat([2.0, 3.0, 5.0, 8.0], 100))):
                I.READERS['toy2'] = lambda: toy_record(n, label, day, sampling_times)
                out = os.path.join(tmp, f'snap_{sampling_times}')
                man = I.build_tier2('toy2', 300, out)
                obs = pd.read_csv(os.path.join(out, 'obs.csv'), keep_default_na=False)
                start = obs['is_start'].astype(str).eq('True')
                assert man['cells'] == len(obs) == 300 and man['tier'] == '2'
                assert start.sum() == 60 == man['scored_cells'] == man['start_cells'] == man['start_cells_in_file']
                assert obs['scored'].astype(str).eq('True').equals(start)
                assert (obs['clone'] == '').all() and not obs['set_aside'].astype(str).eq('True').any()
                full = obs['full_cell'].to_numpy()
                keep = np.zeros(n, bool)
                keep[:60] = True
                rest = np.arange(60, n)
                keep[np.random.default_rng(0).choice(rest, 240, replace=False)] = True
                assert np.array_equal(full, np.flatnonzero(keep))           # the draw of section 2.7, seed 0
                counts = {e: int(sum(1 for i in full if label[i] == e)) for e in ('E1', 'E2', 'E3')}
                assert man['ends'] == [e for e in ('E1', 'E2', 'E3') if counts[e] >= 30]
                if sampling_times:
                    assert man['time_tier']['status'].startswith('run on the record') and len(man['days']) == 4
                else:
                    assert obs['day'].nunique() == 1 and man['days'] == [0.0]
                    assert man['time_tier']['status'] == 'not run: no sampling times (deviation 5)'
                json.load(open(os.path.join(out, 'manifest.json')))
        finally:
            I.DATA = data0
            I.FILES.clear()
            I.FILES.update(files0)
            I.READERS.clear()
            I.READERS.update(readers0)
            I.SOURCES.pop('toy2', None)


if __name__ == '__main__':
    for t in (test_mtx10x, test_mtx10x_stops_on_duplicates, test_build_tier2):
        t()
        print('ok ', t.__name__, flush=True)
