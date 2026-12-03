"""Box: builds tier 2's datasets from their public records (protocol, section 2.4), in the layout the harness reads, and
checks each against the protocol's definitions (section 14). fetch_data.sh runs it once the records are fetched and
env/matrix is built:
    env/matrix/bin/python -I benchmark/box/build_tier2.py --box /root/bench
    env/matrix/bin/python -I benchmark/box/build_tier2.py --laptop-fingerprints     (laptop: the workstation's copies)
    env/matrix/bin/python -I benchmark/box/build_tier2.py --dry-run                 (laptop: synthetic records; no network)
Sources (datasets.tsv): setty, CellRank's file of Setty et al. (figshare 35826944, as fetched: no rebuild); pancreas and
lung, CellRank's files (figshare 25060877 and 25038224; MD5 from figshare's single-part ETag); dentate, the La Manno et
al. loom that scVelo reads (pklab.med.harvard.edu; no published checksum: an HDF5 loom with 18,213 cells and a
ClusterName column, or the dataset is left out); hemato, GEO GSE255019's counts, barcodes, features and annotation table
(no published checksum). Where no checksum is published, fetch_data.sh records the size and sha256 at fetch.
Output: data/DevelopmentDatasets/built/<name>.h5ad (setty stays data/DevelopmentDatasets/setty.h5ad):
- X as the record stores it (hemato: the counts of its matrix.mtx, cells limited to the annotation table's, gene
  expression features only), obs with every annotation column of the record, var named by gene; a loom's layers are
  kept as layers; uns['box_source'] names the files and their checksums.
Checks (protocol, section 14): the annotation column exists, and every start and end state named there has cells. A
dataset that fails a check, or whose record could not be fetched, is left out: out/data/T<k>.failed with the reason;
otherwise out/data/T<k>.ok. The job's tier-2 runs wait for these markers.
Fingerprint, for the record only: cell names sorted, gene names sorted (sha256 of each list), the cell and gene counts,
and the sum and sum of squares of X; compared with tier2_laptop_fingerprints.json (the workstation's copies, which the
protocol does not use, so a difference is recorded, not acted on). Record: out/data/tier2_build.json.
"""
import argparse
import gzip
import hashlib
import json
import os
import sys
import tempfile

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
LAPTOP_DD = '/home/zeyufu/Desktop/data/datasets/DevelopmentDatasets'
# protocol, section 14 (tier 2): annotation column, start states, end states; checked against PROTOCOL.md (--dry-run)
PROTOCOL = {
    'setty': ('clusters', ['HSC_1', 'HSC_2'], ['Ery_2', 'Mono_2', 'DCs', 'CLP', 'Mega']),
    'pancreas': ('clusters', ['Ngn3 low EP'], ['Alpha', 'Beta', 'Delta', 'Epsilon']),
    'dentate': ('ClusterName', ['RadialGlia', 'RadialGlia2', 'nIPC'], ['Granule', 'ImmAstro', 'OPC']),
    'lung': ('clusters', ['AT2', 'Club'], ['AT1', 'Ciliated', 'Goblet']),
    'hemato': ('Cell type', ['HSC'], ['Ery D', 'GFP+ MkP', 'Tom+ MkP', 'GMP/Neut progenitor B', 'Lymphoid C',
                                      'DC progenitor']),
}
IDS = {'setty': 'T1', 'pancreas': 'T2', 'dentate': 'T3', 'lung': 'T4', 'hemato': 'T5'}
LAPTOP_FILE = {'setty': 'setty.h5ad', 'pancreas': 'endo.h5ad', 'dentate': 'dentate.h5ad', 'lung': 'lung.h5ad',
               'hemato': 'hemato.h5ad'}
PUBLIC = {'setty': ['setty.h5ad'], 'pancreas': ['public/endocrinogenesis_day15.5.h5ad'],
          'lung': ['public/lung_regeneration_after_bleo.h5ad'], 'dentate': ['public/DentateGyrus.loom'],
          'hemato': ['public/GSE255019_barcodes.tsv.gz', 'public/GSE255019_features.tsv.gz',
                     'public/GSE255019_matrix.mtx.gz', 'public/GSE255019_meta_aging_final_annotation.csv.gz']}
DENTATE_CELLS = 18213
HDF5_MAGIC = b'\x89HDF\r\n\x1a\n'


def sha256_file(p):
    h = hashlib.sha256()
    with open(p, 'rb') as fh:
        for b in iter(lambda: fh.read(1 << 20), b''):
            h.update(b)
    return h.hexdigest()


def _names(g):
    """An h5ad obs/var index as a list of str (anndata >= 0.7 groups, or the older compound dataset)."""
    import h5py
    if isinstance(g, h5py.Dataset):                     # anndata < 0.7: a compound array with an 'index' field
        v = g['index'] if 'index' in g.dtype.names else g[g.dtype.names[0]]
    else:
        d = g[g.attrs.get('_index', '_index')]
        v = d[:] if isinstance(d, h5py.Dataset) else d['categories'][:][d['codes'][:]]
    return [x.decode() if isinstance(x, bytes) else str(x) for x in v]


def _column(g, col):
    import h5py
    if isinstance(g, h5py.Dataset):
        if col not in g.dtype.names:
            return None
        v = g[col]
    else:
        if col not in g:
            return None
        d = g[col]
        if isinstance(d, h5py.Group):                    # categorical (anndata >= 0.8)
            cats = [x.decode() if isinstance(x, bytes) else str(x) for x in d['categories'][:]]
            return [cats[c] if c >= 0 else '' for c in d['codes'][:]]
        v = d[:]
        cats = g.get('__categories', {}).get(col) if '__categories' in g else None
        if cats is not None:                             # categorical (anndata 0.7)
            cn = [x.decode() if isinstance(x, bytes) else str(x) for x in cats[:]]
            return [cn[c] if c >= 0 else '' for c in v]
    return [x.decode() if isinstance(x, bytes) else str(x) for x in v]


def fingerprint(path, name):
    """Sorted cell and gene names (sha256 of each, newline-joined), counts, sum and sum of squares of X, and the cell
    counts of the protocol's states. Streams X from the file (dense or sparse), so the workstation's large copies are
    never loaded whole."""
    import h5py
    col, starts, ends = PROTOCOL[name]
    with h5py.File(path, 'r') as h:
        cells, genes = _names(h['obs']), _names(h['var'])
        X = h['X']
        s = ss = 0.0
        data = X['data'] if isinstance(X, h5py.Group) else X
        step = 1 << 22 if data.ndim == 1 else max(1, (1 << 22) // max(1, data.shape[1]))
        for i in range(0, data.shape[0], step):
            blk = np.asarray(data[i:i + step], dtype=np.float64)
            s += float(blk.sum())
            ss += float(np.square(blk).sum())
        ann = _column(h['obs'], col)
    states = {}
    if ann is not None:
        u, c = np.unique(np.asarray(ann, dtype=object).astype(str), return_counts=True)
        cnt = dict(zip(u.tolist(), c.tolist()))
        states = {st: int(cnt.get(st, 0)) for st in starts + ends}
    sh = lambda xs: hashlib.sha256('\n'.join(sorted(xs)).encode()).hexdigest()
    return dict(n_cells=len(cells), n_genes=len(genes), cells_sha256=sh(cells), genes_sha256=sh(genes),
                x_sum=s, x_sumsq=ss, annotation_column=col, annotation_present=ann is not None, state_cells=states)


# ---- builders -------------------------------------------------------------------------------------------------------
def build_h5ad(src, out, sources):
    import anndata as ad
    a = ad.read_h5ad(src)
    a.uns['box_source'] = json.dumps(sources)
    a.write_h5ad(out)


def build_loom(src, out, sources, expect_cells=None):
    """A velocyto loom (genes x cells, dense chunked layers) to AnnData (cells x genes, CSR float32), read in blocks."""
    import anndata as ad
    import h5py
    import pandas as pd
    import scipy.sparse as sp
    with open(src, 'rb') as fh:
        head = fh.read(8)
    if head != HDF5_MAGIC:
        raise ValueError(f'not an HDF5 loom: {os.path.getsize(src)} bytes beginning {head!r}')
    with h5py.File(src, 'r') as h:
        dec = lambda v: [x.decode() if isinstance(x, bytes) else str(x) for x in v]
        n_genes, n_cells = h['matrix'].shape
        if expect_cells is not None and n_cells != expect_cells:
            raise ValueError(f'{n_cells} cells, not the {expect_cells} the protocol names')

        def csr(ds):
            blocks = []
            for j in range(0, n_cells, 2048):
                blocks.append(sp.csr_matrix(np.asarray(ds[:, j:j + 2048], dtype=np.float32).T))
            return sp.vstack(blocks).tocsr()
        X = csr(h['matrix'])
        layers = {k: csr(h['layers'][k]) for k in (h['layers'].keys() if 'layers' in h else [])}
        ca = {k: dec(h['col_attrs'][k][:]) if h['col_attrs'][k].dtype.kind in 'SOU' else h['col_attrs'][k][:]
              for k in h['col_attrs'].keys() if h['col_attrs'][k].ndim == 1}
        ra = {k: dec(h['row_attrs'][k][:]) if h['row_attrs'][k].dtype.kind in 'SOU' else h['row_attrs'][k][:]
              for k in h['row_attrs'].keys() if h['row_attrs'][k].ndim == 1}
    obs = pd.DataFrame(ca)
    obs.index = pd.Index(ca.get('CellID', [str(i) for i in range(n_cells)]), name=None).astype(str)
    var = pd.DataFrame(ra)
    var.index = pd.Index(ra.get('Gene', [str(i) for i in range(n_genes)]), name=None).astype(str)
    a = ad.AnnData(X=X, obs=obs, var=var, layers=layers)
    a.uns['box_source'] = json.dumps(sources)
    a.write_h5ad(out)


def build_mtx(paths, out, sources):
    """10x-style files with a GEO prefix: counts (features x barcodes), cells limited to the annotation table's."""
    import anndata as ad
    import pandas as pd
    import scipy.io
    import scipy.sparse as sp
    bc = pd.read_csv(paths['barcodes'], header=None, sep='\t')[0].astype(str).to_numpy()
    ft = pd.read_csv(paths['features'], header=None, sep='\t')
    with gzip.open(paths['matrix'], 'rb') as fh:
        M = sp.csr_matrix(scipy.io.mmread(fh)).astype(np.float32)
    if M.shape == (len(ft), len(bc)):
        M = M.T.tocsr()
    elif M.shape != (len(bc), len(ft)):
        raise ValueError(f'matrix {M.shape} matches neither {len(bc)} barcodes nor {len(ft)} features')
    keep_g = np.ones(len(ft), bool)
    if ft.shape[1] >= 3:
        keep_g = ft[2].astype(str).to_numpy() == 'Gene Expression'
    ann = pd.read_csv(paths['annotation'], index_col=0)
    ann.index = ann.index.astype(str)
    pos = pd.Series(np.arange(len(bc)), index=bc)
    if not pos.index.is_unique:
        raise ValueError('duplicate barcodes')
    hit = ann.index.isin(pos.index)
    if hit.mean() < 0.9:
        raise ValueError(f'only {int(hit.sum())} of {len(ann)} annotated cells match a barcode exactly')
    ann = ann[hit]
    X = M[pos[ann.index].to_numpy()][:, keep_g]
    genes = ft[1].astype(str).to_numpy()[keep_g] if ft.shape[1] >= 2 else ft[0].astype(str).to_numpy()[keep_g]
    var = pd.DataFrame({'gene_ids': ft[0].astype(str).to_numpy()[keep_g]}, index=pd.Index(genes).astype(str))
    a = ad.AnnData(X=X, obs=ann, var=var)
    a.uns['box_source'] = json.dumps(sources)
    a.uns['box_cells_unmatched'] = int((~hit).sum())
    a.write_h5ad(out)


def check(path, name):
    fp = fingerprint(path, name)
    col, starts, ends = PROTOCOL[name]
    missing = [s for s in starts + ends if fp['state_cells'].get(s, 0) == 0]
    if not fp['annotation_present']:
        return fp, f'no annotation column "{col}" (protocol, section 14)'
    if missing:
        return fp, f'states named in section 14 without a cell: {", ".join(missing)}'
    return fp, None


def compare(fp, lap):
    if not lap:
        return None
    return {k: (fp[k] == lap[k]) if not isinstance(fp[k], float) else abs(fp[k] - lap[k]) <= 1e-9 * max(1.0, abs(lap[k]))
            for k in ('n_cells', 'n_genes', 'cells_sha256', 'genes_sha256', 'x_sum', 'x_sumsq')}


def build_all(box, names=None):
    dd = os.path.join(box, 'data', 'DevelopmentDatasets')
    out_dir = os.path.join(box, 'out', 'data')
    os.makedirs(os.path.join(dd, 'built'), exist_ok=True)
    os.makedirs(out_dir, exist_ok=True)
    lap = json.load(open(os.path.join(HERE, 'tier2_laptop_fingerprints.json'))) \
        if os.path.exists(os.path.join(HERE, 'tier2_laptop_fingerprints.json')) else {}
    rec = {}
    for name in names or PROTOCOL:
        k = IDS[name]
        for m in ('ok', 'failed'):
            if os.path.exists(os.path.join(out_dir, f'{k}.{m}')):
                os.remove(os.path.join(out_dir, f'{k}.{m}'))
        srcs = [os.path.join(dd, p) for p in PUBLIC[name]]
        r = dict(id=k, sources=[dict(file=os.path.relpath(p, dd), bytes=os.path.getsize(p) if os.path.exists(p) else None,
                                     sha256=sha256_file(p) if os.path.exists(p) else None) for p in srcs])
        try:
            missing = [p for p in srcs if not os.path.exists(p)]
            if missing:
                raise ValueError('record not fetched: ' + ', '.join(os.path.basename(p) for p in missing))
            out = os.path.join(dd, 'built', f'{name}.h5ad') if name != 'setty' else srcs[0]
            if name in ('pancreas', 'lung'):
                build_h5ad(srcs[0], out, r['sources'])
            elif name == 'dentate':
                build_loom(srcs[0], out, r['sources'], expect_cells=DENTATE_CELLS)
            elif name == 'hemato':
                build_mtx(dict(zip(('barcodes', 'features', 'matrix', 'annotation'), srcs)), out, r['sources'])
            fp, why = check(out, name)
            r.update(built=os.path.relpath(out, box), fingerprint=fp, laptop_copy_equal=compare(fp, lap.get(name)))
            if why:
                raise ValueError(why)
            r['status'] = 'ok'
            with open(os.path.join(out_dir, f'{k}.ok'), 'w') as fh:
                fh.write(r['built'] + '\n')
        except Exception as e:                           # recorded, never raised: one dataset never stops the others
            r.update(status='left out', reason=f'{type(e).__name__}: {e}')
            with open(os.path.join(out_dir, f'{k}.failed'), 'w') as fh:
                fh.write(f'{name} left out: {r["reason"]}\n')
        rec[name] = r
        print(f"{k} {name}: {r['status']}{' (' + r.get('reason', '') + ')' if r['status'] != 'ok' else ''}", flush=True)
    with open(os.path.join(out_dir, 'tier2_build.json'), 'w') as fh:
        json.dump(rec, fh, indent=1)
    return rec


# ---- the laptop's side ----------------------------------------------------------------------------------------------
def laptop_fingerprints():
    out = {}
    for name, f in LAPTOP_FILE.items():
        p = os.path.join(LAPTOP_DD, f)
        out[name] = dict(file=f, bytes=os.path.getsize(p), **fingerprint(p, name))
        print(name, out[name]['n_cells'], out[name]['n_genes'], 'states ok' if all(out[name]['state_cells'].values()) else
              'MISSING STATES', flush=True)
    out['_note'] = ('fingerprints of the workstation copies in ' + LAPTOP_DD + ' (2026-11-25), for comparison only: the '
                    'protocol builds tier 2 from the public records on the matrix machine')
    with open(os.path.join(HERE, 'tier2_laptop_fingerprints.json'), 'w') as fh:
        json.dump(out, fh, indent=1)
    print('wrote benchmark/box/tier2_laptop_fingerprints.json')


def protocol_table_matches():
    """The PROTOCOL dict above against PROTOCOL.md's section-14 tier-2 table."""
    p = os.path.join(ROOT, 'notes', 'benchmark', 'PROTOCOL.md')
    rows = {}
    for line in open(p):
        cells = [c.strip() for c in line.strip().strip('|').split('|')]
        if len(cells) == 4 and cells[0].strip('`') in PROTOCOL:
            rows[cells[0].strip('`')] = (cells[1], [s.strip() for s in cells[2].split(',')], [s.strip() for s in cells[3].split(',')])
    bad = {k: (rows.get(k), v) for k, v in PROTOCOL.items() if rows.get(k) != v}
    return bad


def dry_run():
    bad = protocol_table_matches()
    print('protocol section 14 table:', 'matches the builder' if not bad else f'DIFFERS: {bad}')
    import anndata as ad
    import h5py
    import pandas as pd
    import scipy.io
    import scipy.sparse as sp
    rng = np.random.default_rng(0)
    with tempfile.TemporaryDirectory() as t:
        box = os.path.join(t, 'box'); dd = os.path.join(box, 'data', 'DevelopmentDatasets')
        os.makedirs(os.path.join(dd, 'public'))
        def obs_with(name, n):
            col, st, en = PROTOCOL[name]
            labs = (st + en + ['other']) * (n // (len(st) + len(en) + 1) + 1)
            return pd.DataFrame({col: labs[:n]}, index=[f'{name}_c{i}' for i in range(n)])
        for name, f in (('setty', 'setty.h5ad'), ('pancreas', 'public/endocrinogenesis_day15.5.h5ad'),
                        ('lung', 'public/lung_regeneration_after_bleo.h5ad')):
            ad.AnnData(X=sp.random(60, 30, 0.2, format='csr', dtype=np.float32, random_state=1), obs=obs_with(name, 60),
                       var=pd.DataFrame(index=[f'g{i}' for i in range(30)])).write_h5ad(os.path.join(dd, f))
        n = DENTATE_CELLS
        with h5py.File(os.path.join(dd, 'public', 'DentateGyrus.loom'), 'w') as h:   # an 18,213-cell loom, 20 genes
            h.create_dataset('matrix', data=rng.integers(0, 3, (20, n)).astype(np.float32), chunks=(20, 1024))
            h.create_group('layers').create_dataset('spliced', data=rng.integers(0, 3, (20, n)).astype(np.uint16))
            ca = h.create_group('col_attrs'); ra = h.create_group('row_attrs')
            ca['CellID'] = np.array([f'c{i}x'.encode() for i in range(n)])
            ca['ClusterName'] = np.array([x.encode() for x in obs_with('dentate', n)['ClusterName']])
            ra['Gene'] = np.array([f'G{i}'.encode() for i in range(20)])
        bcs = [f'A1_BC{i}-1' for i in range(50)]
        pd.Series(bcs).to_csv(os.path.join(dd, 'public', 'GSE255019_barcodes.tsv.gz'), index=False, header=False)
        pd.DataFrame({0: [f'ENSG{i}' for i in range(12)], 1: [f'Gene{i}' for i in range(12)],
                      2: ['Gene Expression'] * 10 + ['Antibody Capture'] * 2}).to_csv(
            os.path.join(dd, 'public', 'GSE255019_features.tsv.gz'), index=False, header=False, sep='\t')
        with gzip.open(os.path.join(dd, 'public', 'GSE255019_matrix.mtx.gz'), 'wb') as fh:
            scipy.io.mmwrite(fh, sp.coo_matrix(rng.integers(0, 4, (12, 50))))
        a = obs_with('hemato', 45); a.index = bcs[:45]
        a.to_csv(os.path.join(dd, 'public', 'GSE255019_meta_aging_final_annotation.csv.gz'))
        rec = build_all(box)
        ok = all(r['status'] == 'ok' for r in rec.values())
        h = rec['hemato']['fingerprint']
        print('synthetic records:', 'every builder ran and every check passed' if ok else 'FAILED',
              f"(hemato: {h['n_cells']} annotated cells of 50 barcodes, {h['n_genes']} gene-expression features)")
        with open(os.path.join(dd, 'public', 'DentateGyrus.loom'), 'wb') as fh:      # the proxy's HTML page instead
            fh.write(b'<html><body>moved</body></html>')
        r = build_all(box, ['dentate'])['dentate']
        print('an HTML page instead of the loom:', r['status'], '-', r.get('reason'))
        return 0 if ok and r['status'] == 'left out' and not bad else 1


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--box', default='/root/bench')
    ap.add_argument('--only')
    ap.add_argument('--laptop-fingerprints', action='store_true')
    ap.add_argument('--dry-run', action='store_true')
    a = ap.parse_args()
    if a.laptop_fingerprints:
        return laptop_fingerprints()
    if a.dry_run:
        return dry_run()
    rec = build_all(a.box, a.only.split(',') if a.only else None)
    return 0 if all(r['status'] == 'ok' for r in rec.values()) else 1


if __name__ == '__main__':
    sys.exit(main())
