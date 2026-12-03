"""How many of the registered matrix's scored LARRY clones are clones that CoSpar's preprocessed file merges across the
culture's separate experiments (plan, section 15, point 3). A count only: nothing is re-analysed.

1. In the original in vitro files (GEO GSM4185642), a clone whose cells come from both starting populations (separate
   cultures) is a barcode collision; there are 42.
2. CoSpar's file has the same 5,864 clone columns. The correspondence of columns is checked by comparing, clone by
   clone, the number of cells per day in the two files.
3. The registered scored clones (results/matrix/splits/larry_clones.json, 267 development + 268 held-out) are then
   looked up among the 42.

Usage  env/matrix/bin/python -I benchmark/checks/merged_clones_count.py
"""
import gzip
import json
import os

import anndata as ad
import numpy as np
import pandas as pd
import scipy.io
import scipy.sparse as sp

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))
GEO = '/home/zeyufu/Desktop/data/datasets/LineageTraced/weinreb2020_invitro_metadata_geo'
COSPAR = '/home/zeyufu/Desktop/data/datasets/LineageTraced/larry_invitro_cospar/LARRY_adata_preprocessed.h5ad'
OUT = os.path.join(ROOT, 'results', 'benchmark', 'checks', 'merged_clones_count.json')


def clone_of(C, n):
    C = sp.csr_matrix(C)
    if C.shape[0] != n:
        C = C.T.tocsr()
    per = np.diff(C.indptr)
    c = np.full(n, -1)
    c[per > 0] = np.asarray(C.argmax(1)).ravel()[per > 0]
    return c, C.shape[1]


def per_day_counts(clone, day, k):
    days = sorted(set(day[clone >= 0]))
    M = np.zeros((k, len(days)), int)
    for j, d in enumerate(days):
        np.add.at(M[:, j], clone[(clone >= 0) & (day == d)], 1)
    return M, days


def main():
    m = pd.read_csv(os.path.join(GEO, 'GSM4185642_stateFate_inVitro_metadata.txt.gz'), sep='\t')
    with gzip.open(os.path.join(GEO, 'GSM4185642_stateFate_inVitro_clone_matrix.mtx.gz'), 'rb') as fh:
        C0 = scipy.io.mmread(fh)
    c0, k0 = clone_of(C0, len(m))
    pop = m['Starting population'].astype(str).to_numpy()
    npop = pd.Series(pop[c0 >= 0]).groupby(c0[c0 >= 0]).nunique()
    merged = np.sort(npop.index[npop > 1].to_numpy())
    day0 = m['Time point'].to_numpy().astype(float).astype(int)
    M0, days0 = per_day_counts(c0, day0, k0)

    a = ad.read_h5ad(COSPAR, backed='r')
    c1, k1 = clone_of(a.obsm['X_clone'][:], a.n_obs)
    day1 = a.obs['time_info'].astype(str).str.extract(r'(\d+)')[0].astype(int).to_numpy()
    M1, days1 = per_day_counts(c1, day1, k1)
    assert k0 == k1 and days0 == days1, (k0, k1, days0, days1)
    same = (M0 == M1).all(1)
    close = (np.abs(M0 - M1).sum(1) <= 1)

    with open(os.path.join(ROOT, 'results', 'matrix', 'splits', 'larry_clones.json')) as fh:
        s = json.load(fh)
    dev = np.asarray(s['development'], int)
    held = np.asarray(s['heldout'], int)
    res = dict(clones=int(k0), merged_across_experiments=int(len(merged)), merged=merged.tolist(),
               columns_identical_counts_per_day=int(same.sum()), columns_within_one_cell=int(close.sum()),
               merged_with_identical_counts=int(same[merged].sum()),
               registered_development=int(len(dev)), registered_heldout=int(len(held)),
               merged_among_development=int(np.isin(dev, merged).sum()),
               merged_among_heldout=int(np.isin(held, merged).sum()),
               merged_development_ids=np.intersect1d(dev, merged).tolist(),
               merged_heldout_ids=np.intersect1d(held, merged).tolist())
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, 'w') as fh:
        json.dump(res, fh, indent=1)
    print(json.dumps({k: v for k, v in res.items() if k != 'merged'}, indent=1))


if __name__ == '__main__':
    main()
