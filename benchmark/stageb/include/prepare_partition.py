"""Stage B, include-tool check: one shared partition of the CellTag cells, for the tools that take clusters (Slingshot's
clusterLabels, FateID's partition, VIA's true_label, scRL's project_cluster).

Leiden at resolution 1 on the shared 15-NN graph with random_state 0, as the registered pipeline clustered CellTag to
find its start cluster (notes/PREREGISTRATION.md, section 1.3); written anew here, so nothing under benchmark/ imports
from analysis/. Then the start cells and the two end populations are labelled as such, because the start and the ends
are given to every entrant alike; the Leiden labels only group the other cells. The comparison with the registered
start cluster (results/matrix/celltag_start.json) is recorded, not required: gate 1b's shared graph mirrors the
registered pipeline but is not identical to it, and the shared start cells (the registered cluster less its end
cells) are used whatever Leiden gives. No clone label is read; no fate is computed.

Output: results/benchmark/stageb/include/inputs/partition.csv with columns cell, leiden, group
  group = 'start' (the shared start cells), 'Reprogrammed' or 'Failed' (the end cells), otherwise 'c<leiden>'.
Usage  env/matrix/bin/python -I benchmark/stageb/include/prepare_partition.py
"""
import csv
import json
import os

import anndata as ad
import numpy as np
import scanpy as sc

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..', '..'))
INP = os.path.join(ROOT, 'results', 'benchmark', 'gate1b', 'inputs', 'celltag')
OUT = os.path.join(ROOT, 'results', 'benchmark', 'stageb', 'include', 'inputs')
KEEP = ('cell', 'day', 'is_start', 'end')            # never 'clone'


def main():
    with open(os.path.join(INP, 'obs.csv'), newline='') as fh:
        rd = csv.reader(fh)
        head = next(rd)
        idx = [head.index(k) for k in KEEP]
        rows = [[r[i] for i in idx] for r in rd]
    cell = np.array([int(r[0]) for r in rows])
    assert np.array_equal(cell, np.arange(len(cell)))
    day = np.array([float(r[1]) for r in rows])
    start = np.array([r[2] == 'True' for r in rows])
    end = np.array([r[3] for r in rows], dtype=object)
    a = ad.read_h5ad(os.path.join(INP, 'celltag_gate1b.h5ad'))
    a = ad.AnnData(obs=a.obs[[]].copy(), obsp={'connectivities': a.obsp['connectivities'],
                                                'distances': a.obsp['distances']},
                   uns={'neighbors': {'connectivities_key': 'connectivities', 'distances_key': 'distances',
                                      'params': {'method': 'umap'}}})
    sc.tl.leiden(a, resolution=1.0, random_state=0, key_added='leiden')
    cl = a.obs['leiden'].astype(str).to_numpy()
    early = np.isin(day, [6, 9])
    share = {c: float(early[cl == c].mean()) for c in np.unique(cl)}
    top = max(share, key=share.get)
    with open(os.path.join(ROOT, 'results', 'matrix', 'celltag_start.json')) as fh:
        reg = json.load(fh)
    reg_cells = np.zeros(len(cell), bool)
    reg_cells[reg['cells']] = True
    check = dict(clusters=int(len(share)), registered_clusters=reg['clusters'], top_cluster=top,
                 top_cluster_cells=int((cl == top).sum()), registered_cluster_cells=reg['cluster_cells'],
                 start_cells_in_top_cluster=int((start & (cl == top)).sum()), start_cells=int(start.sum()),
                 registered_cells_equal_top_cluster=bool(np.array_equal(reg_cells, cl == top)))
    group = np.where(start, 'start', np.where(np.isin(end, ['Reprogrammed', 'Failed']), end, np.char.add('c', cl)))
    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, 'partition.csv'), 'w', newline='') as fh:
        w = csv.writer(fh)
        w.writerow(['cell', 'leiden', 'group'])
        w.writerows(zip(cell, cl, group))
    vals, counts = np.unique(group, return_counts=True)
    check['groups'] = {str(v): int(c) for v, c in zip(vals, counts)}
    check['start_and_end_overlap'] = int((start & np.isin(end, ['Reprogrammed', 'Failed'])).sum())
    check['versions'] = dict(scanpy=sc.__version__, anndata=ad.__version__)
    with open(os.path.join(OUT, 'partition_check.json'), 'w') as fh:
        json.dump(check, fh, indent=1)
    print(json.dumps(check, indent=1))


if __name__ == '__main__':
    main()
