"""Claim 1's inputs on a simulated dataset (notes/benchmark/PROTOCOL.md, sections 8.2 and 9.1, the simulations'
paragraph; "two UMAPs and three draws per seed"): the dataset on the 2-D UMAP and on the 3-D UMAP (all cells), and one
draw of 90% of its cells on the principal components, on the 2-D UMAP and on the 3-D UMAP, each with the shared
pipeline recomputed on the cells kept, as benchmark/stageb/data/prepare.py does for real data (benchmark/sims/layout.py,
write_inputs with space 'pca', 'umap2' or 'umap3'). The run on all cells on the principal components is the dataset
itself. L comes from the principal components and the 2-D UMAP; the 3-D UMAP's ratio is printed beside (section 9.1). A draw keeps round(0.9 n) cells drawn with numpy's default_rng(seed), as prepare.py's
keep:<fraction>:<seed>; each folder holds full_cell.npy, its cells' rows in the dataset.
Usage  env/matrix/bin/python -I benchmark/sims/claim1_inputs.py <dataset folder> <out folder> [--seed 0]
Writes <out folder>/<dataset>@umap2/, <dataset>@umap3/, <dataset>+keep_0.9_<seed>@pca/, <dataset>+keep_0.9_<seed>@umap2/
and <dataset>+keep_0.9_<seed>@umap3/.
"""
import csv
import json
import os
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import layout as L  # noqa: E402


def load(folder):
    import anndata as ad
    with open(os.path.join(folder, 'manifest.json')) as fh:
        man = json.load(fh)
    with open(os.path.join(folder, 'obs.csv'), newline='') as fh:
        obs = pd.DataFrame(list(csv.DictReader(fh)))
    a = ad.read_h5ad(os.path.join(folder, 'source.h5ad'))
    X = a.X.toarray() if hasattr(a.X, 'toarray') else np.asarray(a.X)
    obs = pd.DataFrame(dict(cell=np.arange(len(obs)), state=obs['state'].to_numpy(),
                            day=obs['day'].astype(int).to_numpy(), clone=obs['clone'].astype(int).to_numpy(),
                            is_start=obs['is_start'].isin(['True', 'true']).to_numpy(), end=obs['end'].to_numpy()))
    return man, obs, X


def build(folder, out, seed=0, frac=0.9):
    man, obs, X = load(folder)
    name = os.path.basename(os.path.normpath(folder))
    kind = 'counts' if man.get('expression_kind') == 'counts' else 'sim'
    n = len(obs)
    keep = np.sort(np.random.default_rng(seed).choice(n, int(round(frac * n)), replace=False))
    made = {}
    for tag, rows, space in ((f'{name}@umap2', np.arange(n), 'umap2'),
                             (f'{name}@umap3', np.arange(n), 'umap3'),
                             (f'{name}+keep_{frac}_{seed}@pca', keep, 'pca'),
                             (f'{name}+keep_{frac}_{seed}@umap2', keep, 'umap2'),
                             (f'{name}+keep_{frac}_{seed}@umap3', keep, 'umap3')):
        o = os.path.join(out, tag)
        if os.path.exists(os.path.join(o, 'manifest.json')):
            made[tag] = o
            continue
        sub = obs.iloc[rows].reset_index(drop=True)
        sub['cell'] = np.arange(len(sub))
        extra = dict(dataset=tag, generator=man.get('generator'), member=man.get('member'),
                     visibility=man.get('visibility'), seed=man.get('seed'), state_space=space,
                     perturbation=(f'keep:{frac}:{seed}' if len(rows) < n else 'full'), parent=name,
                     expression_kind=kind)
        L.write_inputs(o, X[rows], sub, list(man['ends']), dict(full_cell=rows), extra, umap=True, kind=kind,
                       space=space)
        np.save(os.path.join(o, 'full_cell.npy'), rows)
        made[tag] = o
    return made


if __name__ == '__main__':
    a = sys.argv[1:]
    s = int(a[a.index('--seed') + 1]) if '--seed' in a else 0
    for t, o in build(a[0], a[1], seed=s).items():
        print(t, o)
