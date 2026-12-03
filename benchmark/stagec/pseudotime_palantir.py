"""A stability source, the pseudotime used (plan, section 6): Palantir's pseudotime in place of the diffusion pseudotime,
for the entrant that reads a pseudotime (CellRank's pseudotime kernel). CellRank's Getting Started computes its
pseudotime this way (notes/benchmark/NATIVE_STEPS.md).

Reads an input folder in the shared layout and writes a copy of it (hard links for the unchanged files) whose dpt.npy
holds Palantir's pseudotime from the same root, computed as Palantir's documented path does on the shared principal
components, every argument at its default (run_diffusion_maps, determine_multiscale_space, run_palantir with the
root as its early cell; 1,200 waypoints, seed 20). The manifest records the change.
Usage  env/bench-main/bin/python -I benchmark/stagec/pseudotime_palantir.py <input folder> <output folder>
"""
import json
import os
import shutil
import sys

import anndata as ad
import numpy as np
import palantir
import pandas as pd


def main(src, out):
    os.makedirs(out, exist_ok=True)
    obs = pd.read_csv(os.path.join(src, 'obs.csv'), keep_default_na=False)
    names = np.array([str(i) for i in range(len(obs))])
    is_root = obs['is_root'].astype(str).isin(['True', 'true']).to_numpy()
    root = names[is_root][0]
    a = ad.AnnData(obs=pd.DataFrame(index=names), obsm={'X_pca': np.load(os.path.join(src, 'pca50.npy'))})
    palantir.utils.run_diffusion_maps(a)
    palantir.utils.determine_multiscale_space(a)
    palantir.core.run_palantir(a, root)
    pt = a.obs['palantir_pseudotime'].to_numpy(float)
    assert np.isfinite(pt).all()
    for f in os.listdir(src):
        if f in ('dpt.npy', 'manifest.json') or not os.path.isfile(os.path.join(src, f)):
            continue
        dst = os.path.join(out, f)
        if not os.path.exists(dst):
            try:
                os.link(os.path.join(src, f), dst)
            except OSError:                       # another file system: a copy
                shutil.copy2(os.path.join(src, f), dst)
    np.save(os.path.join(out, 'dpt.npy'), pt)
    with open(os.path.join(src, 'manifest.json')) as fh:
        man = json.load(fh)
    man.update(perturbation=man.get('perturbation', 'full') + '; pseudotime: palantir',
               pseudotime="Palantir's pseudotime from the same root (defaults: 1,200 waypoints, seed 20), in place "
                          'of the diffusion pseudotime', palantir_version=palantir.__version__,
               pseudotime_spearman_with_dpt=float(pd.Series(pt).corr(pd.Series(np.load(os.path.join(src, 'dpt.npy'))),
                                                                     method='spearman')))
    with open(os.path.join(out, 'manifest.json'), 'w') as fh:
        json.dump(man, fh, indent=1)
    print(json.dumps({k: man[k] for k in ('perturbation', 'cells', 'pseudotime_spearman_with_dpt')}))


if __name__ == '__main__':
    main(sys.argv[1], sys.argv[2])
