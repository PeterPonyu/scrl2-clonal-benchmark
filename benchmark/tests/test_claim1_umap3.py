"""Claim 1's input on the 3-D UMAP (benchmark/sims/layout.py, space 'umap3'; benchmark/sims/claim1_inputs.py): its
coordinates come from the same call and seed that benchmark/stageb/data/prepare.py uses on real data (section 3.6:
three components, minimum distance 0.5, seed 0), on a development member (LineageSim seed 0's base member at
beta = 0.40, read only; the input is written to a scratch folder). The coordinates every tool reads (pca50.npy) are the
input's 3-D UMAP, equal to the member's own 3-D UMAP and to an independent scanpy call with prepare.py's arguments on
the member's principal components; the neighbour graph and the pseudotime are recomputed on them.

Run it in an 8-core slot, as the member was built (section 8.3: inputs built on fewer cores have other principal
components, and so another UMAP):
Usage  bash benchmark/stageb/slot.sh --cap 4 -- env/matrix/bin/python -I -W ignore benchmark/tests/test_claim1_umap3.py
"""
import json
import os
import re
import sys
import tempfile

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'benchmark', 'sims'))
import claim1_inputs as C  # noqa: E402
import layout as L  # noqa: E402

MEMBER = os.path.join(ROOT, 'results', 'benchmark', 'sims', 'lineagesim', 'ls_r0_base_b040')


def test_umap3_input():
    import anndata as ad
    import scanpy as sc
    # prepare.py's own call on real data: three components, minimum distance 0.5, its UMAP seed 0 by default
    src = open(os.path.join(ROOT, 'benchmark', 'stageb', 'data', 'prepare.py')).read()
    assert re.search(r"sc\.tl\.umap\(a, n_components=3, min_dist=0\.5, random_state=umap_seed\)", src)
    assert "umap_seed = int(useed) if useed else 0" in src
    man, obs, X = C.load(MEMBER)
    kind = 'counts' if man.get('expression_kind') == 'counts' else 'sim'
    with tempfile.TemporaryDirectory() as tmp:
        out = os.path.join(tmp, 'umap3')
        L.write_inputs(out, X, obs.copy(), list(man['ends']), dict(full_cell=np.arange(len(obs))),
                       dict(state_space='umap3'), umap=True, kind=kind, space='umap3')
        coords = np.load(os.path.join(out, 'pca50.npy'))
        u3 = np.load(os.path.join(out, 'umap3d.npy'))
        assert coords.shape == (len(obs), 3)
        assert np.array_equal(coords, u3), 'the coordinates are the input\'s 3-D UMAP'
        assert np.array_equal(u3, np.load(os.path.join(MEMBER, 'umap3d.npy'))), 'the member\'s own 3-D UMAP'
        # an independent call with prepare.py's arguments on the member's principal components
        pcs = np.load(os.path.join(MEMBER, 'pca50.npy')).astype(np.float32)
        b = ad.AnnData(np.zeros((len(pcs), 1), np.float32))
        b.obsm['X_pca'] = pcs
        sc.pp.neighbors(b, n_neighbors=15, n_pcs=pcs.shape[1], use_rep='X_pca', random_state=0)
        sc.tl.umap(b, n_components=3, min_dist=0.5, random_state=0)
        assert np.allclose(np.asarray(b.obsm['X_umap'], np.float32), coords, atol=1e-5), 'prepare.py\'s call'
        # what rests on the coordinates is recomputed on them: the graph differs from the member's
        import scipy.sparse as sp
        G = sp.load_npz(os.path.join(out, 'knn15_distances.npz'))
        G0 = sp.load_npz(os.path.join(MEMBER, 'knn15_distances.npz'))
        assert abs(G - G0).max() > 0, 'the neighbour graph is recomputed on the 3-D UMAP'
        assert json.load(open(os.path.join(out, 'manifest.json')))['state_space'] == 'umap3'


if __name__ == '__main__':
    test_umap3_input()
    print('ok  the 3-D input\'s coordinates are prepare.py\'s call (3 components, minimum distance 0.5, seed 0)')
