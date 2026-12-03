"""Section 6.4's check on real depletions (benchmark/confirm/transfer_check.py) on synthetic inputs in a temporary
folder, and on the culture's depletions (discovery data): the premise holds where every scored cell is kept with the
snapshot's counts over every gene the snapshot's components read and the same source; a scored cell dropped, a count
changed on a shared gene, or another source each fail it; a snapshot gene the depleted input does not store leaves it not
shown (finding F5), and a gene of the input's own beyond the snapshot's is not compared; where each input is
brought to its own total (deviation 2's fifth case, the in vivo experiment), the scored cells are compared up to the two
totals, and a change beyond float32's rounding still fails."""
import json
import os
import sys
import tempfile

import numpy as np
import pandas as pd
import scipy.sparse as sp

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'benchmark', 'confirm'))
sys.path.insert(0, os.path.join(ROOT, 'benchmark'))
import transfer_check as TR  # noqa: E402


def write(folder, full, X, genes, src='file.h5ad', **man):
    os.makedirs(folder)
    pd.DataFrame(dict(cell=np.arange(len(full)), full_cell=full, end='')).to_csv(os.path.join(folder, 'obs.csv'),
                                                                                index=False)
    sp.save_npz(os.path.join(folder, 'X_hvg_stored.npz'), sp.csr_matrix(X))
    with open(os.path.join(folder, 'genes_hvg.txt'), 'w') as fh:
        fh.write('\n'.join(genes) + '\n')
    with open(os.path.join(folder, 'manifest.json'), 'w') as fh:
        json.dump(dict(source=src, **man), fh)


def test_the_premise_and_its_failures():
    rng = np.random.default_rng(0)
    n, g = 40, 12
    X = rng.poisson(2.0, (n, g)).astype(float)
    G = [f'g{i}' for i in range(g)]
    rows = np.arange(10)                                  # the scored cells
    keep = np.r_[np.arange(10), np.arange(10, n)[rng.random(n - 10) < 0.5]]
    order = [0, 1, 2, 3, 4, 5, 6, 7, 8, 13, 14, 15]          # the input's own genes: three not the snapshot's, in its order
    G2 = [f'g{i}' if i < g else f'x{i}' for i in order]
    Xfull = np.hstack([X, rng.poisson(2.0, (n, 4)).astype(float)])
    with tempfile.TemporaryDirectory() as tmp:
        snap = os.path.join(tmp, 'snap')
        write(snap, np.arange(n), X, G)
        root = os.path.join(tmp, 'pert')

        def cols(k):
            return [order[j] if order[j] < g else g + (order[j] - 13) for j in range(len(order))]
        good = Xfull[keep][:, cols(0)]
        write(os.path.join(root, 'deplete_E_0.5_0@pca'), keep, good, G2)
        r = TR.check(snap, root, rows)
        # finding F5 as amended (2026-11-29): the input's own choice of genes is no part of the premise; three of the
        # snapshot's genes not stored there are a fact, printed with the sentence; the nine compared all equal and
        # every scored cell non-zero among them: holds
        x = r['inputs'][0]
        assert r['all_hold'] and x['genes']['compared'] == 9 and x['max_abs_difference'] == 0
        assert x['premise'] == 'holds' and x['genes']['snapshot_genes_not_on_the_input'] == 3
        assert "source's row of the same cell" in x['genes']['note'] and x['scored_cells_without_a_non_zero_compared_value'] == 0
        assert 'not recomputed' in x['checked'] and r['checked'] == x['checked'] and r['not_shown'] == []
        # every snapshot gene stored (and genes of the input's own beside them): the premise holds
        G3 = G + ['x13', 'x14']
        full_good = Xfull[keep][:, list(range(g)) + [g, g + 1]]
        write(os.path.join(root, 'deplete_E_0.5_3@pca'), keep, full_good, G3)
        r = {x['input']: x for x in TR.check(snap, root, rows)['inputs']}
        assert r['deplete_E_0.5_3@pca']['premise'] == 'holds' and r['deplete_E_0.5_3@pca']['response_0_by_construction']
        assert r['deplete_E_0.5_3@pca']['genes']['snapshot_genes_not_on_the_input'] == 0
        bad = good.copy()
        bad[3, 2] += 1                                     # a scored cell's count changed on a shared gene
        write(os.path.join(root, 'deplete_E_0.5_1@pca'), keep, bad, G2)
        dropped = keep[keep != 4]                          # a scored cell not kept
        write(os.path.join(root, 'branch_E_0.5_0@pca'), dropped, Xfull[dropped][:, cols(0)], G2)
        write(os.path.join(root, 'branch_E_0.5_1@pca'), keep, good, G2, src='other.h5ad')
        bad2 = full_good.copy()
        bad2[3, g] += 1                                    # on a gene the snapshot does not store: not compared
        write(os.path.join(root, 'deplete_E_0.5_2@pca'), keep, bad2, G3)
        r = {x['input']: x for x in TR.check(snap, root, rows)['inputs']}
        assert r['deplete_E_0.5_0@pca']['premise'] == 'holds' and r['deplete_E_0.5_2@pca']['response_0_by_construction']
        assert r['deplete_E_0.5_1@pca']['why_not'] == 'the scored cells\' counts differ'
        assert r['deplete_E_0.5_1@pca']['premise'] == 'fails'
        assert r['branch_E_0.5_0@pca']['premise'] == 'fails' and r['branch_E_0.5_1@pca']['premise'] == 'fails'
        # a single shared gene, zero on some scored cells: their scale is not pinned there: not shown, with their number
        one = Xfull[keep][:, [0]].copy()
        one[[1, 2], 0] = 0
        Xs1 = X.copy()
        Xs1[[1, 2], 0] = 0
        write(os.path.join(tmp, 'snap1'), np.arange(n), Xs1, G)
        write(os.path.join(root, 'deplete_E_0.5_4@pca'), keep, one, ['g0'])
        write(os.path.join(root, 'deplete_E_0.5_5@pca'), keep, Xfull[keep][:, [g]], ['x13'])      # no gene shared
        r1 = {x['input']: x for x in TR.check(os.path.join(tmp, 'snap1'), root, rows,
                                               tags=['deplete_E_0.5_4@pca', 'deplete_E_0.5_5@pca'])['inputs']}
        a = r1['deplete_E_0.5_4@pca']
        assert a['premise'] == 'not shown' and a['scored_cells_without_a_non_zero_compared_value'] == 2
        assert a['why_not'].startswith('premise not shown: 2 scored cells without a non-zero value')
        b = r1['deplete_E_0.5_5@pca']
        assert b['premise'] == 'not shown' and b['why_not'] == 'premise not shown: no gene shared'
        assert r['branch_E_0.5_0@pca']['why_not'] == 'scored cells not kept' and r['branch_E_0.5_0@pca']['scored_cells_not_kept'] == 1
        assert r['branch_E_0.5_1@pca']['why_not'] == 'another source'


def test_the_cultures_depletions():
    import truth as T
    t = T.load('larry', 2)
    r = TR.check(os.path.join(ROOT, 'results', 'benchmark', 'stageb', 'perturbed', 'larry', 'full@pca'),
                 os.path.join(ROOT, 'results', 'benchmark', 'stageb', 'perturbed', 'larry'), t['rows'])
    # finding F5 as amended: each depleted input stores its own 2,000 variable genes, 125 to 150 of the snapshot's not
    # among them (a fact, printed); every compared value equal and every scored cell non-zero among them: all hold
    assert r['all_hold'] and len(r['inputs']) == 7 and r['not_shown'] == [] and r['fail'] == []
    assert all(x['genes']['compared'] > 1800 and x['scored_cells'] == len(t['rows']) for x in r['inputs'])
    assert sorted(x['genes']['snapshot_genes_not_on_the_input'] for x in r['inputs']) == [125, 125, 125, 128, 131,
                                                                                          146, 150]
    assert all(x['max_abs_difference'] == 0 and x['scored_cells_without_a_non_zero_compared_value'] == 0
               for x in r['inputs'])


def test_each_input_at_its_own_total():
    """The in vivo experiment's handing on (deviation 2's fifth case): the snapshot's cells at the median total over
    them, a depleted input's at the median over its own; the scored cells are then the snapshot's scaled by the ratio of
    the two totals (perturb.py's expression_target_total against the snapshot's storage.target_total)."""
    rng = np.random.default_rng(3)
    n, g = 60, 10
    base = rng.gamma(2.0, 1.0, (n, g)) * (rng.random((n, g)) < 0.6)
    tot = base.sum(1, keepdims=True)
    tot[tot == 0] = 1
    G = [f'g{i}' for i in range(g)]
    rows = np.arange(12)
    keep = np.r_[np.arange(12), np.arange(12, n)[rng.random(n - 12) < 0.5]]
    ts, tp = 2363.854, 2363.862                          # the reader's synthetic C1-like case: a scale of 1.0000033
    with tempfile.TemporaryDirectory() as tmp:
        snap = os.path.join(tmp, 'snap')
        write(snap, np.arange(n), (base / tot * ts).astype(np.float32), G, storage=dict(target_total=ts))
        root = os.path.join(tmp, 'pert')
        scaled = (base[keep] / tot[keep] * tp).astype(np.float32)
        write(os.path.join(root, 'deplete_E_0.5_0@pca'), keep, scaled, G, expression_target_total=tp,
              storage=dict(target_total=ts))
        changed = scaled.copy()
        changed[2, int(np.flatnonzero(changed[2])[0])] *= 1.001     # a scored cell changed beyond the totals' scale
        write(os.path.join(root, 'deplete_E_0.5_1@pca'), keep, changed, G, expression_target_total=tp,
              storage=dict(target_total=ts))
        r = {x['input']: x for x in TR.check(snap, root, rows)['inputs']}
        a = r['deplete_E_0.5_0@pca']
        assert a['response_0_by_construction'] and a['compared'] == "up to each input's total"
        assert np.isclose(a['scale'], tp / ts) and a['max_relative_difference_up_to_the_totals'] <= TR.REL
        assert a['max_abs_difference'] > 0                 # as stored they differ: an exact comparison would fail
        b = r['deplete_E_0.5_1@pca']
        assert not b['response_0_by_construction'] and b['why_not'] == "the scored cells' counts differ"
        # an input without its own total recorded is compared as stored: the scaled cells then differ
        write(os.path.join(root, 'deplete_E_0.5_2@pca'), keep, scaled, G)
        c = TR.check(snap, root, rows, ['deplete_E_0.5_2@pca'])['inputs'][0]
        assert c['compared'] == 'as stored' and not c['response_0_by_construction']

