"""The confirmation datasets' perturbed snapshots (benchmark/confirm/perturb.py), on synthetic data only:
- the draws: keep and deplete are prepare.py's own (the same cells for the same seed); the whole committed branch keeps
  every scored cell and every cell outside the branch, the fraction of the other branch cells, and coincides with the
  end cluster's draw where no cluster has the end's cells as its majority; tags quote an end's name for a file name;
- the expression: read once for the snapshot's cells and taken for a subset, it equals the loader's own reading of that
  subset (inputs.expression), in a file pair brought to one total (joined on common genes, two totals), in log1p values
  and in counts;
- the pipeline at its defaults is inputs.shared_pipeline exactly; on a UMAP the coordinates are that UMAP and the graph
  is recomputed; a root seed draws a start cell;
- the root (correction C4): root:k is never the default root, and is the generator's first draw that is not;
- the branch on a toy holding scored cells inside a branch's cluster, at a fraction other than 0.5, and a cluster in
  which the end's cells are exactly half (not a majority);
- the spec list (specs(): the counts of section 8.1, the three ends with the most cells, ties by name; a fate named with
  ':' or '@' stops it), and benchmark/staged/build_perturbed.sh in a scratch tree (the list it passes, the stop file);
- a whole run on a toy snapshot built the loader's way: the snapshot rebuilt equals its input, each perturbation is
  written with the snapshot's fates and its scored cells, the UMAP's seed reaches the coordinates, root:k's root is
  draw_root's, a second run builds nothing, a changed input (its coordinates, either graph) stops it (exit 3), a build
  that crashes leaves no folder taken for built (it is made in <tag>.part), and the stop file stops it.

Usage  env/matrix/bin/python -I -W ignore benchmark/tests/test_confirm_perturb.py
"""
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
import perturb as PB  # noqa: E402
import test_confirm_storage as TS  # noqa: E402

RNG = np.random.default_rng(1)


def toy_obs(n=400):
    end = np.array([''] * n, dtype=object)
    end[100:180] = 'E1'
    end[180:240] = 'Ery/Meg'
    scored = np.zeros(n, bool)
    scored[:40] = True
    leiden = np.array(['0'] * n, dtype=object)
    leiden[100:160] = '1'                         # E1's cells are the majority of cluster 1 and 2 ...
    leiden[160:180] = '2'
    leiden[300:320] = '1'                         # ... which also hold 20 + 10 cells without an end annotation
    leiden[320:330] = '2'
    leiden[180:240] = '3'                         # Ery/Meg: cluster 3 holds only its cells (no branch beyond them)
    leiden[240:250] = '0'
    obs = pd.DataFrame(dict(cell=np.arange(n), end=end, scored=scored, is_start=scored.copy(), day=0.0))
    return obs, leiden


def test_masks():
    sys.path.insert(0, os.path.join(ROOT, 'benchmark', 'stageb', 'data'))
    import prepare as PREP
    obs, leiden = toy_obs()
    for spec in ('keep:0.9:0', 'keep:0.5:3', 'deplete:E1:0.5:1'):
        assert np.array_equal(PB.mask_for(obs, leiden, spec.split(':'), {}), PREP.mask_for(obs, spec, None, {})), spec
    info = {}
    keep = PB.mask_for(obs, leiden, ['branch', 'E1', '0.5', '0'], info)
    branch = np.zeros(len(obs), bool)
    branch[100:180] = True
    branch[300:330] = True
    assert info['branch_clusters'] == ['1', '2'] and info['branch_cells'] == 110
    assert keep[~branch].all() and keep[obs['scored'].to_numpy()].all()
    assert keep[branch].sum() == 55 and 'coincides_with' not in info
    info = {}
    keep = PB.mask_for(obs, leiden, ['branch', 'Ery/Meg', '0.5', '2'], info)
    assert info['branch_clusters'] == ['3'] and info['branch_cells'] == 60
    obs2 = obs.copy()
    obs2.loc[np.arange(240, 250), 'end'] = ''
    leiden2 = leiden.copy()
    leiden2[180:240] = '0'                        # Ery/Meg now the majority of no cluster: the two forms coincide
    info = {}
    keep = PB.mask_for(obs2, leiden2, ['branch', 'Ery/Meg', '0.5', '2'], info)
    assert info['branch_clusters'] == [] and info['coincides_with'] == 'deplete:Ery/Meg:0.5:2'
    assert np.array_equal(keep, PREP.mask_for(obs2, 'deplete:Ery/Meg:0.5:2', None, {}))
    # tags
    assert PB.tag('keep:0.9:0@pca') == 'keep_0.9_0@pca' and PB.tag('keep:0.9:0') == 'keep_0.9_0@pca'
    assert PB.tag('full@umap2:1') == 'full@umap2_1' and PB.tag('full@umap2') == 'full@umap2'
    assert PB.tag('deplete:Ery/Meg:0.5:0@pca') == 'deplete_Ery%2FMeg_0.5_0@pca'
    assert PB.tag('branch:Granule  cells:0.5:1') == 'branch_Granule%20%20cells_0.5_1@pca'
    for bad in ('mix:0.5', 'keep:0.9', 'full@tsne', 'limit:12000:0'):       # mix:<fraction>:<seed> is built here now
        try:
            PB.parse(bad)
        except ValueError:
            continue
        raise AssertionError(bad)


def test_root():
    st = np.array([3, 7, 11])
    hits = [k for k in range(41) if int(np.random.default_rng(k).choice(st)) == 7]
    assert hits, 'no seed whose first draw is the default root: the test would not bite'
    for k in range(41):
        rng = np.random.default_rng(k)
        want = int(rng.choice(st))
        while want == 7:
            want = int(rng.choice(st))
        r = PB.draw_root(st, 7, k)
        assert r != 7 and r == want, (k, r, want)
    try:
        PB.draw_root(np.array([5]), 5, 1)
    except ValueError:
        pass
    else:
        raise AssertionError('a single start cell gave a root')


def test_branch_details():
    n = 300
    end = np.array([''] * n, dtype=object)
    end[100:160] = 'E1'
    end[230:240] = 'E1'
    scored = np.zeros(n, bool)
    scored[:20] = True
    scored[200:210] = True                       # scored cells inside a branch's cluster
    leiden = np.array(['0'] * n, dtype=object)
    leiden[100:160] = '1'
    leiden[200:220] = '1'                        # cluster 1: 60 E1 cells and 20 without an end (10 of them scored)
    leiden[230:250] = '4'                        # cluster 4: 10 E1 cells and 10 without an end: exactly half
    obs = pd.DataFrame(dict(cell=np.arange(n), end=end, scored=scored, is_start=False, day=0.0))
    info = {}
    keep = PB.mask_for(obs, leiden, ['branch', 'E1', '0.3', '5'], info)
    branch = (end == 'E1') | ((leiden == '1') & (end == ''))
    assert info['branch_clusters'] == ['1'] and info['branch_cells'] == int(branch.sum()) == 90
    assert keep[scored].all() and keep[~branch].all()
    assert keep[branch & ~scored].sum() == int(round(0.3 * (branch & ~scored).sum())) == 24


def test_mix():
    """The mixing ratio (section 6.3): the population with more scored clones kept whole, the other's cells kept at the
    fraction by a draw with the seed, every scored cell kept; other cohorts, or two populations as rich in scored
    clones, refused; the twelve specs and their tags."""
    n = 300
    cohort = np.array(['A'] * 100 + ['B'] * 100 + ['LK'] * 100, dtype=object)
    clone = np.array([f'{c}|{i // 4}' for i, c in enumerate(cohort)], dtype=object)
    scored = np.zeros(n, bool)
    scored[[0, 4, 8, 104, 108]] = True                  # five scored cells in five clones of cohorts A and B
    scored[[201]] = True                                 # and one in cohort LK: kept whatever the draw
    obs = pd.DataFrame(dict(cell=np.arange(n), end=np.array([''] * n, dtype=object), scored=scored,
                            is_start=np.zeros(n, bool), day=0.0, cohort=cohort, clone=clone))
    for frac in (0.75, 0.5, 0.25, 0.1):
        for seed in range(3):
            info = {}
            keep = PB.mask_for(obs, np.zeros(n, int), ['mix', str(frac), str(seed)], info)
            assert keep[:200].all() and keep[scored].all(), (frac, seed)
            assert info['mix_thinned_population'] == 'Lin-Kit' and keep[200:].sum() == 1 + round(frac * 99)
            assert info['mix_scored_cells_kept'] == 6 and info['mix_populations']['Lin-Kit+Sca1hi']['scored_clones'] == 5
            again = PB.mask_for(obs, np.zeros(n, int), ['mix', str(frac), str(seed)], {})
            assert np.array_equal(keep, again)                               # the same draw for the same seed
    a = PB.mask_for(obs, np.zeros(n, int), ['mix', '0.5', '0'], {})
    b = PB.mask_for(obs, np.zeros(n, int), ['mix', '0.5', '1'], {})
    assert not np.array_equal(a, b)                                          # another seed, another draw
    for bad in (dict(cohort=np.where(cohort == 'LK', 'X', cohort)), dict(scored=np.isin(np.arange(n), [0, 201]))):
        try:
            PB.mask_for(obs.assign(**bad), np.zeros(n, int), ['mix', '0.5', '0'], {})
        except ValueError:
            continue
        raise AssertionError(bad)
    assert PB.mixing_specs() == [f'mix:{f}:{s}@pca' for f in (0.75, 0.5, 0.25, 0.1) for s in range(3)]
    assert PB.tag('mix:0.75:2@pca') == 'mix_0.75_2@pca' and PB.parse('mix:0.1:0')[0] == ['mix', '0.1', '0']


def test_specs():
    man = dict(ends=['A', 'B', 'C', 'D', 'E'], end_cells=dict(A=10, B=30, C=30, D=5, E=30))
    sp_ = PB.specs(man)
    assert len(sp_) == 56 and len(set(sp_)) == 56
    dep = [x for x in sp_ if x.startswith(('deplete:', 'branch:'))]
    assert [x.split(':')[1] for x in dep[::6]] == ['B', 'C', 'E'], dep      # the most cells, ties by name
    assert sum(x.startswith('keep:0.9:') and x.endswith('@pca') for x in sp_) == 10
    assert sum(x.startswith('keep:0.9:') and x.endswith('@umap2') for x in sp_) == 10
    assert [x for x in sp_ if x.startswith('full@umap2')] == ['full@umap2'] + [f'full@umap2:{k}' for k in range(1, 5)]
    assert [x for x in sp_ if x.startswith('root:')] == [f'root:{k}@pca' for k in range(1, 5)]
    assert len(PB.specs(dict(ends=['A', 'B'], end_cells=dict(A=40, B=50)))) == 50
    # tier 2 (section 6): claim 1's draws on the principal components and the 2-D UMAP, the end cluster only
    t2 = PB.specs(dict(man, tier='2'))
    assert len(t2) == 30 and t2[:10] == [f'keep:0.9:{s}@pca' for s in range(10)] and t2[10] == 'full@umap2'
    assert t2[11:21] == [f'keep:0.9:{s}@umap2' for s in range(10)]
    assert [x.split(':')[1] for x in t2[21::3]] == ['B', 'C', 'E'] and not [x for x in t2 if x.startswith('branch:')]
    assert not [x for x in t2 if x.startswith(('root:', 'keep:0.5', 'full@umap3', 'keep:0.9:0@umap3'))]
    for bad in ('Ery:Meg', 'x@y'):
        try:
            PB.specs(dict(ends=['A', bad], end_cells={'A': 40, bad: 50}))
        except ValueError:
            continue
        raise AssertionError(bad)


def test_build_driver():
    """benchmark/staged/build_perturbed.sh in a scratch tree, with a slot that records what it is given."""
    import subprocess
    with tempfile.TemporaryDirectory() as tmp:
        os.makedirs(os.path.join(tmp, 'benchmark', 'staged'))
        os.makedirs(os.path.join(tmp, 'benchmark', 'stageb'))
        for d in ('confirm', 'gate1b', 'sims'):
            os.symlink(os.path.join(ROOT, 'benchmark', d), os.path.join(tmp, 'benchmark', d))
        os.symlink(os.path.join(ROOT, 'benchmark', 'stageb', 'data'), os.path.join(tmp, 'benchmark', 'stageb', 'data'))
        os.symlink(os.path.join(ROOT, 'env'), os.path.join(tmp, 'env'))
        drv = os.path.join(tmp, 'benchmark', 'staged', 'build_perturbed.sh')
        open(drv, 'w').write(open(os.path.join(ROOT, 'benchmark', 'staged', 'build_perturbed.sh')).read())
        rec = os.path.join(tmp, 'slot_args.txt')
        open(os.path.join(tmp, 'benchmark', 'stageb', 'slot.sh'), 'w').write(
            f'printf "%s\\n" "$@" > {rec}\nexit 0\n')
        snap = os.path.join(tmp, 'results', 'benchmark', 'confirm', 'inputs', 'CX_12000')
        os.makedirs(snap)
        man = dict(dataset='toy', ends=['A', 'B', 'C', 'D'], end_cells=dict(A=31, B=90, C=90, D=60))
        json.dump(man, open(os.path.join(snap, 'manifest.json'), 'w'))
        stop = os.path.join(tmp, 'results', 'benchmark', 'staged', 'STOP')
        os.makedirs(os.path.dirname(stop))
        log = os.path.join(tmp, 'results', 'benchmark', 'confirm', 'perturbed', 'build.log')
        open(stop, 'w').close()
        subprocess.run(['bash', drv, '12000', 'CX:4'], check=True, capture_output=True)
        assert not os.path.exists(rec) and 'the stop file: CX' in open(log).read()
        os.remove(stop)
        subprocess.run(['bash', drv, '12000', 'CX:4'], check=True, capture_output=True)
        args = open(rec).read().splitlines()
        i = args.index('benchmark/confirm/perturb.py')
        assert args[:2] == ['--cap', '4'] and args[i + 1].endswith('inputs/CX_12000')
        assert args[i + 2].endswith('perturbed/CX_12000') and args[i + 3:] == PB.specs(man)
        assert 'CX at 12000: 56 perturbed snapshots (cap 4 GiB)' in open(log).read()


def test_expression_of_a_subset():
    with tempfile.TemporaryDirectory() as tmp:
        data0, files0 = I.DATA, dict(I.FILES)
        try:
            I.DATA = tmp
            g = [f'g{i}' for i in range(40)]
            C1, C2 = TS.counts(60, 40), TS.counts(50, 40)
            TS._write(os.path.join(tmp, 'c.h5ad'), TS.linear(C1, 1739.0), g)
            g2 = g[5:] + ['h1', 'h2']
            TS._write(os.path.join(tmp, 'd.h5ad'), TS.linear(sp.hstack([C2[:, 5:], TS.counts(50, 2)]).tocsr(), 6388.0), g2)
            A, B = TS.counts(70, 40), TS.counts(40, 40, 2.0)
            TS._write(os.path.join(tmp, 'a.h5ad'), TS.logged(A), g)
            TS._write(os.path.join(tmp, 'b.h5ad'), TS.logged(B), g)
            TS._write(os.path.join(tmp, 'f.h5ad'), TS.counts(110, 40), g)
            I.FILES['pair'] = [('h5ad', 'c.h5ad'), ('h5ad', 'd.h5ad')]
            I.FILES['logs'] = [('h5ad', 'a.h5ad'), ('h5ad', 'b.h5ad')]
            I.FILES['cnts'] = [('h5ad', 'f.h5ad')]
            snap = np.sort(RNG.choice(110, 80, replace=False))
            for ds, pending_expected in (('pair', True), ('logs', False), ('cnts', False)):
                pre, genes, counts, rec = I.expression(ds, snap, 110, rescale=False)
                pending = rec.pop('_rescale_pending')
                assert pending == pending_expected, ds
                assert (rec['target_total'] is None) and (rec['scale_by_total'] is None)
                # the snapshot itself: the loader's reading of all its cells
                X_all, _, _, rec_all = I.expression(ds, snap, 110)
                X0, t0 = PB.handed_on(pre, np.arange(len(snap)), pending)
                assert np.array_equal(X0.toarray(), X_all.toarray()) and t0 == rec_all['target_total'], ds
                for seed in range(3):
                    pos = np.sort(RNG.choice(len(snap), 50, replace=False))
                    X, t = PB.handed_on(pre, pos, pending)
                    Y, genes_y, counts_y, rec_y = I.expression(ds, snap[pos], 110)
                    assert genes_y == genes and counts_y == counts
                    assert np.array_equal(X.toarray(), Y.toarray()), (ds, seed)
                    assert t == rec_y['target_total'], (ds, t, rec_y['target_total'])
                    if pending:                    # the subset's own median total (not the snapshot's)
                        assert abs(t - np.median(np.asarray(pre[pos].sum(1)).ravel())) <= 1e-4 * t
        finally:
            I.DATA = data0
            I.FILES.clear()
            I.FILES.update(files0)


def toy_counts(n=300, g=2500):
    lam = RNG.gamma(0.6, 1.0, size=(1, g)) * RNG.gamma(4.0, 0.25, size=(n, 1))
    prog = np.linspace(0, 1, n)[:, None]
    lam = lam * (1 + 3 * prog * (np.arange(g)[None, :] % 7 == 0))      # a gradient for the pseudotime to follow
    return sp.csr_matrix(RNG.poisson(lam).astype(np.float32))


def test_pipeline():
    X = toy_counts()
    genes = [f'g{i}' for i in range(X.shape[1])]
    start = np.zeros(X.shape[0], bool)
    start[:30] = True
    P = PB.pipeline(X, genes, start, True)
    Q = I.shared_pipeline(X, genes, start, True)
    for k in ('pcs', 'dpt', 'u2', 'u3', 'leiden', 'hv'):
        assert np.array_equal(P[k], Q[k]), k
    for k in ('X', 'conn', 'dist'):
        assert (P[k] != Q[k]).nnz == 0, k
    assert P['root'] == Q['root'] and P['genes'] == Q['genes']
    U = PB.pipeline(X, genes, start, True, space='umap2')
    assert np.array_equal(U['pcs'], P['u2']) and U['pcs'].dtype == np.float32
    assert U['root'] == P['root'] and abs(U['dist'] - P['dist']).max() > 0
    U3 = PB.pipeline(X, genes, start, True, space='umap3', umap_seed=2)
    assert U3['pcs'].shape == (X.shape[0], 3) and not np.array_equal(U3['u3'], P['u3'])
    R = PB.pipeline(X, genes, start, True, root_seed=1)
    assert R['root'] == int(np.random.default_rng(1).choice(np.flatnonzero(start)))
    assert np.array_equal(R['pcs'], P['pcs'])
    # beside the verdicts (item 4): the 2-D PCA is the first two principal components of the same cells, the graph and
    # the pseudotime recomputed on them, the root the one chosen on the 50
    D = PB.pipeline(X, genes, start, True, space='pca2')
    assert D['pcs'].shape == (X.shape[0], 2) and D['pcs'].dtype == np.float32
    assert np.allclose(D['pcs'], P['pcs'][:, :2].astype(np.float32))
    assert D['root'] == P['root'] and abs(D['dist'] - P['dist']).max() > 0 and not np.array_equal(D['dpt'], P['dpt'])
    assert np.array_equal(D['u2'], P['u2'])
    assert PB.tag('keep:0.9:3@pca2') == 'keep_0.9_3@pca2' and PB.tag('full@pca2') == 'full@pca2'
    import pytest
    with pytest.raises(ValueError):
        PB.parse('full@pca2:1')


def toy_snapshot(tmp, name='toysnap'):
    """A snapshot built the loader's way (inputs.build's own steps from the reading on), on a toy file."""
    X = toy_counts(320, 2500)
    g = [f'g{i}' for i in range(X.shape[1])]
    TS._write(os.path.join(tmp, f'{name}.h5ad'), X, g)
    I.FILES[name] = [('h5ad', f'{name}.h5ad')]
    rows = np.sort(RNG.choice(320, 300, replace=False))
    stored, genes, counts, rec = I.expression(name, rows, 320)
    rec.pop('_cell_groups')
    start = np.zeros(len(rows), bool)
    start[:30] = True
    end = np.array([''] * len(rows), dtype=object)
    end[200:260] = 'E1'
    end[260:300] = 'E2'
    P = I.shared_pipeline(stored, genes, start, counts)
    obs = pd.DataFrame(dict(cell=np.arange(len(rows)), full_cell=rows, state=np.where(start, 'P', 'X'),
                            day=np.where(start, 2.0, 4.0), clone=np.where(start, 'k', ''), cohort='',
                            is_start=start, end=end, is_root=np.arange(len(rows)) == P['root'], scored=start.copy(),
                            set_aside=False))
    obs.loc[25:29, 'scored'] = False
    obs.loc[25:29, 'set_aside'] = True
    base = os.path.join(tmp, 'snap')
    man = dict(dataset=name, short=name, cells=len(rows), cells_full=320, limit=300, ends=['E1', 'E2'],
               end_cells={'E1': 60, 'E2': 40}, storage=rec, scored_cells=25)
    I.write_layout(base, P, stored, obs, man)
    return base


def test_whole_run():
    with tempfile.TemporaryDirectory() as tmp:
        data0, files0, stop0 = I.DATA, dict(I.FILES), PB.STOP
        try:
            I.DATA = tmp
            PB.STOP = os.path.join(tmp, 'STOP')
            base = toy_snapshot(tmp)
            out = os.path.join(tmp, 'perturbed')
            specs = ['keep:0.9:0@pca', 'keep:0.9:0@umap2', 'full@umap2', 'full@umap2:1', 'root:1@pca', 'root:2@pca',
                     'deplete:E1:0.5:0@pca', 'branch:E2:0.5:1@pca', 'full@umap3']
            assert PB.main([base, out] + specs) == 0
            obs0 = pd.read_csv(os.path.join(base, 'obs.csv'), keep_default_na=False)
            for s in specs:
                d = os.path.join(out, PB.tag(s))
                man = json.load(open(os.path.join(d, 'manifest.json')))
                obs = pd.read_csv(os.path.join(d, 'obs.csv'), keep_default_na=False)
                assert man['ends'] == ['E1', 'E2'] and man['spec'] == s and man['cells'] == len(obs)
                assert man['snapshot']['cells'] == 300 and man['snapshot']['folder'].endswith('snap')
                assert set(obs['full_cell']) <= set(obs0['full_cell']) and list(obs['cell']) == list(range(len(obs)))
                assert obs['is_root'].astype(str).eq('True').sum() == 1
                assert np.load(os.path.join(d, 'pca50.npy')).shape[0] == len(obs)
                assert not os.path.exists(d + '.part')
            # the draws: the same cells in both spaces for one seed (claim 1's pairs)
            a = pd.read_csv(os.path.join(out, 'keep_0.9_0@pca', 'obs.csv'))['full_cell'].to_numpy()
            b = pd.read_csv(os.path.join(out, 'keep_0.9_0@umap2', 'obs.csv'))['full_cell'].to_numpy()
            assert np.array_equal(a, b) and len(a) == 270
            assert np.load(os.path.join(out, 'full@umap2_1', 'pca50.npy')).shape[1] == 2
            assert np.load(os.path.join(out, 'full@umap3', 'pca50.npy')).shape[1] == 3
            br = pd.read_csv(os.path.join(out, 'branch_E2_0.5_1@pca', 'obs.csv'), keep_default_na=False)
            assert br['scored'].astype(str).eq('True').sum() == 25 and (br['end'] == 'E2').sum() <= 40
            dep = pd.read_csv(os.path.join(out, 'deplete_E1_0.5_0@pca', 'obs.csv'), keep_default_na=False)
            assert (dep['end'] == 'E1').sum() == 30 and (dep['end'] == 'E2').sum() == 40
            # the UMAP's seed reaches the coordinates: seed 1's are the pipeline's at seed 1 on the snapshot's cells
            u0 = np.load(os.path.join(out, 'full@umap2', 'pca50.npy'))
            u1 = np.load(os.path.join(out, 'full@umap2_1', 'pca50.npy'))
            stored = I.expression('toysnap', obs0['full_cell'].to_numpy(), 320)[0]
            start0 = obs0['is_start'].astype(str).eq('True').to_numpy()
            Q = PB.pipeline(stored, [f'g{i}' for i in range(2500)], start0, True, umap_seed=1, space='umap2')
            assert not np.array_equal(u0, u1) and np.array_equal(u1, Q['pcs'])
            # root:k's root is draw_root's (seeds 1 and 2 give different cells here)
            r0 = json.load(open(os.path.join(base, 'manifest.json')))['root']
            st = np.flatnonzero(start0)
            want = {k: PB.draw_root(st, r0, k) for k in (1, 2)}
            assert want[1] != want[2]
            for k in (1, 2):
                assert json.load(open(os.path.join(out, f'root_{k}@pca', 'manifest.json')))['root'] == want[k] != r0
            # a second run builds nothing
            t = os.path.getmtime(os.path.join(out, 'keep_0.9_0@pca', 'manifest.json'))
            assert PB.main([base, out] + specs) == 0
            assert os.path.getmtime(os.path.join(out, 'keep_0.9_0@pca', 'manifest.json')) == t
            # the stop file: nothing more built
            open(PB.STOP, 'w').close()
            assert PB.main([base, out, 'keep:0.5:0@pca']) == 0
            assert not os.path.exists(os.path.join(out, 'keep_0.5_0@pca'))
            os.remove(PB.STOP)
            # a crash during a build leaves no folder taken for built: the build is made in <tag>.part
            real, seen = PB.I.write_layout, []

            def crash(where, *a, **k):
                seen.append(where)
                real(where, *a, **k)
                raise RuntimeError('a crash once the files are written')
            PB.I.write_layout = crash
            try:
                PB.main([base, out, 'keep:0.5:1@pca'])
            except RuntimeError:
                pass
            finally:
                PB.I.write_layout = real
            assert seen and seen[0].endswith('.part')
            assert not os.path.exists(os.path.join(out, 'keep_0.5_1@pca', 'manifest.json'))
            assert PB.main([base, out, 'keep:0.5:1@pca']) == 0
            assert os.path.exists(os.path.join(out, 'keep_0.5_1@pca', 'manifest.json'))
            # an input that differs from what the reading gives (its coordinates, either graph): nothing built
            pcs0 = np.load(os.path.join(base, 'pca50.npy'))
            pcs = pcs0.copy()
            pcs[0, 0] += 1e-3
            np.save(os.path.join(base, 'pca50.npy'), pcs)
            assert PB.main([base, out, 'keep:0.5:0@pca']) == 3
            np.save(os.path.join(base, 'pca50.npy'), pcs0)
            for g in ('knn15_connectivities.npz', 'knn15_distances.npz'):
                G0 = sp.load_npz(os.path.join(base, g))
                G = G0.copy()
                G.data[0] *= 1.001
                sp.save_npz(os.path.join(base, g), G)
                assert PB.main([base, out, 'keep:0.5:0@pca']) == 3, g
                sp.save_npz(os.path.join(base, g), G0)
            assert not os.path.exists(os.path.join(out, 'keep_0.5_0@pca'))
        finally:
            I.DATA = data0
            I.FILES.clear()
            I.FILES.update(files0)
            PB.STOP = stop0


if __name__ == '__main__':
    for t in (test_masks, test_root, test_branch_details, test_mix, test_specs, test_build_driver,
              test_expression_of_a_subset,
              test_pipeline, test_whole_run):
        t()
        print('ok ', t.__name__, flush=True)
