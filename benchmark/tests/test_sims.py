"""Known-answer tests of the simulation generators (benchmark/sims/): the Wright-Fisher chain is a martingale and the
clone readout of clones split at sampling is unbiased for the early cell's x; the committor solver agrees with
absorption frequencies of simulated paths, its rows sum to 1 and it is 1 in its own basin; LineageSim's truth is the
realised share it defines, and the adapter reproduces its generate_dataset; the triplets' thinned member observes the
changed member's realised numbers per sample, label and progress bin (at the early sample, its cells with an end
label) and keeps the base member's progenitors; the written datasets have
the shared-input layout that the entrants' reader expects. The LineageSim tests run LineageSim in env/bench-main
through the adapter (a subprocess) and are skipped where that environment is absent.

Usage  env/matrix/bin/python -I -m pytest -q benchmark/tests/test_sims.py
       env/matrix/bin/python -I benchmark/tests/test_sims.py      (prints each check; exits 1 on a failure)
"""
import importlib.util
import json
import os
import shutil
import sys
import tempfile

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
BENCH = os.path.abspath(os.path.join(HERE, '..'))
sys.path.insert(0, os.path.join(BENCH, 'sims'))
sys.path.insert(0, BENCH)
import branching_diffusion as BD  # noqa: E402
import population as P  # noqa: E402
import wf_clones as W  # noqa: E402

FAIL = []


def check(name, ok, detail=''):
    print(f"{'ok  ' if ok else 'FAIL'} {name} {detail}", flush=True)
    if not ok:
        FAIL.append(name)


def slope(x, y):
    """Least-squares slope of y on x, both centred within each fate, pooled over the fates."""
    xc, yc = x - x.mean(0), y - y.mean(0)
    return float((xc * yc).sum() / (xc ** 2).sum())


def boot_se(x, y, fn, reps=400, seed=0):
    rng = np.random.default_rng(seed)
    return float(np.std([fn(x[i], y[i]) for i in (rng.integers(0, len(x), len(x)) for _ in range(reps))]))


# ----------------------------------------------------------------------------------------------------- Wright-Fisher
def test_wf_martingale():
    """E[x after n steps | x] = x for the generator's step, within Monte Carlo error (4 standard errors)."""
    rng = np.random.default_rng(11)
    worst = 0.0
    for M, start in ((100, (34, 33, 33)), (100, (70, 20, 10)), (100, (5, 90, 5)), (50, (10, 40)), (20, (1, 2, 17))):
        c0 = np.array(start)
        for n in (1, 10, 60):
            R = 40000
            c = np.repeat(c0[None], R, 0)
            for _ in range(n):
                c = W.wf_step(c, M, rng)
            x = c / M
            z = np.abs(x.mean(0) - c0 / M) / (x.std(0, ddof=1) / np.sqrt(R) + 1e-12)
            worst = max(worst, float(z.max()))
            assert (c.sum(1) == M).all() and (c >= 0).all()
    check('Wright-Fisher step: mean of x after n steps equals x (5 starts, n = 1, 10, 60)', worst < 4.0,
          f'largest |z| {worst:.2f}')


def test_wf_split_readout_unbiased():
    """Clones split at sampling (the default schedule: the early sample is taken just after the clone's first
    division), with M small enough that every later end-state cell is absorbed: the clone readout is unbiased for the
    scored cell's own x. Checked on the clone's population composition that the readout samples (expected_counts)
    and on the observed counts, pooled over 4 seeds."""
    prm = dict(W.DEFAULTS, M=25, founders=800)
    X, E, Y, absorbed, split_dev = [], [], [], [], 0.0
    for seed in range(4):
        model, sim = W.simulate_member(seed, 'base', prm)
        rates = P.member_rates(sim)[0]
        obs = P.observe(sim, rates)
        r = P.readout(sim, rates, obs)
        X.append(r['p_true'])
        E.append(r['expected_counts'] / r['expected_counts'].sum(1, keepdims=True))
        Y.append(r['counts'] / r['counts'].sum(1, keepdims=True))
        split_dev = max(split_dev, float(np.abs(r['p_split'] - r['p_true']).max()))
        for s in sim['snaps'][1:]:
            end = np.char.startswith(s['labels'].astype(str), 'F')
            absorbed.append(np.isclose(s['p'][end].max(1), 1.0))
    X, E, Y = map(np.concatenate, (X, E, Y))
    absorbed = np.concatenate(absorbed).mean()
    check('Wright-Fisher clones: the later end-state cells are absorbed in this setting', absorbed > 0.999,
          f'share absorbed {absorbed:.4f}')
    check('Wright-Fisher clones split at sampling: p_split equals p_true', split_dev < 1e-12, f'max {split_dev:.1e}')
    d = E - X
    z = np.abs(d.mean(0)) / (d.std(0, ddof=1) / np.sqrt(len(d)))
    check('Wright-Fisher clones: mean(clone composition - x) = 0 per fate', z.max() < 4.0,
          f'{len(X)} scored cells, means {np.round(d.mean(0), 4)}, largest |z| {z.max():.2f}')
    b, se = slope(X, E), boot_se(X, E, slope)
    check('Wright-Fisher clones: slope of the clone composition on x is 1', abs(b - 1) < 4 * se,
          f'slope {b:.3f} (bootstrap se {se:.3f})')
    b, se = slope(X, Y), boot_se(X, Y, slope)
    check('Wright-Fisher clones: slope of the observed readout on x is 1', abs(b - 1) < 4 * se,
          f'slope {b:.3f} (bootstrap se {se:.3f})')


def test_wf_readout_at_defaults():
    """At the default parameters a later cell can be labelled F<k> before it is absorbed, so unbiasedness is not exact
    there; the slope of the clone composition on x stays within 4 standard errors of 1 (6 seeds)."""
    X, E = [], []
    for seed in range(6):
        model, sim = W.simulate_member(seed, 'base', dict(W.DEFAULTS))
        rates = P.member_rates(sim)[0]
        r = P.readout(sim, rates, P.observe(sim, rates))
        X.append(r['p_true'])
        E.append(r['expected_counts'] / r['expected_counts'].sum(1, keepdims=True))
    X, E = np.concatenate(X), np.concatenate(E)
    b, se = slope(X, E), boot_se(X, E, slope)
    check('Wright-Fisher defaults: slope of the clone composition on x within 4 se of 1', abs(b - 1) < 4 * se,
          f'{len(X)} scored cells, slope {b:.3f} (bootstrap se {se:.3f})')


# --------------------------------------------------------------------------------------------------------- committor
def test_committor():
    """q against Monte Carlo absorption frequencies of Euler-Maruyama paths (the generator's own step) from three
    start points, for K = 2, K = 2 with the changed member's tilt, and K = 3; rows sum to 1; q = 1 in its own basin
    (on the grid and at points inside a basin)."""
    rng = np.random.default_rng(3)
    for K, tilt in ((2, 0.0), (2, BD.default_changed_tilt(2)), (3, 0.0)):
        land = BD.Landscape(K, tilt=tilt)
        q = BD.Committor(land, BD.DEFAULTS['D'], BD.DEFAULTS['h'])
        tag = f'K = {K}, tilt {tilt}'
        dev = float(np.abs(q.q.sum(-1) - 1).max())
        check(f'committor ({tag}): rows sum to 1 on the grid', dev < 1e-9, f'max |sum - 1| {dev:.1e}')
        own = all(np.allclose(q.q[q.basin_grid == k], np.eye(K)[k]) for k in range(K))
        inner = np.concatenate([e + rng.uniform(-0.6, 0.6, (50, 2)) * land.r_B for e in land.E])
        inner = inner[land.basin_of(inner) >= 0]
        own_pts = np.allclose(q(inner), np.eye(K)[land.basin_of(inner)])
        check(f'committor ({tag}): q = 1 in its own basin (grid and points)', own and own_pts)
        starts = np.array([[0.0, 0.0], [0.3, 1.6], [-0.5, 2.4]])
        n = 2500
        freq, left = BD.absorption_mc(land, BD.DEFAULTS['D'], BD.DEFAULTS['dt'], starts, n,
                                      seed=K * 10 + int(tilt != 0))
        qs = q(starts)
        se = np.sqrt(np.maximum(qs * (1 - qs), 1e-4) / n)
        z = np.abs(freq - qs) / se
        check(f'committor ({tag}): Monte Carlo absorption frequencies agree (3 starts, {n} paths)',
              left == 0 and bool((np.abs(freq - qs) < 4 * se + 0.01).all()),
              f'largest |z| {z.max():.2f}, largest |diff| {np.abs(freq - qs).max():.3f}, not absorbed {left}')


# ---------------------------------------------------------------------------------------------------------- triplets
def _triplet_checks(name, mod, prm):
    """The thinned member observes, at every later sample, the changed member's realised numbers per label (each fate
    past the decision, and the cells before it) and progress bin, and at the early sample its numbers of cells with an
    end label per fate and bin (population.member_rates, realised=True); what a bin of the base population cannot
    supply is moved to the nearest bins of its label and recorded. The early cells without an end label, the
    progenitors, are the base member's cells with the base truth, and the changed member observes the same population
    cells there."""
    mem, diag = mod.triplet(0, prm)
    mb, sb, rb = mem['base']
    _, st, rt = mem['thinned']
    _, sc, rc = mem['changed']
    nb = mod.N_BINS
    moved, short = float(sum(diag['moved'])), float(sum(diag['shortfall']))
    per_bin = per_label = True
    differ = 0
    for i, (s_t, s_c, r_t, r_c) in enumerate(zip(st['snaps'], sc['snaps'], rt, rc)):
        if i == 0:                                               # the early sample: the cells with an end label
            Nt = P.realised_counts(s_t, r_t, nb, P.end_labels_of(s_t))[:-1]
            Nc = P.realised_counts(s_c, r_c, nb, P.end_labels_of(s_c))[:-1]
        else:
            Nt, Nc = P.realised_counts(s_t, r_t, nb), P.realised_counts(s_c, r_c, nb)
        per_bin &= bool(np.array_equal(Nt, Nc))
        per_label &= bool(np.array_equal(Nt.sum(1), Nc.sum(1)))
        differ += int(np.abs(Nt - Nc).sum())
    check(f'{name} triplet: per sample, label and bin, the thinned member observes the changed member\'s realised '
          f'numbers (the early sample: its cells with an end label; moved {moved:.0f}, shortfall {short:.0f})',
          per_bin if moved == 0 else (per_label and short == 0),
          f'cells differing between the two members, summed over classes: {differ}')
    check(f'{name} triplet: the per-label totals agree at every sample', per_label or short > 0)
    # the early sample's cells without an end label are the base member's in the thinned member, with the base truth;
    # the changed member observes the same population cells at the early sample
    ob, ot, oc = P.observe(sb, rb), P.observe(st, rt), P.observe(sc, rc)
    K = sb['snaps'][0]['p'].shape[1]
    pre = lambda s, o: o[P.end_labels_of(s['snaps'][0])[o] == K]
    same = bool(np.array_equal(pre(sb, ob[0]), pre(st, ot[0])) and np.array_equal(ob[0], oc[0]))
    same &= bool(np.array_equal(sb['snaps'][0]['p'][pre(sb, ob[0])], st['snaps'][0]['p'][pre(st, ot[0])]))
    check(f'{name} triplet: the early cells without an end label are the same cells in all three members, with the '
          f'base truth in thinned', same)
    print(f'     early sample, cells without an end label: base and thinned {len(pre(sb, ob[0]))}, changed '
          f'{len(pre(sc, oc[0]))}')
    return mem


def test_triplet_wf():
    mem = _triplet_checks('Wright-Fisher', W, dict(W.DEFAULTS))
    # the changed member's progenitors carry the changed start composition: its stem cells' x
    for m, share in (('base', 1 / 3), ('changed', W.WFModel(0).share0)):
        s = mem[m][1]['snaps'][0]
        x0 = s['p'][~s['state']['started']][:, 0]
        check(f'Wright-Fisher {m} member: stem cells carry fate 0 share {share:.3f}',
              abs(x0.mean() - share) < 0.011, f'mean {x0.mean():.3f}')


def test_triplet_diffusion():
    prm = dict(BD.DEFAULTS, founders=800, fractions=(0.5, 0.05, 0.027))      # half the default size, for speed
    mem = _triplet_checks('Diffusion', BD, prm)
    qb = mem['base'][0].q(mem['base'][0].land.S[None])[0]
    qc = mem['changed'][0].q(mem['changed'][0].land.S[None])[0]
    check('Diffusion triplet: the tilt changes the committor at the start basin', qc[0] < qb[0] - 0.2,
          f'base {np.round(qb, 3)}, changed {np.round(qc, 3)}')


# ------------------------------------------------------------------------------------------------------------ layout
def _load_shared(folder):
    """benchmark/stageb/include/shared.py, the reader every Python entrant uses, pointed at `folder`."""
    old = os.environ.get('BENCH_INPUTS_DIR')
    os.environ['BENCH_INPUTS_DIR'] = folder
    try:
        spec = importlib.util.spec_from_file_location('shared_simtest', os.path.join(BENCH, 'stageb', 'include',
                                                                                     'shared.py'))
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
    finally:
        if old is None:
            os.environ.pop('BENCH_INPUTS_DIR')
        else:
            os.environ['BENCH_INPUTS_DIR'] = old
    return mod


def _layout_checks(name, folder):
    import pandas as pd
    import scipy.sparse as sp
    import layout as LY
    import truth as T
    missing = [f for f in LY.SHARED_FILES + ('truth.npz', 'partition_merge.json')
               if not os.path.exists(os.path.join(folder, f))]
    check(f'{name} layout: every shared file exists', not missing, f'missing {missing}')
    o = pd.read_csv(os.path.join(folder, 'obs.csv'), keep_default_na=False)
    check(f'{name} layout: obs.csv columns', list(o.columns) == ['cell', 'state', 'day', 'clone', 'is_start', 'end',
                                                                  'is_root'], str(list(o.columns)))
    n = len(o)
    man = json.load(open(os.path.join(folder, 'manifest.json')))
    S = _load_shared(folder)
    ob = S.obs()
    X = S.x_log1p()
    C, Dd = S.graph()
    shapes = dict(obs=len(ob['cell']), pca=S.pca().shape, umap2=S.umap().shape, umap3=S.umap3d().shape,
                  dpt=S.dpt().shape, x=X.shape, genes=len(S.genes()), conn=C.shape, dist=Dd.shape,
                  partition=len(S.partition()), stored=sp.load_npz(os.path.join(folder, 'X_hvg_stored.npz')).shape)
    g = man['genes_hvg']
    ok = (shapes['obs'] == n and shapes['pca'] == (n, 50) and shapes['umap2'] == (n, 2) and shapes['umap3'] == (n, 3)
          and shapes['dpt'] == (n,) and shapes['x'] == (n, g) and shapes['genes'] == g and shapes['conn'] == (n, n)
          and shapes['dist'] == (n, n) and shapes['partition'] == n and shapes['stored'] == (n, g)
          and man['cells'] == n and list(S.FATES) == man['ends'])
    check(f'{name} layout: the shared reader loads every file with matching shapes', ok, str(shapes))
    full, genes = S.full_expression()
    check(f'{name} layout: the source file serves full_expression',
          full.shape[0] == n and g <= full.shape[1] == len(genes), f'{full.shape}')
    root = np.flatnonzero(ob['is_root'])
    ok = (len(root) == 1 and ob['is_start'][root[0]] and set(np.unique(ob['end'])) <= set(man['ends']) | {''}
          and np.isfinite(S.dpt()).all() and S.dpt()[root[0]] == 0)
    check(f'{name} layout: one root among the start cells, ends as in the manifest, DPT finite and 0 at the root', ok)
    # dtypes the R reader (benchmark/stageb/include/read_inputs.R) handles
    allowed = {'<f4', '<f8', '<i4', '<i8'}
    bad = [f for f in ('pca50.npy', 'dpt.npy', 'umap2d.npy', 'umap3d.npy')
           if np.load(os.path.join(folder, f)).dtype.str not in allowed]
    for f in ('X_hvg_log1p.npz', 'X_hvg_stored.npz', 'knn15_connectivities.npz', 'knn15_distances.npz'):
        z = np.load(os.path.join(folder, f))
        bad += [f'{f}:{k}' for k in ('data', 'indices', 'indptr', 'shape') if z[k].dtype.str not in allowed]
        bad += [f'{f}:format'] if z['format'].dtype.str != '|S3' else []
    check(f'{name} layout: array types that the R reader handles', not bad, str(bad))
    # benchmark/truth.py, given the dataset's rule, finds the scored cells and readout that truth.npz holds
    t = np.load(os.path.join(folder, 'truth.npz'))
    T.DATASETS['simtest'] = dict(inputs=folder, early_days=tuple(man['early_days']),
                                 later_days=tuple(man['later_days']), min_later=int(man['min_later']),
                                 strata=('day',), cohort=None)
    try:
        tt = T.load('simtest')
    finally:
        T.DATASETS.pop('simtest')
    ok = (np.array_equal(tt['rows'], t['scored']) and np.array_equal(tt['counts'], t['counts'])
          and t['p_true'].shape == (n, len(man['ends'])) and np.allclose(t['p_true'].sum(1), 1)
          and len(t['scored']) > 0)
    check(f'{name} layout: benchmark/truth.py reproduces truth.npz (scored cells and counts)', ok,
          f'{len(t["scored"])} scored cells')


def test_layout_wf():
    out = tempfile.mkdtemp(prefix='simtest_wf_')
    try:
        prm = dict(W.DEFAULTS, founders=150)
        model, sim = W.simulate_member(0, 'base', prm)
        W.write_member(out, 'wf_test', 0, 'base', model, sim, P.member_rates(sim)[0], 0.5, prm)
        _layout_checks('Wright-Fisher', os.path.join(out, 'wf_test'))
    finally:
        shutil.rmtree(out, ignore_errors=True)


def test_layout_diffusion():
    out = tempfile.mkdtemp(prefix='simtest_diff_')
    try:
        prm = dict(BD.DEFAULTS, founders=200, fractions=(0.5, 0.1, 0.05))
        model, sim = BD.simulate_member(0, 'base', prm)
        BD.write_member(out, 'diff_test', 0, 'base', model, sim, P.member_rates(sim)[0], 0.5, prm)
        _layout_checks('Diffusion', os.path.join(out, 'diff_test'))
    finally:
        shutil.rmtree(out, ignore_errors=True)



# -------------------------------------------------------------------------------------------------------- LineageSim
LS_PRM = dict(n_cells=2000, n_genes=300)          # small trees, for speed


def _ls():
    import lineagesim_clones as LS
    if not os.path.exists(LS.BENCH_MAIN):
        print('skip: env/bench-main (LineageSim) not found')
        return None
    return LS


def _realised_share(parent, depth, fate):
    """LineageSim's truth recomputed from the tree alone: share of fate 1 among each node's committed descendants
    (itself included if committed)."""
    ones, cnt = (fate == 1).astype(float), (fate >= 0).astype(float)
    for v in np.argsort(-depth, kind='stable'):
        if parent[v] >= 0:
            ones[parent[v]] += ones[v]
            cnt[parent[v]] += cnt[v]
    with np.errstate(invalid='ignore'):
        return ones / cnt


def test_lineagesim_truth():
    """Truth exactness as LineageSim defines it: fate_prob is the realised share of fate 1 among a node's committed
    descendants; the adapter's base member is generate_dataset's own output bit for bit; the changed member's fates
    are the base member's clade draws read against a lower class probability; with the clone rooted at the scored
    cell and every later committed cell observed, the readout is LineageSim's truth exactly."""
    LS = _ls()
    if LS is None:
        return
    import subprocess
    prm = LS.resolved(LS_PRM)
    code = f"""
import sys, json, io, contextlib, numpy as np
sys.path.insert(0, {os.path.join(BENCH, 'sims')!r})
import lineagesim_clones as LS
from lineagesim.simulator import LineageSim
prm = LS.resolved(json.loads({json.dumps(json.dumps(prm))}))
with contextlib.redirect_stdout(io.StringIO()):
    tree, X = LineageSim(seed=3).generate_dataset(n_cells=prm['n_cells'], n_genes=prm['n_genes'], n_CIF=prm['n_CIF'],
        sigma=prm['sigma'], beta=0.2, gene_effect_prob=prm['gene_effect_prob'], scale_s=prm['scale_s'],
        protocol=prm['protocol'], skip_technical_noise=prm['skip_technical_noise'], commit_depth=prm['commit_depth'])
out = LS.run_lineagesim(3, prm, 0.2, expression_for=('base',))
ref = LS.tree_arrays(tree)
same = all(np.array_equal(ref[k], out['base'][k]) for k in ref) and np.array_equal(X, out['base']['counts'])
print(json.dumps(dict(same=bool(same), cells=len(ref['depth']))))
"""
    r = subprocess.run([LS.BENCH_MAIN, '-I', '-c', code], capture_output=True, text=True, check=True)
    res = json.loads(r.stdout.strip().splitlines()[-1])
    check('LineageSim: the adapter base member equals generate_dataset (tree, truth, counts)', res['same'],
          f"{res['cells']} cells")
    z = LS.simulate_member(3, prm, 'base', 0.2)
    b = {k[5:]: z[k] for k in z if k.startswith('base_')}
    c = {k[8:]: z[k] for k in z if k.startswith('changed_')}
    share = _realised_share(b['parent'], b['depth'], b['fate'])
    com = b['fate'] >= 0
    ok = np.allclose(share, b['fate_prob'], rtol=0, atol=1e-12) and np.array_equal(b['fate_prob'][com], b['fate'][com])
    check('LineageSim: fate_prob is the realised share of fate 1 among committed descendants (recomputed)', ok,
          f'max |diff| {np.nanmax(np.abs(share - b["fate_prob"])):.1e}')
    coupled = (np.array_equal(com, c['fate'] >= 0) and bool((c['fate'][com] <= b['fate'][com]).all())
               and np.array_equal(b['parent'], c['parent']))
    check('LineageSim: changed member = same tree and clade draws at a lower class probability', coupled,
          f"fate 1 share of committed cells {b['fate'][com].mean():.3f} -> {c['fate'][com].mean():.3f}")
    # the readout is LineageSim's truth when the clone is the scored cell's own subtree, fully observed
    prm_x = LS.resolved(dict(LS_PRM, clone_depth=prm['early_depth'], later_rate=1.0))
    zx = LS.simulate_member(3, prm_x, 'base', 0.2)
    bx = {k[5:]: zx[k] for k in zx if k.startswith('base_')}
    obs = np.sort(zx['observed'])
    obs = obs[np.lexsort((obs, bx['depth'][obs]))]
    t = LS.truth_arrays(bx, prm_x, obs, zx['rate'], prm_x['frac_one'])
    y = t['counts'][:, 1] / t['counts'].sum(1)
    dev = float(np.abs(y - t['p_true'][t['scored'], 1]).max())
    check('LineageSim: readout of the own subtree, fully observed, equals fate_prob', dev < 1e-12 and len(y) > 50,
          f'{len(y)} scored cells, max |diff| {dev:.1e}')
    # with the default clone (rooted one depth earlier), the readout's expectation is the clone root's realised share
    # over its committed descendants at the later depths
    obs = np.sort(z['observed'])
    obs = obs[np.lexsort((obs, b['depth'][obs]))]
    t = LS.truth_arrays(b, prm, obs, z['rate'], prm['frac_one'])
    later = np.isin(b['depth'], LS.later_depths(b, prm)) & com
    share_later = _realised_share(b['parent'], b['depth'], np.where(later, b['fate'], -1))
    e = t['expected_counts'][:, 1] / t['expected_counts'].sum(1)
    dev = float(np.abs(e - share_later[t['clone_of_scored']]).max())
    check("LineageSim: expected readout = the clone root's realised share at the later depths", dev < 1e-12,
          f'{len(e)} scored cells in {len(np.unique(t["clone_of_scored"]))} clones, max |diff| {dev:.1e}')


def test_lineagesim_triplet():
    """The thinned member observes the base member's cells past the decision (committed) at the changed member's
    expected numbers per depth and fate; the base and thinned members observe the same progenitors with the same
    truth; the changed member's progenitors carry the changed class probability."""
    LS = _ls()
    if LS is None:
        return
    prm = LS.resolved(LS_PRM)
    zt = LS.simulate_member(5, prm, 'thinned', 0.2)
    zc = LS.simulate_member(5, prm, 'changed', 0.2)
    th = json.loads(str(zt['thinning']))
    et, ec = np.array(th['expected_thinned_per_fate']), np.array(th['expected_changed_per_fate'])
    check('LineageSim triplet: expected committed cells per fate, thinned = changed',
          np.allclose(et, ec, rtol=1e-9, atol=1e-9) and sum(th['shortfall']) == 0,
          f'thinned {np.round(et, 2)}, changed {np.round(ec, 2)}, base {np.round(th["expected_base_per_fate"], 2)}')
    fb, fc = zt['base_fate'], zc['changed_fate']
    rng = np.random.default_rng(9)
    reps = 300
    ct = np.array([np.bincount(fb[(fb >= 0) & (rng.random(len(fb)) < zt['rate'])], minlength=2) for _ in range(reps)])
    cc = np.array([np.bincount(fc[(fc >= 0) & (rng.random(len(fc)) < zc['rate'])], minlength=2) for _ in range(reps)])
    z = np.abs(ct.mean(0) - cc.mean(0)) / np.sqrt(ct.var(0, ddof=1) / reps + cc.var(0, ddof=1) / reps)
    check(f'LineageSim triplet: realised committed cells per fate, thinned against changed ({reps} draws)',
          z.max() < 4.0,
          f'thinned {np.round(ct.mean(0), 1)}, changed {np.round(cc.mean(0), 1)}, largest |z| {z.max():.2f}')
    zb = LS.simulate_member(5, prm, 'base', 0.2)
    pre_b = np.sort(zb['observed'][zb['base_fate'][zb['observed']] < 0])
    pre_t = np.sort(zt['observed'][zt['base_fate'][zt['observed']] < 0])
    same = np.array_equal(pre_b, pre_t) and np.array_equal(zb['base_fate_prob'], zt['base_fate_prob'])
    check('LineageSim triplet: base and thinned observe the same progenitors with the same truth', bool(same),
          f'{len(pre_b)} progenitors')
    obs = np.sort(zc['observed'])
    c = {k[8:]: zc[k] for k in zc if k.startswith('changed_')}
    t = LS.truth_arrays(c, prm, obs, zc['rate'], prm['changed_frac_one'])
    prog = ~t['post_decision']
    check('LineageSim triplet: the changed member\'s progenitors carry the changed class probability',
          np.allclose(t['p_propensity'][prog, 1], prm['changed_frac_one']),
          f"{prm['frac_one']} -> {prm['changed_frac_one']}")


def test_layout_lineagesim():
    LS = _ls()
    if LS is None:
        return
    out = tempfile.mkdtemp(prefix='simtest_ls_')
    try:
        LS.write_member(out, 'ls_test', 4, LS_PRM, 'base', 0.2)
        _layout_checks('LineageSim', os.path.join(out, 'ls_test'))
    finally:
        shutil.rmtree(out, ignore_errors=True)


if __name__ == '__main__':
    import time
    for f in (test_wf_martingale, test_wf_split_readout_unbiased, test_wf_readout_at_defaults, test_committor,
              test_triplet_wf, test_triplet_diffusion, test_layout_wf, test_layout_diffusion, test_lineagesim_truth,
              test_lineagesim_triplet, test_layout_lineagesim):
        t0 = time.time()
        f()
        print(f'     ({f.__name__}: {time.time() - t0:.1f} s)', flush=True)
    print('all checks passed' if not FAIL else f'{len(FAIL)} failed: {FAIL}')
    sys.exit(1 if FAIL else 0)
