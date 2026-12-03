"""LineageSim (Lai and Sadria 2026, bioRxiv 10.64898/2026.02.08.704635; PyPI lineage-simulator 0.1.2, module
`lineagesim`, installed in env/bench-main) in the benchmark's shared-input layout: the second simulation family, the one
that is not ours (notes/benchmark/A2_DATASETS.md, "LineageSim's caveat").

What LineageSim does (lineagesim/simulator.py, read in env/bench-main):
- one lineage tree grown from a single root by rounds of random division; every node of the tree is emitted as a cell,
  and its depth is its number of divisions from the root. (A cell put back on the active list while still active can
  divide twice in a round, so a node can have four children.)
- fates: the tree is cut into clades at the commitment depth D (`commit_depth`, default 7; a leaf shallower than D is a
  clade of its own); each clade draws fate 1 with the class probability `frac_one` (0.5 in generate_dataset) and passes
  it to all its nodes. A node with a fate is committed.
- LineageSim's truth, `fate_prob`: 1 or 0 for a committed node; for a node above D, the realised share of fate 1 among
  its committed descendants (each committed node counted once). It is a realised outcome. Every node above D has the
  same expected fate, frac_one: the fates are drawn independently of everything before D.
- expression: cell identity factors CIF_child = CIF_parent + N(0, sigma^2) + beta M(depth) (2 fate_prob - 1), with
  M = 0.4, 0.8, 1.2 before 3D/7, up to D and past D, added to every factor alike; then a kinetic (beta-Poisson) model
  of gene counts and technical noise (UMI protocol by default). So a cell's expression carries the realised future of
  its own subtree and of its ancestors' subtrees, not a propensity. beta is the visibility (beta = 0: no fate signal,
  also at the ends).

The adapter.
- Runs LineageSim's own phases in generate_dataset's order with its global random state: the base member at a given
  beta is generate_dataset's output for the same arguments, bit for bit (tested). The changed member reruns the fate
  draws from the same random state with another class probability (LineageSim's _assign_fate takes it), so each
  clade keeps its uniform: a clade of fate 1 in the changed member (frac 0.25) has fate 1 in the base member (0.5).
  The cell identity noise, the gene effects and the tree are the same in both; the expression differs through the
  fates.
- Days are depths. The early sample is the depth `early_depth` (default D - 1, the last depth before commitment);
  the later samples are the depths past it (by default every depth that holds committed nodes past the early depth).
- Labels: committed nodes are end states F0/F1 (their fate); nodes at depth <= `start_depth` (3) that are not
  committed are 'start'; the rest 'mid'.
- Clones: the descendants of a node at depth `clone_depth` (default early_depth - 1), from the true tree. Every node is
  emitted, so a clone holds the scored cell's own descendants as well as its sisters' (no cell is destroyed by
  sampling).
- Observation: the cells above D are all observed; committed cells are observed at `later_rate` (0.5), by uniforms
  that depend on the seed only. The thinned member is the base member with its committed cells observed at the changed
  member's expected numbers per depth and fate (population.member_rates on one pseudo-sample whose bins are depths).
- truth.npz: p_true is LineageSim's fate_prob (its truth, as it defines it); p_propensity the expected fate (frac_one
  above D, the fate below); clone_root_p_true the clone root's fate_prob. The readout's expectation given the tree
  (expected_counts) is the share of fate 1 among the clone root's committed descendants at the later depths, which is
  the clone root's fate_prob when the clone has no committed node at the early depth or above it.

Two stages, because LineageSim lives in env/bench-main and the shared pipeline in env/matrix:
  env/bench-main/bin/python -I benchmark/sims/lineagesim_clones.py --stage simulate --member base --beta 0.2 --out x.npz
  env/matrix/bin/python -I benchmark/sims/lineagesim_clones.py [--seed 0] [--beta 0 0.2 0.5]
         [--members base changed thinned] [--out results/benchmark/sims/lineagesim] [--no-umap]
The second runs the first for each member and beta (env/bench-main/bin/python -I, in a temporary folder) and writes
the layout.
"""
import argparse
import contextlib
import copy
import io
import json
import os
import subprocess
import sys
import tempfile
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, HERE)
import population as P  # noqa: E402

BENCH_MAIN = os.path.join(ROOT, 'env', 'bench-main', 'bin', 'python')
# LineageSim's generate_dataset defaults, and the adapter's own choices
DEFAULTS = dict(n_cells=8192, n_genes=3000, n_CIF=32, sigma=0.2, gene_effect_prob=0.3, scale_s=1.0, protocol='UMI',
                skip_technical_noise=False, commit_depth=7, frac_one=0.5, changed_frac_one=0.25, early_depth=None,
                clone_depth=None, later_depths=None, start_depth=3, later_rate=0.5, min_later=2)
BETAS = (0.0, 0.2, 0.5)            # 0.2 is LineageSim's default


def resolved(prm):
    p = dict(DEFAULTS, **prm)
    if p['early_depth'] is None:
        p['early_depth'] = p['commit_depth'] - 1
    if p['clone_depth'] is None:
        p['clone_depth'] = p['early_depth'] - 1
    assert 0 <= p['clone_depth'] <= p['early_depth'] < p['commit_depth']
    return p


# ------------------------------------------------------------------------------------------- stage 1: env/bench-main
def tree_arrays(tree):
    nodes = tree['nodes']
    return dict(parent=np.array([-1 if n['parent'] is None else n['parent'] for n in nodes], np.int64),
                depth=np.array([n['depth'] for n in nodes], np.int64),
                fate=np.array([-1 if n['fate'] is None else n['fate'] for n in nodes], np.int64),
                fate_prob=np.array([n['fate_prob'] for n in nodes], float),
                committed_count=np.array([n['committed_count'] for n in nodes], np.int64),
                is_leaf=np.array([n['is_leaf'] for n in nodes], bool),
                division_time=np.array([n['division_time'] for n in nodes], float))


def run_lineagesim(seed, prm, beta, expression_for=('base', 'changed')):
    """LineageSim's phases in generate_dataset's order. Returns the tree arrays of both members' fates and the
    expression ('counts') of the members in expression_for at this beta."""
    from lineagesim.simulator import LineageSim
    out = {}
    with contextlib.redirect_stdout(io.StringIO()):
        sim = LineageSim(seed=seed)                       # seeds numpy's global random state, as LineageSim does
        tree = sim.generate_phylogenetic_tree(n_cells=prm['n_cells'])
        before_fates = np.random.get_state()
        trees, after = {}, []
        for member, frac in (('base', prm['frac_one']), ('changed', prm['changed_frac_one'])):
            t = copy.deepcopy(tree)
            np.random.set_state(before_fates)
            sim._assign_fate(t, commit_depth=prm['commit_depth'], frac_one=frac)
            sim._compute_fate_bias(t)
            trees[member] = t
            after.append(np.random.get_state()[1].copy())
        assert np.array_equal(after[0], after[1]), 'the members drew different numbers of fates'
        after_fates = np.random.get_state()
        for member, t in trees.items():
            out[member] = tree_arrays(t)
            if member not in expression_for:
                continue
            np.random.set_state(after_fates)
            cif = sim.simulate_cell_identity_factors(tree=t, beta=beta, n_CIF=prm['n_CIF'], sigma=prm['sigma'],
                                                     commit_depth=prm['commit_depth'])
            counts = sim.CIF_to_gene_expression(CIF_matrix=cif, n_genes=prm['n_genes'],
                                                gene_effect_prob=prm['gene_effect_prob'], scale_s=prm['scale_s'])
            if prm['skip_technical_noise']:
                counts = counts.astype(float)
            else:
                counts = sim.add_technical_noise(true_counts=counts, protocol=prm['protocol'])
            out[member]['counts'] = counts
    return out


def pseudo_sim(arrays, prm, U):
    """The tree as population.py's one-sample structure, for member_rates: bins are depths."""
    committed = arrays['fate'] >= 0
    p1 = arrays['fate_prob']
    rate = np.where(committed, prm['later_rate'], 1.0)
    snap = dict(step=0, U=U, rate=rate, p=np.stack([1 - p1, p1], 1), post=committed, bins=arrays['depth'])
    return dict(snaps=[snap], K=2)


def observation(seed, prm, base, changed, member):
    """Observation rate of every node for a member (base, changed or thinned), the uniforms, and the thinning
    diagnostics."""
    U = np.random.default_rng([int(seed), 303]).random(len(base['depth']))   # common to the members
    sb, sc = pseudo_sim(base, prm, U), pseudo_sim(changed, prm, U)
    if member == 'thinned':
        rates, diag = P.member_rates(sb, sc, n_bins=int(base['depth'].max()) + 1)
        return rates[0], U, diag
    return (sc if member == 'changed' else sb)['snaps'][0]['rate'], U, None


def stage_simulate(seed, prm, member, beta, out):
    prm = resolved(prm)
    t0 = time.time()
    which = 'changed' if member == 'changed' else 'base'
    sims = run_lineagesim(seed, prm, beta, expression_for=(which,))
    base, changed = sims['base'], sims['changed']
    rate, U, diag = observation(seed, prm, base, changed, member)
    obs = np.flatnonzero(U < rate)
    expr = sims[which]['counts'][obs]
    import lineagesim
    np.savez_compressed(out, observed=obs, rate=rate, U=U, counts=expr.astype(np.int32),
                        **{f'base_{k}': v for k, v in base.items() if k != 'counts'},
                        **{f'changed_{k}': v for k, v in changed.items() if k != 'counts'},
                        thinning=json.dumps(P.thinning_summary(diag)), seconds=time.time() - t0,
                        lineagesim_version=getattr(lineagesim, '__version__', '?'))


# -------------------------------------------------------------------------------------------- stage 2: env/matrix
def ancestor_at(parent, depth, d):
    """For every node, its ancestor at depth d (itself if at depth d; -1 if shallower)."""
    anc = np.arange(len(parent))
    for _ in range(int(depth.max())):
        deeper = depth[anc] > d
        if not deeper.any():
            break
        anc = np.where(deeper, parent[anc], anc)
    return np.where(depth >= d, anc, -1)


def frame(arrays, prm, obs):
    """obs.csv's columns for the observed nodes (in order of depth, then node id)."""
    import pandas as pd
    d, f = arrays['depth'][obs], arrays['fate'][obs]
    clone = ancestor_at(arrays['parent'], arrays['depth'], prm['clone_depth'])[obs]
    state = np.where(f >= 0, np.char.add('F', f.astype(str)),
                     np.where(d <= prm['start_depth'], 'start', 'mid'))
    out = pd.DataFrame(dict(state=state, day=d, clone=clone, is_start=state == 'start',
                            end=np.where(f >= 0, state, '')))
    out.insert(0, 'cell', np.arange(len(obs)))
    return out


def later_depths(arrays, prm):
    if prm['later_depths'] is not None:
        return sorted(int(x) for x in prm['later_depths'])
    d = arrays['depth']
    return sorted(int(x) for x in np.unique(d[(arrays['fate'] >= 0) & (d > prm['early_depth'])]))


def readout(arrays, prm, obs, rate):
    """Scored cells and their clone readout, by the rule of benchmark/truth.py (early day, later days, min_later)."""
    depth, fate, parent = arrays['depth'], arrays['fate'], arrays['parent']
    clone = ancestor_at(parent, depth, prm['clone_depth'])
    later = np.isin(depth, later_depths(arrays, prm)) & (fate >= 0)
    n_clone = int(clone.max()) + 1
    seen = np.zeros(len(depth), bool)
    seen[obs] = True
    cnt, exp = np.zeros((n_clone, 2)), np.zeros((n_clone, 2))
    for k in range(2):
        m = later & (fate == k)
        np.add.at(cnt[:, k], clone[m & seen], 1)
        np.add.at(exp[:, k], clone[m], rate[m])
    early = obs[(depth[obs] == prm['early_depth']) & (fate[obs] < 0)]
    rows_node = early[cnt[clone[early]].sum(1) >= prm['min_later']]
    pos = {int(v): i for i, v in enumerate(obs)}
    return dict(rows=np.array([pos[int(v)] for v in rows_node], np.int64), nodes=rows_node, clone=clone[rows_node],
                counts=cnt[clone[rows_node]], expected_counts=exp[clone[rows_node]])


def truth_arrays(arrays, prm, obs, rate, frac):
    r = readout(arrays, prm, obs, rate)
    p1 = arrays['fate_prob']
    committed = arrays['fate'] >= 0
    prop = np.where(committed, arrays['fate'], frac).astype(float)
    clone_root = ancestor_at(arrays['parent'], arrays['depth'], prm['clone_depth'])
    return dict(p_true=np.stack([1 - p1, p1], 1)[obs], p_propensity=np.stack([1 - prop, prop], 1)[obs],
                fates=np.array(['F0', 'F1']), post_decision=committed[obs], slot_node=obs.astype(np.int64),
                slot_depth=arrays['depth'][obs], slot_clone_root=clone_root[obs], observation_rate=rate[obs],
                committed_count=arrays['committed_count'][obs], scored=r['rows'], counts=r['counts'],
                expected_counts=r['expected_counts'], clone_of_scored=r['clone'],
                clone_root_p_true=np.stack([1 - p1, p1], 1)[r['clone']], min_later=np.int64(prm['min_later']))


def simulate_member(seed, prm, member, beta, workdir=None):
    """Runs stage 1 in env/bench-main and returns its arrays (a dict)."""
    prm = resolved(prm)
    with tempfile.TemporaryDirectory(dir=workdir) as tmp:
        out = os.path.join(tmp, 'member.npz')
        cmd = [BENCH_MAIN, '-I', os.path.join(HERE, 'lineagesim_clones.py'), '--stage', 'simulate', '--seed',
               str(seed), '--member', member, '--beta', repr(float(beta)), '--out', out, '--params', json.dumps(prm)]
        subprocess.run(cmd, check=True, cwd=tmp)
        z = np.load(out, allow_pickle=False)
        return {k: z[k] for k in z.files}


def write_member(out_dir, name, seed, prm, member, beta, umap=True, data=None):
    import layout as L
    import pandas as pd
    prm = resolved(prm)
    z = data if data is not None else simulate_member(seed, prm, member, beta)
    which = 'changed' if member == 'changed' else 'base'
    arrays = {k[len(which) + 1:]: z[k] for k in z if k.startswith(which + '_')}
    obs, rate = z['observed'], z['rate']
    order = np.lexsort((obs, arrays['depth'][obs]))
    obs_sorted = obs[order]
    counts = z['counts'][order]
    frac = prm['changed_frac_one'] if member == 'changed' else prm['frac_one']
    df = frame(arrays, prm, obs_sorted)
    truth = truth_arrays(arrays, prm, obs_sorted, rate, frac)
    n_sc = len(truth['scored'])
    man = dict(dataset=name, generator='benchmark/sims/lineagesim_clones.py (LineageSim ' +
               str(z['lineagesim_version']) + ', env/bench-main)', member=member, visibility=float(beta),
               visibility_parameter='beta, LineageSim\'s fate-signal strength (0: no fate signal)', seed=int(seed),
               params=prm, class_probability=frac, early_days=[prm['early_depth']],
               later_days=later_depths(arrays, prm), min_later=prm['min_later'],
               truth_rule="p_true = LineageSim's fate_prob (realised share of fate 1 among committed descendants); "
                          'readout = clone composition of later end-state cells (truth.py rule with early_days, '
                          'later_days, min_later); clone = descendants of the node at depth clone_depth',
               readout=dict(scored_cells=n_sc, scored_clones=int(len(np.unique(truth['clone_of_scored']))),
                            later_cells_per_scored_median=float(np.median(truth['counts'].sum(1))) if n_sc else None),
               thinning=json.loads(str(z['thinning'])), seconds_lineagesim=round(float(z['seconds']), 1))
    return L.write_inputs(os.path.join(out_dir, name), counts, df, ['F0', 'F1'], truth, man, umap=umap,
                          kind='counts')


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument('--stage', choices=('simulate', 'write'), default='write')
    ap.add_argument('--seed', type=int, default=0)
    ap.add_argument('--member', default='base')
    ap.add_argument('--members', nargs='+', default=['base', 'changed', 'thinned'])
    ap.add_argument('--beta', type=float, nargs='+', default=list(BETAS))
    ap.add_argument('--params', default='{}', help='JSON overrides of DEFAULTS')
    ap.add_argument('--out', default=None)
    ap.add_argument('--no-umap', action='store_true')
    a = ap.parse_args(argv)
    prm = json.loads(a.params)
    if a.stage == 'simulate':
        stage_simulate(a.seed, prm, a.member, a.beta[0], a.out)
        return 0
    out = a.out or os.path.join(ROOT, 'results', 'benchmark', 'sims', 'lineagesim')
    for member in a.members:
        for beta in a.beta:
            name = f'ls_r{a.seed}_{member}_b{int(round(100 * beta)):03d}'
            t0 = time.time()
            man = write_member(out, name, a.seed, prm, member, beta, umap=not a.no_umap)
            print(json.dumps(dict(name=name, cells=man['cells'], end_cells=man['end_cells'],
                                  start_cells=man['start_cells'], readout=man['readout'],
                                  seconds=round(time.time() - t0, 1))), flush=True)
    return 0


if __name__ == '__main__':
    sys.exit(main())
