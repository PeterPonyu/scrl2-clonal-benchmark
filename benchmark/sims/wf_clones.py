"""Wright-Fisher simulations with clones by inheritance at division (benchmark plan, sections 5 and 12: "Extend the
Wright-Fisher generator with clones by inheritance at division, keeping the truth exact"). Nothing is imported from
analysis/; the chain, the curve and the expression follow the registered generator (analysis/matrix/wf_generate.py).

The cell. Commitment x is the neutral K-type Wright-Fisher chain with population M: one step is Multinomial(M, x)/M,
drawn as a sequence of binomials. x is a bounded martingale absorbed at the corners, so P(a line of descent from the
cell is absorbed at fate k) = x_k, and with fate-independent division the expected share of its descendants absorbed
at k is x_k too. The truth of every cell is therefore its own x (truth.npz, p_true), exactly.
- A cell is a stem cell until its onset, which happens with probability `onset` per time step (memoryless,
  independently for every cell, daughters included). A stem cell keeps the start composition x0 and sits in the stem
  segment of the curve, t in [0, 0.1), at a position u drawn anew at every division. From its onset the cell moves
  along the curve at a constant speed, t = progress / P_t, starting from where it sat.
- The registered clock: a cell at t has taken round(G t^2) Wright-Fisher steps, so commitment accelerates along the
  curve as in the registered generator (a cell that left the stem segment at t_s has taken
  round(G t^2) - round(G t_s^2), at most 2 fewer). A cell that reaches t = 1 stays at the end of the curve, in the
  terminal segment [0.9, 1] at a position u drawn anew at every division, and keeps taking max(1, round(2 G / P_t))
  steps per time step (the clock's slope at 1), so that its commitment resolves. The steps depend on progress only,
  never on x, so x stays a martingale. G is 400 by default, against the registered 250: with 250 the readout
  over-stated commitment in a trial (slope 1.08 on the truth, seed 0), because the sampling design keeps few of the
  long-absorbed cells at the end; with 400 commitment happens earlier along the curve, and the slope pooled over
  seeds 0 to 5 is 0.99 (bootstrap 95% interval 0.97 to 1.02).
- The later samples follow a sampling design: each observes the cells of a progress bin (stem; ten bins of t of width
  0.1, the last holding the cells at the end) at the rate that gives the bin its share of the sample (`design`: the
  stem bin's share, the last bin's share, the rest spread evenly). Without it the stem cells and the cells resolving
  at the end pile up, and the shared pseudotime (scanpy's DPT) runs backwards: DPT drops diffusion components with
  eigenvalue >= 0.9994, and two dense piles joined by a thin continuum push the monotone component above that line.
  With cells spread along the curve, as in the registered snapshot (t uniform), DPT follows progress. The design
  depends on progress only, never on x, so it does not bias the clone readout (as a stated sampling design by
  population would not). The early sample observes every cell at the same rate.
- Start composition, as registered: counts spread as evenly as possible over the K fates, in a random order per
  founder. The changed member of a triplet gives fate 0 the share `changed_share0` of M (rounded) and spreads the rest
  as evenly as possible over the other fates, in a random order per founder.
- Expression (50 observed dimensions), as registered: A f(t) + s B x + Gaussian noise (sd 0.1), with f(t) = (t, t^2,
  sin pi t, cos pi t, sin 2 pi t, cos 2 pi t), A scaled to a curve of length 10 on [0, 1], B's columns centred and
  scaled to a mean distance of 2 between corners. s is the visibility of commitment in state (s = 0: hidden, also at
  the ends).
- Labels, as registered: 'start' (t < 0.1), 'F<k>' (t > 0.8 and x_k > 0.9), 'mid'.

The clones (population.py). Founders are barcoded at step 0, each its own clone; before that each founder has lived
`pre_steps` steps on its own (onset and chain as above), so the founders differ in progress and commitment. Every
living cell divides every `division_every` steps; both daughters inherit x, progress and clone, then evolve
independently. The early sample is taken just after division number `early_divisions` (default 1, the first), with
fraction f_early of the cells removed and observed: the candidates for scoring. Later samples at the steps `later`
observe and remove their fraction of the population, spread over the progress bins by the sampling design. `day` in
obs.csv is the step of the sample.

What a scored cell's readout measures. Its clone's later end-state cells descend from cells that split from the scored
cell's line at a division; a later cell's line evolved independently from the split value x_split, so its probability
of absorption at k is x_split,k (martingale). With the default schedule the only relative alive after the early sample
is the scored cell's sister, split at the sample itself, so x_split = the scored cell's own x (truth.npz, p_split, is
computed from the genealogy and equals p_true then). Two departures from an exact equality of readout and truth remain,
both recorded in the manifest:
- sampling: the readout counts a few later cells (truth.npz, counts) from the clone's population (expected_counts),
  and cells of one clone share their path after the split, so they are not independent draws;
- finite time: a later cell counts only once it is labelled F<k> (t > 0.8, x_k > 0.9). Given x_split, lines that
  commit to the nearer corner do so sooner, so among cells already committed the nearer fate is over-represented. The
  bias falls as the Wright-Fisher steps from the split to the later sample grow relative to M (the manifest's
  readout_on_truth_slope measures what remains).

Triplets (plan, sections 3, 12, 30 and 31), from one seed: base; changed (start composition, as above); thinned (the
base member's population observed, at every sample, at the changed member's realised numbers per label (each
fate past the decision, max_k x_k > 0.9, and the cells before it) and progress bin: the base cells of each class with
the smallest of the shared uniforms; population.member_rates with realised=True). At the early sample only the cells
with an end label are matched, per fate and bin: its cells without one are the progenitors, the same cells in all three
members. Each crossed with visibility levels s. The members share the structure stream, so base and
changed have the same cells at the same places, sampled alike.

Clone depth (the timing simulation beside the frozen verdicts, notes/benchmark/BESIDE_2026-12-01.md, item 4):
--later-scale multiplies the later samples' fractions (DEFAULTS' fractions after the first) and leaves the early
sample's (population.later_scaled); a scale other than 1 is recorded in the manifest (later_scale, and params'
fractions), and at 1 every file is written as without the option. --name gives the folder of the one dataset written
(one member at one level) in place of the generator's own name.

Usage
  env/matrix/bin/python -I benchmark/sims/wf_clones.py [--seed 0] [--K 3] [--M 100] [--visibility 0 0.5 1]
         [--members base changed thinned] [--founders 800] [--out results/benchmark/sims/wf] [--no-umap]
         [--later-scale 1] [--name <folder>]
"""
import argparse
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import layout as L  # noqa: E402
import population as P  # noqa: E402

DIM = 50
CURVE_LENGTH = 10.0
CORNER_DISTANCE = 2.0
NOISE_SD = 0.1
START_T, END_T, END_X = 0.1, 0.8, 0.9
N_BINS = 11              # progress bins of the sampling design and of the thinned member: stem, then t in tenths

DEFAULTS = dict(M=100, K=3, G=400, P_t=250, onset=0.003, pre_steps=175, founders=800, division_every=50,
                early_divisions=1, later=(325, 425), fractions=(0.5, 0.1, 0.028), design=(0.08, 0.2),
                changed_share0=None, min_later=2)


def start_counts(M, K):
    c = np.full(K, M // K)
    c[:M % K] += 1
    return c


def wf_step(c, M, rng):
    """One K-type Wright-Fisher step for counts c (n x K): the first fate, then the conditional binomials (as the
    registered generator draws it)."""
    n, K = c.shape
    out = np.zeros_like(c)
    out[:, 0] = rng.binomial(M, c[:, 0] / M)
    left_n = M - out[:, 0]
    left_p = M - c[:, 0]
    for k in range(1, K - 1):
        p = np.divide(c[:, k], left_p, out=np.zeros(n), where=left_p > 0)
        out[:, k] = rng.binomial(left_n, p)
        left_n = left_n - out[:, k]
        left_p = left_p - c[:, k]
    out[:, K - 1] = left_n
    return out


def curve(t):
    return np.stack([t, t ** 2, np.sin(np.pi * t), np.cos(np.pi * t), np.sin(2 * np.pi * t), np.cos(2 * np.pi * t)], 1)


class WFModel:
    steps_per_day = 1

    def __init__(self, seed, M=100, K=3, G=400, P_t=250, onset=0.003, pre_steps=175, design=(0.08, 0.2),
                 changed_share0=None, member='base'):
        self.seed, self.M, self.K, self.G, self.P_t = int(seed), int(M), int(K), int(G), int(P_t)
        self.k_end = max(1, int(round(2 * self.G / self.P_t)))      # steps per time step past t = 1
        share = np.full(N_BINS, (1 - design[0] - design[1]) / (N_BINS - 2))
        share[0], share[-1] = design
        self.share = share
        self.onset, self.pre_steps = float(onset), int(pre_steps)
        self.member = member
        self.share0 = changed_share0 if changed_share0 is not None else 0.5 / K
        self.rng_onset = np.random.default_rng([self.seed, 1])        # common to the members (structure)
        self.rng_wf = np.random.default_rng([self.seed, 2])           # the chain's draws
        self.rng_init = np.random.default_rng([self.seed, 3])         # common to the members (order of start counts)
        self.rng_u = np.random.default_rng([self.seed, 5])            # common to the members (segment positions)
        er = np.random.default_rng([self.seed, 4])                     # expression map, common to the members
        A = er.normal(size=(DIM, 6))
        tt = np.linspace(0, 1, 2001)
        A *= CURVE_LENGTH / np.linalg.norm(np.diff(curve(tt) @ A.T, axis=0), axis=1).sum()
        B = er.normal(size=(DIM, K))
        B -= B.mean(1, keepdims=True)
        d = np.mean([np.linalg.norm(B[:, i] - B[:, j]) for i in range(K) for j in range(i + 1, K)])
        self.A, self.B = A, B * CORNER_DISTANCE / d

    def x0_counts(self, n):
        """Start counts per founder: the registered even start (base) or fate 0 at share0 (changed). The random order
        uses one permutation of K per founder from a stream common to the members."""
        M, K = self.M, self.K
        perms = np.stack([self.rng_init.permutation(K) for _ in range(n)])
        if self.member == 'changed':
            c0 = int(round(self.share0 * M))
            rest = start_counts(M - c0, K - 1)
            out = np.zeros((n, K), np.int64)
            out[:, 0] = c0
            for i in range(n):              # the other fates take the rest in the order of the founder's permutation
                out[i, [k for k in perms[i] if k != 0]] = rest
            return out
        return start_counts(M, K)[perms]

    def init(self, n):
        st = dict(c=self.x0_counts(n), progress=np.zeros(n, np.int64), started=np.zeros(n, bool),
                  u=self.rng_u.random(n))
        self.advance(st, self.pre_steps)
        return st

    def on_division(self, st):
        """Each daughter draws a new position u in its segment (stem or terminal)."""
        st['u'] = self.rng_u.random(len(st['u']))

    def wf_steps(self, progress):
        """Wright-Fisher steps taken at this progress: round(G t^2) up to t = 1, then k_end per time step."""
        p = np.asarray(progress)
        t = np.minimum(p / self.P_t, 1.0)
        return np.rint(self.G * t ** 2).astype(np.int64) + np.maximum(p - self.P_t, 0) * self.k_end

    def sampling_rates(self, st, frac, i):
        """The sampling design (later samples only): frac times the population observed, each progress bin at the
        rate that gives it its share (capped at every cell of the bin)."""
        if i == 0:
            return np.full(len(st['u']), float(frac))
        b = self.progress_bin(st)
        n_b = np.bincount(b, minlength=N_BINS)
        with np.errstate(divide='ignore', invalid='ignore'):
            r = np.where(n_b > 0, np.minimum(1.0, frac * len(b) * self.share / n_b), 0.0)
        return r[b]

    def advance(self, st, n_steps):
        for _ in range(int(n_steps)):
            stem = np.flatnonzero(~st['started'])
            if len(stem):
                go = stem[self.rng_onset.random(len(stem)) < self.onset]
                st['started'][go] = True                 # a cell leaves the stem segment from where it sits
                st['progress'][go] = np.floor(START_T * st['u'][go] * self.P_t).astype(np.int64)
            act = np.flatnonzero(st['started'])
            if not len(act):
                continue
            p = st['progress'][act]
            todo = self.wf_steps(p + 1) - self.wf_steps(p)
            st['progress'][act] = p + 1
            for r in range(int(todo.max())):
                sel = act[todo > r]
                st['c'][sel] = wf_step(st['c'][sel], self.M, self.rng_wf)

    def fate_prob(self, st):
        return st['c'] / self.M

    def t(self, st):
        """Position on the curve: progress / P_t on the way; a stem cell at START_T * u in the stem segment; a cell
        past the end at 1 - 0.1 u in the terminal segment."""
        t = np.where(st['started'], np.minimum(st['progress'] / self.P_t, 1.0), START_T * st['u'])
        return np.where(st['progress'] >= self.P_t, 1.0 - 0.1 * st['u'], t)

    def labels(self, st):
        t, x = self.t(st), self.fate_prob(st)
        lab = np.full(len(t), 'mid', dtype=object)
        lab[t < START_T] = 'start'
        for k in range(self.K):
            lab[(t > END_T) & (x[:, k] > END_X)] = f'F{k}'
        return lab.astype(str)

    def progress_bin(self, st):
        """0 for stem cells, then 1 + tenths of progress / P_t (cells past the end in the last bin)."""
        q = np.minimum((st['progress'] * 10) // self.P_t, 9)
        return np.where(st['started'], 1 + q, 0).astype(np.int64)

    def expression(self, st, s, noise):
        return curve(self.t(st)) @ self.A.T + s * self.fate_prob(st) @ self.B.T + noise

    def truth_extra(self, st):
        return dict(t=self.t(st), progress=st['progress'], started=st['started'])


def schedule(prm):
    last = max(prm['later'])
    D = prm['division_every']
    divisions = list(range(D, last + 1, D))
    early = prm['early_divisions'] * D
    sampling = [(early, prm['fractions'][0])] + list(zip(prm['later'], prm['fractions'][1:]))
    return divisions, sampling


def simulate_member(seed, member, prm):
    model = WFModel(seed, M=prm['M'], K=prm['K'], G=prm['G'], P_t=prm['P_t'], onset=prm['onset'],
                    pre_steps=prm['pre_steps'], design=prm['design'], changed_share0=prm['changed_share0'],
                    member=member)
    divisions, sampling = schedule(prm)
    sim = P.simulate(model, prm['founders'], divisions, sampling, seed, record_generations=prm['early_divisions'])
    return model, sim


def triplet(seed, prm, members=('base', 'changed', 'thinned')):
    """The populations and observation rates of the members asked for (the thinned member needs both others'
    populations). Returns {member: (model, sim, rates)} and the thinning diagnostics."""
    out, diag = {}, None
    need_changed = 'changed' in members or 'thinned' in members
    mb, sb = simulate_member(seed, 'base', prm)
    rb, _ = P.member_rates(sb)
    if 'base' in members:
        out['base'] = (mb, sb, rb)
    if need_changed:
        mc, sc = simulate_member(seed, 'changed', prm)
        if 'changed' in members:
            out['changed'] = (mc, sc, P.member_rates(sc)[0])
        if 'thinned' in members:
            rt, diag = P.member_rates(sb, sc, n_bins=N_BINS, realised=True)
            out['thinned'] = (mb, sb, rt)
    return out, diag


def write_member(out_dir, name, seed, member, model, sim, rates, s, prm, umap=True, extra=None):
    obs_idx = P.observe(sim, rates)
    obs = L.dataset_frame(sim, obs_idx, model)
    st = L.stack_state(sim, obs_idx)
    X = model.expression(st, s, L.noise_rows(seed, sim, obs_idx, DIM, NOISE_SD))
    truth = L.truth_arrays(sim, obs_idx, rates, model, min_later=prm['min_later'])
    ends = [f'F{k}' for k in range(model.K)]
    divisions, sampling = schedule(prm)
    man = dict(dataset=name, generator='benchmark/sims/wf_clones.py', member=member, visibility=float(s),
               visibility_parameter='s (expression = A f(t) + s B x + noise)', seed=int(seed),
               params={k: (list(v) if isinstance(v, tuple) else v) for k, v in prm.items()},
               start_counts=(start_counts(model.M, model.K).tolist() if member != 'changed' else
                             [int(round(model.share0 * model.M))]
                             + start_counts(model.M - int(round(model.share0 * model.M)), model.K - 1).tolist()),
               start_counts_note='fate 0 first for the changed member; the other counts in a random order per founder',
               divisions=divisions, early_days=[sampling[0][0]], later_days=[s_ for s_, _ in sampling[1:]],
               min_later=prm['min_later'], truth_rule='p_true = x (own commitment); readout = clone composition of '
               'later end-state cells (truth.py rule with early_days, later_days, min_later)',
               readout=L.summarise_truth(truth))
    if extra:
        man.update(extra)
    return L.write_inputs(os.path.join(out_dir, name), X, obs, ends, truth, man, umap=umap)


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument('--seed', type=int, default=0)
    ap.add_argument('--K', type=int, default=DEFAULTS['K'])
    ap.add_argument('--M', type=int, default=DEFAULTS['M'])
    ap.add_argument('--founders', type=int, default=DEFAULTS['founders'])
    ap.add_argument('--visibility', type=float, nargs='+', default=[0.0, 0.5, 1.0])
    ap.add_argument('--members', nargs='+', default=['base', 'changed', 'thinned'])
    ap.add_argument('--changed-share0', type=float, default=None)
    ap.add_argument('--out', default=os.path.join(L.OUT_ROOT, 'wf'))
    ap.add_argument('--no-umap', action='store_true')
    ap.add_argument('--later-scale', type=float, default=1.0,
                    help="the later samples' fractions times this (clone depth); the early sample's unchanged")
    ap.add_argument('--name', default=None, help='the folder of the one dataset written (one member, one level)')
    a = ap.parse_args(argv)
    if a.name is not None and (len(a.members) != 1 or len(a.visibility) != 1 or not a.name.strip()
                               or os.sep in a.name or a.name in ('.', '..')):
        ap.error('--name gives the folder of one dataset: one member, one visibility, a name without a path')
    prm = dict(DEFAULTS, K=a.K, M=a.M, founders=a.founders, changed_share0=a.changed_share0)
    scaled = {}
    if a.later_scale != 1:
        try:
            prm['fractions'] = P.later_scaled(DEFAULTS['fractions'], a.later_scale)
        except ValueError as e:
            ap.error(str(e))
        scaled = dict(later_scale=dict(scale=a.later_scale, fractions_at_scale_1=list(DEFAULTS['fractions']),
                                       fractions=list(prm['fractions']), rule=P.LATER_SCALE_RULE))
    t0 = time.time()
    mem, diag = triplet(a.seed, prm, a.members)
    t_sim = time.time() - t0
    extra = dict(thinning=P.thinning_summary(diag)) if diag is not None else None
    for member in a.members:
        model, sim, rates = mem[member]
        for s in a.visibility:
            name = a.name or f'wf_M{prm["M"]:03d}_K{prm["K"]}_r{a.seed}_{member}_s{int(round(100 * s)):03d}'
            t1 = time.time()
            man = write_member(a.out, name, a.seed, member, model, sim, rates, s, prm, umap=not a.no_umap,
                               extra=dict(extra or {}, seconds_simulation_all_members=round(t_sim, 1), **scaled))
            print(json.dumps(dict(name=name, cells=man['cells'], end_cells=man['end_cells'],
                                  start_cells=man['start_cells'], readout=man['readout'],
                                  seconds=round(time.time() - t1, 1))), flush=True)
    return 0


if __name__ == '__main__':
    sys.exit(main())
