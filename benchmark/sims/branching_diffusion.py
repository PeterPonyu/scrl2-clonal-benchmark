"""A diffusion on a branching potential with the committor solved numerically: the benchmark's transparent second
simulation family (plan, section 5: "a diffusion on a branching potential with the committor solved numerically is
acceptable as a transparent second family"). Nothing is imported from analysis/.

The latent cell. A position z = (x, y) in a box, moving by the overdamped Langevin equation
    dz = -grad U(z) dt + sqrt(2 D) dW,     reflected at the box's walls (Euler-Maruyama, step dt),
until it enters an end basin B_k (a disc of radius r_B around E_k), where it is absorbed: its fate is decided and it
stays in the basin (it then moves as an Ornstein-Uhlenbeck process around E_k, with the same noise, so that the end
states are clusters).

The potential U (a Y-shaped landscape, K = 2 or 3 end basins; positions in latent units):
    U = (1 - sig(y)) a x^2 + sig(y) c V_K(x / w)                  the trunk (one lateral well), then K lateral wells
        - g y                                                      a downhill drive from the start towards the ends
        - A_s exp(-|z - S|^2 / (2 s_s^2))                          the start basin at S = (0, 0)
        - A_e sum_k exp(-|z - E_k|^2 / (2 s_e^2))                  the end wells, E_k = (w_k, y_E)
        + mid sig(y) exp(-x^2 / (2 (w/4)^2))                       (K = 3 only) a ridge on the middle arm's entry
        + tilt x exp(-(y - y_J)^2 / (2 s_t^2))                     the changed member's tilt at the branch
    sig(y) = 1 / (1 + exp(-(y - y_J) / l)), V_2(u) = (u^2 - 1)^2, V_3(u) = (27/4) u^2 (u^2 - 1)^2 (barrier 1 between
    neighbouring wells), each continued beyond the outer wells (|u| > 1) by the quadratic of the same curvature. Fate
    k's arm is at w_k = -w, +w (K = 2) or -w, 0, +w (K = 3): fate 0 is the left arm, so a positive tilt pushes cells
    at the branch towards fate 0 and a negative tilt away from it. The values (LANDSCAPE) give a soft trunk (a = 0.05)
    along which the lateral position, and with it the committor, drifts gradually, a start basin shallow enough
    (A_s = 0.8) that lines are absorbed well before the later samples (deeper basins left the readout biased towards
    the nearer basin), and for K = 3 a ridge (mid = 0.40) that gives the three fates about equal committors at S.

The truth. q_k(z), the probability of reaching B_k before any other basin, solves the backward Kolmogorov equation
    D lap q_k - grad U . grad q_k = 0 outside the basins,  q_k = 1 on B_k, 0 on the other basins,
    grad q_k . n = 0 on the box's walls (reflection).
It is solved on a regular grid of cell centres (spacing h) with the square-root approximation of the generator: the
rate from a grid point to a neighbour is (D / h^2) exp(-(U_neighbour - U_here) / (2 D)). The discrete generator has
non-negative rates and rows that sum to 0, has the stationary density exp(-U/D) in detailed balance, is consistent
with D lap - grad U . grad to second order in h, and lets no probability leave the box (the walls reflect). So every q
is in [0, 1] and the q_k sum to 1. A cell's truth is q at its position (bilinear interpolation); an absorbed cell's
is the unit vector of its basin. q(z_t) is a martingale until absorption (q is harmonic for the generator), which is
what makes the clone readout an unbiased view of it, as for the Wright-Fisher generator (population.py; wf_clones.py
for the two remaining departures, sampling and finite time).

Visibility. A nuisance coordinate nu (an Ornstein-Uhlenbeck process, stationary sd `nuisance_sd`, rate
`nuisance_rate`; inherited at division, independent of the dynamics) is mixed into the lateral coordinate, which is
the one that carries the fate:  x_obs = v x + sqrt(1 - v^2) nu.  v = 1: fully visible; v = 0: hidden (the lateral
position, and with it the arms and the end basins, are invisible; only y and nu show). Since x and nu are independent,
the knob changes what the observed lateral position says about fate while the manifold stays two-dimensional.

Expression. A fixed random smooth nonlinear map of the observed latent (x_obs, y) to 50 dimensions, plus Gaussian noise
(sd 0.1): Phi(u) = L u' + W cos(Om u' + b), u' = (u - (0, 2)) / 2, with L (50 x 2) and W (50 x 64) Gaussian, Om
Gaussian with scale 1 / 0.8, b uniform; Phi is scaled so that the path S -> branch -> E_0 has length 10 at v = 1 (the
Wright-Fisher curve's length).

Labels. 'start' (not absorbed and within r_S of S), 'F<k>' (absorbed in B_k), 'mid'. Cells past the decision (for the
thinned member): absorbed, or in an arm beyond the tilt's reach (y >= y_J + 2 s_t) with max_k q_k > 0.9; the
committor alone would count the changed member's trunk cells near the branch, which its tilt commits. Progress bins:
the start disc, bins of y of width 0.5 for the cells on their way, and the absorbed cells. The later samples follow a
sampling design over these bins, as in wf_clones.py and for the same reason (absorbed cells and the start basin
otherwise pile up, and the shared DPT runs backwards); an absorbed cell's rate is the same in every basin. The
default of 1,600 founders leaves the design's rates in the arms below 1, so that the thinned member can find in the
base population most of the extra arm cells that the changed member has (not in the last bin of the favoured fate's
arm, where the design observes nearly every cell: about 50 per later sample are moved to the nearest bins). The thinned member observes, at every sample, the
changed member's realised numbers per label (each fate past the decision, and the cells before it) and progress bin
(population.member_rates with realised=True). At the early sample only the cells with an end label (absorbed; about
two fifths of the sample) are matched, per fate and bin: its cells without one are the progenitors, the same cells in
all three members.

Clones, samples and triplets as in wf_clones.py (population.py): founders start at S and live `pre_time` alone before
barcoding; divisions every `division_every`; the early sample just after the first division; later samples at `later`.
Times are in latent time units; `day` in obs.csv is the sample's time. The changed member uses the potential with
`changed_tilt` at the branch; the members share every random number (noise, nuisance, sampling uniforms), so their
paths differ only through the tilt (the sampling design's rates follow each member's own population).

Clone depth (the timing simulation beside the frozen verdicts, notes/benchmark/BESIDE_2026-12-01.md, item 4), as in
wf_clones.py: --later-scale multiplies the later samples' fractions (DEFAULTS' fractions after the first) and leaves the
early sample's (population.later_scaled); a scale other than 1 is recorded in the manifest (later_scale, and params'
fractions), and at 1 every file is written as without the option. --name gives the folder of the one dataset written.

Usage
  env/matrix/bin/python -I benchmark/sims/branching_diffusion.py [--seed 0] [--K 2] [--visibility 0 0.5 1]
         [--members base changed thinned] [--founders 800] [--out results/benchmark/sims/diffusion] [--no-umap]
         [--later-scale 1] [--name <folder>]
"""
import argparse
import json
import os
import sys
import time

import numpy as np
import scipy.sparse as sp
from scipy.interpolate import RegularGridInterpolator
from scipy.sparse.linalg import splu

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import layout as L  # noqa: E402
import population as P  # noqa: E402

DIM = 50
NOISE_SD = 0.1
PATH_LENGTH = 10.0
Y_EDGES = tuple(np.arange(0.5, 4.01, 0.5))     # bins of y for the cells on their way (between start and basins)
N_BINS = len(Y_EDGES) + 3                       # start, the y bins, absorbed

LANDSCAPE = dict(w=1.2, y_J=2.0, ell=0.35, a=0.05, c=1.0, g=0.5, A_s=0.8, s_s=0.45, y_E=4.2, A_e=0.8, s_e=0.4,
                 r_B=0.35, r_S=0.45, mid=None, tilt=0.0, s_t=0.5, box=(-2.8, 2.8, -1.0, 4.8))
MID_K3 = 0.40            # K = 3: the ridge that gives the three fates about equal committors at S
DEFAULTS = dict(K=2, D=0.2, dt=0.005, h=0.025, founders=1600, pre_time=8, division_every=3, early_divisions=1,
                later=(22, 26), fractions=(0.5, 0.025, 0.0135), design=(0.08, 0.35), changed_tilt=None,
                nuisance_sd=0.5, nuisance_rate=0.5, min_later=2, landscape=None)


class Landscape:
    def __init__(self, K=2, **kw):
        p = dict(LANDSCAPE)
        p.update(kw)
        if p['mid'] is None:
            p['mid'] = MID_K3 if int(K) == 3 else 0.0
        self.K = int(K)
        self.p = p
        for k, v in p.items():
            setattr(self, k, v)
        xs = {2: (-self.w, self.w), 3: (-self.w, 0.0, self.w)}[self.K]
        self.E = np.array([[x, self.y_E] for x in xs])
        self.S = np.array([0.0, 0.0])
        self.theta_end = 0.0

    def _sig(self, y):
        return 1.0 / (1.0 + np.exp(-(y - self.y_J) / self.ell))

    def _V(self, u):
        """The lateral wells and their derivative; beyond the outer wells (|u| > 1) continued by the quadratic with
        the same curvature (C2), so that the walls grow like x^2 rather than x^4 or x^6."""
        out = np.abs(u) > 1
        if self.K == 2:
            V, dV, k2 = (u ** 2 - 1) ** 2, 4 * u * (u ** 2 - 1), 4.0
        else:
            V, dV, k2 = 6.75 * u ** 2 * (u ** 2 - 1) ** 2, 13.5 * u * (u ** 2 - 1) * (3 * u ** 2 - 1), 27.0
        d = np.abs(u) - 1
        V = np.where(out, k2 * d ** 2, V)
        dV = np.where(out, 2 * k2 * d * np.sign(u), dV)
        return V, dV

    def U(self, x, y):
        sg = self._sig(y)
        V, _ = self._V(x / self.w)
        u = (1 - sg) * self.a * x ** 2 + sg * self.c * V - self.g * y
        u = u - self.A_s * np.exp(-(x ** 2 + y ** 2) / (2 * self.s_s ** 2))
        for ex, ey in self.E:
            u = u - self.A_e * np.exp(-((x - ex) ** 2 + (y - ey) ** 2) / (2 * self.s_e ** 2))
        if self.K == 3 and self.mid:
            u = u + self.mid * sg * np.exp(-x ** 2 / (2 * (self.w / 4) ** 2))
        if self.tilt:
            u = u + self.tilt * x * np.exp(-(y - self.y_J) ** 2 / (2 * self.s_t ** 2))
        return u

    def grad(self, x, y):
        sg = self._sig(y)
        dsg = sg * (1 - sg) / self.ell
        V, dV = self._V(x / self.w)
        gx = (1 - sg) * 2 * self.a * x + sg * self.c * dV / self.w
        gy = dsg * (self.c * V - self.a * x ** 2) - self.g
        es = self.A_s * np.exp(-(x ** 2 + y ** 2) / (2 * self.s_s ** 2)) / self.s_s ** 2
        gx = gx + es * x
        gy = gy + es * y
        for ex, ey in self.E:
            ee = self.A_e * np.exp(-((x - ex) ** 2 + (y - ey) ** 2) / (2 * self.s_e ** 2)) / self.s_e ** 2
            gx = gx + ee * (x - ex)
            gy = gy + ee * (y - ey)
        if self.K == 3 and self.mid:
            sm = (self.w / 4) ** 2
            em = self.mid * np.exp(-x ** 2 / (2 * sm))
            gx = gx - em * sg * x / sm
            gy = gy + em * dsg
        if self.tilt:
            et = np.exp(-(y - self.y_J) ** 2 / (2 * self.s_t ** 2))
            gx = gx + self.tilt * et
            gy = gy - self.tilt * x * et * (y - self.y_J) / self.s_t ** 2
        return gx, gy

    def basin_of(self, z):
        """Index of the end basin containing each point, -1 if none."""
        out = np.full(len(z), -1)
        for k, e in enumerate(self.E):
            out[((z - e) ** 2).sum(1) < self.r_B ** 2] = k
        return out


def solve_committor(land, D, h=0.025):
    """q (nx, ny, K) on the cell centres of a grid of spacing h over the box; see the module's docstring."""
    x0, x1, y0, y1 = land.box
    xs = x0 + h * (np.arange(int(round((x1 - x0) / h))) + 0.5)
    ys = y0 + h * (np.arange(int(round((y1 - y0) / h))) + 0.5)
    X, Y = np.meshgrid(xs, ys, indexing='ij')
    nx, ny = X.shape
    u = land.U(X, Y).ravel()
    idx = np.arange(nx * ny).reshape(nx, ny)
    a = np.concatenate([idx[:-1, :].ravel(), idx[:, :-1].ravel()])
    b = np.concatenate([idx[1:, :].ravel(), idx[:, 1:].ravel()])
    k_ab = D / h ** 2 * np.exp(-(u[b] - u[a]) / (2 * D))
    k_ba = D / h ** 2 * np.exp(-(u[a] - u[b]) / (2 * D))
    n = nx * ny
    Q = sp.csr_matrix((np.concatenate([k_ab, k_ba]), (np.concatenate([a, b]), np.concatenate([b, a]))), shape=(n, n))
    Q = Q - sp.diags(np.asarray(Q.sum(1)).ravel())
    basin = land.basin_of(np.stack([X.ravel(), Y.ravel()], 1))
    for k in range(land.K):
        assert (basin == k).any(), f'basin {k} holds no grid point'
    inn = basin < 0
    Q = Q.tocsr()
    A = Q[inn][:, inn].tocsc()
    Bm = Q[inn][:, ~inn]
    qB = np.eye(land.K)[basin[~inn]]
    rhs = -(Bm @ qB)
    qI = splu(A).solve(np.asarray(rhs))
    q = np.zeros((n, land.K))
    q[inn] = qI
    q[~inn] = qB
    return xs, ys, q.reshape(nx, ny, land.K), basin.reshape(nx, ny)


class Committor:
    def __init__(self, land, D, h=0.025):
        self.land = land
        self.xs, self.ys, self.q, self.basin_grid = solve_committor(land, D, h)
        self.f = [RegularGridInterpolator((self.xs, self.ys), self.q[..., k], bounds_error=False, fill_value=None)
                  for k in range(land.K)]

    def __call__(self, z, basin=None):
        """q at the points z (n, 2); points absorbed in a basin (basin >= 0, or inside one) get its unit vector."""
        z = np.asarray(z, float)
        out = np.stack([f(z) for f in self.f], 1)
        out = np.clip(out, 0.0, 1.0)
        out /= out.sum(1, keepdims=True)
        b = self.land.basin_of(z) if basin is None else basin
        out[b >= 0] = np.eye(self.land.K)[b[b >= 0]]
        return out


def em_step(land, z, D, dt, xi):
    """One Euler-Maruyama step for free points, reflected at the box's walls."""
    gx, gy = land.grad(z[:, 0], z[:, 1])
    z = z + np.stack([-gx, -gy], 1) * dt + np.sqrt(2 * D * dt) * xi
    x0, x1, y0, y1 = land.box
    for j, (lo, hi) in enumerate(((x0, x1), (y0, y1))):
        c = z[:, j]
        c = np.where(c < lo, 2 * lo - c, c)
        c = np.where(c > hi, 2 * hi - c, c)
        z[:, j] = c
    return z


def absorption_mc(land, D, dt, starts, n_paths, seed, t_max=200.0):
    """Monte Carlo of the basin reached first from each start point (the committor's known-answer check). Returns the
    frequencies (len(starts), K) and the number of paths not absorbed by t_max."""
    rng = np.random.default_rng(seed)
    freq = np.zeros((len(starts), land.K))
    left = 0
    for i, s in enumerate(starts):
        z = np.repeat(np.asarray(s, float)[None], n_paths, 0)
        fate = np.full(n_paths, -1)
        steps = int(t_max / dt)
        for _ in range(steps):
            act = np.flatnonzero(fate < 0)
            if not len(act):
                break
            z[act] = em_step(land, z[act], D, dt, rng.standard_normal((len(act), 2)))
            b = land.basin_of(z[act])
            fate[act[b >= 0]] = b[b >= 0]
        left += int((fate < 0).sum())
        for k in range(land.K):
            freq[i, k] = (fate == k).mean()
    return freq, left


class DiffusionModel:
    def __init__(self, seed, K=2, D=0.2, dt=0.005, h=0.025, pre_time=8, nuisance_sd=0.5, nuisance_rate=0.5,
                 tilt=0.0, design=(0.08, 0.35), landscape=None):
        self.seed, self.K, self.D, self.dt = int(seed), int(K), float(D), float(dt)
        share = np.full(N_BINS, (1 - design[0] - design[1]) / (N_BINS - 2))
        share[0], share[-1] = design
        self.share = share
        self.steps_per_day = int(round(1 / dt))
        self.pre_steps = int(round(pre_time / dt))
        self.nu_sd, self.nu_rate = float(nuisance_sd), float(nuisance_rate)
        self.land = Landscape(K, **dict(landscape or {}, tilt=tilt))
        self.theta = self.D / (self.land.r_B / 2) ** 2           # absorbed cells: OU around E_k, sd r_B / 2
        self.q = Committor(self.land, self.D, h)
        self.rng_noise = np.random.default_rng([self.seed, 11])   # Brownian increments, common to the members
        self.rng_nu = np.random.default_rng([self.seed, 12])      # nuisance coordinate, common to the members
        er = np.random.default_rng([self.seed, 14])               # expression map, common to the members
        self.Lm = er.normal(size=(DIM, 2))
        self.Om = er.normal(size=(64, 2)) / 0.8
        self.b = er.uniform(0, 2 * np.pi, 64)
        self.W = er.normal(size=(DIM, 64)) * np.sqrt(2 / 64)
        lw = self.land
        pts = np.concatenate([np.linspace(lw.S, [0, lw.y_J], 400), np.linspace([0, lw.y_J], lw.E[0], 400)])
        self.scale = 1.0
        self.scale = PATH_LENGTH / np.linalg.norm(np.diff(self.phi(pts), axis=0), axis=1).sum()

    def phi(self, u):
        un = (np.asarray(u, float) - np.array([0.0, 2.0])) / 2.0
        return self.scale * (un @ self.Lm.T + np.cos(un @ self.Om.T + self.b) @ self.W.T)

    def init(self, n):
        st = dict(z=np.repeat(self.land.S[None], n, 0).astype(float), basin=np.full(n, -1),
                  nu=self.rng_nu.normal(0, self.nu_sd, n))
        self.advance(st, self.pre_steps)
        return st

    def advance(self, st, n_steps):
        land, D, dt = self.land, self.D, self.dt
        E = land.E
        for _ in range(int(n_steps)):
            n = len(st['nu'])
            xi = self.rng_noise.standard_normal((n, 2))
            eta = self.rng_nu.standard_normal(n)
            free = st['basin'] < 0
            z = st['z']
            if free.any():
                zf = em_step(land, z[free], D, dt, xi[free])
                b = land.basin_of(zf)
                z[free] = zf
                fi = np.flatnonzero(free)
                st['basin'][fi[b >= 0]] = b[b >= 0]
            ab = ~free
            if ab.any():
                c = E[st['basin'][ab]]
                z[ab] = z[ab] - self.theta * (z[ab] - c) * dt + np.sqrt(2 * D * dt) * xi[ab]
            st['nu'] = st['nu'] - self.nu_rate * st['nu'] * dt + self.nu_sd * np.sqrt(2 * self.nu_rate * dt) * eta

    def fate_prob(self, st):
        return self.q(st['z'], st['basin'])

    def labels(self, st):
        lab = np.full(len(st['nu']), 'mid', dtype=object)
        near = ((st['z'] - self.land.S) ** 2).sum(1) < self.land.r_S ** 2
        lab[(st['basin'] < 0) & near] = 'start'
        for k in range(self.K):
            lab[st['basin'] == k] = f'F{k}'
        return lab.astype(str)

    def post_decision(self, st):
        """Past the decision: absorbed, or in an arm beyond the reach of the tilt (y >= y_J + 2 s_t) with a committor
        above DECISION for one fate. Cells of the trunk and of the branch stay progenitors in every member, though the
        changed member's tilt commits many of them."""
        land = self.land
        far = (st['z'][:, 1] >= land.y_J + 2 * land.s_t) & (self.fate_prob(st).max(1) > P.DECISION)
        return (st['basin'] >= 0) | far

    def progress_bin(self, st):
        """0: in the start disc; 1 + bin of y for the cells on their way; N_BINS - 1: absorbed in a basin."""
        b = 1 + np.digitize(st['z'][:, 1], Y_EDGES)
        near = ((st['z'] - self.land.S) ** 2).sum(1) < self.land.r_S ** 2
        b = np.where((st['basin'] < 0) & near, 0, b)
        return np.where(st['basin'] >= 0, N_BINS - 1, b).astype(np.int64)

    def sampling_rates(self, st, frac, i):
        """The sampling design (later samples only), as in wf_clones: frac times the population observed, each bin
        (start disc, bins of y on the way, absorbed) at the rate that gives it its share. The rate of an absorbed cell
        is the same in every basin, so the design does not change the composition the readout samples."""
        if i == 0:
            return np.full(len(st['nu']), float(frac))
        b = self.progress_bin(st)
        n_b = np.bincount(b, minlength=N_BINS)
        with np.errstate(divide='ignore', invalid='ignore'):
            r = np.where(n_b > 0, np.minimum(1.0, frac * len(b) * self.share / n_b), 0.0)
        return r[b]

    def observed_latent(self, st, v):
        return np.stack([v * st['z'][:, 0] + np.sqrt(max(0.0, 1 - v ** 2)) * st['nu'], st['z'][:, 1]], 1)

    def expression(self, st, v, noise):
        return self.phi(self.observed_latent(st, v)) + noise

    def truth_extra(self, st):
        return dict(z=st['z'], absorbed_basin=st['basin'], nuisance=st['nu'])


def default_changed_tilt(K):
    """The tilt of the changed member: about halves fate 0's committor at the start basin S, with the default landscape
    and D (K = 2: 0.500 to 0.253; K = 3: 0.332 to 0.170, the other two 0.335 to 0.306 and 0.332 to 0.525). The
    manifest records committor_at_start for every member."""
    return {2: -0.34, 3: -0.25}[K]


def schedule(prm):
    spd = int(round(1 / prm['dt']))
    last = max(prm['later'])
    D = prm['division_every']
    divisions = [int(t * spd) for t in range(D, last + 1, D)]
    early = prm['early_divisions'] * D
    sampling = [(int(early * spd), prm['fractions'][0])] + [(int(t * spd), f) for t, f in
                                                             zip(prm['later'], prm['fractions'][1:])]
    return divisions, sampling


def simulate_member(seed, member, prm):
    tilt = 0.0
    if member == 'changed':
        tilt = prm['changed_tilt'] if prm['changed_tilt'] is not None else default_changed_tilt(prm['K'])
    model = DiffusionModel(seed, K=prm['K'], D=prm['D'], dt=prm['dt'], h=prm['h'], pre_time=prm['pre_time'],
                           nuisance_sd=prm['nuisance_sd'], nuisance_rate=prm['nuisance_rate'], tilt=tilt,
                           design=prm['design'], landscape=prm['landscape'])
    divisions, sampling = schedule(prm)
    sim = P.simulate(model, prm['founders'], divisions, sampling, seed, record_generations=prm['early_divisions'])
    return model, sim


def triplet(seed, prm, members=('base', 'changed', 'thinned')):
    """As wf_clones.triplet."""
    out, diag = {}, None
    mb, sb = simulate_member(seed, 'base', prm)
    if 'base' in members:
        out['base'] = (mb, sb, P.member_rates(sb)[0])
    if 'changed' in members or 'thinned' in members:
        mc, sc = simulate_member(seed, 'changed', prm)
        if 'changed' in members:
            out['changed'] = (mc, sc, P.member_rates(sc)[0])
        if 'thinned' in members:
            rt, diag = P.member_rates(sb, sc, n_bins=N_BINS, realised=True)
            out['thinned'] = (mb, sb, rt)
    return out, diag


def write_member(out_dir, name, seed, member, model, sim, rates, v, prm, umap=True, extra=None):
    obs_idx = P.observe(sim, rates)
    obs = L.dataset_frame(sim, obs_idx, model)
    st = L.stack_state(sim, obs_idx)
    X = model.expression(st, v, L.noise_rows(seed, sim, obs_idx, DIM, NOISE_SD))
    truth = L.truth_arrays(sim, obs_idx, rates, model, min_later=prm['min_later'])
    ends = [f'F{k}' for k in range(model.K)]
    divisions, sampling = schedule(prm)
    spd = model.steps_per_day
    man = dict(dataset=name, generator='benchmark/sims/branching_diffusion.py', member=member, visibility=float(v),
               visibility_parameter='v (observed lateral coordinate = v x + sqrt(1 - v^2) nu)', seed=int(seed),
               params={k: (list(x) if isinstance(x, tuple) else x) for k, x in prm.items()},
               landscape=dict(model.land.p, K=model.K, E=model.land.E.tolist()),
               committor_at_start=model.q(model.land.S[None])[0].tolist(),
               divisions=[d / spd for d in divisions], early_days=[sampling[0][0] // spd],
               later_days=[s_ // spd for s_, _ in sampling[1:]], min_later=prm['min_later'],
               truth_rule='p_true = committor q at the cell position (unit vector once absorbed); readout = clone '
               'composition of later end-state cells (truth.py rule with early_days, later_days, min_later)',
               readout=L.summarise_truth(truth))
    if extra:
        man.update(extra)
    return L.write_inputs(os.path.join(out_dir, name), X, obs, ends, truth, man, umap=umap)


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument('--seed', type=int, default=0)
    ap.add_argument('--K', type=int, default=DEFAULTS['K'], choices=(2, 3))
    ap.add_argument('--founders', type=int, default=DEFAULTS['founders'])
    ap.add_argument('--visibility', type=float, nargs='+', default=[0.0, 0.5, 1.0])
    ap.add_argument('--members', nargs='+', default=['base', 'changed', 'thinned'])
    ap.add_argument('--changed-tilt', type=float, default=None)
    ap.add_argument('--out', default=os.path.join(L.OUT_ROOT, 'diffusion'))
    ap.add_argument('--no-umap', action='store_true')
    ap.add_argument('--later-scale', type=float, default=1.0,
                    help="the later samples' fractions times this (clone depth); the early sample's unchanged")
    ap.add_argument('--name', default=None, help='the folder of the one dataset written (one member, one level)')
    a = ap.parse_args(argv)
    if a.name is not None and (len(a.members) != 1 or len(a.visibility) != 1 or not a.name.strip()
                               or os.sep in a.name or a.name in ('.', '..')):
        ap.error('--name gives the folder of one dataset: one member, one visibility, a name without a path')
    prm = dict(DEFAULTS, K=a.K, founders=a.founders, changed_tilt=a.changed_tilt)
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
        for v in a.visibility:
            name = a.name or f'diff_K{prm["K"]}_r{a.seed}_{member}_v{int(round(100 * v)):03d}'
            t1 = time.time()
            man = write_member(a.out, name, a.seed, member, model, sim, rates, v, prm, umap=not a.no_umap,
                               extra=dict(extra or {}, seconds_simulation_all_members=round(t_sim, 1), **scaled))
            print(json.dumps(dict(name=name, cells=man['cells'], end_cells=man['end_cells'],
                                  start_cells=man['start_cells'], readout=man['readout'],
                                  seconds=round(time.time() - t1, 1))), flush=True)
    return 0


if __name__ == '__main__':
    sys.exit(main())
