"""Clones by inheritance at division, destructive sampling, the triplet's thinned member and the clone readout, shared
by the two simulation generators (wf_clones.py, branching_diffusion.py).

A model supplies the cell state and its dynamics:
    model.init(n)                    the founders' states at barcoding (time 0), as a dict of arrays (axis 0 = cell)
    model.advance(state, n_steps)    the dynamics over n model steps, in place
    model.fate_prob(state)           (n, K) exact fate probabilities (a bounded martingale along every lineage)
    model.labels(state)              'start', 'mid' or 'F<k>' per cell
    model.progress_bin(state)        an integer bin of true progress per cell (for matching the thinned member)
    model.on_division(state)         optional: redraws per-daughter attributes after a division (never the fate)
    model.post_decision(state)       optional: which cells are past the decision (default: max_k p_k > DECISION)
    model.sampling_rates(state, f, i) optional: the sampling design of sample i, a rate per cell for a target of
                                     f times the population; it must not depend on the fate (default: f for every
                                     cell)

The life of a dataset (`simulate`):
- Each founder is one clone. Divisions happen at fixed steps, for every living cell at once; both daughters inherit the
  mother's state and clone, then evolve independently. A cell's `path` holds one bit per division (its genealogy within
  the clone).
- At each sampling step, every living cell draws a uniform U from the structure stream. The cells with U < rate are
  removed (sampling destroys them); rate is f for every cell, or the model's sampling design, which may depend on a
  cell's progress but never on its fate (so that the clone readout stays unbiased). The snapshot keeps every living
  cell with its U and rate, so that any member can be observed from it afterwards.
- The structure stream (divisions, U) does not depend on the cell states, so two members simulated from one seed (the
  base and the changed member) have the same cells at the same places in the genealogy, with the same U; only their
  states differ (and, where a sampling design depends on the population, their rates).

Members of a triplet (`member_rates`):
- base and changed: a cell is observed if U < rate.
- thinned: the base member's population, with its progenitors observed exactly as in the base member, and its cells
  past the decision (model.post_decision; by default max_k p_k > DECISION) observed at the rate E_changed / N_base,
  computed per class (day, fate = argmax p, progress bin) from the two full populations: E_changed is the changed
  member's expected number observed in the class (the sum of its cells' rates), N_base the base population's count.
  So the expected number of observed cells past the decision equals the changed member's in every class, and hence
  per fate. Where the changed member has
  fewer such cells this is a random thinning of the base member's own sample (same U); where it has more, the extra
  cells are further cells of the same base population (U between the base rate and the higher rate), observed without
  removing them, so that the thinned member keeps the base member's every cell history. Where a bin cannot be matched
  (the base population has too few cells there), the rest goes to the nearest bins of the same fate; the expected
  number per fate then still equals the changed member's, and what was moved, or could not be placed at all, is
  recorded, never hidden.

The clone readout of a member (`readout`): the scored cells are the early cells that are not in an end state and whose
clone has at least `min_later` observed later end-state cells, as benchmark/truth.py defines them. For each scored
cell it returns the observed counts, their expectation given the full population (`expected_counts`), and `p_split`:
the mean, over the clone's later end-state cells in the population weighted by their observation rates, of the fate
probability at the division where that cell's line and the scored cell's line separated.
"""
import numpy as np

DECISION = 0.9           # a cell is past the decision when its exact fate probability for one fate exceeds this
LATER_SCALE_RULE = ("the later samples' fractions (params' fractions after the first) are the defaults' times "
                    "later_scale; the early sample's fraction is the default's")


def later_scaled(fractions, scale):
    """The sampling fractions with every later sample's (all but the first, the early sample's) multiplied by scale:
    the clone depth of the timing simulation beside the frozen verdicts (notes/benchmark/BESIDE_2026-12-01.md, item 4).
    The early sample is taken before any later one, so its cells and their states are the same at every scale. Each
    later sample observes the scale times its default share of the population then living (each progress bin at a rate
    capped at every cell of the bin), and so of the clones' later cells; as sampling removes what it observes, a later
    sample's population is what the samples before it left. A scale that is not positive and finite, or a later
    fraction above 1, is refused."""
    scale = float(scale)
    if not (np.isfinite(scale) and scale > 0):
        raise ValueError(f"the later samples' scale must be positive and finite, not {scale!r}")
    out = (fractions[0],) + tuple(float(f) * scale for f in fractions[1:])
    if any(f > 1 for f in out[1:]):
        raise ValueError(f'a later fraction above 1 at the scale {scale:g}: {list(out[1:])}')
    return out


def split_events(division_steps, sampling):
    """Event steps in order; at a step that has both, the division comes first (the sample is taken just after it)."""
    steps = sorted(set(division_steps) | {s for s, _ in sampling})
    return [(s, s in set(division_steps), dict(sampling).get(s)) for s in steps]


def simulate(model, n_founders, division_steps, sampling, seed, record_generations=1):
    """Runs one member. sampling: [(step, fraction), ...]; the first entry is the early sample. Returns a dict with the
    snapshots per sampling step (every living cell before removal) and the fate probabilities at the divisions of the
    first `record_generations` generations (for p_split)."""
    rs = np.random.default_rng([int(seed), 101])            # the structure stream: sampling uniforms only
    state = model.init(n_founders)
    clone = np.arange(n_founders, dtype=np.int64)
    path = np.zeros(n_founders, dtype=np.int64)
    gen = 0
    nodes = {}                                               # generation g (1-based) -> (n_founders, 2^(g-1), K)
    snaps = []
    now = 0
    for step, divide, frac in split_events(division_steps, sampling):
        model.advance(state, step - now)
        now = step
        if divide:
            if gen < record_generations:
                p = model.fate_prob(state)
                arr = np.full((n_founders, 2 ** gen, p.shape[1]), np.nan)
                arr[clone, path] = p
                nodes[gen + 1] = arr
            state = {k: np.repeat(v, 2, axis=0) for k, v in state.items()}
            if hasattr(model, 'on_division'):          # per-daughter attributes that do not touch the fate
                model.on_division(state)
            clone = np.repeat(clone, 2)
            path = np.repeat(path, 2) * 2 + np.tile(np.array([0, 1], np.int64), len(path))
            gen += 1
        if frac is not None:
            U = rs.random(len(clone))
            rate = (model.sampling_rates(state, frac, len(snaps)) if hasattr(model, 'sampling_rates')
                    else np.full(len(clone), float(frac)))
            p = model.fate_prob(state)
            post = model.post_decision(state) if hasattr(model, 'post_decision') else post_decision(p)
            snaps.append(dict(step=int(step), fraction=float(frac), rate=rate, gen=gen, clone=clone.copy(),
                              path=path.copy(), U=U, p=p, post=post, labels=model.labels(state),
                              bins=model.progress_bin(state), state={k: v.copy() for k, v in state.items()}))
            keep = U >= rate
            state = {k: v[keep] for k, v in state.items()}
            clone, path = clone[keep], path[keep]
    return dict(snaps=snaps, nodes=nodes, n_founders=n_founders, record_generations=record_generations,
                K=int(snaps[0]['p'].shape[1]))


def post_decision(p):
    return p.max(1) > DECISION


def class_counts(snap, n_bins, weights=None):
    """Counts (or summed weights, e.g. observation rates) of the cells past the decision by (fate, progress bin)."""
    K = snap['p'].shape[1]
    post = snap['post']
    fate = snap['p'].argmax(1)
    N = np.zeros((K, n_bins))
    np.add.at(N, (fate[post], snap['bins'][post]), 1.0 if weights is None else weights[post])
    return N


def fill_nearest(target, capacity):
    """Assigns each bin min(target, capacity) and moves what a full bin cannot take to the nearest bins with room, so
    that the total equals the target's wherever the capacity allows. Returns (assigned, moved, shortfall)."""
    got = np.minimum(target, capacity)
    left = float((target - got).sum())
    moved = 0.0
    if left > 1e-12:
        over = np.flatnonzero(target > capacity)
        order = np.argsort(np.min(np.abs(np.arange(len(target))[:, None] - over[None, :]), axis=1), kind='stable')
        for b in order:
            room = capacity[b] - got[b]
            if room <= 0:
                continue
            take = min(room, left)
            got[b] += take
            left -= take
            moved += take
            if left <= 1e-12:
                break
    return got, moved, max(left, 0.0)


def member_rates(base, changed=None, n_bins=None, realised=False):
    """Observation rate of every population cell at every sampling step. base only: the base (or changed) member.
    With changed: the thinned member, on the base population. Returns (rates per snapshot, diagnostics).
    realised=False (LineageSim's single pseudo-sample): the cells past the decision are observed at the changed
    member's expected numbers per (fate, bin). realised=True (Wright-Fisher and the diffusion): at every sample, the
    thinned member observes, in each label (each fate past the decision, and the cells before it) and progress bin,
    exactly as many cells as the changed member observed there: the base cells of that class with the smallest
    uniforms. At the early sample only the cells with an end label are matched, per fate and progress bin: they are
    end cells for every entrant. Its cells without one are the progenitors, and they keep the base member's
    observation, so that they are the same cells in all three members (the changed member observes the same
    population cells there, sampled alike, with its own states and labels)."""
    if changed is None:
        return [s['rate'].copy() for s in base['snaps']], None
    if realised:
        return _realised_rates(base, changed, n_bins)
    rates, diag = [], dict(days=[], expected_thinned=[], expected_changed=[], expected_base=[], moved=[],
                           shortfall=[])
    for sb, sc in zip(base['snaps'], changed['snaps']):
        assert sb['step'] == sc['step'], 'members differ in their sampling steps'
        NB = class_counts(sb, n_bins)
        EB = class_counts(sb, n_bins, sb['rate'])            # expected numbers observed past the decision, base
        EC = class_counts(sc, n_bins, sc['rate'])            # and changed member, per (fate, bin)
        # Per fate, each bin gets the changed member's expected number where the base population has the cells;
        # what a bin cannot take goes to the nearest bins of the same fate that can (diag 'moved'), so the expected
        # number per fate is the changed member's exactly unless the fate's whole base population is too small
        # (diag 'shortfall').
        T = np.zeros_like(EC)
        moved = short = 0.0
        for k in range(EC.shape[0]):
            T[k], mv, sh = fill_nearest(EC[k], NB[k])
            moved += mv
            short += sh
        with np.errstate(divide='ignore', invalid='ignore'):
            r = np.where(NB > 0, T / NB, 0.0)
        post = sb['post']
        rate = sb['rate'].copy()
        fate, b = sb['p'].argmax(1), sb['bins']
        rate[post] = r[fate[post], b[post]]
        rates.append(rate)
        diag['days'].append(sb['step'])
        diag['expected_thinned'].append(T.sum(1))
        diag['expected_changed'].append(EC.sum(1))
        diag['expected_base'].append(EB.sum(1))
        diag['moved'].append(moved)
        diag['shortfall'].append(short)
    for k in ('expected_thinned', 'expected_changed', 'expected_base'):
        diag[k] = np.array(diag[k])
    return rates, diag


def labels_of(snap):
    """Each population cell's class for the realised thinning: its fate (0..K-1) past the decision, K before it."""
    K = snap['p'].shape[1]
    return np.where(snap['post'], snap['p'].argmax(1), K)


def end_labels_of(snap):
    """Each population cell's class at the early sample: the fate (0..K-1) of its end label (state 'F<k>'), K for the
    cells without one (the progenitors)."""
    K = snap['p'].shape[1]
    lab = np.full(len(snap['U']), K, dtype=np.int64)
    for k in range(K):
        lab[snap['labels'] == f'F{k}'] = k
    return lab


def realised_counts(snap, rate, n_bins, lab=None):
    """The numbers observed (uniform below rate) per (label, progress bin): (K + 1) x n_bins. lab: each population
    cell's class (default labels_of: each fate past the decision, and the cells before it)."""
    K = snap['p'].shape[1]
    lab = labels_of(snap) if lab is None else lab
    o = snap['U'] < rate
    N = np.zeros((K + 1, n_bins))
    np.add.at(N, (lab[o], snap['bins'][o]), 1.0)
    return N


def _realised_rates(base, changed, n_bins):
    rates = []
    diag = dict(days=[], realised_thinned=[], realised_changed=[], realised_base=[], moved=[], shortfall=[])
    for i, (sb, sc) in enumerate(zip(base['snaps'], changed['snaps'])):
        assert sb['step'] == sc['step'], 'members differ in their sampling steps'
        rate = sb['rate'].copy()
        K = sb['p'].shape[1]
        # a later sample: each fate past the decision, and the cells before it, all matched; the early sample: the
        # cells with an end label, per fate, matched, and those without one (the progenitors) at the base member's rates
        lab, labc = (labels_of(sb), labels_of(sc)) if i > 0 else (end_labels_of(sb), end_labels_of(sc))
        NCo = realised_counts(sc, sc['rate'], n_bins, labc)     # the changed member's realised numbers
        NBo = realised_counts(sb, sb['rate'], n_bins, lab)      # the base member's
        matched = range(K + 1) if i > 0 else range(K)
        bins = sb['bins']
        cap = np.zeros((K + 1, n_bins))
        np.add.at(cap, (lab, bins), 1.0)                         # the base population per class
        T = NBo.copy()
        moved = short = 0.0
        for k in matched:
            T[k], mv, sh = fill_nearest(NCo[k], cap[k])
            moved += mv
            short += sh
        T = np.rint(T)
        for k in matched:
            for b in range(n_bins):
                idx = np.flatnonzero((lab == k) & (bins == b))
                if not len(idx):
                    continue
                t = int(T[k, b])
                if t <= 0:
                    rate[idx] = 0.0
                elif t >= len(idx):
                    rate[idx] = 1.0                              # every uniform is below 1
                else:
                    u = np.sort(sb['U'][idx])
                    rate[idx] = (u[t - 1] + u[t]) / 2            # exactly the t smallest uniforms below it
        rates.append(rate)
        diag['days'].append(sb['step'])
        diag['realised_thinned'].append(realised_counts(sb, rate, n_bins, lab).sum(1))
        diag['realised_changed'].append(NCo.sum(1))
        diag['realised_base'].append(NBo.sum(1))
        diag['moved'].append(moved)
        diag['shortfall'].append(short)
    for k in ('realised_thinned', 'realised_changed', 'realised_base'):
        diag[k] = np.array(diag[k])
    return rates, diag


def thinning_summary(diag):
    """The thinning diagnostics for a manifest: the numbers observed past the decision per fate, by member (expected
    numbers for LineageSim's thinning; for the realised thinning of Wright-Fisher and the diffusion, realised numbers
    per fate and, last, before the decision, summed over the later samples, and the early sample's apart, per end
    label and, last, without one)."""
    if diag is None:
        return None
    if 'realised_thinned' in diag:
        return dict(rule='realised numbers per sample, label and progress bin; at the early sample the cells with '
                    'an end label only, its cells without one (the progenitors) the base member\'s',
                    realised_thinned_per_label=diag['realised_thinned'][1:].sum(0).tolist(),
                    realised_changed_per_label=diag['realised_changed'][1:].sum(0).tolist(),
                    realised_base_per_label=diag['realised_base'][1:].sum(0).tolist(),
                    early_thinned_per_label=diag['realised_thinned'][0].tolist(),
                    early_changed_per_label=diag['realised_changed'][0].tolist(),
                    early_base_per_label=diag['realised_base'][0].tolist(),
                    moved_to_nearest_bins=diag['moved'], shortfall=diag['shortfall'])
    return dict(expected_thinned_per_fate=diag['expected_thinned'].sum(0).tolist(),
                expected_changed_per_fate=diag['expected_changed'].sum(0).tolist(),
                expected_base_per_fate=diag['expected_base'].sum(0).tolist(),
                moved_to_nearest_bins=diag['moved'], shortfall=diag['shortfall'])


def observe(sim, rates, U=None):
    """The observed cells of a member: per snapshot, the population indices with U < rate. U may be replaced (for
    Monte Carlo checks of the thinning); by default the structure stream's U is used."""
    out = []
    for i, (s, r) in enumerate(zip(sim['snaps'], rates)):
        u = s['U'] if U is None else U[i]
        out.append(np.flatnonzero(u < r))
    return out


def readout(sim, rates, obs, min_later=2):
    """Scored cells and their clone readout for one member. obs: per snapshot, the observed population indices (the
    first snapshot is the early sample). Returns a dict whose rows follow the early snapshot's observed cells that
    are scored."""
    K = sim['K']
    ends = [f'F{k}' for k in range(K)]
    nf = sim['n_founders']
    snaps = sim['snaps']
    early, later = snaps[0], snaps[1:]
    # observed later end-state cells per clone and fate
    cnt = np.zeros((nf, K))
    exp = np.zeros((nf, K))
    for s, r, o in zip(later, rates[1:], obs[1:]):
        lab = s['labels']
        for k, e in enumerate(ends):
            m = lab[o] == e
            np.add.at(cnt[:, k], s['clone'][o][m], 1)
            pm = lab == e
            np.add.at(exp[:, k], s['clone'][pm], r[pm])
    e_idx = obs[0]
    e_lab = early['labels'][e_idx]
    not_end = ~np.isin(e_lab, ends)
    e_clone = early['clone'][e_idx]
    keep = not_end & (cnt[e_clone].sum(1) >= min_later)
    rows = np.flatnonzero(keep)                       # positions among the early observed cells
    pop_rows = e_idx[keep]                            # population indices in the early snapshot
    clones = early['clone'][pop_rows]
    p_split = np.full((len(rows), K), np.nan)
    g_e = early['gen']
    nodes = sim['nodes']
    for i, (pc, cl) in enumerate(zip(early['path'][pop_rows], clones)):
        num, den = np.zeros(K), 0.0
        for s, r in zip(later, rates[1:]):
            sel = (s['clone'] == cl) & np.isin(s['labels'], ends)
            if not sel.any():
                continue
            top = s['path'][sel] >> (s['gen'] - g_e)       # each later cell's ancestor at the early sample
            val = np.empty((sel.sum(), K))
            same = top == pc
            val[same] = early['p'][pop_rows[i]]          # descends from the scored cell's own slot (thinned member)
            diff = ~same
            if diff.any():
                m = g_e - np.floor(np.log2(top[diff] ^ pc)).astype(int) - 1   # common leading bits
                if m.max() >= sim['record_generations']:
                    raise ValueError('a split happened in a generation whose fate probabilities were not recorded')
                mother = pc >> (g_e - m)
                val[diff] = np.stack([nodes[int(mm) + 1][cl, int(mo)] for mm, mo in zip(m, mother)])
            w = r[sel]
            num += (w[:, None] * val).sum(0)
            den += w.sum()
        if den > 0:
            p_split[i] = num / den
    return dict(rows=rows, pop_rows=pop_rows, clone=clones, counts=cnt[clones], expected_counts=exp[clones],
                p_split=p_split, p_true=early['p'][pop_rows])
