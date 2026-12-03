"""Scores of the benchmark (plan sections 6 and 12; notes/benchmark/A0_CHALLENGE.md; notes/benchmark/STAGE_B_TODO.md).

Pure functions on arrays; nothing here reads a dataset. Conventions:
- p: predicted shares, cells x K (rows sum to 1 over the given fates);
- y: observed clonal composition of each scored cell's clone over the same K fates (rows sum to 1);
- n: the number of later end-state cells behind each row of y;
- the unit of inference is the clone; cell-level values are averaged within clone before any clone-level statistic;
- each clone counts once in every quantity pooled over cells (gate 3, S7): a cell weighs 1 over its clone's number of
  cells in the set the quantity uses (clone_weights). Functions take these weights (w) or the clone labels (clone);
  without them every cell weighs 1, which is the same where each clone has one cell.
"""
import numpy as np


# ---------------------------------------------------------------------------------------------------- clone weights
def clone_weights(clone):
    """1 over each cell's clone's number of cells among the cells given (gate 3, S7), so that every clone's weights sum
    to 1. Give the clone labels of exactly the cells that the quantity uses. In a bootstrap of clones a clone drawn
    several times contributes each copy with its own weights, so each copy counts once: take the weights over the
    original set and index them with the draw (or give each copy a label of its own), never recompute them from the
    labels of the draw. (stagec/counts.clone_weights is another thing: a bootstrap's multiplicities.)"""
    _, inv, size = np.unique(np.asarray(clone), return_inverse=True, return_counts=True)
    return 1.0 / size[inv.reshape(-1)]


def _weights(w, n):
    return np.ones(n) if w is None else np.asarray(w, float)


# ----------------------------------------------------------------------------------------------------------- truth
def clone_codes(clone):
    """Integer clone codes, negative for no clone: integer labels as given (the discovery data: -1 for none); clone keys
    (cohort|label, as the confirmation data give them; '' or None for none) by their sorted order, never read as
    integers. Other numbers (floats) are refused, as the counting always refused them."""
    clone = np.asarray(clone)
    if np.issubdtype(clone.dtype, np.integer):
        return clone
    if clone.dtype.kind not in 'OUS':
        raise TypeError(f'clone labels of dtype {clone.dtype}: integers (negative for none) or keys (\'\' for none)')
    keys = np.array(['' if k is None else str(k) for k in clone.ravel()]).reshape(clone.shape)
    _, codes = np.unique(keys, return_inverse=True)
    return np.where(keys == '', -1, codes.reshape(clone.shape))


def clone_composition(clone, label, later, ends, rows, strata=None):
    """For each scored cell in `rows`: counts over `ends` of its clone's later end-state cells (cells with `later`
    True and a label in `ends`), and per stratum if `strata` (one value per cell) is given. Clones are integer labels
    (negative for none) or keys ('' for none; clone_codes).

    Returns counts (len(rows) x K) and, with strata, a dict stratum -> counts (len(rows) x K)."""
    clone = clone_codes(clone)
    label = np.asarray(label)
    later = np.asarray(later, bool)
    K = len(ends)
    top = int(clone.max()) + 2
    def count(mask):
        E = np.zeros((top, K))
        for j, e in enumerate(ends):
            sel = mask & (label == e) & (clone >= 0)
            np.add.at(E[:, j], clone[sel], 1)
        return E[clone[rows]]
    total = count(later)
    if strata is None:
        return total, None
    strata = np.asarray(strata)
    per = {s: count(later & (strata == s)) for s in np.unique(strata[later])}
    return total, per


# ---------------------------------------------------------------------------------------------------- brier score
def brier(p, y):
    """Sum over fates of (p_k - y_k)^2, per row."""
    return ((np.asarray(p, float) - np.asarray(y, float)) ** 2).sum(1)


def correction_pooled(y, n):
    """Multinomial sampling variance of the observed composition, estimated without bias: sum_k y_k (1 - y_k) / (n - 1).
    Requires n >= 2."""
    y = np.asarray(y, float)
    n = np.asarray(n, float)
    if np.any(n < 2):
        raise ValueError('the pooled correction needs at least 2 later cells per row')
    return (y * (1 - y)).sum(1) / (n - 1)


def correction_strata(counts_by_stratum):
    """Stratified sampling variance of the pooled composition, estimated without bias:
    sum_s (n_s / n)^2 sum_k y_sk (1 - y_sk) / (n_s - 1), over strata with n_s >= 1.
    A stratum with n_s = 1 contributes no estimable variance term; rows where any stratum has n_s = 1 are returned as
    NaN (the caller decides: pool those strata, or report the row without the correction)."""
    mats = [np.asarray(c, float) for c in counts_by_stratum.values()]
    n_s = np.stack([m.sum(1) for m in mats], 1)                    # rows x strata
    n = n_s.sum(1)
    out = np.zeros(len(n))
    bad = np.zeros(len(n), bool)
    for j, m in enumerate(mats):
        ns = n_s[:, j]
        has = ns > 0
        bad |= ns == 1
        ok = ns >= 2
        y = np.divide(m, ns[:, None], out=np.zeros_like(m), where=has[:, None])
        term = np.zeros(len(n))
        term[ok] = (ns[ok] / n[ok]) ** 2 * (y[ok] * (1 - y[ok])).sum(1) / (ns[ok] - 1)
        out += term
    out[bad] = np.nan
    return out


def correction_strata_plugin(counts_by_stratum):
    """As correction_strata, with one rule for a stratum that holds a single cell (proposed at gate 2): its term
    (1/n)^2 sum_k pi_sk (1 - pi_sk) cannot be estimated from one cell, so the clone's pooled composition over all
    strata is plugged in for pi_s, with the pooled estimate's own small-sample factor n/(n - 1). Strata with n_s >= 2
    keep their unbiased terms. Rows are never NaN."""
    mats = [np.asarray(c, float) for c in counts_by_stratum.values()]
    n_s = np.stack([m.sum(1) for m in mats], 1)
    n = n_s.sum(1)
    pooled = np.sum(mats, axis=0)
    ybar = np.divide(pooled, n[:, None], out=np.zeros_like(pooled), where=n[:, None] > 0)
    v_pool = np.divide((ybar * (1 - ybar)).sum(1) * n, n - 1, out=np.zeros(len(n)), where=n > 1)
    out = np.zeros(len(n))
    for j, m in enumerate(mats):
        ns = n_s[:, j]
        ok = ns >= 2
        one = ns == 1
        y = np.divide(m, ns[:, None], out=np.zeros_like(m), where=ns[:, None] > 0)
        term = np.zeros(len(n))
        term[ok] = (ns[ok] / n[ok]) ** 2 * (y[ok] * (1 - y[ok])).sum(1) / (ns[ok] - 1)
        term[one] = (1.0 / n[one]) ** 2 * v_pool[one]
        out += term
    return out


def plugin_overcorrection(counts_by_stratum):
    """The plug-in rule's expected over-correction per row, at the rows' own numbers of cells per stratum (plan,
    section 21). The plug-in term of a one-cell stratum estimates W + n B / (n - 1), where the stratum's own term needs
    pi_s (1 - pi_s); W is the clone's mean within-stratum variance and B its between-stratum variance, each summed over
    fates. Taking a one-cell stratum as typical of its clone (its pi_s (1 - pi_s) equal to W on average), a row with
    m one-cell strata is over-corrected by m B / (n (n - 1)) in expectation.
    B is estimated by the method of moments, pooled over the rows with at least two non-empty strata and at least one
    stratum of two or more cells: the between-stratum dispersion D = sum_s (n_s / n) |y_s - ybar|^2 has expectation
    B + sum_s (1 - n_s / n) pi_s (1 - pi_s) / n, taken as B + (S - 1) W / n with S the non-empty strata and W
    estimated without bias from the strata of two or more cells.
    Returns (expected over-correction per row, the estimate of B, the number of rows it rests on)."""
    mats = [np.asarray(c, float) for c in counts_by_stratum.values()]
    n_s = np.stack([m.sum(1) for m in mats], 1)                    # rows x strata
    n = n_s.sum(1)
    pooled = np.sum(mats, axis=0)
    ybar = np.divide(pooled, n[:, None], out=np.zeros_like(pooled), where=n[:, None] > 0)
    D = np.zeros(len(n))
    w_num = np.zeros(len(n))
    w_den = np.zeros(len(n))
    for j, m in enumerate(mats):
        ns = n_s[:, j]
        has = ns > 0
        y = np.divide(m, ns[:, None], out=np.zeros_like(m), where=has[:, None])
        D += np.where(has, ns / np.maximum(n, 1) * ((y - ybar) ** 2).sum(1), 0.0)
        ok = ns >= 2
        w_num += np.where(ok, ns * (y * (1 - y)).sum(1) * ns / np.maximum(ns - 1, 1), 0.0)
        w_den += np.where(ok, ns, 0.0)
    S = (n_s > 0).sum(1)
    use = (S >= 2) & (w_den > 0)
    W = np.divide(w_num, w_den, out=np.zeros(len(n)), where=w_den > 0)
    B = float(np.mean(D[use] - (S[use] - 1) * W[use] / n[use])) if use.any() else 0.0
    m1 = (n_s == 1).sum(1)
    over = np.divide(m1 * max(B, 0.0), n * (n - 1), out=np.zeros(len(n)), where=n > 1)
    return over, B, int(use.sum())


def corrected_brier(p, counts, counts_by_stratum=None):
    """Brier score against the observed composition, minus its sampling-noise term (pooled, or within strata with the
    plug-in rule for a stratum of one cell, as the scorer uses). Unbiased for sum_k (p_k - pi_k)^2 under multinomial
    (or stratified) sampling of the later cells, but for the plug-in's small over-correction where a stratum holds
    one cell (tests/test_gate2_rules.py)."""
    counts = np.asarray(counts, float)
    n = counts.sum(1)
    y = counts / n[:, None]
    raw = brier(p, y)
    corr = correction_pooled(y, n) if counts_by_stratum is None else correction_strata_plugin(counts_by_stratum)
    return raw - corr, raw


def by_clone(values, clone_of_row):
    """Mean of a per-row value within each clone; returns (clones, means)."""
    values = np.asarray(values, float)
    u, inv = np.unique(np.asarray(clone_of_row), return_inverse=True)
    s = np.bincount(inv, weights=values, minlength=len(u))
    c = np.bincount(inv, minlength=len(u))
    return u, s / c


def skill(score_method, score_floor):
    """1 - (mean score of the method) / (mean score of the abundance floor), both over the same clones."""
    return 1.0 - float(np.mean(score_method)) / float(np.mean(score_floor))


def floor_abundance(end_counts, rows):
    """The abundance floor: every scored cell gets the end clusters' relative sizes."""
    a = np.asarray(end_counts, float)
    return np.tile(a / a.sum(), (len(rows), 1))


# ------------------------------------------------------------------------------------------- calibration and C2
def _centre(x, w=None):
    """x (cells x fates) minus its mean over cells within each fate, the mean weighted by w where given. A fate whose
    value is the same in every cell (the abundance floor's shares) is centred to exactly 0, not to the mean's rounding
    error, so that it has no spread."""
    x = np.asarray(x, float)
    w = _weights(w, len(x))
    xc = x - (w[:, None] * x).sum(0, keepdims=True) / w.sum()
    xc[:, (x == x[:1]).all(0)] = 0.0
    return xc


def calibration_slope(p, y, w=None):
    """The pooled slope b = Cov(y, p) / Var(p), pooled over (cell, fate) pairs after centring within each fate, each
    cell weighted by w (the clone weights over the cells given; gate 3, S7). NaN where Var(p) = 0."""
    w = _weights(w, len(p))
    pc, yc = _centre(p, w), _centre(y, w)
    den = (w[:, None] * pc * pc).sum()
    return float((w[:, None] * pc * yc).sum() / den) if den > 0 else float('nan')


def c_ref(p, y, mhat, w=None):
    """Reference-scaled compression: Cov(p, y) / Cov(mhat, y), after centring within each fate, each cell weighted by
    w (the clone weights over the cells given; gate 3, S7). Undefined (NaN) where Cov(mhat, y) <= 0 (gate 3, S3)."""
    w = _weights(w, len(p))
    pc, yc, mc = _centre(p, w), _centre(y, w), _centre(mhat, w)
    cov_my = (w[:, None] * mc * yc).sum()
    return float((w[:, None] * pc * yc).sum() / cov_my) if cov_my > 0 else float('nan')


def c2_reading(cov_py_ci, cref_ci, sd_ratio_ci, cov_my_ci):
    """A method's reading in a dataset (PROTOCOL.md, section 5.7), from the 95% intervals (lo, hi) of Cov(p, y), c_ref,
    the spread ratio sd(p)/sd(mhat) and Cov(mhat, y): the first of these that holds:
    1. not readable: the interval of Cov(mhat, y) is undefined or does not lie above 0;
    2. opposite direction: the interval of Cov(p, y) lies below 0;
    3. not readable: the interval of Cov(p, y) includes 0;
    4. c_ref above 1: not later: the interval of c_ref lies above 1. c_ref = c / lambda bounds c from above only, so
       this shows no earlier separation (gate 3, S4: claim 2 has no "contradicted");
    5. later: the intervals of c_ref and of the spread ratio both lie below 1;
    6. wrong rather than late: the interval of c_ref lies below 1 and that of the spread ratio at or above 1;
    7. undecided: none of the above.
    An undefined end bounds nothing: a NaN lower end is read as minus infinity and a NaN upper end as plus infinity,
    as section 5.7's rule for undefined draws gives them, so that an undefined interval of Cov(mhat, y) is reading 1,
    not 'undecided' (gate 3, S13)."""
    def ends(ci):
        lo, hi = float(ci[0]), float(ci[1])
        return -np.inf if np.isnan(lo) else lo, np.inf if np.isnan(hi) else hi
    (py_lo, py_hi), (cr_lo, cr_hi), (sd_lo, sd_hi), (my_lo, my_hi) = map(ends, (cov_py_ci, cref_ci, sd_ratio_ci,
                                                                               cov_my_ci))
    if not (np.isfinite(my_lo) and np.isfinite(my_hi) and my_lo > 0):
        return 'not readable'                      # the reference carries no fate information here
    if py_hi < 0:
        return 'opposite direction'
    if py_lo <= 0:
        return 'not readable'
    if cr_lo > 1:
        return 'c_ref above 1: not later'
    if cr_hi < 1:
        if sd_hi < 1:
            return 'later'
        if sd_lo >= 1:
            return 'wrong rather than late'
    return 'undecided'


def reliability(p, y, bins=10, w=None):
    """Reliability curve per fate (section 5.6): the mean predicted share and the mean observed composition in `bins`
    bins of equal total weight, means and totals weighted by w (the clone weights over the cells given; gate 3, S7;
    without w, bins of equal count). A cell goes to the bin that holds the midpoint of its share's weight in the
    weighted distribution of the predicted share, so cells with the same share share a bin and a clone's cells split
    into copies that share their weight move nothing. Returns, per fate, (mean share, mean truth, cells, weight) for
    each bin that holds a cell."""
    p = np.asarray(p, float)
    y = np.asarray(y, float)
    w = _weights(w, len(p))
    out = []
    for k in range(p.shape[1]):
        u, inv = np.unique(p[:, k], return_inverse=True)
        wu = np.bincount(inv.reshape(-1), weights=w, minlength=len(u))
        mid = np.cumsum(wu) - wu / 2
        b = np.minimum((bins * mid / wu.sum()).astype(int), bins - 1)[inv.reshape(-1)]
        curve = []
        for j in range(bins):
            s = b == j
            if s.any():
                ws = w[s].sum()
                curve.append((float((w[s] * p[s, k]).sum() / ws), float((w[s] * y[s, k]).sum() / ws), int(s.sum()),
                              float(ws)))
        out.append(curve)
    return out


# ---------------------------------------------------------------------------------------- stability and response
def tv(P, Q):
    """Total-variation distance per row."""
    return 0.5 * np.abs(np.asarray(P, float) - np.asarray(Q, float)).sum(1)


# Deviation 8 (notes/benchmark/DEVIATIONS.md; the coordinating session's ruling of 2026-11-28): the abundance reference
# is the reweighting of a probability, with a pole at p = 1 / (1 - f), so a cell whose share of the lineage read before
# lies outside [-REFERENCE_TOLERANCE, 1 + REFERENCE_TOLERANCE] has no reference; within it the share is used as it is
REFERENCE_TOLERANCE = 1e-6


def has_abundance_reference(p, tol=REFERENCE_TOLERANCE):
    """Deviation 8: whether each cell's share p of the lineage read, before the perturbation, has an abundance
    reference (p within [-tol, 1 + tol])."""
    p = np.asarray(p, float)
    return (p >= -tol) & (p <= 1 + tol)


def abundance_reference(p, f):
    """The share a cell would have if it followed abundance fully, after its lineage is thinned to a fraction f:
    p' = f p / (1 - (1 - f) p)."""
    p = np.asarray(p, float)
    return f * p / (1 - (1 - f) * p)


def response_index(p_before, p_after, ref_after, min_ref_change=0.01, clone=None):
    """The response index of one fate's share (PROTOCOL.md, section 6.3; gate 3, S11): over the cells whose reference
    change d_ref = ref_after - p_before exceeds min_ref_change in absolute value,
        sum(w sign(d_ref) d_obs) / sum(w |d_ref|),    d_obs = p_after - p_before,
    0 for no response and 1 for a full one. Where every reference change has one sign (a single depleted lineage)
    this is sum(w d_obs) / sum(w d_ref), the index as first defined; with signs mixed it does not cancel towards 0 as
    that ratio can. w: the clone weights over the cells used, from `clone`, the clone labels of the rows (gate 3, S7;
    every cell weighs 1 without them). The rows are the scored cells covered in both runs. NaN where no cell's
    reference change exceeds min_ref_change."""
    d_obs = np.asarray(p_after, float) - np.asarray(p_before, float)
    d_ref = np.asarray(ref_after, float) - np.asarray(p_before, float)
    keep = np.abs(d_ref) > min_ref_change
    if not keep.any():
        return np.nan
    w = np.ones(keep.sum()) if clone is None else clone_weights(np.asarray(clone)[keep])
    return float((w * np.sign(d_ref[keep]) * d_obs[keep]).sum() / (w * np.abs(d_ref[keep])).sum())


def mixing_reference(p, kept):
    """The shares that follow abundance fully when end population k keeps a fraction kept[k] of its cells (section
    6.3, the mixing ratio): p'_k = p_k kept_k / sum_j p_j kept_j. For one lineage thinned to f, abundance_reference."""
    q = np.asarray(p, float) * np.asarray(kept, float)[None, :]
    return q / q.sum(1, keepdims=True)


def mixing_response_index(p_before, p_after, kept, min_ref_change=0.01, clone=None):
    """The mixing ratio's index (section 6.3; gate 3, S11): response_index of the fate whose reference change has the
    largest sum(w |d_ref|) over the rows (the scored cells covered in both runs; w the clone weights over them, from
    `clone`), with the reference of mixing_reference. Returns (index, the fate's column)."""
    p_before, p_after = np.asarray(p_before, float), np.asarray(p_after, float)
    ref = mixing_reference(p_before, kept)
    w = np.ones(len(p_before)) if clone is None else clone_weights(clone)
    j = int(np.argmax((w[:, None] * np.abs(ref - p_before)).sum(0)))
    return response_index(p_before[:, j], p_after[:, j], ref[:, j], min_ref_change, clone), j


def cytokine_slope(p_a, p_b, counts_a, counts_b, clone=None, strata_a=None, strata_b=None):
    """R_P on the cytokine experiment for one pair of media a and b (PROTOCOL.md, section 9.3; gate 3, S12): the slope
    through the origin of the change of the day-2 cells' shares, dp = p_b - p_a, on the change of their clones'
    compositions, dy = y_b - y_a (y = counts / n in each medium, over the same fates), pooled over cells and fates,
        slope = sum(w dp . dy) / sum(w (|dy|^2 - v_a - v_b)),
    w the clone weights over the cells used (from `clone`; gate 3, S7), v the estimated sampling variance of the
    clone's composition in a medium, summed over fates: section 5.2's estimator, sum_k y_k (1 - y_k) / (n - 1), or
    within strata with the plug-in rule for a stratum of one cell where the medium's counts by stratum (stratum ->
    counts, rows as counts) are given. Since E|dy|^2 = |pi_b - pi_a|^2 + Var(y_a) + Var(y_b), the uncorrected
    denominator sum(w |dy|^2) holds the sampling noise and its slope is attenuated; it is returned beside. The slope
    is NaN where the corrected denominator is not above 0. Rows: the day-2 cells whose clones meet the minimum of later
    cells (at least 2) in both media; those without a share in either run are left out (section 5.4).
    Returns dict(slope, slope_uncorrected, cells, clones)."""
    p_a, p_b = np.asarray(p_a, float), np.asarray(p_b, float)
    c_a, c_b = np.asarray(counts_a, float), np.asarray(counts_b, float)
    n_a, n_b = c_a.sum(1), c_b.sum(1)
    y_a, y_b = c_a / n_a[:, None], c_b / n_b[:, None]
    v_a = correction_pooled(y_a, n_a) if strata_a is None else correction_strata_plugin(strata_a)
    v_b = correction_pooled(y_b, n_b) if strata_b is None else correction_strata_plugin(strata_b)
    use = np.all(np.isfinite(p_a), 1) & np.all(np.isfinite(p_b), 1)
    if not use.any():
        return dict(slope=float('nan'), slope_uncorrected=float('nan'), cells=0, clones=0)
    w = np.ones(use.sum()) if clone is None else clone_weights(np.asarray(clone)[use])
    dp, dy = (p_b - p_a)[use], (y_b - y_a)[use]
    num = (w * (dp * dy).sum(1)).sum()
    den_raw = (w * (dy * dy).sum(1)).sum()
    den = den_raw - (w * (v_a[use] + v_b[use])).sum()
    return dict(slope=float(num / den) if den > 0 else float('nan'),
                slope_uncorrected=float(num / den_raw) if den_raw > 0 else float('nan'), cells=int(use.sum()),
                clones=int(use.sum() if clone is None else len(np.unique(np.asarray(clone)[use]))))


def pearson(x, z, w=None):
    """The Pearson correlation of x and z with cell weights w (the clone weights; gate 3, S7). NaN where either has no
    spread."""
    x, z = np.asarray(x, float), np.asarray(z, float)
    xc, zc = _centre(x[:, None], w)[:, 0], _centre(z[:, None], w)[:, 0]
    w = _weights(w, len(x))
    sxx, szz = (w * xc * xc).sum(), (w * zc * zc).sum()
    return float((w * xc * zc).sum() / np.sqrt(sxx * szz)) if sxx > 0 and szz > 0 else float('nan')


def spread(P):
    """A method's spread on the full data: mean TV between each row and the mean row (the scale of the change)."""
    P = np.asarray(P, float)
    return float(tv(P, np.tile(P.mean(0), (len(P), 1))).mean())


# ------------------------------------------------------------------------------------------------------ bootstrap
UNDEFINED_RULES = ('void', 'unbounded')


def percentile_interval(vals, level=0.95, undefined='void'):
    """The percentile interval of bootstrap values (draws along the first axis, one column per quantity where 2-D),
    under one of the protocol's two rules for a draw in which the statistic is undefined (not finite):
    - 'void', section 5.3's rule (skill): any undefined draw makes the interval undefined, (NaN, NaN);
    - 'unbounded', section 5.7's rule (the quantities of claim 2): an undefined draw is never dropped; it counts at
      minus infinity for the lower end and at plus infinity for the upper end, so an end is finite only while at most
      2.5% of the draws are undefined (with the interpolated quantiles used here, at most 49 of 2,000).
    With every draw defined the two rules give the same interval. Returns (lo, hi), floats or arrays per column."""
    if undefined not in UNDEFINED_RULES:
        raise ValueError(f'undefined={undefined!r}: one of {UNDEFINED_RULES}')
    vals = np.asarray(vals, float)
    a = (1 - level) / 2
    fin = np.isfinite(vals)
    if undefined == 'void':
        ok = fin.all(0)
        lo = np.where(ok, np.quantile(np.where(fin, vals, 0.0), a, axis=0), np.nan)
        hi = np.where(ok, np.quantile(np.where(fin, vals, 0.0), 1 - a, axis=0), np.nan)
    else:
        # an interpolation that reaches an infinite value gives NaN (inf - inf); its value is that infinity
        with np.errstate(invalid='ignore'):
            lo = np.quantile(np.where(fin, vals, -np.inf), a, axis=0)
            hi = np.quantile(np.where(fin, vals, np.inf), 1 - a, axis=0)
        lo, hi = np.where(np.isnan(lo), -np.inf, lo), np.where(np.isnan(hi), np.inf, hi)
    if vals.ndim == 1:
        return float(lo), float(hi)
    return lo, hi


def boot_ci(stat_of_index, n_units, reps=2000, seed=0, level=0.95, undefined='void'):
    """Percentile interval of a statistic recomputed on units (clones, draws, seeds) resampled with replacement, with
    the rule for a draw whose statistic is not finite chosen by `undefined` (percentile_interval): 'void', the
    default, serves section 5.3 (skill: such a draw makes the interval NaN rather than being dropped; independent
    review, finding 12); 'unbounded' serves section 5.7 (the quantities of claim 2: it counts at minus infinity for
    the lower end and plus infinity for the upper end)."""
    rng = np.random.default_rng(seed)
    vals = np.array([stat_of_index(rng.integers(0, n_units, n_units)) for _ in range(reps)], float)
    return percentile_interval(vals, level, undefined)
