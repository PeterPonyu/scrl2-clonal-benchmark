"""Statistics across datasets (PROTOCOL.md, sections 7 and 9; plan, sections 7, 12, 17 and 30).

The test of claims 1 and 2 is the one-sample t-test over the dataset-level effects, one-sided in the claim's
direction, on k - 1 degrees of freedom, k the number of datasets (t_test; gate 3, S2: the random-effects summary with
the Hartung-Knapp variance rejects above its level when a few datasets differ in precision, the t-test does not). The
random-effects summary is the weighted summary printed beside the test, not a test of a claim. Verdicts (verdicts;
gate 3, S1): "supported" by Holm's procedure over the claims at 0.05, a claim that cannot be supported entering with
p = 1; "contradicted" at a fixed 0.05 / (number of claims) per claim, tested apart from Holm's procedure. The two
directions are controlled separately, each at 0.05 familywise.

    r = t_test(y)                                 # y: one effect per dataset
    r['mu'], r['se'], r['p_greater'], r['ci95']   # t with k - 1 degrees of freedom
    s = random_effects(y, v)                      # beside it; v: each effect's squared standard error
    holm([p_C1, p_C2, p_C3])                      # adjusted p-values, in the given order
    verdicts([p_C1, p_C2, p_C3], [q_C1, None, q_C3])   # 'supported', 'contradicted' or 'not decided' per claim
    leave_one_source_out(y, v, sources)           # the test and the summary with each source's datasets left out

Between-dataset variance of the summary: REML by default (maximised directly on [0, 100 x the variance of y + max v]),
or DerSimonian-Laird. The Hartung-Knapp variance is the plain one, q / sum(w), q = sum(w (y - mu)^2) / (k - 1). The
option hk_floor=True floors q at 1 (the modification that keeps the interval no narrower than the usual one); the
protocol does not use it (nor would it repair the level: 0.083 at a nominal 0.05 in the first case of S2).
"""
import numpy as np
from scipy import optimize, stats


def tau2_dl(y, v):
    """DerSimonian-Laird estimate of the between-dataset variance."""
    y, v = np.asarray(y, float), np.asarray(v, float)
    w = 1 / v
    mu = (w * y).sum() / w.sum()
    q = (w * (y - mu) ** 2).sum()
    c = w.sum() - (w ** 2).sum() / w.sum()
    return float(max(0.0, (q - (len(y) - 1)) / c))


def restricted_loglik(t2, y, v):
    """The restricted (REML) log-likelihood of the between-dataset variance t2, up to a constant."""
    w = 1 / (np.asarray(v, float) + t2)
    mu = (w * y).sum() / w.sum()
    return float(-0.5 * (np.log(1 / w).sum() + np.log(w.sum()) + (w * (y - mu) ** 2).sum()))


def tau2_reml(y, v):
    """REML estimate of the between-dataset variance, maximised over [0, upper]."""
    y, v = np.asarray(y, float), np.asarray(v, float)
    upper = 100 * (float(np.var(y, ddof=1)) + float(v.max())) + 1e-12
    res = optimize.minimize_scalar(lambda t: -restricted_loglik(t, y, v), bounds=(0.0, upper), method='bounded',
                                   options=dict(xatol=1e-12 * max(upper, 1.0)))
    t = float(res.x)
    return 0.0 if restricted_loglik(0.0, y, v) >= restricted_loglik(t, y, v) else t


def t_test(y, null=0.0, level=0.95):
    """The one-sample t-test over the dataset-level effects y, one per dataset (gate 3, S2: the test of claims 1 and
    2): the mean, its standard error sd / sqrt(k) (sd with ddof = 1), t, df = k - 1, one-sided p-values against `null`
    in both directions (p_greater for an effect above it, p_less below) and the two-sided t interval at `level`.
    Needs k >= 2. A 2-D y is read as one set of effects per row, all rows tested at once (the level tests use this);
    the statistics, p-values and interval ends are then arrays."""
    y = np.asarray(y, float)
    k = y.shape[-1]
    if k < 2:
        raise ValueError('a t-test over datasets needs at least two datasets')
    df = k - 1
    mu = y.mean(-1)
    se = y.std(-1, ddof=1) / np.sqrt(k)
    with np.errstate(divide='ignore', invalid='ignore'):
        # all effects equal: t is infinite in the direction of the mean, undefined at the null itself
        t = np.where(se > 0, (mu - null) / np.where(se > 0, se, 1.0), np.sign(mu - null) * np.inf)
    half = stats.t.ppf(0.5 + level / 2, df) * se
    out = dict(mu=mu, se=se, t=t, p_greater=stats.t.sf(t, df), p_less=stats.t.cdf(t, df), lo=mu - half, hi=mu + half)
    out = {key: (float(val) if y.ndim == 1 else np.asarray(val)) for key, val in out.items()}
    lo, hi = out.pop('lo'), out.pop('hi')
    return dict(out, ci95=[lo, hi], k=k, df=df, level=level, test='one-sample t')


def random_effects(y, v, method='REML', hk_floor=False, null=0.0, level=0.95):
    """Random-effects summary with the Hartung-Knapp correction, printed beside the t-test (gate 3, S2). One-sided
    p-values against `null` in both directions; the two-sided interval at `level`."""
    y, v = np.asarray(y, float), np.asarray(v, float)
    k = len(y)
    if k < 2:
        raise ValueError('a random-effects summary needs at least two datasets')
    t2 = tau2_reml(y, v) if method == 'REML' else tau2_dl(y, v)
    w = 1 / (v + t2)
    mu = float((w * y).sum() / w.sum())
    q = float((w * (y - mu) ** 2).sum() / (k - 1))
    if hk_floor:
        q = max(q, 1.0)
    se = float(np.sqrt(q / w.sum()))
    t = (mu - null) / se if se > 0 else np.inf * np.sign(mu - null)
    df = k - 1
    half = stats.t.ppf(0.5 + level / 2, df) * se
    return dict(mu=mu, se=se, tau2=t2, k=k, df=df, t=float(t), p_greater=float(stats.t.sf(t, df)),
                p_less=float(stats.t.cdf(t, df)), ci95=[mu - half, mu + half], method=method, hk_floor=hk_floor,
                weights=(w / w.sum()).tolist())


def holm(p):
    """Holm's step-down adjustment; returns adjusted p-values in the given order."""
    p = np.asarray(p, float)
    m = len(p)
    order = np.argsort(p, kind='stable')
    adj = np.empty(m)
    running = 0.0
    for i, j in enumerate(order):
        running = max(running, min(1.0, (m - i) * p[j]))
        adj[j] = running
    return adj


def verdicts(p_supported, p_contradicted, alpha=0.05):
    """Each claim's verdict, for the protocol's three claims in their order (gate 3, S1).
    - "supported": Holm's procedure over the three claims at alpha (adjusted p below alpha) on p_supported, each
      claim's one-sided p-value in its stated direction; a claim that cannot be supported (no verdict, or a failed
      simulation condition) enters with p = 1, and None is read as 1;
    - "contradicted": p_contradicted below a fixed alpha / 3 for each claim on its own, apart from Holm's procedure;
      None for a claim that has no "contradicted" (claim 2) or cannot be contradicted;
    - otherwise "not decided".
    The two directions are controlled separately, each at alpha familywise. Exactly three claims are taken, since the
    fixed level and Holm's factors are those of three. A claim found both supported and contradicted means that its two
    p-values are not of opposite directions, and raises ValueError, as do a NaN and any number of claims but three."""
    ps = np.array([1.0 if p is None else float(p) for p in p_supported])
    qs = [None if q is None else float(q) for q in p_contradicted]
    m = len(ps)
    if len(qs) != m:
        raise ValueError(f'{m} p-values for "supported" and {len(qs)} for "contradicted"')
    if m != 3:
        raise ValueError(f'the three claims, not {m}: the fixed level 0.05/3 and Holm\'s factors are those of three')
    if np.isnan(ps).any() or any(q is not None and np.isnan(q) for q in qs):
        raise ValueError('a NaN p-value: a claim that cannot be supported enters with 1, one without "contradicted" '
                         'with None')
    out = []
    for i, (a, q) in enumerate(zip(holm(ps), qs)):
        sup, con = bool(a < alpha), q is not None and q < alpha / m
        if sup and con:
            raise ValueError(f'claim {i + 1} is both supported and contradicted')
        out.append('supported' if sup else 'contradicted' if con else 'not decided')
    return out


def leave_one_source_out(y, v, sources, **kw):
    """The test and the summary beside it with the datasets of each source left out in turn (plan, section 17).
    Returns {source: dict(t_test=..., random_effects=...)} (keywords go to random_effects); a source whose removal
    leaves fewer than two datasets gets None."""
    y, v, sources = np.asarray(y, float), np.asarray(v, float), np.asarray(sources)
    out = {}
    for s in dict.fromkeys(sources.tolist()):
        keep = sources != s
        out[s] = dict(t_test=t_test(y[keep]), random_effects=random_effects(y[keep], v[keep], **kw)) \
            if keep.sum() >= 2 else None
    return out
