"""Known-answer tests of the rulings of gate 3's first reading (notes/benchmark/GATE3_REVIEW_2026-11-25.md; plan,
section 30): S1, the verdict levels; S2, the t-test across datasets and its level; S3, c_ref undefined where
Cov(mhat, y) <= 0; S4 and S13, claim 2's readings, the two rules for undefined bootstrap draws and the rule applied
per quantity; S7, each clone counting once in every pooled quantity (in a clone bootstrap, each copy once); S11, the
response index; S12, the cytokine slope. Synthetic numbers only.

Usage  env/matrix/bin/python -I benchmark/tests/test_gate3_rules.py      (prints each check; exits 1 on a failure)
       env/matrix/bin/python -I -m pytest -q benchmark/tests/test_gate3_rules.py
"""
import os
import sys

import numpy as np
from scipy import stats as sps

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..'))
sys.path.insert(0, os.path.join(HERE, '..', 'stageb'))
import scores as S  # noqa: E402
import stats as ST  # noqa: E402
import score_dryrun as SD  # noqa: E402
import power as PW  # noqa: E402

FAIL = []
ENDS = ['Neutrophil', 'Monocyte', 'Erythroid']


def check(name, ok, detail=''):
    print(f"{'ok  ' if ok else 'FAIL'} {name} {detail}")
    if not ok:
        FAIL.append(name)


def close(a, b, tol=1e-12):
    a, b = np.asarray(a, float), np.asarray(b, float)
    return a.shape == b.shape and bool(np.all((a == b) | (np.abs(a - b) <= tol)))


def clonal_data(seed, n_clones=60, K=3):
    """Clones of 1 to 5 scored cells; each cell's truth is its clone's later composition (2 to 11 later cells), its
    shares p and the reference m noisy readings of it, cell by cell. Labels are not 0..C-1 on purpose."""
    rng = np.random.default_rng(seed)
    size = rng.integers(1, 6, n_clones)
    of = np.repeat(np.arange(n_clones), size)
    clone = 7 * of + 3
    pi = rng.dirichlet(np.ones(K), n_clones)
    counts = np.array([rng.multinomial(n, q) for n, q in zip(rng.integers(2, 12, n_clones), pi)], float)[of]
    y = counts / counts.sum(1, keepdims=True)

    def reading(scale):
        q = np.clip(y + rng.normal(0, scale, y.shape), 0.01, None)
        return q / q.sum(1, keepdims=True)
    return clone, counts, y, reading(0.15), reading(0.1)


def with_copy(clone, c, *arrays):
    """Every cell of clone c duplicated, under the same label."""
    idx = np.r_[np.arange(len(clone)), np.flatnonzero(clone == c)]
    return (clone[idx],) + tuple(np.asarray(a)[idx] for a in arrays)


def explicit_bootstrap(P, y, m, clone, reps, seed, per_copy=True):
    """c2_block's draws (the same generator calls), each copy of a clone given a label of its own (per_copy) or,
    as the control, the weights recomputed from the draw's own labels, which merges a clone's copies."""
    uc, inv = np.unique(clone, return_inverse=True)
    members = [np.flatnonzero(inv == j) for j in range(len(uc))]
    vals = []
    for d in np.random.default_rng(seed).integers(0, len(uc), (reps, len(uc))):
        rows = np.concatenate([members[j] for j in d])
        labels = np.repeat(np.arange(len(d)), [len(members[j]) for j in d]) if per_copy else clone[rows]
        vals.append(SD.c2_quantities(P[rows], y[rows], m[rows], S.clone_weights(labels)))
    return np.array(vals)


# ----------------------------------------------------------------------------------------------------------- S2
def test_t_test_known_answers():
    y = np.array([0.1, -0.05, 0.3, 0.2, 0.15])
    r = ST.t_test(y)
    g, lt = sps.ttest_1samp(y, 0.0, alternative='greater'), sps.ttest_1samp(y, 0.0, alternative='less')
    ci = sps.ttest_1samp(y, 0.0).confidence_interval(0.95)
    check('S2 t-test: t, df = k - 1 and both one-sided p-values as scipy\'s one-sample t-test',
          close(r['t'], g.statistic) and r['df'] == 4 and close(r['p_greater'], g.pvalue) and
          close(r['p_less'], lt.pvalue), f"t {r['t']:.6f}, p {r['p_greater']:.6f} / {r['p_less']:.6f}")
    check('S2 t-test: mean, se = sd / sqrt(k) with ddof 1, and the two-sided 95% t interval',
          close(r['mu'], y.mean()) and close(r['se'], y.std(ddof=1) / np.sqrt(5)) and
          close(r['ci95'], [ci.low, ci.high]), str(r['ci95']))
    r1 = ST.t_test(y, null=0.1)
    check('S2 t-test: against another null', close(r1['p_greater'],
                                                  sps.ttest_1samp(y, 0.1, alternative='greater').pvalue))
    re = ST.random_effects(y, np.full(5, 0.01))
    check('S2: with equal within-dataset variances the weighted summary beside it is the same test',
          close(re['t'], r['t'], 1e-9) and close(re['p_greater'], r['p_greater'], 1e-9))
    Y = np.random.default_rng(1).normal(0.05, 0.1, (50, 6))
    R = ST.t_test(Y)
    rows = [ST.t_test(row) for row in Y]
    check('S2 t-test: rows of a 2-D array tested at once, as one at a time',
          all(close(R[key], [q[key] for q in rows]) for key in ('mu', 'se', 't', 'p_greater', 'p_less')) and
          close(R['ci95'][0], [q['ci95'][0] for q in rows]))
    try:
        ST.t_test([0.3])
        ok = False
    except ValueError:
        ok = True
    check('S2 t-test: one dataset is refused', ok)


def test_t_test_holds_its_level():
    """Gate 3, S2: no effect, between-dataset variance 0.01, the datasets' own variances unequal; 4,000 trials, seed 0.
    The one-sided rejection rate, in either direction, at 0.05 and at 0.05/3, at most the nominal level plus two
    Monte-Carlo standard errors (the random-effects summary with Hartung-Knapp rejected 0.115 and 0.058 in the first
    case, the review's table)."""
    n = 4000
    for name, v in (('k = 4, v = (.001, .001, .1, .1)', np.array([0.001, 0.001, 0.1, 0.1])),
                    ('k = 6, v = 3 x .001, 3 x .05', np.array([0.001] * 3 + [0.05] * 3))):
        rng = np.random.default_rng(0)
        r = ST.t_test(rng.normal(0.0, np.sqrt(0.01 + v), size=(n, len(v))))
        for a in (0.05, 0.05 / 3):
            limit = a + 2 * np.sqrt(a * (1 - a) / n)
            for side in ('p_greater', 'p_less'):
                rate = float((r[side] < a).mean())
                check(f'S2 level, {name}, {side} below {a:.4f}: at most the nominal level + 2 Monte-Carlo se',
                      rate <= limit, f'{rate:.4f} (limit {limit:.4f})')


# ----------------------------------------------------------------------------------------------------------- S1
def test_verdicts():
    V = ST.verdicts
    none = [None] * 3
    check('S1 supported by Holm over the claims: adjusted 0.03, 0.06, 0.06',
          V([0.01, 0.04, 0.03], none) == ['supported', 'not decided', 'not decided'])
    check('S1 supported: adjusted 0.03, 0.04, 0.04, all below 0.05', V([0.01, 0.02, 0.04], none) == ['supported'] * 3)
    check('S1 a claim that cannot be supported enters with p = 1 (or None) and still counts in Holm\'s factor',
          V([0.02, None, 1.0], none) == ['not decided'] * 3)
    check('S1 contradicted at a fixed 0.05/3, apart from Holm: a claim ranked last by Holm is reached',
          V([0.99, 0.01, 0.012], [0.015, None, 0.988]) == ['contradicted', 'supported', 'supported'])
    check('S1 contradicted: p = 0.03 is not below 0.05/3, the level Holm\'s last step would have given it',
          V([0.99, 0.01, 0.012], [0.03, None, 0.988]) == ['not decided', 'supported', 'supported'])
    check('S1 claim 2 has no "contradicted" (None), whatever the others', V([1.0, 1.0, 0.2], [0.001, None, 0.8])
          == ['contradicted', 'not decided', 'not decided'])
    check('S1 the fixed level is 0.05/3: p = 0.0166 contradicted, 0.0167 not',
          V([1.0, 1.0, 1.0], [0.0166, None, 0.0167]) == ['contradicted', 'not decided', 'not decided'])
    for name, args in (('both supported and contradicted', ([0.01, 1, 1], [0.001, None, None])),
                       ('a NaN p-value', ([np.nan, 1, 1], none)), ('lists of different lengths', ([0.1, 0.2], none)),
                       ('two claims', ([1.0, 1.0], [0.024, 0.026])), ('four claims', ([1.0] * 4, [None] * 4))):
        try:
            V(*args)
            ok = False
        except ValueError:
            ok = True
        check(f'S1 refused: {name}', ok)


# ----------------------------------------------------------------------------------------------------------- S3
def test_c_ref_undefined_where_cov_my_not_above_0():
    rng = np.random.default_rng(3)
    y1 = rng.uniform(0.1, 0.9, 200)
    Y = np.c_[y1, 1 - y1]
    p1 = np.clip(y1 + rng.normal(0, 0.05, 200), 0, 1)
    P = np.c_[p1, 1 - p1]
    m1 = np.clip(y1 + rng.normal(0, 0.05, 200), 0, 1)
    cases = (('Cov(mhat, y) < 0', Y[:, ::-1], False),
             ('Cov(mhat, y) = 0', np.full((200, 2), 0.5), False),
             ('Cov(mhat, y) > 0', np.c_[m1, 1 - m1], True))
    for name, M, defined in cases:
        q = SD.c2_quantities(P, Y, M)
        c = S.c_ref(P, Y, M)
        ok = (np.isfinite(q[1]) and close(q[1], q[0] / q[3]) and close(c, q[1])) if defined else \
            (np.isnan(q[1]) and np.isnan(c) and np.isfinite(q[0]) and np.isfinite(q[3]))
        check(f'S3 c_ref {"defined" if defined else "undefined (NaN)"} where {name} (c2_quantities and scores.c_ref)',
              ok, f'c_ref {q[1]:.4f}, Cov(mhat, y) {q[3]:+.2e}')


# ----------------------------------------------------------------------------------------------------- S4, S13
def test_readings_and_their_order():
    R = S.c2_reading
    nan, inf = np.nan, np.inf
    up = (0.2, 0.3)                                   # Cov(mhat, y) above 0
    for name, got, want in (
            ('1, Cov(mhat, y) includes 0', R((0.1, 0.2), (0.3, 0.7), (0.4, 0.8), (-0.1, 0.3)), 'not readable'),
            ('1 before 2', R((-0.3, -0.1), (0.3, 0.7), (0.4, 0.8), (-0.1, 0.3)), 'not readable'),
            ('2', R((-0.3, -0.1), (0.3, 0.7), (0.4, 0.8), up), 'opposite direction'),
            ('3, Cov(p, y) includes 0', R((-0.1, 0.2), (1.2, 1.5), (0.4, 0.8), up), 'not readable'),
            ('4 (S4: renamed, no longer "earlier")', R((0.1, 0.2), (1.2, 1.5), (1.1, 1.4), up),
             'c_ref above 1: not later'),
            ('5', R((0.1, 0.2), (0.3, 0.7), (0.4, 0.8), up), 'later'),
            ('6, spread ratio at 1', R((0.1, 0.2), (0.3, 0.7), (1.0, 1.6), up), 'wrong rather than late'),
            ('7, c_ref includes 1', R((0.1, 0.2), (0.8, 1.2), (0.4, 0.8), up), 'undecided'),
            ('7, c_ref below 1 and the spread ratio includes 1', R((0.1, 0.2), (0.3, 0.7), (0.8, 1.2), up),
             'undecided'),
            ('S13: a NaN interval of Cov(mhat, y), the others reading "later"',
             R((0.1, 0.2), (0.3, 0.7), (0.4, 0.8), (nan, nan)), 'not readable'),
            ('S13: every interval NaN (read "undecided" before)', R((nan, nan), (nan, nan), (nan, nan), (nan, nan)),
             'not readable'),
            ('S13: a NaN lower end of Cov(mhat, y)', R((0.1, 0.2), (0.3, 0.7), (0.4, 0.8), (nan, 0.3)), 'not readable'),
            ('S13: Cov(mhat, y) undefined under section 5.7 (infinite ends)',
             R((0.1, 0.2), (0.3, 0.7), (0.4, 0.8), (-inf, inf)), 'not readable'),
            ('S13: an undefined interval of Cov(p, y) includes 0', R((nan, nan), (0.3, 0.7), (0.4, 0.8), up),
             'not readable'),
            ('S13: an undefined interval of c_ref settles nothing', R((0.1, 0.2), (-inf, inf), (0.4, 0.8), up),
             'undecided'),
            ('S13: an undefined spread ratio with c_ref below 1', R((0.1, 0.2), (0.3, 0.7), (nan, nan), up),
             'undecided')):
        check(f'reading {name}: {want}', got == want, got)


def test_two_rules_for_undefined_draws():
    """scores.percentile_interval and boot_ci. Draws 0, 1, ..., 1999: with the k largest undefined, section 5.7's rule
    lowers the lower end by k and leaves the upper end; with the k smallest undefined, it raises the upper end by k;
    an end stays finite up to 49 undefined draws of 2,000. Section 5.3's rule: any undefined draw, no interval."""
    base = np.arange(2000.0)
    lo0, hi0 = np.quantile(base, 0.025), np.quantile(base, 0.975)
    check('S13 every draw defined: both rules give the plain percentile interval',
          close(S.percentile_interval(base), (lo0, hi0)) and
          close(S.percentile_interval(base, undefined='unbounded'), (lo0, hi0)), f'({lo0}, {hi0})')
    for k in (1, 49):
        top, bottom = base.copy(), base.copy()
        top[-k:], bottom[:k] = np.nan, np.nan
        check(f'S13 section 5.3\'s rule (void), {k} undefined: (NaN, NaN)', np.isnan(S.percentile_interval(top)).all())
        check(f'S13 section 5.7\'s rule (unbounded), the {k} largest undefined: lower end down by {k}',
              close(S.percentile_interval(top, undefined='unbounded'), (lo0 - k, hi0), 1e-9))
        check(f'S13 section 5.7\'s rule, the {k} smallest undefined: upper end up by {k}',
              close(S.percentile_interval(bottom, undefined='unbounded'), (lo0, hi0 + k), 1e-9))
    top = base.copy()
    top[-50:] = np.inf
    check('S13 section 5.7\'s rule, 50 undefined (2.5%) of 2,000: both ends infinite',
          S.percentile_interval(top, undefined='unbounded') == (-np.inf, np.inf))
    cols = np.c_[base, np.where(base < 100, np.nan, base)]
    lo, hi = S.percentile_interval(cols, undefined='unbounded')
    check('S13 per quantity: one column\'s undefined draws leave the other column\'s interval alone',
          close((lo[0], hi[0]), (lo0, hi0)) and lo[1] == -np.inf and hi[1] == np.inf)
    x = np.random.default_rng(0).normal(size=50)
    few = lambda i: np.nan if (i == 0).sum() >= 4 else x[i].mean()         # 40 of the 2,000 draws at seed 0
    many = lambda i: np.nan if (i == 0).any() else x[i].mean()             # about 64% of the draws
    void, unb = S.boot_ci(lambda i: x[i].mean(), 50), S.boot_ci(lambda i: x[i].mean(), 50, undefined='unbounded')
    check('S13 boot_ci, no undefined draw: the two rules agree', close(void, unb), str(void))
    void, unb = S.boot_ci(few, 50), S.boot_ci(few, 50, undefined='unbounded')
    check('S13 boot_ci, 2% undefined: 5.3\'s rule NaN, 5.7\'s finite and wider than without them',
          np.isnan(void).all() and np.isfinite(unb).all() and unb[0] < S.boot_ci(lambda i: x[i].mean(), 50)[0],
          f'{void} / {unb}')
    check('S13 boot_ci, most draws undefined: 5.7\'s rule gives infinite ends',
          S.boot_ci(many, 50, undefined='unbounded') == (-np.inf, np.inf))
    try:
        S.boot_ci(few, 50, undefined='drop')
        ok = False
    except ValueError:
        ok = True
    check('S13 boot_ci: an unknown rule is refused', ok)


def test_rule_per_quantity_in_c2_block():
    """A reference that carries no fate information: Cov(mhat, y) <= 0 in about half the draws, so c_ref (S3) is
    undefined there, while Cov(p, y) is defined in every draw. Its interval is the plain percentile interval of its
    draws, not voided by c_ref's; the reading is reading 1, with its plain label."""
    rng = np.random.default_rng(2)
    clone = np.repeat(np.arange(60), 3)
    y1 = rng.uniform(0.1, 0.9, 60)[clone]
    Y = np.c_[y1, 1 - y1]
    p1 = np.clip(y1 + rng.normal(0, 0.05, len(y1)), 0, 1)
    P = np.c_[p1, 1 - p1]
    m1 = rng.uniform(0.2, 0.8, len(y1))
    M = np.c_[m1, 1 - m1]
    b = SD.c2_block(P, Y, M, clone, np.ones(len(y1), bool))
    vals = explicit_bootstrap(P, Y, M, clone, SD.REPS, 0)
    und = b['draws_undefined']
    check('S13 the share of undefined draws is recorded per quantity',
          und['c_ref'] > 0.025 and und['cov_py'] == und['sd_ratio'] == und['cov_my'] == 0.0 and
          close(und['c_ref'], np.isnan(vals[:, 1]).mean()), str(und))
    check('S13 c_ref undefined in more than 2.5% of the draws: its interval has infinite ends',
          b['c_ref_ci95'] == [-np.inf, np.inf])
    check('S13 Cov(p, y)\'s interval is its own: the percentile interval of its draws',
          close(b['cov_py_ci95'], np.quantile(vals[:, 0], [0.025, 0.975])) and b['cov_py_ci95'][0] > 0,
          str(b['cov_py_ci95']))
    check('S13 the reading reads each interval: reading 1, from the interval of Cov(mhat, y)',
          b['reading'] == 'not readable' and b['cov_my_ci95'][0] <= 0, b['reading'])


# ----------------------------------------------------------------------------------------------------------- S7
def test_clone_weights():
    w = S.clone_weights(np.array([5, 5, 2, 9, 9, 9]))
    check('S7 clone weights: 1 over the clone\'s number of cells in the set',
          close(w, [.5, .5, 1, 1 / 3, 1 / 3, 1 / 3]))
    check('S7 clone weights: each clone sums to 1, the set to its number of clones',
          close(w.sum(), 3) and close(S.clone_weights(np.array(['a', 'b', 'a'])), [.5, 1, .5]))


def weighted_quantities(clone, counts, y, p, m, early, after, after_mix, p_b, counts_b):
    """Every quantity of gate 3, S7, with the clone weights of the cells given."""
    w = S.clone_weights(clone)
    out = dict(c2=SD.c2_quantities(p, y, m, w), c_ref=S.c_ref(p, y, m, w), slope=S.calibration_slope(p, y, w),
               by_fate=[v for d in SD.calibration_by_fate(p, y, ENDS, w).values() for v in d.values()],
               reliability=[[b[0], b[1], b[3]] for curve in S.reliability(p, y, 10, w) for b in curve])
    nm = SD.neu_mono_block(p, counts, ENDS, early, clone=clone)
    out['neutrophil_or_monocyte'] = [nm[k][q] for k in ('scored', 'earliest_third') for q in ('pearson', 'auroc')]
    out['response_index'] = S.response_index(p[:, 1], after, S.abundance_reference(p[:, 1], 0.5), clone=clone)
    out['mixing_ratio'] = S.mixing_response_index(p, after_mix, [0.3, 0.7, 1.0], clone=clone)[0]
    cs = S.cytokine_slope(p, p_b, counts, counts_b, clone=clone)
    out['cytokine_slope'] = [cs['slope'], cs['slope_uncorrected']]
    return out


def s7_inputs(seed):
    """clonal_data, with an earliest-third mask, a depleted run (fate 1 at half), a mixing run, and a second medium:
    each clone's composition there (counts_b, one per clone) and the cells' shares on it (p_b)."""
    clone, counts, y, p, m = clonal_data(seed)
    rng = np.random.default_rng(seed + 100)
    early = rng.random(len(clone)) < 0.6
    after = p[:, 1] + rng.uniform(0, 1, len(clone)) * (S.abundance_reference(p[:, 1], 0.5) - p[:, 1])
    mix = S.mixing_reference(p, [0.3, 0.7, 1.0])
    after_mix = p + rng.uniform(0, 1, (len(clone), 1)) * (mix - p)
    _, first, of = np.unique(clone, return_index=True, return_inverse=True)
    shift = 0.3 * y[first] + 0.7 * rng.dirichlet(np.ones(y.shape[1]), len(first))   # a change the noise leaves
    counts_b = np.array([rng.multinomial(n, q) for n, q in zip(rng.integers(10, 40, len(first)), shift)], float)[of]
    y_b = counts_b / counts_b.sum(1, keepdims=True)
    p_b = np.clip(p + 0.5 * (y_b - y) + rng.normal(0, 0.05, y.shape), 0.01, None)
    p_b /= p_b.sum(1, keepdims=True)
    return clone, counts, y, p, m, early, after, after_mix, p_b, counts_b


def test_duplicating_a_clone_changes_nothing():
    """Gate 3, S7: every cell of one clone duplicated (same label) leaves each weighted quantity unchanged; without
    the weights the same duplication moves them, so the check can see a difference."""
    args = s7_inputs(0)
    clone = args[0]
    big = int(np.unique(clone)[np.argmax(np.unique(clone, return_counts=True)[1])])
    dup = with_copy(clone, big, *args[1:])
    a, b = weighted_quantities(*args), weighted_quantities(*dup)
    for k in a:
        check(f'S7 duplicating every cell of one clone: {k} unchanged', close(a[k], b[k]), str(np.round(a[k], 6)))
    _, _, y, p, m = args[:5]
    _, _, dy, dp, dm = dup[:5]
    check('S7 control: unweighted, the same duplication moves c2\'s quantities',
          not close(SD.c2_quantities(p, y, m), SD.c2_quantities(dp, dy, dm), 1e-6))


def test_one_cell_per_clone_is_the_unweighted_form():
    """Gate 3, S7: with one cell per clone every weight is 1, and each weighted quantity is the unweighted one as it
    was computed before the ruling (the formulas are written out here)."""
    from sklearn.metrics import roc_auc_score
    rng = np.random.default_rng(4)
    n, K = 1000, 3
    one = np.arange(n)
    y = rng.dirichlet(np.ones(K), n)
    p = 0.6 * y + 0.4 * rng.dirichlet(np.ones(K), n)
    m = 0.7 * y + 0.3 * rng.dirichlet(np.ones(K), n)
    w = S.clone_weights(one)
    pc, yc, mc = p - p.mean(0), y - y.mean(0), m - m.mean(0)
    old_c2 = [(pc * yc).sum() / n, (pc * yc).sum() / (mc * yc).sum(), np.sqrt((pc * pc).sum() / (mc * mc).sum()),
              (mc * yc).sum() / n, (pc * yc).sum() / (pc * pc).sum()]           # the last: the pooled slope b
    check('S7 one cell per clone: c2_quantities as before', close(SD.c2_quantities(p, y, m, w), old_c2))
    check('S7 one cell per clone: c_ref and the pooled slope as before',
          close(S.c_ref(p, y, m, w), old_c2[1]) and close(S.calibration_slope(p, y, w),
                                                          (pc * yc).sum() / (pc * pc).sum()))
    old_fate = []
    for k in range(K):
        b = np.cov(p[:, k], y[:, k], bias=True)[0, 1] / np.var(p[:, k])
        old_fate += [b, y[:, k].mean() - b * p[:, k].mean()]
    new_fate = [v for d in SD.calibration_by_fate(p, y, ENDS, w).values() for v in d.values()]
    check('S7 one cell per clone: the per-fate slope and intercept as before', close(new_fate, old_fate))
    old_rel = []
    for k in range(K):
        parts = np.array_split(np.argsort(p[:, k], kind='stable'), 10)
        old_rel += [[p[i, k].mean(), y[i, k].mean(), len(i)] for i in parts]
    new_rel = [[b[0], b[1], b[2]] for curve in S.reliability(p, y, 10, w) for b in curve]
    check('S7 one cell per clone: the reliability curve as before (ten bins of equal count)', close(new_rel, old_rel))
    counts = np.array([rng.multinomial(int(k), q) for k, q in zip(rng.integers(2, 12, n), y)], float)
    early = rng.random(n) < 0.5
    nm = SD.neu_mono_block(p, counts, ENDS, early, clone=one)
    ok = True
    for label, mask in (('scored', np.ones(n, bool)), ('earliest_third', early)):
        tot = counts[:, 0] + counts[:, 1]
        use = mask & (tot >= 2)
        obs, pred = counts[use, 0] / tot[use], p[use, 0] / (p[use, 0] + p[use, 1])
        r = sps.pearsonr(pred, obs)[0]
        auc = roc_auc_score(obs[obs != 0.5] > 0.5, pred[obs != 0.5])
        ok &= close(nm[label]['pearson'], r) and close(nm[label]['auroc'], auc) and nm[label]['clones'] == use.sum()
    check('S7 one cell per clone: the neutrophil-or-monocyte Pearson correlation and AUROC as before', ok)
    after = p[:, 0] + rng.uniform(-0.2, 1, n) * (S.abundance_reference(p[:, 0], 0.5) - p[:, 0])
    ref = S.abundance_reference(p[:, 0], 0.5)
    keep = np.abs(ref - p[:, 0]) > 0.01
    check('S7 one cell per clone: the response index as before',
          close(S.response_index(p[:, 0], after, ref, clone=one),
                (after - p[:, 0])[keep].sum() / (ref - p[:, 0])[keep].sum()))
    counts_b = np.array([rng.multinomial(int(k), q) for k, q in zip(rng.integers(2, 12, n), m)], float)
    ya, yb = counts / counts.sum(1, keepdims=True), counts_b / counts_b.sum(1, keepdims=True)
    va = (ya * (1 - ya)).sum(1) / (counts.sum(1) - 1)
    vb = (yb * (1 - yb)).sum(1) / (counts_b.sum(1) - 1)
    dp, dy = m - p, yb - ya
    cs = S.cytokine_slope(p, m, counts, counts_b, clone=one)
    check('S7 one cell per clone: the cytokine slope, unweighted',
          close(cs['slope'], (dp * dy).sum() / ((dy * dy).sum() - (va + vb).sum())) and
          close(cs['slope_uncorrected'], (dp * dy).sum() / (dy * dy).sum()) and cs['clones'] == n)


def test_constant_shares_have_no_spread():
    """The abundance floor gives every cell the same shares. Weighted centring leaves no rounding error behind: no
    slope (NaN), no correlation (NaN), and covariances of exactly 0 (the weighted mean of a constant is not always
    the constant to the last bit, and a slope of that residue is an arbitrary number)."""
    clone, _, y, _, m = clonal_data(7)
    F = np.tile([0.1, 0.7, 0.2], (len(clone), 1))
    w = S.clone_weights(clone)
    q = SD.c2_quantities(F, y, m, w)
    by_fate = SD.calibration_by_fate(F, y, ENDS, w)
    check('constant shares: no pooled slope, no per-fate slope, no correlation (NaN)',
          np.isnan(S.calibration_slope(F, y, w)) and all(np.isnan(v['slope']) for v in by_fate.values()) and
          np.isnan(S.pearson(F[:, 0], y[:, 0], w)))
    check('constant shares: Cov(p, y) and the spread ratio exactly 0', q[0] == 0.0 and q[2] == 0.0, str(q))


def test_bootstrap_counts_each_copy_once():
    """Gate 3, S7: in a clone bootstrap a clone drawn several times contributes each copy with its own weights.
    c2_block's intervals equal those of the same draws with a label of its own for each copy; recomputing the weights
    from the draw's own labels (copies merged) gives other intervals. Duplicating every cell of a clone leaves
    c2_block, and power.c2_precision, unchanged."""
    clone, _, y, p, m = clonal_data(1, n_clones=40)
    mask = np.ones(len(clone), bool)
    b = SD.c2_block(p, y, m, clone, mask)
    copies = explicit_bootstrap(p, y, m, clone, SD.REPS, 0)
    merged = explicit_bootstrap(p, y, m, clone, SD.REPS, 0, per_copy=False)
    got = np.array([b[f'{k}_ci95'] for k in SD.C2_NAMES]).T
    check('S7 c2_block: each copy of a clone counts once (the draws with a label per copy)',
          close(got, S.percentile_interval(copies, 0.95, 'unbounded'), 1e-12))
    check('S7 control: copies merged into one clone give other intervals',
          not close(got, S.percentile_interval(merged, 0.95, 'unbounded'), 1e-6))
    big = int(np.unique(clone)[np.argmax(np.unique(clone, return_counts=True)[1])])
    dclone, dy, dp, dm = with_copy(clone, big, y, p, m)
    bd = SD.c2_block(dp, dy, dm, dclone, np.ones(len(dclone), bool))
    same = all(close(b[k], bd[k]) and close(b[f'{k}_ci95'], bd[f'{k}_ci95']) for k in SD.C2_NAMES)
    check('S7 c2_block: duplicating every cell of one clone leaves the point estimates and intervals unchanged',
          same and b['reading'] == bd['reading'] and b['clones'] == bd['clones'], b['reading'])
    a = PW.c2_precision(p, y, m, clone, mask, np.unique(clone))
    ad = PW.c2_precision(dp, dy, dm, dclone, np.ones(len(dclone), bool), np.unique(dclone))
    check('S7 power.c2_precision: duplicating every cell of one clone changes nothing',
          close(a['c_ref_halfwidth'], ad['c_ref_halfwidth']) and close(a['cov_my_ci95'], ad['cov_my_ci95']) and
          a['reference_positive'] == ad['reference_positive'], f"half-width {a['c_ref_halfwidth']:.4f}")


# ---------------------------------------------------------------------------------------------------------- S11
def test_response_index_sign_form():
    """Gate 3, S11: sum(w sign(d_ref) d_obs) / sum(w |d_ref|). Where every reference change has one sign (a depleted
    lineage) it is the index as first defined, sum(w d_obs) / sum(w d_ref), with or without clone weights; with signs
    mixed it does not cancel to 0."""
    rng = np.random.default_rng(5)
    before = rng.uniform(0.05, 0.95, 500)
    ref = S.abundance_reference(before, 0.5)
    after = before + rng.uniform(-0.3, 1.2, 500) * (ref - before)
    keep = np.abs(ref - before) > 0.01
    d_obs, d_ref = after - before, ref - before
    check('S11 one sign (a depleted lineage): the index as first defined', np.all(d_ref < 0) and
          close(S.response_index(before, after, ref), d_obs[keep].sum() / d_ref[keep].sum()))
    clone = rng.integers(0, 120, 500)
    w = S.clone_weights(clone[keep])
    check('S11 one sign, with clone weights: sum(w d_obs) / sum(w d_ref)',
          close(S.response_index(before, after, ref, clone=clone), (w * d_obs[keep]).sum() / (w * d_ref[keep]).sum()))
    b, r = np.array([0.5, 0.5]), np.array([0.6, 0.3])        # reference changes +0.1 and -0.2
    a = np.array([0.6, 0.4])                                  # the share moves with the reference in both cells
    first = (a - b).sum() / (r - b).sum()
    got = S.response_index(b, a, r)
    check('S11 mixed signs: (0.1 + 0.1) / (0.1 + 0.2) = 2/3, where the first form cancels to 0',
          close(got, 2 / 3) and close(first, 0.0), f'{got:.4f} against {first:.4f}')
    check('S11 mixed signs: a full follower 1, no movement 0, movement against the reference -1',
          close(S.response_index(b, r, r), 1) and S.response_index(b, b, r) == 0 and
          close(S.response_index(b, 2 * b - r, r), -1))
    check('S11 only cells whose reference change exceeds 0.01 count; none: NaN',
          close(S.response_index([0.5, 0.5], [0.6, 0.9], [0.6, 0.505]), 1) and
          np.isnan(S.response_index([0.5], [0.6], [0.505])))


def test_mixing_index():
    """The mixing ratio (section 6.3; S11): the fate with the largest sum of |reference change|. In this example
    fate 1's reference changes are +0.25 and -0.125 (sum of absolute values 0.375, against 0.25 and 0.125): the
    absolute sums pick it, where the signed sums would have picked fate 0."""
    F = np.array([[0.5, 0.5, 0.0], [0.0, 0.5, 0.5]])
    kept = np.array([0.2, 0.6, 1.0])
    ref = S.mixing_reference(F, kept)
    check('S11 mixing reference p\'_k = p_k w_k / sum_j p_j w_j', close(ref - F, [[-.25, .25, 0], [0, -.125, .125]]))
    Q = F.copy()
    Q[0] = ref[0]                                             # follows abundance in the first cell only
    check('S11 mixing: the fate with the largest sum of |reference change|; index (0.25 + 0) / 0.375',
          S.mixing_response_index(F, Q, kept)[1] == 1 and close(S.mixing_response_index(F, Q, kept)[0], 2 / 3))
    check('S11 mixing: shares following abundance give 1, unchanged shares 0',
          close(S.mixing_response_index(F, ref, kept)[0], 1) and S.mixing_response_index(F, F, kept)[0] == 0)
    rng = np.random.default_rng(6)
    P = rng.dirichlet(np.ones(3), 300)
    after = rng.dirichlet(np.ones(3), 300)
    one = np.array([1.0, 0.5, 1.0])
    idx, j = S.mixing_response_index(P, after, one)
    check('S11 mixing with one lineage thinned: that lineage, and the depletion index',
          j == 1 and close(idx, S.response_index(P[:, 1], after[:, 1], S.abundance_reference(P[:, 1], 0.5))))


# ---------------------------------------------------------------------------------------------------------- S12
def test_cytokine_slope():
    """Gate 3, S12: the slope through the origin of the change of shares on the change of the clones' compositions,
    its denominator corrected by the estimated sampling variance in each medium (section 5.2), the uncorrected slope
    beside."""
    # By hand. Clone 1: y_a = (3/4, 1/4), y_b = (1/4, 3/4), dp = (-0.2, 0.2); clone 2: y_a = (1/2, 1/2), y_b = (1, 0),
    # dp = (0.2, -0.2). Numerator 0.2 + 0.2; |dy|^2 = 0.5 each; variances 2 (3/16) / 3 = 1/8 (twice), 2 (1/4) / 3 = 1/6
    # and 0; corrected denominator 1 - 1/4 - 1/6 = 7/12.
    pa, pb = [[0.6, 0.4], [0.5, 0.5]], [[0.4, 0.6], [0.7, 0.3]]
    ca, cb = [[3, 1], [2, 2]], [[1, 3], [4, 0]]
    r = S.cytokine_slope(pa, pb, ca, cb)
    check('S12 by hand: slope 0.4 / (7/12), uncorrected 0.4', close(r['slope'], 0.4 * 12 / 7) and
          close(r['slope_uncorrected'], 0.4), f"{r['slope']:.6f}, {r['slope_uncorrected']:.6f}")
    r1 = S.cytokine_slope(pa, pb, ca, cb, strata_a={'day 4': np.array(ca, float)},
                          strata_b={'day 4': np.array(cb, float)})
    check('S12 one stratum per medium: the within-strata estimator is the pooled one', close(r1['slope'], r['slope']))
    pa_nan = np.r_[pa, [[np.nan, np.nan]]]
    r2 = S.cytokine_slope(pa_nan, np.r_[pb, [[0.5, 0.5]]], np.r_[ca, [[1, 1]]], np.r_[cb, [[2, 0]]])
    check('S12 a cell without a share in either run is left out', close(r2['slope'], r['slope']) and r2['cells'] == 2)
    same = S.cytokine_slope([[0.5, 0.5]] * 2, [[0.6, 0.4]] * 2, [[2, 2], [3, 1]], [[2, 2], [3, 1]])
    check('S12 no change of composition: the corrected denominator is below 0, the slope undefined (NaN)',
          np.isnan(same['slope']) and np.isnan(same['slope_uncorrected']))
    noisy = S.cytokine_slope([[0.5, 0.5]], [[0.6, 0.4]], [[1, 1]], [[2, 1]])
    check('S12 a small change against much noise: slope NaN, the uncorrected slope beside it defined',
          np.isnan(noisy['slope']) and np.isfinite(noisy['slope_uncorrected']), str(noisy))
    # Simulated clones: compositions pi_a, pi_b, 2 to 10 later cells per medium; a method whose shares change by
    # beta (pi_b - pi_a). The corrected slope recovers beta; the uncorrected one is attenuated to about
    # beta D / (D + V), D = sum |pi_b - pi_a|^2 and V the sampling variance.
    beta, C, K = 0.7, 20000, 3
    slopes, raws, expect = [], [], []
    for seed in range(5):
        rng = np.random.default_rng(seed)
        pi_a = rng.dirichlet(np.ones(K), C)
        pi_b = 0.6 * pi_a + 0.4 * rng.dirichlet(np.ones(K), C)
        n_a, n_b = rng.integers(2, 11, C), rng.integers(2, 11, C)
        c_a = np.array([rng.multinomial(n, q) for n, q in zip(n_a, pi_a)])
        c_b = np.array([rng.multinomial(n, q) for n, q in zip(n_b, pi_b)])
        base = rng.dirichlet(np.ones(K), C)
        r = S.cytokine_slope(base, base + beta * (pi_b - pi_a), c_a, c_b)
        slopes.append(r['slope'])
        raws.append(r['slope_uncorrected'])
        D = ((pi_b - pi_a) ** 2).sum()
        V = ((pi_a * (1 - pi_a)).sum(1) / n_a + (pi_b * (1 - pi_b)).sum(1) / n_b).sum()
        expect.append(beta * D / (D + V))
    se = np.std(slopes, ddof=1) / np.sqrt(len(slopes))
    check('S12 simulated clones: the corrected slope recovers beta = 0.7',
          abs(np.mean(slopes) - beta) < 3 * se, f'mean {np.mean(slopes):.4f} (se {se:.4f})')
    se_raw = np.std(np.array(raws) - np.array(expect), ddof=1) / np.sqrt(len(raws))
    check('S12 simulated clones: the uncorrected slope is attenuated to beta D / (D + V)',
          abs(np.mean(raws) - np.mean(expect)) < 3 * se_raw + 1e-3 and np.mean(raws) < 0.5 * beta,
          f'mean {np.mean(raws):.4f} against {np.mean(expect):.4f}')


def main():
    for t in (test_t_test_known_answers, test_t_test_holds_its_level, test_verdicts,
              test_c_ref_undefined_where_cov_my_not_above_0, test_readings_and_their_order,
              test_two_rules_for_undefined_draws, test_rule_per_quantity_in_c2_block, test_clone_weights,
              test_duplicating_a_clone_changes_nothing, test_one_cell_per_clone_is_the_unweighted_form,
              test_constant_shares_have_no_spread, test_bootstrap_counts_each_copy_once,
              test_response_index_sign_form, test_mixing_index,
              test_cytokine_slope):
        t()
    print('FAILED: ' + ', '.join(FAIL) if FAIL else 'all checks passed')
    return 1 if FAIL else 0


if __name__ == '__main__':
    sys.exit(main())
