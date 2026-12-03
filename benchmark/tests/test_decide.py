"""Known-answer tests of the decision code (benchmark/decide.py; notes/benchmark/PROTOCOL.md, sections 7 and 9).

The expected values are worked by hand, at the thresholds. Most cases use three seeds or three sources, whose t-test
has 2 degrees of freedom and closed forms: the upper tail sf(t) = 1/2 - t / (2 sqrt(t^2 + 2)) and the quantile at q,
(2q - 1) / sqrt(2q(1 - q)); four datasets have 3 degrees of freedom, sf(t) = 1/2 - (u / (1 + u^2) + arctan u) / pi
with u = t / sqrt(3). Data of the form m - s sqrt(3), m, m + s sqrt(3) have mean m and standard error s exactly. These
closed forms stand in the tests for the arithmetic done by hand; the code uses scipy's t distribution.
Run: env/matrix/bin/python -I -m pytest -q benchmark/tests/test_decide.py
     env/matrix/bin/python -I benchmark/tests/test_decide.py      (prints each check)
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
import decide as D  # noqa: E402
import stats as BS  # noqa: E402

FAIL = []
ALL = D.CLAIM23


def check(name, ok, detail=''):
    print(('ok   ' if ok else 'FAIL ') + name + (f'  ({detail})' if detail else ''))
    if not ok:
        FAIL.append(name)


def close(a, b, tol=1e-9):
    return a is not None and b is not None and abs(a - b) < tol


def raises(f, *a, **k):
    try:
        f(*a, **k)
    except ValueError:
        return True
    return False


def sf2(t):                       # the upper tail of the t distribution with 2 degrees of freedom
    return 0.5 - t / (2 * np.sqrt(t * t + 2))


def q2(q):                        # its quantile at q
    return (2 * q - 1) / np.sqrt(2 * q * (1 - q))


def sf3(t):                       # the upper tail with 3 degrees of freedom
    u = t / np.sqrt(3)
    return 0.5 - (u / (1 + u * u) + np.arctan(u)) / np.pi


def three(m, se):                 # three values with mean m and standard error se
    s = se * np.sqrt(3)
    return [m - s, m, m + s]


def rec(R_B, R_P, evaluated=None):
    return dict(R_B=list(R_B), R_P=list(R_P), evaluated=[True] * len(R_B) if evaluated is None else list(evaluated))


# Three seeds each. OUT: |R_B| 0.7, 0.8, 0.9 (mean 0.8, SE 0.1/sqrt 3, t = 6 sqrt 3 for > 0.2: p_B = sf(10.392) =
# 0.004566), R_P 0.1, 0.2, 0.3 (t = -3 sqrt 3 for < 0.5: p_P = sf(5.196) = 0.017549): p_out = 2 p_B = 0.009132,
# p_in = 1 (|R_B| above 0.2 on its seeds).
OUT = rec([0.7, 0.8, 0.9], [0.1, 0.2, 0.3])
P_OUT = 2 * sf2(6 * np.sqrt(3))
# IN: |R_B| 0.09, 0.10, 0.11 (t = -10 sqrt 3 for < 0.2), R_P 1.4, 1.5, 1.6 (t = 10 sqrt 3 for > 0.5): p_in = sf(17.32)
# = 0.001658 (both tests alike). MID: the same R_B, R_P 0.9, 1.0, 1.1 (t = 5 sqrt 3): p'_P = sf(8.660) = 0.006537, the
# larger of the two, against p'_B = 0.001658.
IN = rec([0.09, 0.10, 0.11], [1.4, 1.5, 1.6])
P_IN = sf2(10 * np.sqrt(3))
MID = rec([0.09, 0.10, 0.11], [0.9, 1.0, 1.1])
P_MID = sf2(5 * np.sqrt(3))
# The hidden level: d = R_P - R_B with mean 0 and SE 0.01 (90% interval +-0.0292, bounded), mean 0 and SE 0.2
# (neither), mean 0.5 and SE 0.01 (departs).
BOUNDED = rec([0, 0, 0], three(0.0, 0.01))
NEITHER = rec([0, 0, 0], three(0.0, 0.2))
DEPARTS = rec([0, 0, 0], three(0.5, 0.01))


def fam(**over):
    """A family in which every claim entrant is OUT, except those named."""
    return {e: over.get(e, OUT) for e in ALL}


def hidden(**over):
    return {e: over.get(e, BOUNDED) for e in ALL}


# ----------------------------------------------------------------------------------------------- the median entrant
def test_median_log():
    check('the median on the log scale, odd: the middle logarithm', close(D.median_log([1, 4, 2]), np.log(2)))
    check('the median on the log scale, even: the mean of the two middle logarithms',
          close(D.median_log([1, 2, 8, 16]), (np.log(2) + np.log(8)) / 2))
    check('a median over entrants with one undefined is undefined',
          np.isnan(D.median_over({'a': 1.0, 'b': np.nan}, ['a', 'b'])))
    check('on the log scale a ratio of 0 or infinity is no value',
          np.isnan(D.median_over({'a': 1.0, 'b': 0.0}, ['a', 'b'], log=True)) and
          np.isnan(D.median_over({'a': 1.0, 'b': np.inf}, ['a', 'b'], log=True)))


# ----------------------------------------------------------------------------------------------------------- claim 1
def ran(spread_pca=0.1, spread_umap=0.1, pca=True, umap=True):
    """An entrant's runs on all cells (claim 1): finished in each space, with the spread of its shares."""
    return dict(pca=pca, umap=umap, spread_pca=spread_pca, spread_umap=spread_umap)


RUNS = {e: ran() for e in D.CLAIM1}


def test_claim1():
    check('claim 1: four entrants, FateCompass not among them (it does not read the space it is given)',
          D.CLAIM1 == ('cellrank', 'palantir', 'pba', 'statot'))
    r = {'cellrank': [2.0, 1.0, 4.0, 1.0], 'palantir': [1.0, np.nan, 2.0, 1.0], 'pba': [4.0, 1.0, 1.0, 1.0],
         'statot': [9.0, 9.0, 9.0, 9.0]}
    runs = dict(RUNS, statot=ran(umap=False))
    out = D.claim1_dataset(r, runs)
    want = np.mean([np.log(2.0), np.log(2.0), np.log(1.0)])          # draw 2 undefined (Palantir has no ratio)
    check('claim 1: the entrants with a value make the median; one that fails on the UMAP has none, tabled beside L',
          out['entrants'] == ['cellrank', 'palantir', 'pba'] and out['fails_on_umap'] == ['statot'])
    check('claim 1: a draw in which an entrant of the median has no ratio is undefined and left out',
          out['defined'] == 3 and np.isnan(out['per_draw'][1]) and close(out['L'], want), f"L {out['L']}")
    check('claim 1: three of the four entrants, eligible', out['eligible'])
    r_half = dict(r, palantir=[np.nan, np.nan, 2.0, 1.0])
    o_half = D.claim1_dataset(r_half, runs)
    check('claim 1: exactly half of the draws defined (2 of 4), eligible',
          o_half['defined'] == 2 and o_half['eligible'] and close(o_half['L'], np.log(2.0) / 2))
    r_below = dict(r, cellrank=[np.nan, np.nan, np.nan, 1.0])
    o_below = D.claim1_dataset(r_below, runs)
    check('claim 1: an entrant with a ratio in fewer than half of its draws (1 of 4) has no value, leaving two: not '
          'eligible', 'cellrank' in o_below['no_value'] and not o_below['eligible'])
    check('claim 1: two entrants with a value, not eligible',
          not D.claim1_dataset(r, dict(runs, pba=ran(pca=False)))['eligible'])
    r4 = {'cellrank': [1.0], 'palantir': [2.0], 'pba': [8.0], 'statot': [16.0]}
    o4 = D.claim1_dataset(r4, RUNS)
    check('claim 1: four entrants, the mean of the two middle logarithms', close(o4['L'], (np.log(2) + np.log(8)) / 2))
    rz = {'cellrank': [2.0, 0.0], 'palantir': [2.0, 2.0], 'pba': [2.0, np.inf]}
    oz = D.claim1_dataset(rz, dict(RUNS, statot=ran(pca=False)))
    check('claim 1: a ratio of 0 or infinity leaves its draw undefined (here the second)',
          oz['defined'] == 1 and np.isnan(oz['per_draw'][1]) and close(oz['L'], np.log(2.0)))
    check('claim 1: the native arm over the matched arm\'s entrants (one of them without ratios: no draw defined)',
          D.claim1_dataset({'cellrank': [2.0], 'pba': [2.0]}, entrants=['cellrank', 'palantir', 'pba'])['L'] is None)
    check('claim 1: FateCompass, or any entrant outside the four, is refused',
          raises(D.claim1_dataset, {'fatecompass': [1.0]}, {'fatecompass': ran()}))


def test_claim1_floor():
    r = {e: [2.0, 2.0] for e in D.CLAIM1}
    at = D.claim1_dataset(r, dict(RUNS, palantir=ran(spread_pca=0.01, spread_umap=0.01)))
    check('claim 1: a spread of exactly 0.01 in each space: a value', 'palantir' in at['entrants'])
    below_p = D.claim1_dataset(r, dict(RUNS, palantir=ran(spread_pca=0.0099999)))
    below_u = D.claim1_dataset(r, dict(RUNS, palantir=ran(spread_umap=0.0099999)))
    check('claim 1: just below 0.01 on the principal components: no value, flat there, with its spread',
          'palantir' not in below_p['entrants'] and
          below_p['no_value']['palantir'] == 'flat on the principal components (spread 0.0099)', below_p['no_value'])
    check('claim 1: just below 0.01 on the UMAP: no value, flat there',
          'palantir' not in below_u['entrants'] and below_u['no_value']['palantir'].startswith('flat on the UMAP'))
    both = D.claim1_dataset(r, dict(RUNS, palantir=ran(spread_pca=0.009, spread_umap=0.0001)))
    check('claim 1: flat in both spaces, both named (Palantir on CellTag: 0.0090 and 0.0001)',
          both['no_value']['palantir'] == 'flat on the principal components (spread 0.0090); flat on the UMAP '
          '(spread 0.0001)')
    check('claim 1: the floor is read on the runs on all cells, so the entrants are the same in every draw',
          below_p['entrants'] == ['cellrank', 'pba', 'statot'] and below_p['defined'] == 2)
    L_seed, _ = D.claim1_seed({e: [2.0] for e in D.CLAIM1}, dict(RUNS, palantir=ran(spread_pca=0.004),
                                                                  cellrank=ran(umap=False)))
    L3, _ = D.claim1_seed({e: [2.0] for e in D.CLAIM1}, dict(RUNS, cellrank=ran(umap=False)))
    check('claim 1: a simulated seed with two entrants left has no L; with three it has one',
          L_seed is None and close(L3, np.log(2.0)))


# ----------------------------------------------------------------------------------------------------------- claim 2
def test_claim2():
    c = dict(zip(ALL, [0.2, 0.4, 0.6, None, 0.8, 1.0, 0.3]))
    s = dict(zip(ALL, [0.5, 0.5, 0.5, 0.9, None, 0.5, 0.1]))
    out = D.claim2_dataset(c, s, True)
    check('claim 2: D = 1 - the median of c_ref over the entrants with a value (0.2, 0.3, 0.4, 0.6, 0.8, 1.0)',
          close(out['D'], 1 - 0.5))
    check('claim 2: E = 1 - the median of the spread ratio over its own entrants (0.1, 0.5 x4, 0.9)',
          close(out['E'], 1 - 0.5))
    check('claim 2: five entrants with both values, eligible', out['eligible'] and len(out['entrants_both']) == 5,
          f"{out['why_not']}")
    c3 = dict(c, pba=None)
    check('claim 2: four with both values (six with c_ref or five with the spread ratio alone), not eligible',
          not D.claim2_dataset(c3, s, True)['eligible'])
    check('claim 2: the reference condition fails, not eligible', not D.claim2_dataset(c, s, False)['eligible'])
    check('claim 2: the reference condition is True or False (NaN, or the string \'False\', refused)',
          raises(D.claim2_dataset, c, s, np.nan) and raises(D.claim2_dataset, c, s, 'False'))
    ents = ['cellrank', 'palantir', 'pba']
    vals = np.linspace(0.1, 0.9, 2000)
    boot = {e: vals.copy() for e in ents}
    v = D.claim2_variance(boot, boot, ents, ents[:2])
    lo, hi = np.percentile(1 - vals, [2.5, 97.5])
    check('claim 2: the variance from the 95% percentile interval of the medians, ((q97.5 - q2.5) / 3.92)^2',
          close(v['var_D'], ((hi - lo) / 3.92) ** 2) and close(v['var_E'], v['var_D']))
    b49 = {e: vals.copy() for e in ents}
    b49['pba'][:49] = np.nan
    b50 = {e: vals.copy() for e in ents}
    b50['pba'][:50] = np.nan
    v49, v50 = D.claim2_variance(b49, b49, ents, ents), D.claim2_variance(b50, b50, ents, ents)
    check('claim 2: 49 undefined draws of 2,000 (fewer than 2.5%): an interval and a variance (section 5.7)',
          v49['var_D'] is not None and v49['var_E'] is not None)
    check('claim 2: 50 undefined draws of 2,000: no interval, no variance (never dropped, section 5.7)',
          v50['var_D'] is None and v50['var_E'] is None)
    # E's variance over E's entrants: CellRank's spread ratios run 0.1 to 0.9 and PBA's 0.3 to 0.5, so E's median over the
    # two is their mean, 0.2 to 0.7 across the draws, and 1 - it has the interval 0.3125 to 0.7875 (width 0.475); over
    # D's three entrants (with Palantir's 0.1 to 0.9) it would be CellRank's alone
    bs = dict(cellrank=vals.copy(), palantir=vals.copy(), pba=np.linspace(0.3, 0.5, 2000))
    vE = D.claim2_variance(boot, bs, ents, ['cellrank', 'pba'])
    check('claim 2: E\'s variance over E\'s own entrants, (0.475 / 3.92)^2', close(vE['var_E'], (0.475 / 3.92) ** 2),
          f"{vE['var_E']}")


# ------------------------------------------------------------------------------------------------- across datasets
NONE = dict(p_supported=None, p_contradicted=None, why='no verdict here')


def seeds_of(effects):
    """The number of seeds each family's list has, for the calls whose subject is not the count itself."""
    return {f: len(v) for f, v in effects.items()}


def test_across():
    few = D.claim_across([0.3, 0.2, 0.4], ['a', 'b', 'c'], +1)
    check('fewer than four eligible datasets: no verdict', few['p_supported'] is None and few['p_contradicted'] is None)
    y = [0.1, 0.2, 0.3, 0.4]                                     # mean 0.25, SE 0.0645: t = sqrt 15
    out = D.claim_across(y, ['a', 'b', 'c', 'd'], +1)
    check('the one-sample t-test, one-sided in the claim\'s direction, on k - 1 = 3 degrees of freedom',
          close(out['p_supported'], sf3(np.sqrt(15))) and close(out['p_contradicted'], 1 - sf3(np.sqrt(15))),
          f"{out['p_supported']:.6f} against {sf3(np.sqrt(15)):.6f}")
    src = D.claim_across([0.30, 0.25, 0.35, 0.28, 0.33, 0.31], ['w', 'w', 'j', 'j', 'x', 'g'], +1)
    check('the test on source means: four sources, each the mean of its datasets',
          src['sources_test']['sources'] == ['w', 'j', 'x', 'g'] and
          np.allclose(src['sources_test']['means'], [0.275, 0.315, 0.33, 0.31]))
    check('an effect of claim 2 has no "contradicted"', D.claim_across(y, list('abcd'), +1, contradicted=False)
          ['p_contradicted'] is None)
    check('an undefined effect of an eligible dataset raises', raises(D.claim_across, [0.1, np.nan, 0.3, 0.4],
                                                                      list('abcd'), +1))
    # no variance: the comparison is exact
    z = D.claim_across([0.0] * 4, list('abcd'), +1)
    check('every effect 0: p = 1 in both directions, no error', z['p_supported'] == 1.0 and z['p_contradicted'] == 1.0)
    e3 = D.claim_across([0.3] * 4, list('abcd'), +1)
    check('every effect 0.3: p = 0 for "supported", 1 for "contradicted"',
          e3['p_supported'] == 0.0 and e3['p_contradicted'] == 1.0)
    v0, _, r0 = D.claims_verdicts([z, NONE, NONE])
    check('every effect at 0: tested, "not decided"; the claims without p-values: "no verdict", with the reason',
          v0 == ['not decided', 'no verdict', 'no verdict'] and r0 == [None, 'no verdict here', 'no verdict here'])
    # the label on source means at 0.05: six datasets, two per source, so the source means are 0.1, 0.2, 0.3 (t =
    # 2 sqrt 3 on 2 degrees of freedom: p = 1/2 - sqrt 3 / sqrt 14 = 0.0371, between 0.025 and 0.05)
    a = D.claim_across([0.1, 0.1, 0.2, 0.2, 0.3, 0.3], ['p', 'p', 'q', 'q', 'r', 'r'], +1)
    v, lab, _ = D.claims_verdicts([a, NONE, NONE])
    check('source means at p = 0.0371 (below 0.05): supported, no label',
          close(a['sources_test']['p'], sf2(2 * np.sqrt(3))) and v[0] == 'supported' and lab[0] == [],
          f"p sources {a['sources_test']['p']:.4f}, {v[0]}, {lab[0]}")
    # twelve datasets, four per source: source means 0, 0.2, 0.4 (t = sqrt 3: p = 1/2 - sqrt 3 / (2 sqrt 5) = 0.1127)
    b = D.claim_across([0.0] * 4 + [0.2] * 4 + [0.4] * 4, ['p'] * 4 + ['q'] * 4 + ['r'] * 4, +1)
    v, lab, _ = D.claims_verdicts([b, NONE, NONE])
    check('source means at p = 0.1127 (not below 0.05): supported on datasets, "not robust to the unit"',
          close(b['sources_test']['p'], sf2(np.sqrt(3))) and v[0] == 'supported' and
          lab[0] == ['not robust to the unit'], f"p datasets {b['p_supported']:.5f}, {v[0]}, {lab[0]}")
    sup = dict(p_supported=0.001, p_contradicted=0.999)
    for p_src, claim, want, name in ((0.05, 0, ['not robust to the unit'], 'at exactly 0.05 (not below it)'),
                                     (0.0499, 0, [], 'at 0.0499'),
                                     (None, 0, ['not robust to the unit (fewer than two sources)'],
                                      'when the test cannot be made, saying why'),
                                     (0.06, 1, ['not robust to the unit'], 'for claim 2 too')):
        claims = [NONE, dict(NONE), NONE]
        claims[claim] = dict(sup, sources_test=dict(p=p_src), p_contradicted=None if claim == 1 else 0.999)
        v, lab, _ = D.claims_verdicts(claims)
        check(f'the label on source means {name}', v[claim] == 'supported' and lab[claim] == want, f'{v}, {lab}')


def test_verdict_levels():
    V = BS.verdicts
    none = [None] * 3
    check('Holm: adjusted 0.03, 0.04, 0.04, all below 0.05 (Bonferroni would give 0.03, 0.06, 0.12)',
          V([0.01, 0.02, 0.04], none) == ['supported'] * 3)
    check('Holm: the last step at exactly 0.05 (1 x 0.05) is not below 0.05',
          V([0.01, 0.02, 0.05], none) == ['supported', 'supported', 'not decided'])
    check('Holm keeps the running maximum: 0.01, 0.04, 0.045 give 0.03, 0.08, 0.08',
          V([0.01, 0.04, 0.045], none) == ['supported', 'not decided', 'not decided'])
    check('"contradicted" at a fixed 0.05/3: 0.0166 is, exactly 0.05/3 and 0.03 are not',
          V([1.0] * 3, [0.0166, 0.05 / 3, 0.03]) == ['contradicted', 'not decided', 'not decided'])
    check('stats.verdicts takes exactly three claims (two refused)', raises(BS.verdicts, [1.0, 1.0], [0.024, 0.026]))
    check('stats.verdicts takes exactly three claims (four refused)', raises(BS.verdicts, [1.0] * 4, [None] * 4))
    check('claims_verdicts takes exactly three claims', raises(D.claims_verdicts, [dict(p_supported=0.01)] * 2))


def test_simulations():
    nan = np.nan
    fe = {'wf': [0.3, 0.4, 0.5, nan, 0.4, 0.4], 'lineagesim': [0.3, 0.4, 0.5]}
    met, _ = D.simulations_condition(fe, +1, seeds_of(fe))
    check('the simulations\' condition: five of six seeds defined, each family below 0.05 one-sided', met)
    f4 = {'wf': [0.3, 0.4, 0.5, 0.4, nan, nan], 'lineagesim': [0.3, 0.4, 0.5]}
    m4, r4 = D.simulations_condition(f4, +1, seeds_of(f4))
    check('exactly two thirds of the seeds defined (4 of 6) meets it', m4 and r4['wf']['n'] == 4)
    f3 = {'wf': [0.3, 0.4, 0.5, nan, nan, nan], 'lineagesim': [0.3, 0.4, 0.5]}
    m3, r3 = D.simulations_condition(f3, +1, seeds_of(f3))
    check('one seed fewer (3 of 6) does not', not m3 and r3['wf']['p'] is None and r3['lineagesim']['met'])
    fz = {'wf': [0.3, 0.4, 0.5], 'lineagesim': [-0.1, 0.0, 0.1]}
    mz, rz = D.simulations_condition(fz, +1, seeds_of(fz))
    check('a family at mean 0 (p = 1/2) fails it, the other meeting it', not mz and rz['wf']['met'] and
          close(rz['lineagesim']['p'], 0.5) and close(rz['wf']['p'], sf2(4 * np.sqrt(3))))
    fm = {'wf': [0.1, 0.2, 0.3], 'lineagesim': [0.3, 0.4, 0.5]}
    mm, rm = D.simulations_condition(fm, +1, seeds_of(fm))
    check('a family at p = 1/2 - sqrt 3 / sqrt 14 = 0.0371 (between 0.05/3 and 0.05) meets it',
          mm and close(rm['wf']['p'], sf2(2 * np.sqrt(3))))
    real = D.one_sided
    try:                                  # the threshold itself, with the test's p-value set exactly
        D.one_sided = lambda y, direction: (0.05, None)
        at, _ = D.simulations_condition(fm, +1, seeds_of(fm))
        D.one_sided = lambda y, direction: (0.0499, None)
        below, _ = D.simulations_condition(fm, +1, seeds_of(fm))
    finally:
        D.one_sided = real
    check('a p-value of exactly 0.05 does not meet it (below 0.05 is needed); 0.0499 does', not at and below)
    check('the families must be Wright-Fisher and LineageSim',
          raises(D.simulations_condition, {'wf': [0.3, 0.4]}, +1, {'wf': 2}))
    check('each family\'s list has its number of seeds: 5 values for 6 seeds raises',
          raises(D.simulations_condition, {'wf': [0.3] * 5, 'lineagesim': [0.3] * 3}, +1, {'wf': 6, 'lineagesim': 3}))
    check('a scalar in place of the seeds\' values raises',
          raises(D.simulations_condition, {'wf': 0.4, 'lineagesim': [0.3] * 3}, +1, {'wf': 1, 'lineagesim': 3}))
    labels, _ = D.claim1_simulation_labels(fz, seeds_of(fz))
    check('claim 1: an evaluable family whose mean L is not above 0: "not reproduced in the simulations"',
          labels == ['not reproduced in the simulations (LineageSim)'])
    fl = {'wf': [0.3, None, None, 0.4, 0.5, None], 'lineagesim': [0.3, 0.4, 0.5, None]}
    l2, _ = D.claim1_simulation_labels(fl, seeds_of(fl))
    check('claim 1: a family with fewer than two thirds of its seeds with an L (3 of 6): "not evaluable in the '
          'simulations"; 3 of 4 is evaluable', l2 == ['not evaluable in the simulations (Wright-Fisher)'], l2)
    f6 = {'wf': [0.3, None, 0.4, 0.5, None, 0.4], 'lineagesim': [0.3, 0.4, 0.5]}
    l3, _ = D.claim1_simulation_labels(f6, seeds_of(f6))
    check('claim 1: exactly two thirds of the seeds with an L (4 of 6), mean above 0: no label', l3 == [])
    l4, _ = D.claim1_simulation_labels({'wf': [None] * 10, 'lineagesim': [-0.1, 0.0, 0.1]}, {'wf': 10, 'lineagesim': 3})
    check('claim 1: the two forms together', l4 == ['not evaluable in the simulations (Wright-Fisher)',
                                                    'not reproduced in the simulations (LineageSim)'])
    check('claim 1: the seeds\' L given without the family\'s missing seeds (3 for 10) raises',
          raises(D.claim1_simulation_labels, {'wf': [0.3, 0.4, 0.5], 'lineagesim': [0.3] * 3},
                 {'wf': 10, 'lineagesim': 3}))


def test_claim2_across():
    # D: 0.1 to 0.4 (t = sqrt 15, p = 0.015234); E: 0 to 0.3 (t = 0.6 sqrt 15, p = 0.051364): the claim's p is E's
    Dv, Ev, src = [0.1, 0.2, 0.3, 0.4], [0.0, 0.1, 0.2, 0.3], ['a', 'b', 'c', 'd']
    sims = {'wf': dict(D=[0.3, 0.4, 0.5], E=[0.3, 0.4, 0.5]), 'diffusion': dict(D=[0.3, 0.4, 0.5], E=[0.3, 0.4, 0.5])}
    n3 = {'wf': 3, 'diffusion': 3}                      # claim 2's families (section 2.8): Wright-Fisher, the diffusion
    check('claim 2: LineageSim is not one of its families (section 2.8)', D.CLAIM2_FAMILIES == ('wf', 'diffusion') and
          raises(D.claim2_across, Dv, Ev, src, {'wf': sims['wf'], 'lineagesim': sims['diffusion']},
                 {'wf': 3, 'lineagesim': 3}) and D.FAMILIES == ('wf', 'lineagesim'))
    out = D.claim2_across(Dv, Ev, src, sims, n3)
    pD, pE = sf3(np.sqrt(15)), sf3(0.6 * np.sqrt(15))
    check('claim 2: the larger of the p-values of D and E (here E\'s, 0.0514, against D\'s 0.0152)',
          close(out['p_supported'], pE) and close(out['D']['p_one_sided'], pD) and close(pE, 0.051364, 1e-6),
          f"{out['p_supported']:.6f}")
    check('claim 2: no "contradicted"', out['p_contradicted'] is None)
    check('claim 2: the label on source means from the larger of the two tests',
          close(out['sources_test']['p'], pE))
    s2 = dict(sims, diffusion=dict(D=[0.3, 0.4, 0.5], E=[-0.1, 0.0, 0.1]))
    o2 = D.claim2_across(Dv, Ev, src, s2, n3)
    check('claim 2: E not above 0 in one family: the simulations\' condition fails, cannot be supported',
          o2['p_supported'] is None and close(o2['p_one_sided'], pE) and not o2['simulations']['met'])
    o3 = D.claim2_across([0.4, 0.4, 0.4, 0.4], [0.3, 0.3, 0.3, 0.3], src, sims, n3)
    check('claim 2: D and E without variance, both above 0: p = 0', o3['p_supported'] == 0.0)
    check('claim 2: E given for two seeds where D has three raises',
          raises(D.claim2_across, Dv, Ev, src, dict(sims, wf=dict(D=[0.3, 0.4, 0.5], E=[0.3, 0.5])), n3))
    check('claim 2: D as a scalar raises', raises(D.claim2_across, Dv, Ev, src, dict(sims, wf=dict(D=0.4, E=[0.3] * 3)),
                                                  n3))
    # correction C13: a failing diffusion family alone blocks "supported", Wright-Fisher meeting the condition
    s3 = {'wf': dict(D=[0.3, 0.4, 0.5], E=[0.3, 0.4, 0.5]), 'diffusion': dict(D=[0.3, None, None], E=[0.3, None, None])}
    o4 = D.claim2_across(Dv, Ev, src, s3, n3)
    check('claim 2: the diffusion with one seed of three defined alone blocks "supported" (C13)',
          o4['p_supported'] is None and o4['simulations']['D']['wf']['met'] and not o4['simulations']['D']['diffusion']['met']
          and o4['why'] == "the simulations' condition fails: cannot be supported")
    check('claim 2: a key other than D and E in a family raises',
          raises(D.claim2_across, Dv, Ev, src, dict(sims, wf=dict(D=[0.3] * 3, E=[0.3] * 3, F=[0.1])), n3))


# ----------------------------------------------------------------------------------------------------------- claim 3
def test_claim3_entrant():
    e = D.claim3_entrant(seeds=3, **OUT)
    check('claim 3: p_out = min(1, 2 min(p_B, p_P)) = 2 sf(6 sqrt 3) = 0.009132',
          close(e['p_out'], P_OUT) and close(P_OUT, 0.009132, 1e-6) and e['outside_by'] == '|R_B| > 0.2',
          f"{e['p_out']:.6f}")
    check('claim 3: p_P for mean R_P < 0.5 = sf(3 sqrt 3) = 0.017549', close(e['p_P'], sf2(3 * np.sqrt(3))))
    sg = D.claim3_entrant(R_B=[-0.3, 0.4, -0.5], R_P=[0.6, 0.7, 0.8], evaluated=[True] * 3, seeds=3)
    check('claim 3: steadiness by |R_B| (0.3, 0.4, 0.5: mean 0.4, p_B = sf(2 sqrt 3) = 0.0371), not the signed R_B',
          close(sg['mean_abs_R_B'], 0.4) and close(sg['p_B'], sf2(2 * np.sqrt(3))) and
          close(sg['p_out'], 2 * sf2(2 * np.sqrt(3))), f"p_B {sg['p_B']:.4f}")
    m = D.claim3_entrant(seeds=3, **MID)
    check('claim 3: p_in = the larger of its two tests (p\'_P = 0.006537 against p\'_B = 0.001658)',
          close(m['p_in'], P_MID) and close(P_MID, 0.006537, 1e-6) and m['every_seed_steady'], f"{m['p_in']:.6f}")
    one = D.claim3_entrant(R_B=[0.09, 0.10, 0.25], R_P=[1.4, 1.5, 1.6], evaluated=[True] * 3, seeds=3)
    check('claim 3: one seed with |R_B| above 0.2 bars "inside" (p_in = 1)', one['p_in'] == 1.0)
    rb, rp = [0.7, 0.8, 0.9, 0.8, 0.7, 0.9], [0.1, 0.2, 0.3, 0.2, 0.1, 0.3]
    check('claim 3: exactly two thirds of the seeds evaluated (4 of 6), evaluable',
          D.claim3_entrant(rb, rp, [True] * 4 + [False] * 2, 6)['evaluable'])
    check('claim 3: one seed fewer (3 of 6), not evaluable',
          not D.claim3_entrant(rb, rp, [True] * 3 + [False] * 3, 6)['evaluable'])
    rb45 = list(np.linspace(0.6, 0.9, 45))
    check('claim 3: 30 of 45 seeds evaluable, 29 not',
          D.claim3_entrant(rb45, rb45, [True] * 30 + [False] * 15, 45)['evaluable'] and
          not D.claim3_entrant(rb45, rb45, [True] * 29 + [False] * 16, 45)['evaluable'])
    check('claim 3: an undefined R_B on an evaluated seed raises',
          raises(D.claim3_entrant, [0.7, np.nan, 0.9], [0.1, 0.2, 0.3], [True] * 3, 3))
    check('claim 3: an undefined R_P on a seed not evaluated is not read',
          D.claim3_entrant([0.7, 0.8, 0.9, 0.5], [0.1, 0.2, 0.3, np.nan], [True] * 3 + [False], 4)['evaluable'])
    check('claim 3: the evaluated seeds given as numbers (1.0, 1.0, NaN) raise',
          raises(D.claim3_entrant, [0.7, 0.8, 0.9], [0.1, 0.2, 0.3], [1.0, 1.0, np.nan], 3))
    check('claim 3: lists of another length than the family\'s seeds raise (3 values, 45 seeds)',
          raises(D.claim3_entrant, [0.7, 0.8, 0.9], [0.1, 0.2, 0.3], [True] * 3, 45))
    ins = D.claim3_entrant(seeds=3, **IN)
    check('claim 3: p_out is capped at 1 (IN: p_B and p_P near 1, twice their smaller value would be about 2)',
          ins['p_out'] == 1.0 and 2 * min(ins['p_B'], ins['p_P']) > 1)
    check('claim 3: one seed, evaluated, is not enough (two thirds of one seed, but a t-test needs two)',
          not D.claim3_entrant([0.7], [0.1], [True], 1)['evaluable'])
    z = D.claim3_entrant([0.3] * 3, [0.5] * 3, [True] * 3, 3)
    check('claim 3: no variance, |R_B| 0.3 on every seed: p_B = 0; R_P 0.5 on every seed: p_P = 1 (not below 0.5)',
          z['p_B'] == 0.0 and z['p_P'] == 1.0 and z['p_out'] == 0.0)
    z2 = D.claim3_entrant([0.2] * 3, [0.9] * 3, [True] * 3, 3)
    check('claim 3: no variance, |R_B| 0.2 on every seed: not above 0.2 (p_B = 1), not below it (p_in = 1)',
          z2['p_B'] == 1.0 and z2['every_seed_steady'] and z2['p_in'] == 1.0)
    rd = dict(evaluable=True, p_out=0.03, p_in=1.0)
    check('a reading at 0.05/3: p_out 0.03 is not outside (it would be at 0.05)', D.reading(rd, 5) == 'neither')
    ri = dict(evaluable=True, p_out=0.5, p_in=0.004)
    check('a reading of "inside" takes p_in times the number in E: 0.004 x 5 = 0.02, not inside; x 1, inside',
          D.reading(ri, 5) == 'neither' and D.reading(ri, 1) == 'inside')


def test_check():
    t90 = q2(0.95)                                                   # 2.919986
    s = D.check_state(three(0.03, 0.02), 7)
    check('the check: the 90% t interval (0.03 +- 2.92 x 0.02, within +-0.1) bounds it, where a 95% one would not',
          s['state'] == 'bounded' and close(s['ci90'][1], 0.03 + t90 * 0.02) and
          0.03 + q2(0.975) * 0.02 > 0.1, f"{s['ci90']}")
    tk7 = q2(1 - 0.05 / 7 / 2)                                       # 11.7687: two-sided at 0.05/7, 2 degrees of freedom
    check('the check: the two-sided t at 0.05 over seven entrants (11.769)', close(s['t_departs'], tk7)
          and close(tk7, 11.76866, 1e-4))
    n2 = D.check_state(three(0.2, 0.01), 7)
    check('the check: |d| 0.2, SE 0.01, seven entrants: 0.2 - 0.1177 = 0.082, not above 0.1, neither (a one-sided t, '
          '8.277, or one entrant\'s, 4.303, would make it depart)',
          n2['state'] == 'neither' and 0.2 - q2(1 - 0.05 / 7) * 0.01 > 0.1 and 0.2 - q2(0.975) * 0.01 > 0.1)
    above = D.check_state(three(0.2180, 0.01), 7)
    below = D.check_state(three(0.2170, 0.01), 7)
    check('the check departs at |d| - 11.769 SE above 0.1: 0.2180 departs, 0.2170 does not',
          above['state'] == 'departs' and below['state'] == 'neither')
    neg = D.check_state([-0.517, -0.5, -0.483], 7)                   # SE 0.017 / sqrt 3 = 0.00981
    check('the check sees a negative departure: d -0.517, -0.5, -0.483 with seven entrants, |d| - 11.769 x 0.00981 = '
          '0.385 above 0.1, departs (not bounded: its interval ends at -0.529 and -0.471)',
          neg['state'] == 'departs' and 0.5 - tk7 * 0.017 / np.sqrt(3) > 0.1)
    check('the check with one entrant: the t at 0.05 two-sided (4.303)',
          close(D.check_state(three(0.2, 0.01), 1)['t_departs'], q2(0.975)))
    check('the check, no variance: d 0 on every seed bounded, 0.15 departs, 0.1 neither',
          D.check_state([0.0] * 3, 7)['state'] == 'bounded' and D.check_state([0.15] * 3, 7)['state'] == 'departs' and
          D.check_state([0.1] * 3, 7)['state'] == 'neither')
    check('the check: an undefined d raises', raises(D.check_state, [0.0, np.nan, 0.1], 7))
    c = D.claim3_check(hidden(scrl=NEITHER), 3)
    check('the check passes with bounded entrants and none departing; k is the number covered',
          c['passes'] and c['k'] == 7 and 'scrl' not in c['bounded'])
    c1 = D.claim3_check({e: (BOUNDED if e == 'statot' else NEITHER) for e in ALL}, 3)
    check('the check passes with exactly one entrant bounded', c1['passes'] and c1['bounded'] == ['statot'])
    c2 = D.claim3_check({e: NEITHER for e in ALL}, 3)
    check('the check fails with no entrant bounded', not c2['passes'] and not c2['bounded'])
    few = rec([0, 0, 0], three(0.0, 0.01), [True, False, False])
    c3 = D.claim3_check(hidden(fatecompass=few), 3)
    check('the check covers the entrants evaluable at the hidden level (two thirds of its seeds): k = 6, the divisor',
          c3['k'] == 6 and 'fatecompass' in c3['not_evaluable'] and 'fatecompass' not in c3['covered'] and
          close(c3['states']['pba']['t_departs'], q2(1 - 0.05 / 6 / 2)))
    six = [0] * 6, [0.0, -0.01, 0.01, 0.0, -0.01, 0.01]
    h6 = {e: rec(*six) for e in ALL}
    c4 = D.claim3_check(dict(h6, fatecompass=rec(*six, [True] * 4 + [False] * 2)), 6)
    c3of6 = D.claim3_check(dict(h6, fatecompass=rec(*six, [True] * 3 + [False] * 3)), 6)
    check('the check covers an entrant evaluated on exactly two thirds of the hidden seeds (4 of 6), not on 3 of 6',
          'fatecompass' in c4['covered'] and c4['k'] == 7 and 'fatecompass' in c3of6['not_evaluable'] and
          c3of6['k'] == 6)
    cd = D.claim3_check(hidden(fatecompass=DEPARTS), 3)
    check('the check fails when one entrant departs, though others are bounded',
          not cd['passes'] and cd['departs'] == ['fatecompass'] and len(cd['bounded']) == 6)
    check('the check: an undefined R_P on an evaluated seed raises',
          raises(D.claim3_check, hidden(pba=rec([0, 0, 0], [0.0, np.nan, 0.0])), 3))
    check('the check: an entrant outside the seven is refused',
          raises(D.claim3_check, dict(hidden(), moscot=BOUNDED), 3))
    check('the check: one of the seven missing (scRL) raises; one not evaluable is given as such',
          raises(D.claim3_check, {e: BOUNDED for e in ALL if e != 'scrl'}, 3))
    check('the check: records of another length than its seeds (3 values, 45 seeds) raise',
          raises(D.claim3_check, hidden(), 45))
    check('the check: an unknown key in a record raises',
          raises(D.claim3_check, hidden(pba=dict(BOUNDED, R_S=[0, 0, 0])), 3))


N3 = {'wf': 3, 'lineagesim': 3}


def test_claim3_verdict():
    chk = D.claim3_check(hidden(), 3)
    v = D.claim3_verdict({'wf': fam(), 'lineagesim': fam()}, chk, N3)
    check('claim 3: every entrant outside in both families: E is all seven, p = the largest p_out = 0.009132',
          len(v['E']) == 7 and close(v['p_supported'], P_OUT) and v['p_contradicted'] == 1.0)
    # LineageSim with one entrant outside by less: |R_B| 0.3, 0.4, 0.5 (p_B = sf(2 sqrt 3) = 0.0371), R_P 0.6, 0.7,
    # 0.8: p_out = 0.0742, the largest there; the claim's p is the larger family's
    weak = rec([0.3, 0.4, 0.5], [0.6, 0.7, 0.8])
    vw = D.claim3_verdict({'wf': fam(), 'lineagesim': fam(cellrank=weak)}, chk, N3)
    check('claim 3: a family\'s p is the largest p_out over E, the claim\'s the larger family\'s (0.0742 against '
          '0.0091)', close(vw['family_p']['lineagesim'], 2 * sf2(2 * np.sqrt(3))) and
          close(vw['family_p']['wf'], P_OUT) and close(vw['p_supported'], 2 * sf2(2 * np.sqrt(3))))
    # E over both families and both levels of Wright-Fisher: FateCompass not evaluable in LineageSim (one seed of
    # three), scRL not evaluable at the hidden level: E is the other five
    few = rec([0.7, 0.8, 0.9], [0.1, 0.2, 0.3], [True, False, False])
    ls = fam(fatecompass=few)
    chk5 = D.claim3_check(hidden(scrl=rec([0, 0, 0], three(0.0, 0.01), [True, False, False])), 3)
    v5 = D.claim3_verdict({'wf': fam(pba=MID), 'lineagesim': dict(ls, pba=MID)}, chk5, N3)
    check('claim 3: an entrant evaluable in one family only, or not at the hidden level, is not in E',
          v5['E'] == ['cellrank', 'palantir', 'pba', 'statot', 'stemnet'], f"{v5['E']}")
    check('claim 3: five in E is enough for a verdict', v5['p_supported'] is not None)
    check('claim 3: p_in times the number in E (5 x 0.006537 = 0.0327), the larger over the two families',
          close(v5['p_contradicted_by_entrant']['pba'], 5 * P_MID) and close(v5['p_contradicted'], 5 * P_MID))
    verdicts, _, _ = D.claims_verdicts([NONE, NONE, v5])
    check('claim 3: 0.0327 is not below 0.05/3, so not contradicted (without the factor 5 it would be)',
          verdicts[2] == 'not decided' and P_MID < 0.05 / 3)
    v_in = D.claim3_verdict({'wf': fam(pba=IN), 'lineagesim': fam(pba=IN)}, chk, N3)
    check('claim 3: the same entrant inside in both families: 7 x 0.001658 = 0.0116, contradicted',
          close(v_in['p_contradicted'], 7 * P_IN) and D.claims_verdicts([NONE, NONE, v_in])[0][2] == 'contradicted')
    v_one = D.claim3_verdict({'wf': fam(pba=IN), 'lineagesim': fam(statot=IN)}, chk, N3)
    check('claim 3: inside in one family each (PBA in one, StationaryOT in the other): no entrant inside in both, '
          'p = 1', v_one['p_contradicted'] == 1.0)
    # the check's outcomes
    dep = D.claim3_check(hidden(fatecompass=DEPARTS), 3)
    v3 = D.claim3_verdict({'wf': fam(), 'lineagesim': fam()}, dep, N3)
    check('claim 3: a departing entrant with no fault found is set aside, E the other six',
          v3['set_aside'] == ['fatecompass'] and len(v3['E']) == 6 and v3['p_supported'] is not None)
    v4 = D.claim3_verdict({'wf': fam(), 'lineagesim': fam()}, dep, N3, fault_found=True)
    check('claim 3: a fault found on the first reading: no verdict yet, the triplets rerun from seed 1046',
          v4['p_supported'] is None and not v4['final'] and '1046' in v4['why'])
    v4r = D.claim3_verdict({'wf': fam(), 'lineagesim': fam()}, dep, N3, fault_found=True, rerun=True)
    check('claim 3: a fault found in the rerun: no verdict, final, no second rerun',
          v4r['p_supported'] is None and v4r['final'] and 'no second rerun' in v4r['why'])
    v3r = D.claim3_verdict({'wf': fam(), 'lineagesim': fam()}, dep, N3, rerun=True)
    check('claim 3: the rerun read by the same rule: a departure with no fault found is set aside, the verdict follows',
          v3r['set_aside'] == ['fatecompass'] and close(v3r['p_supported'], P_OUT) and v3r['final'])
    v6r = D.claim3_verdict({'wf': fam(), 'lineagesim': fam()}, D.claim3_check({e: NEITHER for e in ALL}, 3), N3,
                           rerun=True)
    check('claim 3: no entrant bounded in the rerun: no verdict', v6r['p_supported'] is None and 'rerun' in v6r['why'])
    dep3 = D.claim3_check(hidden(fatecompass=DEPARTS, pba=DEPARTS, statot=DEPARTS), 3)
    v5b = D.claim3_verdict({'wf': fam(), 'lineagesim': fam()}, dep3, N3)
    check('claim 3: fewer than five in E (four), no verdict', v5b['p_supported'] is None and len(v5b['E']) == 4)
    vv, _, rr = D.claims_verdicts([NONE, NONE, v5b])
    check('claim 3 without a verdict reads "no verdict", with its reason', vv[2] == 'no verdict' and 'five' in rr[2])
    check('claim 3: a fault found with no entrant departing raises',
          raises(D.claim3_verdict, {'wf': fam(), 'lineagesim': fam()}, chk, N3, fault_found=True))
    check('claim 3: an entrant outside the seven is refused',
          raises(D.claim3_verdict, {'wf': dict(fam(), moscot=OUT), 'lineagesim': fam()}, chk, N3))
    check('claim 3: one of the seven missing from a family raises',
          raises(D.claim3_verdict, {'wf': {e: OUT for e in ALL if e != 'pba'}, 'lineagesim': fam()}, chk, N3))
    check('claim 3: the families must be Wright-Fisher and LineageSim',
          raises(D.claim3_verdict, {'wf': fam(), 'diffusion': fam()}, chk, N3))
    check('claim 3: a family\'s records of another length than its seeds raise (LineageSim given 2 seeds of 3)',
          raises(D.claim3_verdict, {'wf': fam(), 'lineagesim': {e: rec([0.7, 0.9], [0.1, 0.3]) for e in ALL}},
                 chk, N3))


def test_marking():
    check('R_P moved by 0.1 towards 0.5 on each seed, not past it',
          np.allclose(D.r_p_moved([0.45, 0.9, 0.55, 0.5, 0.0, 0.62]), [0.5, 0.8, 0.5, 0.5, 0.1, 0.52]))
    steady = [0.09, 0.10, 0.11]
    # R_P 0.15, 0.20, 0.25: outside by R_P (2 sf(6 sqrt 3) = 0.0091 < 0.0167); moved to 0.25-0.35, 2 sf(4 sqrt 3) =
    # 0.0202: neither, so marked. R_P 0.05, 0.10, 0.15: 2 sf(8 sqrt 3) = 0.0052; moved by 0.1, 0.0091, still outside
    # (moved by 0.2 it would be neither): not marked.
    fams = {'wf': fam(statot=rec(steady, [0.15, 0.20, 0.25]), stemnet=rec(steady, [0.05, 0.10, 0.15])),
            'lineagesim': fam()}
    v = D.claim3_verdict(fams, D.claim3_check(hidden(), 3), N3)
    st, sm = v['per_family']['wf']['statot'], v['per_family']['wf']['stemnet']
    check('the marking: an entrant whose reading changes with R_P moved by 0.1 is marked, one whose reading would '
          'change only with a larger shift is not',
          v['marked_by_R_P'] == {'statot': ['wf']} and close(st['p_out'], 2 * sf2(6 * np.sqrt(3))) and
          close(sm['p_out'], 2 * sf2(8 * np.sqrt(3))) and 2 * sf2(4 * np.sqrt(3)) > 0.05 / 3,
          f"{v['marked_by_R_P']}")


# ------------------------------------------------------------------------------------------------- the three claims
def inputs():
    """Every claim's inputs. Claim 1: four datasets of four sources with L 0.5, 0.6, 0.7, 0.8 (mean 0.65, SE 0.0645:
    t = 10.07 on 3 df), three entrants per dataset with the ratio e^L in each of three draws, StationaryOT failing on
    the UMAP; Wright-Fisher's L 0.3-0.5 (p = sf(4 sqrt 3) = 0.0101), LineageSim's -0.1 to 0.1 (p = 1/2); in the native
    arm L = -0.5 on every dataset. Claim 2: four datasets, c_ref 0.6 and the spread ratio 0.7 for every entrant (D 0.4,
    E 0.3, no variance: p = 0); E not above 0 in the diffusion, so it cannot be supported; the native arm not run; at
    49,116 cells, on three datasets, three entrants with c_ref 1.3 (D -0.3 against 0.4 at the limit over the same three).
    Claim 3: every entrant outside in both families, every one bounded at the hidden level."""
    def c1(L):
        r = {e: [np.exp(L)] * 3 for e in ('cellrank', 'palantir', 'pba')}
        nat = {e: [np.exp(-0.5)] * 3 for e in r}
        return dict(source=f's{L}', ratios=r, runs=dict(RUNS, statot=ran(umap=False)), native=dict(ratios=nat))

    def c2(i):
        larger = dict(c_ref={'cellrank': 1.3, 'palantir': 1.3, 'pba': 1.3},
                      spread={'cellrank': 0.7, 'palantir': 0.7, 'pba': 0.7}) if i < 3 else D.NOT_RUN
        return dict(source=f't{i}', c_ref={e: 0.6 for e in ALL}, spread={e: 0.7 for e in ALL}, condition=True,
                    native=D.NOT_RUN, larger=larger)
    claim1 = dict(datasets={f'd{i}': c1(L) for i, L in enumerate((0.5, 0.6, 0.7, 0.8))},
                  simulations={'wf': [0.3, 0.4, 0.5], 'lineagesim': [-0.1, 0.0, 0.1]}, seeds=N3)
    claim2 = dict(datasets={f'e{i}': c2(i) for i in range(4)},
                  simulations={'wf': dict(D=[0.3, 0.4, 0.5], E=[0.3, 0.4, 0.5]),
                               'diffusion': dict(D=[0.3, 0.4, 0.5], E=[-0.1, 0.0, 0.1])}, seeds=dict(wf=3, diffusion=3))
    claim3 = dict(families={'wf': fam(), 'lineagesim': fam()}, hidden=hidden(), seeds=dict(N3, hidden=3))
    return claim1, claim2, claim3


def test_decide():
    claim1, claim2, claim3 = inputs()
    out = D.decide(claim1, claim2, claim3)
    p1 = sf3(0.65 / (np.std([0.5, 0.6, 0.7, 0.8], ddof=1) / 2))
    check('decide: claim 1 at p = 0.0010 and claim 3 at 0.0091 supported by Holm (x3, x2); claim 2 has no verdict',
          out['verdicts'] == ['supported', 'no verdict', 'supported'] and
          close(out['claim1']['across']['p_supported'], p1) and close(out['claim3']['verdict']['p_supported'], P_OUT),
          f"{out['verdicts']}")
    check('decide: claim 2\'s reason is the simulations\' condition',
          'simulations' in out['reasons'][1] and out['reasons'][0] is None and out['reasons'][2] is None,
          f"{out['reasons']}")
    check('decide: claim 1\'s labels: not reproduced in LineageSim, not robust to the pipeline (mean L +0.65, -0.5 in '
          'the native arm); no label on the unit (four sources)',
          out['labels'][0] == ['not reproduced in the simulations (LineageSim)', 'not robust to the pipeline'],
          f"{out['labels'][0]}")
    pipe = out['claim1']['pipeline']['effects']['L']
    ci = BS.t_test([0.5, 0.6, 0.7, 0.8])['ci95']
    check('decide: the means beside the pipeline label with their t intervals (+0.65 over four datasets)',
          close(pipe['matched'], 0.65) and np.allclose(pipe['matched_ci95'], ci) and close(pipe['native'], -0.5))
    check('decide: claim 2: the native arm not run, which the result says; not robust to the snapshot size (D -0.3 at '
          '49,116 cells against +0.4 at the limit, over three datasets)',
          out['labels'][1] == ['not robust to the snapshot size'] and
          out['claim2']['pipeline']['note'] == 'the native arm not run on e0, e1, e2, e3: not computed' and
          out['claim2']['snapshot_size']['effects']['D']['datasets'] == 3, f"{out['labels'][1]}")
    check('decide: claim 3 has no label', out['labels'][2] == [])
    claim2b = dict(claim2, datasets={k: dict(v, larger=dict(c_ref={'cellrank': 1.3, 'palantir': 1.3},
                                                            spread={'cellrank': 0.7, 'palantir': 0.7}))
                                     for k, v in claim2['datasets'].items()})
    o2 = D.decide(claim1, claim2b, claim3)
    check('decide: a dataset with two entrants at 49,116 cells is not compared, so no label',
          o2['labels'][1] == [] and o2['claim2']['snapshot_size']['effects']['D']['datasets'] == 0)
    # four entrants with a value at 49,116 cells, one of them (StationaryOT) without one at the limit: the comparison
    # takes the three with a value at both sizes, and is made
    claim2d = dict(claim2, datasets={
        k: dict(v, c_ref=dict(v['c_ref'], statot=None),
                larger=dict(c_ref={'cellrank': 1.3, 'palantir': 1.3, 'pba': 1.3, 'statot': 1.3},
                            spread={e: 0.7 for e in ('cellrank', 'palantir', 'pba', 'statot')})
                if v['larger'] != D.NOT_RUN else D.NOT_RUN)
        for k, v in claim2['datasets'].items()})
    o4 = D.decide(claim1, claim2d, claim3)
    check('decide: at 49,116 cells the same entrants at both sizes, those with a value at both (three of four here)',
          o4['claim2']['snapshot_size']['effects']['D']['datasets'] == 3 and
          'not robust to the snapshot size' in o4['labels'][1])
    # the native arm of claim 2 over the matched arm's entrants: five entrants with a value (c_ref 0.6, D +0.4); in the
    # native arm those five at 0.9, 0.9, 0.9, 1.5, 1.5 (median 0.9, D +0.1: the same sign) and STEMNET and scRL, which
    # have no value in the matched arm, at 1.5 (with them the median would be 1.5 and D -0.5)
    five = ('cellrank', 'palantir', 'pba', 'fatecompass', 'statot')
    nat = dict(c_ref=dict(zip(ALL, [0.9, 0.9, 0.9, 1.5, 1.5, 1.5, 1.5])), spread={e: 0.7 for e in ALL})
    claim2c = dict(claim2, datasets={k: dict(v, c_ref={e: (0.6 if e in five else None) for e in ALL}, native=nat)
                                     for k, v in claim2['datasets'].items()})
    o3 = D.decide(claim1, claim2c, claim3)
    check('decide: claim 2\'s native arm over the matched arm\'s five entrants: D +0.1 there, the same sign, no label',
          close(o3['claim2']['pipeline']['effects']['D']['native'], 0.1) and
          'not robust to the pipeline' not in o3['labels'][1])
    check('the other sign: 0 has none (0 against 0.5 is not the other sign); -0.1 against 0.5 is',
          not D.other_sign(0.0, 0.5) and D.other_sign(-0.1, 0.5) and not D.other_sign(None, 0.5))


def test_wrong_inputs():
    def bad(change):
        c = list(inputs())
        change(c)
        return raises(D.decide, *c)
    nan = np.nan
    cases = [
        ('claim 2\'s reference condition NaN', lambda c: c[1]['datasets']['e0'].__setitem__('condition', nan)),
        ('claim 2\'s reference condition the string \'False\'',
         lambda c: c[1]['datasets']['e0'].__setitem__('condition', 'False')),
        ('claim 2\'s E in the simulations for two seeds where D has three',
         lambda c: c[1]['simulations'].__setitem__('wf', dict(D=[0.3, 0.4, 0.5], E=[0.3, 0.5]))),
        ('claim 2\'s D in the simulations a scalar', lambda c: c[1]['simulations'].__setitem__('wf', dict(D=0.4,
                                                                                                          E=[0.3] * 3))),
        ('claim 3: LineageSim given two seeds of three',
         lambda c: c[2]['families'].__setitem__('lineagesim', {e: rec([0.7, 0.9], [0.1, 0.3]) for e in ALL})),
        ('claim 3: one entrant with 1,000 seeds',
         lambda c: c[2]['families']['wf'].__setitem__('pba', rec([0.8] * 1000, [0.2] * 1000))),
        ('claim 3: the evaluated seeds as numbers with a NaN',
         lambda c: c[2]['families']['wf'].__setitem__('pba', dict(R_B=[0.7, 0.8, nan], R_P=[0.1, 0.2, 0.3],
                                                                  evaluated=[1.0, 1.0, nan]))),
        ('claim 3: a fault found with no entrant departing', lambda c: c[2].__setitem__('fault_found', True)),
        ('claim 3: the hidden level empty', lambda c: c[2].__setitem__('hidden', {})),
        ('claim 3: scRL missing at the hidden level', lambda c: c[2]['hidden'].pop('scrl')),
        ('claim 3: an unknown key (fault_fonud)', lambda c: c[2].__setitem__('fault_fonud', True)),
        ('claim 3: the hidden level\'s number of seeds left out', lambda c: c[2].__setitem__('seeds', N3)),
        ('claim 1: an entrant run in both spaces with its ratios missing',
         lambda c: [d['ratios'].pop('pba') for d in c[0]['datasets'].values()]),
        ('claim 1: an entrant\'s runs missing', lambda c: [d['runs'].pop('statot') for d in c[0]['datasets'].values()]),
        ('claim 1: draws of different lengths', lambda c: c[0]['datasets']['d0']['ratios'].__setitem__('pba', [1.0] * 4)),
        ('claim 1: ratios given as a scalar', lambda c: c[0]['datasets']['d0']['ratios'].__setitem__('pba', 2.0)),
        ('claim 1: the simulations given an unknown family', lambda c: c[0]['simulations'].__setitem__('diffusion',
                                                                                                         [1, 2])),
        ('claim 1: six seeds\' L for a family of three', lambda c: c[0]['simulations'].__setitem__(
            'wf', [0.3, 0.5, nan, nan, nan, nan])),
        ('claim 2: the spread ratio left out', lambda c: c[1]['datasets']['e0'].pop('spread')),
        ('claim 2: an unknown entrant', lambda c: c[1]['datasets']['e0']['c_ref'].__setitem__('moscot', 0.5)),
        ('claim 1: the native arm left out (not "not run")', lambda c: c[0]['datasets']['d0'].pop('native')),
        ('claim 2: the 49,116-cell runs left out (not "not run")', lambda c: c[1]['datasets']['e0'].pop('larger')),
        ('claim 2: the native arm given with a key missing',
         lambda c: c[1]['datasets']['e0'].__setitem__('native', dict(c_ref={e: 1.0 for e in ALL}))),
        ('claim 1: an unknown key in a dataset', lambda c: c[0]['datasets']['d0'].__setitem__('has_value', {})),
    ]
    for name, change in cases:
        check(f'decide refuses: {name}', bad(change))
    check('decide takes the same inputs when nothing is wrong', D.decide(*inputs())['verdicts'] is not None)


if __name__ == '__main__':
    for f in (test_median_log, test_claim1, test_claim1_floor, test_claim2, test_across, test_verdict_levels,
              test_simulations, test_claim2_across, test_claim3_entrant, test_check, test_claim3_verdict,
              test_marking, test_decide, test_wrong_inputs):
        f()
    print('all checks passed' if not FAIL else f'FAILED: {FAIL}')
    sys.exit(1 if FAIL else 0)
