"""The decision code (notes/benchmark/PROTOCOL.md, sections 7 and 9; plan, sections 33 and 34): from the entrants'
values to each claim's dataset-level effect, eligibility and verdict, with the labels printed beside the verdicts.
`decide` takes every claim's inputs and returns the three verdicts with their labels, so that no caller combines
anything; the functions it calls take plain arrays, so that the tests (benchmark/tests/test_decide.py) give them answers
worked by hand. benchmark/stagec/decide_dryrun.py runs it on the discovery data and the development triplets, the only
data it has seen before the protocol is fixed. Inputs are checked, and a wrong one raises ValueError rather than give a
verdict: an entrant outside the claim's own entrants, or one of them missing; a family other than the claim's own
(section 2.8: Wright-Fisher and LineageSim for claims 1 and 3, Wright-Fisher and the diffusion for claim 2); a number of seeds that the lists do not have (each family's number of seeds is an argument); an evaluated
seed given otherwise than as True or False; a reference condition that is not True or False; an undefined value where
a value is counted (an effect of an eligible dataset, R_B or R_P on an evaluated seed); an unknown key; a fault found
with no entrant departing; and the native arm's or the 49,116-cell runs' inputs left out (a dataset where they were not
made says "not run", which prints as such). A claim that cannot be decided (too few eligible datasets, the simulations'
condition failing, the check without a bounded entrant, a fault, fewer than five in E) gets "no verdict" with its
reason; "not decided" is for a claim tested and neither supported nor contradicted.

Claim 1 (sections 6.1 and 9.1; plan, section 35). The claim's four entrants are CellRank, Palantir, PBA and
StationaryOT; FateCompass is not one, since its own call computes principal components from the expression and so never
reads the space it is given. An entrant has a value on a dataset where its runs on all cells finished, after rule 1, in
both spaces, the spread of its shares on all cells over the scored cells is at least 0.01 in each space (below it the
entrant is flat there and has no ratio), and at least half of its draws have a ratio (exactly half passing). An entrant
that runs on the principal components and fails on the UMAP has no value and is tabled beside L. In each draw the
median entrant's paired ratio, on the log scale (for an even number of entrants, the mean of the two middle
logarithms), over the entrants with a value; a draw in which one of them has no ratio (none, or a ratio of 0 or
infinity) is undefined and left out. L is the mean of the defined draws' values, s_d their standard deviation. A
dataset is eligible with at least three of the four entrants and at least half of its draws defined (exactly half
passing). In the simulations a seed has an L only with three entrants with a value; a family with fewer than two
thirds of its seeds with an L is "not evaluable in the simulations (<family>)", and an evaluable family whose mean L is
not above 0 at 0.05 one-sided is "not reproduced in the simulations (<family>)"; neither conditions the verdict.

Claim 2 (section 9.2). D = 1 - the median entrant's c_ref and E = 1 - the median entrant's spread ratio over the
earliest third, each median over the entrants with a value for it (coverage of at least half of the earliest third's
cells, the quantity defined). A dataset is eligible when the reference condition holds (the 95% interval of
Cov(m, y) above 0), at least five of the seven entrants have a value for both quantities and D and E are defined.
Inside a bootstrap draw the medians are taken over the same entrants, and a draw in which one of them is undefined is
an undefined draw, which counts at minus infinity for the lower end of the interval and at plus infinity for the upper
end (section 5.7): with 50 or more of the 2,000 draws undefined there is no interval and no variance.

Across datasets (section 7). The one-sample t-test of the eligible datasets' effects, one-sided in the claim's
direction (benchmark/stats.py, t_test); fewer than four eligible datasets: estimates and no verdict. Effects that are
all equal have no variance, and the comparison is exact: p = 0 where their common value lies strictly beyond 0 in the
tested direction, else 1 (so effects all at 0 give p = 1); the same holds over seeds. Claim 2's p-value is the larger
of those of D and E, both one-sided above 0, and it has no "contradicted". The simulations condition claim 2's verdict:
in each of its families (Wright-Fisher and the diffusion, CLAIM2_FAMILIES) the means of D and of E over seeds above 0 with a one-sided p below 0.05, at least two thirds of the
seeds defined (exactly two thirds passing). They do not condition claim 1's, which they label (above). "Supported" by Holm's
procedure over the three claims, "contradicted" at 0.05/3 (stats.verdicts, which takes exactly three claims). The
labels printed with the verdicts: "not robust to the unit", for a claim supported on datasets whose test on source means
(a source's effect the mean of its datasets'; for claim 2 the larger of the two tests' p-values) is not below 0.05;
"not robust to the pipeline", where the mean of the effect (for claim 2, of D or of E) over the eligible datasets has
the other sign in the native arm, over the same entrants and the same datasets; for claim 2, "not robust to the
snapshot size", where the mean of D or of E over the datasets compared has the other sign at 49,116 cells than at the
limit: the datasets run at 49,116 cells that are claim 2's datasets at the limit (section 2.3's point 4 and section
9.2's reference condition there; five of seven not required), over the entrants with a value at both sizes (a dataset
with fewer than three such entrants is not compared for that effect; finding F3 and ruling R4, correction C13); whether
the label would differ over the eligible datasets alone is printed beside.
Where the test on source means cannot be made (fewer than two sources), the label reads "not robust to the unit (fewer
than two sources)". The means beside these two labels are printed with their t intervals.

Claim 3 (section 9.3). Per family and entrant, over the seeds on which it is evaluated (at least two thirds of the
family's seeds, exactly two thirds passing, else not evaluable): p_B, the one-sided t-test of mean |R_B| > 0.2; p_P, of
mean R_P < 0.5; p_out = min(1, 2 min(p_B, p_P)); p_in = max(p'_B, p'_P) for mean |R_B| < 0.2 and mean R_P > 0.5, and 1
unless |R_B| is at most 0.2 on every evaluated seed. The check (Wright-Fisher at the hidden level) covers the entrants
evaluable there; for each, d is the mean of R_P - R_B over its evaluated seeds, and it is bounded (the 90% t interval of
d within +-0.1), departs (|d| - t SE above 0.1, the two-sided t at 0.05 over the number of entrants the check covers)
or neither; the check passes with at least one entrant bounded and none departing. A departing entrant for which no
fault of our code is found is set aside. E: the entrants evaluable in both families, in Wright-Fisher at both of its
levels (so an entrant the check cannot read is not in E), and not set aside. A fault found sends the triplets to their
one rerun; the rerun is read by the same rule (rerun=True) and nothing follows it: a fault found there, or no entrant
bounded, gives no verdict. With fewer than five in E, or no entrant bounded, claim 3 gets no verdict. A family's
p-value for "supported" is the largest p_out over E, the claim's the larger of the two families'; an entrant's p_in is
multiplied by the number in E (Bonferroni), its p-value for "contradicted" is the larger of its two families' adjusted
values, and the claim's the smallest over E. An entrant whose reading (outside, inside or neither, at 0.05/3) would
change if each seed's R_P moved by 0.1 towards 0.5, and not past it, is marked.
"""
import os
import sys

import numpy as np
from scipy import stats as sps

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import scores as SC  # noqa: E402  (benchmark/scores.py: percentile intervals under section 5.7's rule)
import stats as BS  # noqa: E402  (benchmark/stats.py: the t-test, Holm's procedure, the verdicts)

CLAIM1 = ('cellrank', 'palantir', 'pba', 'statot')   # FateCompass reads no space (fatecompass.py line 44: sc.tl.pca)
CLAIM23 = ('cellrank', 'palantir', 'pba', 'fatecompass', 'statot', 'stemnet', 'scrl')
FAMILIES = ('wf', 'lineagesim')                    # claims 1 and 3's families (section 2.8): claim 3's verdict, claim 1's
CLAIM2_FAMILIES = ('wf', 'diffusion')               # labels; claim 2's condition rests on Wright-Fisher and the diffusion
FAMILY_NAMES = {'wf': 'Wright-Fisher', 'lineagesim': 'LineageSim', 'diffusion': 'the diffusion'}   # (section 2.8:
                                                    # LineageSim "cannot serve claim 2")
B_MAX, P_MIN, MARGIN = 0.2, 0.5, 0.1
FLAT = 0.01                                         # claim 1: the least spread of an entrant's shares on all cells
MIN_DATASETS = 4
MIN_E = 5
LEVEL = 0.05


# ------------------------------------------------------------------------------------------------- inputs and counts
def _known(names, allowed, what):
    """Only the claim's own entrants: any other name is an error of the inputs."""
    bad = sorted(set(names) - set(allowed))
    if bad:
        raise ValueError(f'{what}: {bad} not among the claim\'s entrants {list(allowed)}')


def _families(fams, what, families=FAMILIES):
    if set(fams) != set(families):
        raise ValueError(f'{what}: the families are {list(families)}, not {sorted(fams)}')


def _seed_count(n, what):
    """A family's number of seeds: a positive integer, given by the caller (the lists are checked against it)."""
    if isinstance(n, (bool, np.bool_)) or not isinstance(n, (int, np.integer)) or n < 1:
        raise ValueError(f'{what}: the number of seeds is a positive integer, not {n!r}')
    return int(n)


def _values(values, n, what):
    """One value per seed (or draw): n numbers, None or NaN where there is none."""
    if np.ndim(values) != 1 or len(values) != n:
        raise ValueError(f'{what}: {n} values expected, one per seed, not {np.shape(values)}')
    return np.array([np.nan if v is None else v for v in values], float)


def _flags(values, n, what):
    """Which seeds are evaluated: n of True or False (a number or NaN is an error of the inputs)."""
    if np.ndim(values) != 1 or len(values) != n or not all(isinstance(v, (bool, np.bool_)) for v in values):
        raise ValueError(f'{what}: the evaluated seeds are {n} of True or False')
    return np.asarray(values, bool)


def _keys(d, required, optional, what):
    """A dict of inputs with exactly the keys it may have: an unknown key (a misspelt one) is an error."""
    if not isinstance(d, dict):
        raise ValueError(f'{what}: a dict of inputs')
    missing, unknown = set(required) - set(d), set(d) - set(required) - set(optional)
    if missing or unknown:
        raise ValueError(f'{what}: missing {sorted(missing)}, unknown {sorted(unknown)}')


NOT_RUN = 'not run'


def at_least_two_thirds(n, total):
    """Enough seeds: at least two thirds of them (exactly two thirds passing), and at least two for a t-test."""
    return n >= 2 and 3 * n >= 2 * total


def at_least_half(n, total):
    """Enough draws: at least half of them (exactly half passing)."""
    return total > 0 and 2 * n >= total


def _defined(v):
    return v is not None and bool(np.isfinite(v))


def _down(v):
    """A spread to four decimals, rounded down, so that one below 0.01 never reads as 0.0100 (below 0.0001, to two
    significant digits)."""
    if not _defined(v):
        return 'undefined'
    return f'{v:.1e}' if v < 1e-4 else f'{np.floor(v * 1e4) / 1e4:.4f}'


# ------------------------------------------------------------------------------------------------ the median entrant
def median_log(values):
    """The median on the log scale: for an even number, the mean of the two middle logarithms."""
    v = np.sort(np.log(np.asarray(values, float)))
    n = len(v)
    return float(v[n // 2]) if n % 2 else float((v[n // 2 - 1] + v[n // 2]) / 2)


def median_plain(values):
    """The median of the values (for an even number, the mean of the two middle values)."""
    return float(np.median(np.asarray(values, float)))


def median_over(values, entrants, log=False):
    """The median over the given entrants of {entrant: value}; NaN (an undefined draw) if one of them has no finite
    value (and, on the log scale, no positive one: a ratio of 0 or infinity is no value)."""
    vals = [values.get(e, np.nan) for e in entrants]
    if not entrants or any(v is None or not np.isfinite(v) or (log and v <= 0) for v in vals):
        return float('nan')
    return median_log(vals) if log else median_plain(vals)


# ----------------------------------------------------------------------------------------------------------- claim 1
def claim1_value(run, draws_with_ratio, draws):
    """An entrant's value for claim 1 on a dataset (sections 6.1 and 9.1). run: dict(pca=, umap=, spread_pca=,
    spread_umap=): whether its run on all cells finished in each space after rule 1, and the spread of its shares there
    over the scored cells (the scale-free change's denominator). Returns None where it has a value, else the reason:
    no run on all cells on the principal components; runs on the principal components and fails on the UMAP (tabled
    beside L); flat on the principal components or on the UMAP (spread below 0.01, with the spread); or fewer than half
    of its draws with a ratio."""
    if not run.get('pca'):
        return 'no run on all cells on the principal components'
    if not run.get('umap'):
        return 'runs on the principal components and fails on the UMAP'
    flat = [f'flat on the {name} (spread {_down(run[key])})' for key, name in (('spread_pca', 'principal components'),
                                                                            ('spread_umap', 'UMAP'))
            if not _defined(run.get(key)) or run[key] < FLAT]
    if flat:
        return '; '.join(flat)
    if not at_least_half(draws_with_ratio, draws):
        return 'fewer than half of its draws with a ratio'
    return None


def claim1_dataset(ratios, runs=None, entrants=None):
    """ratios: {entrant: the paired ratio per draw (NaN where it has none)}, the draws in one order for every entrant;
    runs: {entrant: dict(pca=, umap=, spread_pca=, spread_umap=)}, its runs on all cells (claim1_value); entrants: the
    median's entrants where they are fixed elsewhere (the native arm, over the matched arm's entrants; runs not read).
    Returns the median's entrants, each other entrant's reason for having no value (and those that run on the
    principal components and fail on the UMAP, tabled beside L), the per-draw values (log of the median ratio; NaN for
    an undefined draw), L, s_d, the numbers of draws and of defined draws, and eligibility (three of the four entrants,
    half of the draws defined)."""
    _known(ratios, CLAIM1, 'claim 1')
    if any(np.ndim(v) != 1 for v in ratios.values()):
        raise ValueError('claim 1: each entrant\'s ratios are a list, one per draw')
    lengths = {len(v) for v in ratios.values()}
    if len(lengths) > 1:
        raise ValueError(f'claim 1: the entrants have different numbers of draws {sorted(lengths)}')
    n = lengths.pop() if lengths else 0

    def with_ratio(e):
        return sum(1 for v in ratios.get(e, []) if _defined(v) and 0 < v < np.inf)
    no_value = {}
    if entrants is None:
        if runs is None:
            raise ValueError('claim 1: the runs on all cells decide each entrant\'s value')
        _known(runs, CLAIM1, 'claim 1')
        for e in CLAIM1:
            if e not in runs:
                raise ValueError(f'claim 1: {e}\'s runs on all cells are missing (an entrant not run is given as such)')
            _keys(runs[e], ('pca', 'umap', 'spread_pca', 'spread_umap'), (), f'claim 1 ({e}\'s runs)')
            if runs[e]['pca'] and runs[e]['umap'] and e not in ratios:
                raise ValueError(f'claim 1: {e} ran in both spaces but has no ratios (NaN per draw where none)')
            why = claim1_value(runs[e], with_ratio(e), n)
            if why:
                no_value[e] = why
        ents = [e for e in CLAIM1 if e not in no_value]
    else:
        _known(entrants, CLAIM1, 'claim 1')
        ents = [e for e in CLAIM1 if e in entrants]
    per = np.array([median_over({e: ratios[e][i] for e in ents if e in ratios}, ents, log=True) for i in range(n)],
                   float)
    ok = np.isfinite(per)
    out = dict(entrants=ents, no_value=no_value,
               fails_on_umap=[e for e, why in no_value.items() if why.startswith('runs on the principal components')],
               per_draw=per.tolist(), draws=int(n), defined=int(ok.sum()),
               L=float(per[ok].mean()) if ok.any() else None,
               s_d=float(per[ok].std(ddof=1)) if ok.sum() > 1 else None)
    out['eligible'] = bool(len(ents) >= 3 and at_least_half(int(ok.sum()), n))
    out['why_not'] = None if out['eligible'] else ('fewer than three of the four entrants with a value'
                                                   if len(ents) < 3 else 'fewer than half of the draws defined')
    return out


def claim1_seed(ratios, runs):
    """One simulated seed (section 9.1): L from its one draw, defined only with three of the four entrants with a value
    (claim1_dataset's eligibility on one draw). Returns the seed's L (None if it has none) and claim1_dataset's result."""
    res = claim1_dataset(ratios, runs)
    return (res['L'] if res['eligible'] else None), res


# ----------------------------------------------------------------------------------------------------------- claim 2
def claim2_dataset(c_ref, spread, condition, entrants_D=None, entrants_E=None):
    """c_ref, spread: {entrant: the point estimate over the earliest third, None where the entrant has no value (its
    coverage there below one half, or the quantity undefined)}; condition: the reference condition (the 95% interval
    of Cov(m, y) above 0); entrants_D, entrants_E: the medians' entrants where they are fixed elsewhere (the native arm,
    the limit beside 49,116 cells). Returns each median's entrants, D, E and eligibility: five of the seven entrants
    with a value for both quantities."""
    _known(c_ref, CLAIM23, 'claim 2')
    _known(spread, CLAIM23, 'claim 2')
    if not isinstance(condition, (bool, np.bool_)):
        raise ValueError(f'claim 2: the reference condition is True or False, not {condition!r}')
    for given in (entrants_D, entrants_E):
        if given is not None:
            _known(given, CLAIM23, 'claim 2')
    ec = [e for e in CLAIM23 if _defined(c_ref.get(e))] if entrants_D is None else \
        [e for e in CLAIM23 if e in entrants_D]
    es = [e for e in CLAIM23 if _defined(spread.get(e))] if entrants_E is None else \
        [e for e in CLAIM23 if e in entrants_E]
    both = [e for e in ec if e in es]
    D = 1 - median_over(c_ref, ec) if ec else float('nan')
    E = 1 - median_over(spread, es) if es else float('nan')
    out = dict(entrants_D=ec, entrants_E=es, entrants_both=both, D=D if np.isfinite(D) else None,
               E=E if np.isfinite(E) else None, condition=bool(condition))
    why = ('the reference condition does not hold' if not condition else
           'fewer than five of the seven entrants with a value for both quantities' if len(both) < 5 else
           'D or E undefined' if not (np.isfinite(D) and np.isfinite(E)) else None)
    return dict(out, eligible=why is None, why_not=why)


def claim2_variance(boot_c_ref, boot_spread, entrants_D, entrants_E):
    """The variances of D and E for the summary beside the test (sections 5.7 and 7): from their 95% percentile
    intervals over the bootstrap draws, ((q97.5 - q2.5) / 3.92)^2, the medians taken in every draw over the same
    entrants. A draw in which one of them is undefined is an undefined draw; it is never dropped but counts at minus
    infinity for the lower end and plus infinity for the upper (scores.percentile_interval, 'unbounded'), so that with
    50 or more of 2,000 draws undefined there is no interval and the variance is None. boot_*: {entrant: values per
    draw}."""
    def var(boot, ents):
        _known(boot, CLAIM23, 'claim 2')
        lengths = {len(boot[e]) for e in ents}
        if len(lengths) != 1:
            raise ValueError(f'claim 2: the entrants have different numbers of bootstrap draws {sorted(lengths)}')
        n = lengths.pop()
        per = np.array([median_over({e: boot[e][i] for e in ents}, ents) for i in range(n)], float)
        lo, hi = SC.percentile_interval(1 - per, 0.95, 'unbounded')
        if not (np.isfinite(lo) and np.isfinite(hi)):
            return None
        return float(((hi - lo) / 3.92) ** 2)
    return dict(var_D=var(boot_c_ref, entrants_D), var_E=var(boot_spread, entrants_E))


# ------------------------------------------------------------------------------------------------- across datasets
def one_sided(y, direction):
    """The one-sample t-test of the effects y (one per dataset, or per seed), one-sided: p for a mean above 0
    (direction +1) or below it (-1). Effects that are all equal are compared exactly: p = 0 where their common value
    lies strictly beyond 0 in the tested direction, else 1. An undefined effect raises."""
    y = np.asarray(y, float)
    if not np.isfinite(y).all():
        raise ValueError('an undefined effect among those tested: a dataset or seed without one is not counted')
    t = BS.t_test(y)
    if np.ptp(y) == 0:
        return (0.0 if direction * y[0] > 0 else 1.0), t
    return float(t['p_greater'] if direction > 0 else t['p_less']), t


def source_means(effects, sources):
    """A source's effect is the mean of its datasets' effects (in the order the sources first appear)."""
    effects, sources = np.asarray(effects, float), np.asarray(sources)
    names = list(dict.fromkeys(sources.tolist()))
    return names, np.array([effects[sources == s].mean() for s in names])


def simulations_condition(family_effects, direction, seeds, families=FAMILIES):
    """In each family, the mean over seeds in the given direction with a one-sided p below 0.05. family_effects:
    {family: the seeds' effects (NaN or None for an undefined seed)}, for the claim's families (claim 1: Wright-Fisher
    and LineageSim; claim 2: Wright-Fisher and the diffusion, CLAIM2_FAMILIES); seeds: {family: its number of seeds},
    which each list must have; a family with fewer than two thirds of its seeds defined does not meet it."""
    _families(family_effects, 'the simulations', families)
    _families(seeds, 'the simulations\' numbers of seeds', families)
    out = {}
    for f in families:
        y = _values(family_effects[f], _seed_count(seeds[f], 'the simulations'), f'the simulations ({FAMILY_NAMES[f]})')
        ok = np.isfinite(y)
        if not at_least_two_thirds(int(ok.sum()), len(y)):
            out[f] = dict(met=False, p=None, n=int(ok.sum()), seeds=int(len(y)),
                          why='fewer than two thirds of the seeds defined')
            continue
        p, _ = one_sided(y[ok], direction)
        out[f] = dict(met=bool(p < LEVEL), p=float(p), mean=float(y[ok].mean()), n=int(ok.sum()), seeds=int(len(y)))
    return all(v['met'] for v in out.values()), out


def claim1_simulation_labels(family_L, seeds):
    """Claim 1's simulations condition nothing; they give labels printed with the verdict (section 9.1). family_L:
    {'wf': the seeds' L (NaN or None for a seed without one), 'lineagesim': ...}; seeds: {family: its number of seeds}.
    A family with fewer than two thirds of its seeds with an L is "not evaluable in the simulations (<family>)"; an
    evaluable family whose mean L over seeds is not above 0 at 0.05 one-sided is "not reproduced in the simulations
    (<family>)"."""
    _, fam = simulations_condition(family_L, +1, seeds)
    labels = []
    for f in FAMILIES:
        if fam[f]['p'] is None:
            labels.append(f'not evaluable in the simulations ({FAMILY_NAMES[f]})')
        elif not fam[f]['met']:
            labels.append(f'not reproduced in the simulations ({FAMILY_NAMES[f]})')
    return labels, fam


def claim_across(effects, sources, direction, contradicted=True, sims_supported=True):
    """One effect's test over the eligible datasets. effects, sources: one per eligible dataset. Returns p_supported
    and p_contradicted for stats.verdicts (None: cannot be), the t-test, and the test on source means beside it (its p
    None with fewer than two sources)."""
    effects = np.asarray(effects, float)
    if len(sources) != len(effects):
        raise ValueError('one source per dataset')
    out = dict(k=int(len(effects)))
    if len(effects) < MIN_DATASETS:
        return dict(out, p_supported=None, p_contradicted=None, p_one_sided=None, sources_test=dict(p=None),
                    why='fewer than four eligible datasets: estimates only')
    p_sup, t = one_sided(effects, direction)
    p_con, _ = one_sided(effects, -direction)
    names, means = source_means(effects, sources)
    src = dict(sources=names, means=means.tolist(),
               p=float(one_sided(means, direction)[0]) if len(means) >= 2 else None)
    out.update(t_test=t, sources_test=src, p_one_sided=float(p_sup), p_opposite=float(p_con),
               p_supported=float(p_sup) if sims_supported else None,
               p_contradicted=float(p_con) if contradicted else None, why=None)
    return out


def claim2_across(D, E, sources, simulations, seeds):
    """Claim 2 over its eligible datasets (sections 9 and 9.2). D, E, sources: one per eligible dataset; simulations:
    {'wf': dict(D=the seeds' D, E=the seeds' E), 'diffusion': ...} at the calibrated level (CLAIM2_FAMILIES, section
    2.8: Wright-Fisher and the diffusion), NaN for an undefined seed,
    each list of the family's number of seeds (seeds: {family: number}).
    The t-tests of D and of E, each one-sided above 0; the claim's p-value for Holm's procedure is the larger of the
    two, since both must hold, and None (cannot be supported) where the simulations' condition fails: in each family
    the means of D and of E over seeds above 0 at 0.05. No "contradicted". Beside it, the tests on source means of D
    and of E; the larger of their p-values decides the label."""
    D, E = np.asarray(D, float), np.asarray(E, float)
    if len(D) != len(E):
        raise ValueError('claim 2: one D and one E per eligible dataset')
    _families(simulations, 'claim 2\'s simulations', CLAIM2_FAMILIES)
    for f in CLAIM2_FAMILIES:
        _keys(simulations[f], ('D', 'E'), (), f'claim 2\'s simulations ({FAMILY_NAMES[f]})')
    met_D, fam_D = simulations_condition({f: simulations[f]['D'] for f in CLAIM2_FAMILIES}, +1, seeds, CLAIM2_FAMILIES)
    met_E, fam_E = simulations_condition({f: simulations[f]['E'] for f in CLAIM2_FAMILIES}, +1, seeds, CLAIM2_FAMILIES)
    sims = dict(met=bool(met_D and met_E), D=fam_D, E=fam_E)
    a = claim_across(D, sources, +1, contradicted=False)
    b = claim_across(E, sources, +1, contradicted=False)
    out = dict(k=a['k'], D=a, E=b, simulations=sims, p_contradicted=None)
    if a['p_one_sided'] is None:
        return dict(out, p_one_sided=None, p_supported=None, sources_test=dict(p=None), why=a['why'])
    p = max(a['p_one_sided'], b['p_one_sided'])
    ps = (a['sources_test']['p'], b['sources_test']['p'])
    return dict(out, p_one_sided=float(p), p_supported=float(p) if sims['met'] else None,
                sources_test=dict(p=None if None in ps else float(max(ps)), D=a['sources_test'], E=b['sources_test']),
                why=None if sims['met'] else 'the simulations\' condition fails: cannot be supported')


def claim3_with_record(claim3, chk):
    """Claim 3's verdict with the record of the search for a fault (ruling R8, the coordinating session, 2026-11-29):
    where claim3 carries 'record' (benchmark/confirm/decision.py reads the committed record named in the ledger, None
    where there is none), fault_found and rerun are the record's, set by the coordinating session after the cause of a
    departing entrant is sought by section 9.3's definition (a test that fails before and passes after); with an
    entrant departing and no record, claim 3 has no verdict, and says why; a record naming other departing entrants
    than the check's is refused. Without 'record' (the dry runs), claim3's own fault_found and rerun, as before."""
    if 'record' not in claim3:
        return claim3_verdict(claim3['families'], chk, {f: claim3['seeds'][f] for f in FAMILIES},
                              fault_found=claim3.get('fault_found', False), rerun=claim3.get('rerun', False))
    rec = claim3['record']
    if rec is not None and sorted(rec.get('departs') or []) != sorted(chk['departs']):
        raise ValueError(f"claim 3: the record of the search for a fault names {rec.get('departs')}, the check's "
                         f"departing entrants are {chk['departs']}")
    if chk['departs'] and rec is None:
        return dict(p_supported=None, p_contradicted=None, E=[], set_aside=[], check_passes=chk['passes'],
                    bounded=chk['bounded'], rerun=False, final=False, departs=list(chk['departs']),
                    why=f"{', '.join(chk['departs'])} depart{'s' if len(chk['departs']) == 1 else ''} in the check and "
                        f"no committed record of the search for a fault of our code (section 9.3) exists: no verdict "
                        f"for claim 3")
    rec = rec or {}
    return claim3_verdict(claim3['families'], chk, {f: claim3['seeds'][f] for f in FAMILIES},
                          fault_found=rec.get('fault_found', False), rerun=rec.get('rerun', False))


def claims_verdicts(per_claim):
    """per_claim: [claim_across(...), claim2_across(...), claim3_verdict(...)] for claims 1, 2 and 3, in that order.
    The verdicts (stats.verdicts; a claim that cannot be decided enters Holm's procedure with p = 1) with, for a claim
    that has neither p-value, "no verdict" and its reason in place of "not decided"; and, per claim, the label "not
    robust to the unit" for a claim 1 or 2 supported on datasets whose test on source means is not below 0.05 (or
    cannot be made, then "not robust to the unit (fewer than two sources)"). Returns the verdicts, the labels and the
    reasons (None where a claim was tested)."""
    if len(per_claim) != 3:
        raise ValueError(f'three claims, not {len(per_claim)}')
    v = BS.verdicts([c.get('p_supported') for c in per_claim], [c.get('p_contradicted') for c in per_claim], LEVEL)
    labels, reasons = [], []
    for i, (c, verdict) in enumerate(zip(per_claim, v)):
        if c.get('p_supported') is None and c.get('p_contradicted') is None:
            v[i] = 'no verdict'
            reasons.append(c.get('why') or 'no p-value')
        else:
            reasons.append(None)
        p_src = (c.get('sources_test') or {}).get('p')
        unit = []
        if i < 2 and v[i] == 'supported':                # claims 1 and 2 have a test on source means beside them
            if p_src is None:
                unit = ['not robust to the unit (fewer than two sources)']
            elif p_src >= LEVEL:
                unit = ['not robust to the unit']
        labels.append(unit)
    return v, labels, reasons


def other_sign(a, b):
    """Two means of one effect have opposite signs (a mean of exactly 0 has none)."""
    return a is not None and b is not None and a * b < 0


# ----------------------------------------------------------------------------------------------------------- claim 3
def _p_one(x, null, greater):
    """The one-sided p-value of the t-test over seeds of a mean above `null` (greater) or below it. Values that are
    all equal are compared exactly: p = 0 where their common value lies strictly beyond `null` in the tested direction,
    else 1."""
    x = np.asarray(x, float)
    if np.ptp(x) == 0:
        return 0.0 if (x[0] > null if greater else x[0] < null) else 1.0
    n = len(x)
    t = (x.mean() - null) / (x.std(ddof=1) / np.sqrt(n))
    return float(sps.t.sf(t, n - 1) if greater else sps.t.cdf(t, n - 1))


def _seeds(R_B, R_P, evaluated, seeds, what):
    n = _seed_count(seeds, what)
    R_B, R_P, ev = _values(R_B, n, f'{what}, R_B'), _values(R_P, n, f'{what}, R_P'), _flags(evaluated, n, what)
    if not (np.isfinite(R_B[ev]).all() and np.isfinite(R_P[ev]).all()):
        raise ValueError(f'{what}: an undefined R_B or R_P on a seed counted as evaluated')
    return R_B, R_P, ev


def claim3_entrant(R_B, R_P, evaluated, seeds):
    """One entrant in one family: R_B, R_P per seed and whether the seed is evaluated, for the family's number of
    seeds. Returns evaluability, p_B, p_P, p_out, the test that put it outside, p_in (1 unless |R_B| <= 0.2 on every
    evaluated seed) and the means."""
    R_B, R_P, ev = _seeds(R_B, R_P, evaluated, seeds, 'claim 3')
    n = int(ev.sum())
    out = dict(seeds=int(len(ev)), evaluated=n, evaluable=at_least_two_thirds(n, len(ev)))
    if not out['evaluable']:
        return out
    a, p = np.abs(R_B[ev]), R_P[ev]
    steady = bool((a <= B_MAX).all())
    p_B, p_P = _p_one(a, B_MAX, True), _p_one(p, P_MIN, False)
    p_in = max(_p_one(a, B_MAX, False), _p_one(p, P_MIN, True)) if steady else 1.0
    out.update(mean_abs_R_B=float(a.mean()), mean_R_P=float(p.mean()), p_B=p_B, p_P=p_P,
               p_out=float(min(1.0, 2 * min(p_B, p_P))), outside_by='|R_B| > 0.2' if p_B <= p_P else 'R_P < 0.5',
               p_in=float(p_in), every_seed_steady=steady)
    return out


def reading(rec, m, level=LEVEL / 3):
    """An entrant's reading in a family at Holm's first level: outside, inside (p_in times m below it) or neither."""
    if not rec.get('evaluable'):
        return 'not evaluable'
    if rec['p_out'] < level:
        return 'outside'
    return 'inside' if min(1.0, rec['p_in'] * m) < level else 'neither'


def r_p_moved(R_P):
    """Each seed's R_P moved by 0.1 towards 0.5, and not past it (the marking of section 9.3)."""
    R_P = np.asarray(R_P, float)
    return R_P + np.clip(P_MIN - R_P, -MARGIN, MARGIN)


def check_state(d, k):
    """One entrant's state in the check, from its R_P - R_B per evaluated seed (Wright-Fisher, hidden level) and the
    number k of entrants the check covers: bounded (the 90% t interval within +-0.1), departs (|d| - t SE above 0.1,
    t the two-sided quantile at 0.05/k) or neither, with the mean, SE and 90% interval. Values that are all equal have
    SE 0."""
    d = np.asarray(d, float)
    if not np.isfinite(d).all():
        raise ValueError('the check: an undefined R_P - R_B on a seed counted as evaluated')
    n = len(d)
    if n < 2 or k < 1:
        raise ValueError('the check: at least two seeds and one entrant')
    mu, se = (float(d[0]), 0.0) if np.ptp(d) == 0 else (float(d.mean()), float(d.std(ddof=1) / np.sqrt(n)))
    t90, tk = sps.t.ppf(0.95, n - 1), sps.t.ppf(1 - LEVEL / k / 2, n - 1)
    lo, hi = mu - t90 * se, mu + t90 * se
    state = 'bounded' if (lo > -MARGIN and hi < MARGIN) else 'departs' if abs(mu) - tk * se > MARGIN else 'neither'
    return dict(n=n, mean=mu, se=se, ci90=[float(lo), float(hi)], t_departs=float(tk), state=state)


def claim3_check(hidden, seeds):
    """The check (section 9.3). hidden: {entrant: dict(R_B=, R_P=, evaluated=)} in Wright-Fisher at the hidden level,
    for all seven entrants (one not evaluable is given as such); seeds: its number of seeds. It covers the entrants
    evaluable there (at least two thirds of its seeds, as in a family); for each, d is R_P - R_B over its evaluated
    seeds, and their number k divides 0.05. Returns the entrants covered and those not evaluable, each state, the
    bounded and the departing entrants, and whether it passes (at least one bounded, none departing)."""
    _known(hidden, CLAIM23, 'the check')
    missing = [e for e in CLAIM23 if e not in hidden]
    if missing:
        raise ValueError(f'the check: {missing} missing; every one of the seven is given, one not evaluable as such')
    d_by, not_ev = {}, []
    for e in CLAIM23:
        _keys(hidden[e], ('R_B', 'R_P', 'evaluated'), (), f'the check ({e})')
        R_B, R_P, ev = _seeds(hidden[e]['R_B'], hidden[e]['R_P'], hidden[e]['evaluated'], seeds, f'the check ({e})')
        if at_least_two_thirds(int(ev.sum()), len(ev)):
            d_by[e] = (R_P - R_B)[ev]
        else:
            not_ev.append(e)
    k = len(d_by)
    states = {e: check_state(d, k) for e, d in d_by.items()}
    bounded = [e for e, s in states.items() if s['state'] == 'bounded']
    departs = [e for e, s in states.items() if s['state'] == 'departs']
    return dict(k=k, covered=list(d_by), not_evaluable=not_ev, states=states, bounded=bounded, departs=departs,
                passes=bool(bounded) and not departs)


def claim3_verdict(families, check, seeds, fault_found=False, rerun=False):
    """families: {'wf': {entrant: R dict}, 'lineagesim': {...}} at the calibrated level, all seven entrants in each,
    with R dict = dict(R_B=, R_P=, evaluated=) per seed; seeds: {family: its number of seeds}; check: claim3_check's
    result. A departing entrant is set aside when no fault of our code is found; a fault is sought only for a departing
    entrant, so fault_found with none departing is an error. A fault found on the first reading sends the triplets to
    their one rerun (no verdict yet); the rerun (rerun=True) is read by the same rule and nothing follows it: a fault
    found there, or no entrant bounded, gives no verdict. Returns E, each family's entrants, the p-values for
    stats.verdicts and the reasons."""
    _families(families, 'claim 3')
    _families(seeds, 'claim 3\'s numbers of seeds')
    for flag, name in ((fault_found, 'fault_found'), (rerun, 'rerun')):
        if not isinstance(flag, (bool, np.bool_)):
            raise ValueError(f'claim 3: {name} is True or False')
    if fault_found and not check['departs']:
        raise ValueError('claim 3: a fault is sought only for a departing entrant, and none departs')
    for f in FAMILIES:
        _known(families[f], CLAIM23, f'claim 3 ({FAMILY_NAMES[f]})')
        missing = [e for e in CLAIM23 if e not in families[f]]
        if missing:
            raise ValueError(f'claim 3 ({FAMILY_NAMES[f]}): {missing} missing; every one of the seven is given')
        for e in CLAIM23:
            _keys(families[f][e], ('R_B', 'R_P', 'evaluated'), (), f'claim 3 ({FAMILY_NAMES[f]}, {e})')
    per = {f: {e: claim3_entrant(seeds=seeds[f], **r) for e, r in families[f].items()} for f in FAMILIES}
    aside = [] if fault_found else list(check['departs'])
    E = [e for e in CLAIM23 if all(per[f].get(e, {}).get('evaluable') for f in FAMILIES)
         and e in check['covered'] and e not in aside]
    out = dict(per_family=per, set_aside=aside, E=E, check_passes=check['passes'], bounded=check['bounded'],
               rerun=bool(rerun), final=not (fault_found and not rerun))
    none = dict(p_supported=None, p_contradicted=None)
    if fault_found:
        return dict(out, **none, why='a fault found in the rerun: no verdict, and no second rerun' if rerun else
                    'a fault found: the triplets are rerun once, from seed 1046, and read by the same rule')
    if not check['bounded']:
        return dict(out, **none, why='no entrant bounded in the check' + (' of the rerun' if rerun else '') +
                    ': no verdict')
    if len(E) < MIN_E:
        return dict(out, **none, why='fewer than five entrants in E: no verdict')
    m = len(E)
    fam_p = {f: max(per[f][e]['p_out'] for e in E) for f in FAMILIES}
    con = {e: max(min(1.0, per[f][e]['p_in'] * m) for f in FAMILIES) for e in E}
    marks = {}
    for f in FAMILIES:
        for e in E:
            r = families[f][e]
            moved = claim3_entrant(r['R_B'], r_p_moved(_values(r['R_P'], seeds[f], 'claim 3')), r['evaluated'],
                                   seeds[f])
            if reading(per[f][e], m) != reading(moved, m):
                marks.setdefault(e, []).append(f)
    return dict(out, family_p=fam_p, p_supported=float(max(fam_p.values())), p_contradicted=float(min(con.values())),
                p_contradicted_by_entrant=con, marked_by_R_P=marks, why=None)


# ------------------------------------------------------------------------------------------------- the three claims
def decide(claim1, claim2, claim3):
    """Every claim's inputs to the three verdicts with their labels (sections 7 and 9).

    claim1: dict(datasets={name: dict(source=, ratios=, runs=, native=dict(ratios=) or 'not run')},
                 simulations={'wf': the seeds' L (None for a seed without one), 'lineagesim': ...},
                 seeds={'wf': number of seeds, 'lineagesim': ...});
    claim2: dict(datasets={name: dict(source=, c_ref=, spread=, condition=, native=dict(c_ref=, spread=) or 'not run',
                                       larger=dict(c_ref=, spread=[, spread_all=]) or 'not run'[, spread_all=])},
                 simulations={'wf': dict(D=, E=), 'diffusion': dict(D=, E=)}, seeds={'wf': ..., 'diffusion': ...});
    claim3: dict(families={'wf': {...}, 'lineagesim': {...}} at the calibrated level, hidden={...} (Wright-Fisher at the
                 hidden level), seeds=dict(wf=, lineagesim=, hidden=)[, fault_found=False][, rerun=False]).
    native: the native arm's values on that dataset; larger: the values from the runs at 49,116 cells; 'not run' where
    they were not made, which the result says. spread_all, at each size: each entrant's spread of its run on all cells,
    over its covered scored cells, for the flat line beside the comparison at 49,116 cells (point 3; it decides
    nothing). Returns dict(verdicts=[three], reasons=[three; why a claim has no
    verdict], labels=[three lists], claim1=..., claim2=..., claim3=...)."""
    _keys(claim1, ('datasets', 'simulations', 'seeds'), (), 'claim 1')
    _keys(claim2, ('datasets', 'simulations', 'seeds'), (), 'claim 2')
    _keys(claim3, ('families', 'hidden', 'seeds'), ('fault_found', 'rerun', 'record'), 'claim 3')
    _keys(claim3['seeds'], ('wf', 'lineagesim', 'hidden'), (), 'claim 3\'s numbers of seeds')
    for name, d in claim1['datasets'].items():
        _keys(d, ('source', 'ratios', 'runs', 'native'), (), f'claim 1 ({name})')
    for name, d in claim2['datasets'].items():
        _keys(d, ('source', 'c_ref', 'spread', 'condition', 'native', 'larger'), ('spread_all',), f'claim 2 ({name})')
    # claim 1
    d1 = claim1['datasets']
    c1 = {n: claim1_dataset(d['ratios'], d['runs']) for n, d in d1.items()}
    e1 = [n for n in d1 if c1[n]['eligible']]
    a1 = claim_across([c1[n]['L'] for n in e1], [d1[n]['source'] for n in e1], +1)
    sim1_labels, sims1 = claim1_simulation_labels(claim1['simulations'], claim1['seeds'])
    nat1 = {n: claim1_dataset(_given(d1[n]['native'], ('ratios',), f'claim 1 ({n}), native')['ratios'],
                              entrants=c1[n]['entrants'])['L'] for n in e1 if d1[n]['native'] != NOT_RUN}
    pipe1 = _pipeline({'L': [(c1[n]['L'], nat1[n]) for n in nat1]}, [n for n in e1 if n not in nat1])
    # claim 2
    d2 = claim2['datasets']
    c2 = {n: claim2_dataset(d['c_ref'], d['spread'], d['condition']) for n, d in d2.items()}
    e2 = [n for n in d2 if c2[n]['eligible']]
    a2 = claim2_across([c2[n]['D'] for n in e2], [c2[n]['E'] for n in e2], [d2[n]['source'] for n in e2],
                       claim2['simulations'], claim2['seeds'])
    nat2, left2 = {}, {'D': {}, 'E': {}}
    for n in e2:
        if d2[n]['native'] != NOT_RUN:
            g = _given(d2[n]['native'], ('c_ref', 'spread'), f'claim 2 ({n}), native')
            nat2[n] = claim2_dataset(g['c_ref'], g['spread'], True, entrants_D=c2[n]['entrants_D'],
                                     entrants_E=c2[n]['entrants_E'])
            # finding F6: a fixed median's entrant without a native value takes the dataset out of that effect's
            # pipeline means; named, with the entrant
            for eff, q in (('D', 'c_ref'), ('E', 'spread')):
                miss = [e for e in c2[n][f'entrants_{eff}'] if not _defined(g[q].get(e))]
                if miss:
                    left2[eff][n] = miss
    pipe2 = _pipeline({'D': [(c2[n]['D'], nat2[n]['D']) for n in nat2],
                       'E': [(c2[n]['E'], nat2[n]['E']) for n in nat2]}, [n for n in e2 if n not in nat2], left2)
    # finding F3 and ruling R4 (correction C13's part, 2026-11-29): section 9.2's sentence governs the label: the
    # datasets compared are those run at 49,116 cells that are claim 2's datasets at L (section 2.3's point 4, which
    # leaves a failing dataset out of this input, and section 9.2's reference condition at L), each with at least three
    # entrants with a value at both sizes for that effect (five of seven not required); beside, whether the label would
    # differ over the eligible datasets alone
    run_big = [n for n in d2 if d2[n]['larger'] != NOT_RUN]
    larger = {n: (d2[n], _given(d2[n]['larger'], ('c_ref', 'spread'), f'claim 2 ({n}), at 49,116 cells',
                                ('spread_all',)))
              for n in run_big if c2[n]['condition']}
    size2 = _snapshot_size(larger)
    size2['run_there_without_the_condition_at_L'] = [n for n in run_big if not c2[n]['condition']]
    alone = _snapshot_size({n: v for n, v in larger.items() if n in e2})
    size2['over_the_eligible_datasets_alone'] = dict(datasets=[n for n in larger if n in e2], label=alone['label'],
                                                    effects=alone['effects'], differs=alone['label'] != size2['label'])
    # claim 3
    chk = claim3_check(claim3['hidden'], claim3['seeds']['hidden'])
    v3 = claim3_with_record(claim3, chk)
    verdicts, unit, reasons = claims_verdicts([a1, a2, v3])
    labels = [unit[0] + sim1_labels + (['not robust to the pipeline'] if pipe1['label'] else []),
              unit[1] + (['not robust to the pipeline'] if pipe2['label'] else []) +
              (['not robust to the snapshot size'] if size2['label'] else []),
              unit[2]]
    return dict(verdicts=verdicts, reasons=reasons, labels=labels,
                claim1=dict(datasets=c1, eligible=e1, across=a1, simulations=sims1, pipeline=pipe1),
                claim2=dict(datasets=c2, eligible=e2, across=a2, pipeline=pipe2, snapshot_size=size2),
                claim3=dict(check=chk, verdict=v3))


def _given(d, required, what, optional=()):
    """The native arm's or the 49,116-cell runs' inputs on a dataset: a dict with exactly these keys, and the optional
    ones where given ('not run' is taken before this)."""
    _keys(d, required, optional, f'{what} (or \'{NOT_RUN}\')')
    return d


def _mean_ci(values):
    """A mean over datasets with its 95% t interval (none with fewer than two)."""
    v = [x for x in values if x is not None]
    if not v:
        return None, None
    return float(np.mean(v)), (BS.t_test(v)['ci95'] if len(v) >= 2 else None)


def _pipeline(pairs_by_effect, not_run, left=None):
    """{effect: [(matched arm, native arm) per eligible dataset the native arm gives]}, and the eligible datasets on
    which the native arm was not run: the label where, for one of the effects, the means over the datasets that have
    both have opposite signs. Each mean is given with its t interval; with no dataset that has both, the label is not
    computed, and the result says so. left: {effect: {dataset: the fixed median's entrants without a native value}},
    the datasets that leave that effect's means for it, named (finding F6)."""
    out = {}
    for name, pairs in pairs_by_effect.items():
        pairs = [(a, b) for a, b in pairs if a is not None and b is not None]
        (ma, ca), (mb, cb) = _mean_ci([a for a, _ in pairs]), _mean_ci([b for _, b in pairs])
        out[name] = dict(datasets=len(pairs), matched=ma, matched_ci95=ca, native=mb, native_ci95=cb,
                         other_sign=other_sign(ma, mb))
    computed = any(v['datasets'] for v in out.values())
    left = {k: v for k, v in (left or {}).items() if v}
    return dict(effects=out, not_run=list(not_run), computed=computed, left_by_an_entrant_without_a_native_value=left,
                note=None if not not_run else f"the native arm not run on {', '.join(not_run)}" +
                ('' if computed else ': not computed'),
                left_note='; '.join(f"{n} leaves the native {eff} mean: no native value for {', '.join(es)}"
                                    for eff, by in left.items() for n, es in by.items()) or None,
                label=any(v['other_sign'] for v in out.values()))


def _flat_at_both_sizes(limit, larger, key, ents):
    """Point 3 (the coordinating session, 2026-11-29), beside the comparison's D or E on one dataset, deciding nothing:
    over the comparison's entrants (ents: a value at both sizes for that effect), those flat at L and those flat at
    49,116 cells, each by that size's own run ('spread_all': the run on all cells, over its covered scored cells, below
    FLAT), named with their spreads (an entrant without a recorded spread named apart and kept); the effect at each size without
    the entrants flat at that size, with their number (none where no entrant is left); and, as section 9.2 compares the
    same entrants at both sizes (K6), the effect at both sizes without the entrants flat at either size, with their
    number. None where a size's spreads are not given."""
    sp = {'L': limit.get('spread_all'), '49116': larger.get('spread_all')}
    if sp['L'] is None or sp['49116'] is None:
        return None
    out, gone = {}, set()
    for size, vals in (('L', limit[key]), ('49116', larger[key])):
        flat = {e: sp[size][e] for e in ents if _defined(sp[size].get(e)) and sp[size][e] < FLAT}
        unknown = [e for e in ents if not _defined(sp[size].get(e))]       # named apart, and kept: not flat (R6,
        rest = [e for e in ents if e not in flat]                          # as flat_beside keeps them)
        gone |= set(flat)
        out.update({f'flat_at_{size}': flat, f'spread_not_recorded_at_{size}': unknown,
                    f'at_{size}_without_the_flat': (1 - median_over(vals, rest)) if rest else None,
                    f'entrants_at_{size}': len(rest)})
    # K6 (the coordinating session, 2026-11-30): the comparison's own form, over the same entrants at both sizes: the
    # effect at each size without the entrants flat at either size, with their number
    both = [e for e in ents if e not in gone]
    out.update(entrants_without_the_flat_at_either=len(both),
               at_L_without_the_flat_at_either=(1 - median_over(limit[key], both)) if both else None,
               at_49116_without_the_flat_at_either=(1 - median_over(larger[key], both)) if both else None)
    return out


def _snapshot_size(by_dataset):
    """Claim 2 at 49,116 cells beside the limit (section 9.2): per dataset run there and per effect, the entrants with
    a value at both sizes; at least three of them, else that dataset is not compared for that effect; the effect at
    both sizes over the same entrants. The label where the mean of D or of E over the datasets compared has the other
    sign at 49,116 cells than at the limit; each mean with its t interval. Beside each dataset compared, deciding
    nothing: its effect at both sizes over those entrants and the flat line (point 3, _flat_at_both_sizes)."""
    out = {}
    for eff, key in (('D', 'c_ref'), ('E', 'spread')):
        pairs, skipped, flat = [], [], {}
        for n, (limit, larger) in by_dataset.items():
            _known(larger[key], CLAIM23, 'claim 2 at 49,116 cells')
            ents = [e for e in CLAIM23 if _defined(larger[key].get(e)) and _defined(limit[key].get(e))]
            if len(ents) < 3:
                skipped.append(n)
                continue
            pairs.append((1 - median_over(limit[key], ents), 1 - median_over(larger[key], ents)))
            fl = _flat_at_both_sizes(limit, larger, key, ents)
            flat[n] = dict(at_L=pairs[-1][0], at_49116=pairs[-1][1], entrants=len(ents),
                           **(fl if fl is not None else dict(note='no spread of the runs on all cells given')))
        (ma, ca), (mb, cb) = _mean_ci([a for a, _ in pairs]), _mean_ci([b for _, b in pairs])
        out[eff] = dict(datasets=len(pairs), not_compared=skipped, limit=ma, limit_ci95=ca, larger=mb,
                        larger_ci95=cb, other_sign=other_sign(ma, mb),
                        flat_beside=dict(datasets=flat, note='beside the comparison, deciding nothing (point 3): over '
                                                             'its entrants, each size by its own run'))
    return dict(effects=out, datasets_run=list(by_dataset),
                note=None if by_dataset else 'no dataset run at 49,116 cells: not computed',
                label=any(v['other_sign'] for v in out.values()))
