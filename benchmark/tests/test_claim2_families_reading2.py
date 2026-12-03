"""The second independent reading's tests (2026-11-29) of correction C13 and readings 1-3 (claim 2's families, a seed's D
and E, the known-answer bracket), adopted from the reading: its 25 surviving faults of 53 are caught by these, each
passing on the code and failing under its fault. Synthetic members, and stage C's dry run with its writes sent to a
temporary folder."""
import builtins
import json
import os
import sys

import numpy as np
import pytest
from scipy import stats

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))
for sub in (('benchmark',), ('benchmark', 'confirm'), ('benchmark', 'tests'), ('benchmark', 'stagec')):
    sys.path.insert(0, os.path.join(ROOT, *sub))
import decide as D  # noqa: E402
import score as SC  # noqa: E402
import simulations as SIM  # noqa: E402
import test_claim2_simulated_reading as TR  # noqa: E402  (the builders: build, write, write_all, grouped_dpt)


# ------------------------------------------------------------------------------------------------------- helpers
def run(mb, x=None):
    """claim2_simulated on a member, with x (cells x fates at the scored rows) as p_true when given."""
    return SC.claim2_simulated(mb['folder'], mb['rows'], mb['counts'], mb['clone'], mb['runs'],
                               None if x is None else {'p_true': x})


def c_ref_against(P, x, m, cells, w):
    """Cov(p, x) / Cov(m, x) over `cells` with weights w (section 5.7's centring within fates); None where Cov(m, x)
    is not above 0."""
    cmx = TR.wcov(m, x, cells, w)
    return TR.wcov(P, x, cells, w) / cmx if cmx > 0 else None


def constant_half(tmp, name='m_base_b040', seed=21, on_half=('pba',)):
    """A member whose earliest third is clones 0-19 (60 cells), clones 0-9 of one composition (y constant there, the
    reference spread by random states); the entrants in on_half cover only those 30 cells (coverage one half: c_ref
    undefined over them, the spread ratio defined), the others every cell."""
    n_clones, per = 60, 3
    rng = np.random.default_rng(seed)
    comp = rng.dirichlet(np.ones(3), n_clones)
    counts = np.vstack([rng.multinomial(8, c) for c in comp]).astype(float)
    const = np.arange(10)
    counts[const] = [3, 3, 2]
    cl = np.repeat(np.arange(n_clones), per)
    counts = counts[cl]
    y = counts / counts.sum(1, keepdims=True)
    Xs = rng.normal(size=(len(cl), 5))
    Xs[:, :3] = 4 * y + 0.3 * rng.normal(size=(len(cl), 3))
    cc = np.flatnonzero(np.isin(cl, const))
    Xs[cc, :3] = 4 * rng.dirichlet(np.ones(3), len(cc))
    mb = TR.build(tmp, name=name, counts=counts, X_scored=Xs, dpt_scored=TR.grouped_dpt(n_clones, per, np.arange(20)),
                  seed=seed)
    assert len(mb['early']) == 60 and set(cc) <= set(mb['early'])
    sh = TR.write_all(mb, skip=on_half)
    for k, t in enumerate(SC.CLAIM23):
        if t in on_half:
            Q = TR.informative_shares(mb, k)
            Q = Q / Q.sum(1, keepdims=True)
            Q[np.setdiff1d(mb['early'], cc)] = np.nan
            TR.write(mb, t, Q)
            sh[t] = Q
    mb['cc'] = cc
    return mb, sh


def truth_file(mb, x_rows):
    pt = np.full((mb['n'], 3), 1 / 3)
    pt[mb['rows']] = x_rows
    TR.write_truth(mb, pt, mb['counts'] + 1.0)


def t_interval(v):
    v = np.asarray(v, float)
    se = v.std(ddof=1) / np.sqrt(len(v))
    h = stats.t.ppf(0.975, len(v) - 1) * se
    return [float(v.mean() - h), float(v.mean() + h)]


# ---------------------------------------------------------------------------------------- C13: claim 2's families
def test_claim2_refuses_a_family_beside_its_own():
    """A4: claim 2's simulations with LineageSim beside Wright-Fisher and the diffusion are refused (section 2.8: it
    "cannot serve claim 2"), not read over the two and the third left silently aside."""
    sims = {f: dict(D=[0.3, 0.4, 0.5], E=[0.3, 0.4, 0.5]) for f in ('wf', 'diffusion', 'lineagesim')}
    with pytest.raises(ValueError):
        D.claim2_across([0.1, 0.2, 0.3, 0.4], [0.0, 0.1, 0.2, 0.3], list('abcd'), sims, {'wf': 3, 'diffusion': 3})


# --------------------------------------------------------------------------------- reading 2: a seed's D and E
def test_five_of_seven_over_both_quantities(tmp_path):
    """C4: five of the seven entrants with a value for both quantities (reading 2; section 9), not five with the
    spread ratio alone: three entrants with a spread ratio and no c_ref leave four with both, so the seed is undefined
    although seven have a spread ratio."""
    mb, _ = constant_half(str(tmp_path), on_half=('pba', 'statot', 'stemnet'))
    r = run(mb)
    assert r['cov_my'] > 0
    assert len(r['entrants_D']) == 4 and len(r['entrants_E']) == 7 and len(r['entrants_both']) == 4
    assert not r['eligible'] and r['D'] is None and r['E'] is None and 'fewer than five' in r['why_not']


def test_the_reading_without_a_minimum_needs_cov_my_above_0(tmp_path):
    """C9: the reading without a minimum keeps the condition Cov(m, y) > 0 (reading 2: "defined where Cov(m, y) > 0
    and the median is"): with Cov(m, y) exactly 0 over the earliest third, neither D nor E without a minimum, although
    the spread ratios have values."""
    n_clones, per = 60, 3
    early_clones = np.arange(20)
    rng = np.random.default_rng(11)
    comp = rng.dirichlet(np.ones(3), n_clones)
    counts = np.vstack([rng.multinomial(8, c) for c in comp]).astype(float)
    counts[early_clones] = [3, 3, 2]
    counts = counts[np.repeat(np.arange(n_clones), per)]
    mb = TR.build(str(tmp_path), counts=counts, dpt_scored=TR.grouped_dpt(n_clones, per, early_clones))
    TR.write_all(mb)
    r = run(mb)
    assert r['cov_my'] == 0.0 and any(v is not None for v in r['spread'].values())
    assert r['no_minimum'] == dict(D=None, E=None)


def test_the_reading_without_a_minimum_takes_each_median_over_its_own_entrants(tmp_path):
    """C10: without a minimum, E is 1 - the median spread ratio over every entrant with one (reading 2: "each median
    over the entrants with a value"), including one without a c_ref."""
    mb, _ = constant_half(str(tmp_path), on_half=('pba',))
    r = run(mb)
    assert r['cov_my'] > 0 and r['c_ref']['pba'] is None and r['spread']['pba'] is not None
    sp_all = [r['spread'][e] for e in SC.CLAIM23 if r['spread'][e] is not None]
    sp_D = [r['spread'][e] for e in r['entrants_D']]
    assert len(sp_all) == 7 and abs(np.median(sp_all) - np.median(sp_D)) > 1e-9      # the test can tell them apart
    assert np.isclose(r['no_minimum']['E'], 1 - np.median(sp_all), rtol=1e-12)
    cr = [r['c_ref'][e] for e in r['entrants_D']]
    assert np.isclose(r['no_minimum']['D'], 1 - np.median(cr), rtol=1e-12)


# ------------------------------------------------------------------------------ reading 3: the known-answer test
def test_the_bracket_at_its_ends(tmp_path):
    """D6b, D7, D8, D9: the seed's reading (reading 3): shown where lambda_up <= 1, contradicted where lambda_low > 1,
    else not shown by the bracket; lambda_up only where Cov(m, x) > 0.
    - x = m (the reference itself): lambda_low = lambda_up = 1 exactly, shown (lambda_up = 1 is <= 1);
    - x = 2/3 - m: Cov(m, x) = -Var(m) < 0: lambda_up None, lambda_low = -1, not shown (no upper bound);
    - x = m / 2 + 1/6: lambda_low = lambda_up = 2, contradicted;
    - x = m / 2 + 1/6 + noise: lambda_low < 1 < lambda_up, not shown (lambda_up > 1 contradicts nothing)."""
    mb = TR.build(str(tmp_path))
    TR.write_all(mb)
    m = mb['m']
    b = run(mb, m.copy())['bracket']
    assert b['lambda_up'] == 1.0 and b['lambda_low'] == 1.0 and b['reading'] == 'shown'
    b = run(mb, 2 / 3 - m)['bracket']
    assert b['cov_m_x'] < 0 and b['lambda_up'] is None and np.isclose(b['lambda_low'], -1.0, rtol=1e-9)
    assert b['reading'] == SC.NO_BRACKET                    # reading 3 as amended: no bracket where Cov(m, x) < 0
    b = run(mb, m / 2 + 1 / 6)['bracket']
    assert np.isclose(b['lambda_low'], 2.0, rtol=1e-9) and np.isclose(b['lambda_up'], 2.0, rtol=1e-9)
    assert b['reading'] == 'contradicted'
    noise = 0.2 * np.random.default_rng(5).normal(size=m.shape)
    b = run(mb, m / 2 + 1 / 6 + noise)['bracket']
    assert b['lambda_low'] < 1 < b['lambda_up']                        # the test can tell the two ends apart
    assert b['reading'] == 'not shown by the bracket'


def test_c_ref_with_x_is_against_x(tmp_path):
    """D12: c_ref with x in place of y is Cov(p, x) / Cov(m, x) (reading 3). The branch's test gives x = 0.8 y + c,
    for which Cov(p, x) / Cov(m, x) is c_ref with y exactly, so it cannot tell x from y; here x = m."""
    mb = TR.build(str(tmp_path))
    sh = TR.write_all(mb)
    r = run(mb, mb['m'].copy())
    early, clone = mb['early'], mb['clone']
    w = TR.wts(early, clone)
    for t, Q in sh.items():
        want = c_ref_against(Q, mb['m'], mb['m'], early, w)
        assert want is not None and abs(want - r['c_ref'][t]) > 1e-6, t      # the test can tell x from y
        assert np.isclose(r['c_ref_x'][t], want, rtol=1e-9), t


def test_c_ref_with_x_weights_are_the_covered_cells(tmp_path):
    """D14: c_ref with x is over the same cells and weights as the entrant's c_ref (reading 3): an entrant covering part
    of a clone's cells in the earliest third weighs each covered cell by 1 over its clone's covered cells there."""
    mb = TR.build(str(tmp_path))
    TR.write_all(mb, skip=('pba',))
    early, clone = mb['early'], mb['clone']
    multi = [i for i in early if (clone[early] == clone[i]).sum() >= 2]
    drop = multi[::2][:max(1, len(early) // 5)]
    Q = TR.informative_shares(mb, 2)
    Q = Q / Q.sum(1, keepdims=True)
    Q[drop] = np.nan
    TR.write(mb, 'pba', Q)
    x = 0.5 * mb['y'] + 0.5 * mb['m']
    r = run(mb, x)
    cov = np.array([i for i in early if i not in set(drop)])
    assert len(cov) >= 0.5 * len(early)
    want = c_ref_against(Q, x, mb['m'], cov, TR.wts(cov, clone))
    bad = c_ref_against(Q, x, mb['m'], cov, SC.S.clone_weights(clone[early])[np.isin(early, cov)])
    assert abs(want - bad) > 1e-6                                            # the test can tell them apart
    assert np.isclose(r['c_ref_x']['pba'], want, rtol=1e-9)


def test_c_ref_with_x_where_c_ref_with_y_is_undefined(tmp_path):
    """D15: each entrant's c_ref with x is reported wherever Cov(m, x) > 0 over its cells, also where its c_ref with y
    is undefined (Cov(m, y) not above 0 over them): PBA covering the earliest third's clones of one composition."""
    mb, sh = constant_half(str(tmp_path), on_half=('pba',))
    x = mb['m'].copy()
    r = run(mb, x)
    cells = np.intersect1d(mb['early'], mb['cc'])
    assert r['c_ref']['pba'] is None and r['spread']['pba'] is not None
    want = c_ref_against(sh['pba'], x, mb['m'], cells, TR.wts(cells, mb['clone']))
    assert want is not None and np.isclose(r['c_ref_x']['pba'], want, rtol=1e-9)


# ------------------------------------------------------------------------- simulations.claim2: the summaries
def members(tmp, plan):
    """plan: [(family, name, seed, x_of(mb) or None, kind)]; kind 'all' (seven entrants), 'four' (cellrank, palantir
    and fatecompass with a run that did not finish, K4: a run the plan names has its folder; the four others' shares 1/3 + 0.4 (y - 1/3) + a little noise, so that c_ref and
    the spread ratio lie near 0.5 on every seed) or 'half' (every entrant on the constant half of the earliest
    third)."""
    sims = os.path.join(tmp, 'sims')
    out, mbs = [], {}
    for fam, name, seed, x_of, kind in plan:
        if kind == 'half':
            mb, _ = constant_half(sims, name=name, seed=seed, on_half=tuple(SC.CLAIM23))
        elif kind == 'four':
            mb = TR.build(sims, name=name, seed=seed)
            for k, t in enumerate(('pba', 'statot', 'stemnet', 'scrl')):
                noise = 0.02 * np.random.default_rng(1000 * seed + k).random(mb['y'].shape)
                Q = 1 / 3 + 0.4 * (mb['y'] - 1 / 3) + noise
                TR.write(mb, t, Q / Q.sum(1, keepdims=True))
            for t in ('cellrank', 'palantir', 'fatecompass'):          # K4: their runs did not finish (no value)
                TR.write(mb, t, None, verdict='failed (exit 1)')
        else:
            mb = TR.build(sims, name=name, seed=seed)
            TR.write_all(mb)
        truth_file(mb, x_of(mb) if x_of is not None else 0.7 * mb['y'] + 0.1)
        out.append((fam, mb['folder']))
        mbs[name] = mb
    return out, os.path.join(sims, 'runs'), mbs


def lin(a, noise=0.0, seed=0):
    """x = a m + (1 - a) / 3 (+ noise): lambda_low = lambda_up = 1 / a without noise."""
    return lambda mb: a * mb['m'] + (1 - a) / 3 + noise * np.random.default_rng(seed).normal(size=mb['m'].shape)


def test_the_known_answer_summaries(tmp_path):
    """E1, E2, E3, E4, E5, E7: simulations.claim2's known-answer test per family (reading 3): lambda_low and lambda_up
    each over the seeds that have it (mean, t interval); "shown" only where every seed has lambda_up and its interval's
    upper end is at most 1; the seeds with lambda_up; the mean over seeds of each seed's mean of c_ref with x less c_ref
    with y. Wright-Fisher: three seeds with lambda_up about 0.4, 0.5 and 0.62 and one with Cov(m, x) < 0 (no
    lambda_up): not shown, although the other three's interval lies below 1; the diffusion: lambda_up about 0.3, 0.9
    and 1.5, mean below 1 and interval above it: not shown."""
    plan = [('wf', 'w0', 0, lin(2.5, 0.003, 1), 'all'), ('wf', 'w1', 1, lin(2.0, 0.003, 2), 'all'),
            ('wf', 'w2', 2, lin(1.6, 0.003, 3), 'all'), ('wf', 'w3', 3, lin(-1.0, 0.003, 4), 'all'),
            ('diffusion', 'd0', 4, lin(1 / 0.3), 'all'), ('diffusion', 'd1', 5, lin(1 / 0.9), 'all'),
            ('diffusion', 'd2', 6, lin(1 / 1.5), 'all')]
    mem, runs_root, _ = members(str(tmp_path), plan)
    out, per, beside = SIM.claim2(mem, runs_root)
    ka = beside['known_answer']
    for f in ('wf', 'diffusion'):
        recs = list(per[f].values())
        pos = [r for r in recs if r['bracket']['cov_m_x'] > 0]       # reading 3 as amended: conditioned on the sign
        lo = [r['bracket']['lambda_low'] for r in pos]
        up = [r['bracket']['lambda_up'] for r in pos]
        c = ka[f]['conditioned']
        assert c['lambda_low']['n'] == len(lo) and np.isclose(c['lambda_low']['mean'], np.mean(lo))
        assert np.allclose(c['lambda_low']['ci95'], t_interval(lo))
        assert c['lambda_up']['n'] == len(up) and np.isclose(c['lambda_up']['mean'], np.mean(up))
        assert np.allclose(c['lambda_up']['ci95'], t_interval(up)) and np.isclose(c['lambda_up']['median'], np.median(up))
        assert ka[f]['seeds_with_a_bracket'] == len(up) and ka[f]['seeds_without_a_bracket'] == len(recs) - len(up)
        covs = [r['bracket']['cov_m_x'] for r in recs]
        assert np.isclose(ka[f]['cov_m_x_over_every_seed']['mean'], np.mean(covs))
        dx = []
        for r in recs:
            d = [r['c_ref_x'][e] - r['c_ref'][e] for e in SC.CLAIM23
                 if r['c_ref_x'][e] is not None and r['c_ref'][e] is not None]
            if d:
                dx.append(np.mean(d))
        got = beside['c_ref_with_x_less_with_y'][f]
        assert got['n'] == len(dx) >= 2 and abs(np.mean(dx)) > 1e-3        # a sign the test can see
        assert np.isclose(got['mean'], np.mean(dx)) and np.allclose(got['ci95'], t_interval(dx))
    # Wright-Fisher: one seed without a bracket; the three others' interval below 1, but "shown" needs every seed
    assert ka['wf']['seeds_with_a_bracket'] == 3 and ka['wf']['seeds_without_a_bracket'] == 1
    assert ka['wf']['conditioned']['lambda_up']['ci95'][1] <= 1
    assert ka['wf']['reading'] == 'not shown by the bracket' and ka['wf']['without_a_bracket'][0]['seed']
    # the diffusion: a bracket at every seed, lambda_up's mean at most 1, its interval's upper end above 1
    assert ka['diffusion']['seeds_with_a_bracket'] == 3
    assert ka['diffusion']['conditioned']['lambda_up']['mean'] <= 1 < ka['diffusion']['conditioned']['lambda_up']['ci95'][1]
    assert ka['diffusion']['reading'] == 'not shown by the bracket'


def test_the_known_answer_family_readings(tmp_path):
    """E6 (and the readings shown and contradicted per family): Wright-Fisher with x = m / 2 + 1/6 + noise on three
    seeds: lambda_up about 2 (interval above 1), lambda_low below 1: not shown, since lambda_up above 1 contradicts
    nothing; the diffusion with x = m / 2 + 1/6 on two seeds: lambda_low = 2 on both, contradicted. Then Wright-Fisher
    with x = 2 m - 1/3 (lambda_up = 1/2 at every seed): shown."""
    plan = [('wf', 'w0', 0, lin(0.5, 0.2, 1), 'all'), ('wf', 'w1', 1, lin(0.5, 0.2, 2), 'all'),
            ('wf', 'w2', 2, lin(0.5, 0.2, 3), 'all'),
            ('diffusion', 'd0', 4, lin(0.5), 'all'), ('diffusion', 'd1', 5, lin(0.5), 'all')]
    mem, runs_root, _ = members(str(tmp_path / 'a'), plan)
    _, per, beside = SIM.claim2(mem, runs_root)
    ka = beside['known_answer']
    assert ka['wf']['conditioned']['lambda_up']['ci95'][0] > 1                                  # the test can tell
    assert ka['wf']['conditioned']['lambda_low']['ci95'][0] <= 1
    assert ka['wf']['reading'] == 'not shown by the bracket'
    assert all(r['bracket']['reading'] == 'contradicted' for r in per['diffusion'].values())
    assert ka['diffusion']['reading'] == 'contradicted'
    plan = [('wf', 'w0', 0, lin(2.0), 'all'), ('wf', 'w1', 1, lin(2.0), 'all'), ('diffusion', 'd0', 4, lin(0.5), 'all')]
    mem, runs_root, _ = members(str(tmp_path / 'b'), plan)
    _, per, beside = SIM.claim2(mem, runs_root)
    assert all(np.isclose(r['bracket']['lambda_up'], 0.5) for r in per['wf'].values())
    assert beside['known_answer']['wf']['reading'] == 'shown'


def condition_by_hand(lists):
    """decide's condition in one family: two thirds of the seeds defined (and two), the mean above 0 at one-sided
    p < 0.05 (all equal: above 0)."""
    v = np.array([np.nan if a is None else a for a in lists], float)
    ok = np.isfinite(v)
    if not (ok.sum() >= 2 and 3 * ok.sum() >= 2 * len(v)):
        return False
    v = v[ok]
    if np.ptp(v) == 0:
        return bool(v[0] > 0)
    return bool(stats.t.sf(v.mean() / (v.std(ddof=1) / np.sqrt(len(v))), len(v) - 1) < 0.05)


def test_the_reading_without_a_minimum_beside_the_condition(tmp_path):
    """F2, F3, F4: seeds with four entrants (cellrank's, palantir's and FateCompass's runs not finished) are undefined
    under reading 2 (fewer than five of seven) and defined without a minimum. decide's lists hold None at every seed; beside,
    the seeds defined each way, the condition each way (by hand here) and that its outcome differs."""
    plan = [(f, f'{f}{s}', s + (10 if f == 'diffusion' else 0), None, 'four')
            for f in ('wf', 'diffusion') for s in range(3)]
    mem, runs_root, _ = members(str(tmp_path), plan)
    out, per, beside = SIM.claim2(mem, runs_root)
    for f in ('wf', 'diffusion'):
        assert out['simulations'][f] == dict(D=[None] * 3, E=[None] * 3)
        assert all(r['no_minimum']['D'] is not None and r['no_minimum']['E'] is not None for r in per[f].values())
    nm = beside['no_minimum']
    met0 = all(condition_by_hand([r['no_minimum'][k] for r in per[f].values()]) for f in ('wf', 'diffusion')
               for k in ('D', 'E'))
    assert met0                                                             # the test can tell the readings apart
    assert nm['defined'] == {'wf': 3, 'diffusion': 3} and nm['defined_with_five_of_seven'] == {'wf': 0, 'diffusion': 0}
    assert nm['condition_met'] is True and nm['condition_met_with_five_of_seven'] is False
    assert nm['outcome_differs'] is True


def test_a_seed_defined_without_a_minimum_needs_both_effects(tmp_path):
    """F1: the seeds the reading without a minimum would define count only those with both D and E (reading 2: a seed
    whose D or E is undefined is undefined): a seed whose every entrant covers only clones of one composition has a
    spread ratio and no c_ref; without a minimum it is undefined too, both effects None (the reading's finding: the
    reading without a minimum had kept its E for E's test), and it is not counted."""
    plan = [('wf', 'wh', 21, None, 'half'), ('wf', 'wa', 1, None, 'all'), ('diffusion', 'da', 2, None, 'all')]
    mem, runs_root, _ = members(str(tmp_path), plan)
    out, per, beside = SIM.claim2(mem, runs_root)
    h = per['wf']['wh']
    assert h['cov_my'] > 0 and h['no_minimum']['D'] is None and h['no_minimum']['E'] is None
    assert any(v is not None for v in h['spread'].values()) and all(v is None for v in h['c_ref'].values())
    assert beside['no_minimum']['defined'] == {'wf': 1, 'diffusion': 1}


# ------------------------------------------------------------------------------------------------- the dry run
def test_the_dry_run_reproduces_its_output(tmp_path, monkeypatch):
    """G1, G3, G4: stage C's decide_dryrun.main() runs and gives its committed decision_dryrun.json (C13's hash):
    claim 2's development simulations over Wright-Fisher (6 seeds) and the diffusion (4 seeds), every seed undefined
    (n 0, no p). Its two writes go to a temporary folder."""
    import decide_dryrun as DD
    real_open = builtins.open
    out = str(tmp_path)

    def redirect(path, mode='r', *a, **k):
        if 'w' in mode and os.path.abspath(str(path)).startswith(os.path.abspath(DD.ST)):
            path = os.path.join(out, os.path.basename(str(path)))
        return real_open(path, mode, *a, **k)
    monkeypatch.setattr(DD, 'open', redirect, raising=False)
    DD.main()
    with open(os.path.join(out, 'decision_dryrun.json')) as fh:
        got = json.load(fh)
    with open(os.path.join(DD.ST, 'decision_dryrun.json')) as fh:
        want = json.load(fh)
    sims = got['claim2']['across']['simulations']
    for k in ('D', 'E'):
        assert set(sims[k]) == {'wf', 'diffusion'}
        assert sims[k]['wf']['seeds'] == 6 and sims[k]['diffusion']['seeds'] == 4
        assert all(v['n'] == 0 and v['p'] is None and not v['met'] for v in sims[k].values())
    assert got == want


def test_the_family_reading_needs_every_seed(tmp_path):
    """The family reading as the coordinating session confirmed it (2026-11-29): "contradicted" (and "shown") need every
    seed of the family with Cov(m, x) > 0, never a subset chosen by the sign; the c_ref difference with each entrant's
    own mean difference and D with x beside D on the same seeds and entrants."""
    plan = [('wf', 'w0', 0, lin(2.0), 'all'), ('wf', 'w1', 1, lin(2.0), 'all'),
            ('diffusion', 'd0', 4, lin(0.5), 'all'), ('diffusion', 'd1', 5, lin(0.5), 'all'),
            ('diffusion', 'd2', 6, lin(-1.0, 0.003, 4), 'all')]
    mem, runs_root, _ = members(str(tmp_path), plan)
    _, per, beside = SIM.claim2(mem, runs_root)
    ka = beside['known_answer']['diffusion']
    assert ka['seeds_with_a_bracket'] == 2 and ka['seeds_without_a_bracket'] == 1
    assert ka['conditioned']['lambda_low']['ci95'] is not None or ka['conditioned']['lambda_low']['mean'] > 1
    assert ka['reading'] == 'not shown by the bracket'          # two seeds with lambda_low = 2 are a chosen subset
    g = beside['c_ref_with_x_less_with_y']['wf']
    recs = list(per['wf'].values())
    for i, r in enumerate(recs):
        both = [e for e in SC.CLAIM23 if r['c_ref_x'][e] is not None and r['c_ref'][e] is not None]
        assert np.isclose(g['D_with_x']['per_seed'][i], 1 - np.median([r['c_ref_x'][e] for e in both]))
        assert np.isclose(g['D_with_y']['per_seed'][i], 1 - np.median([r['c_ref'][e] for e in both]))
    e0 = next(e for e in SC.CLAIM23 if g['per_entrant'][e]['seeds'])
    want = np.mean([r['c_ref_x'][e0] - r['c_ref'][e0] for r in recs
                    if r['c_ref_x'][e0] is not None and r['c_ref'][e0] is not None])
    assert np.isclose(g['per_entrant'][e0]['mean'], want) and g['seeds'] == len(recs)
