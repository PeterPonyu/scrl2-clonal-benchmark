"""The independent reading of 2026-11-29 of the 19:30 changes (R_P in R14's form, reading 3 amended, the flat entrants;
61 planted faults): its suggested tests, one per surviving fault or group of them, adopted (this file: the tests of
this branch's code)."""
import copy
import json
import os
import sys
import tempfile

import numpy as np
import pytest

W = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))
for sub in (('benchmark',), ('benchmark', 'confirm'), ('benchmark', 'tests'), ('benchmark', 'stagec'),
            ('benchmark', 'staged')):
    sys.path.insert(0, os.path.join(W, *sub))
import score as SC  # noqa: E402
import simulations as SIM  # noqa: E402
import decision as DN  # noqa: E402
import test_rulings_reading as RR  # noqa: E402
import test_claim2_dataset as CD  # noqa: E402
import test_claim2_simulated_reading as TR  # noqa: E402
import test_claim2_families_reading2 as FR  # noqa: E402
import test_decision as TD  # noqa: E402


# ------------------------------------------------------------------------------------------------ rule 1: R_P
def fifty(monkeypatch, tmp, patch=None):
    """test_rulings_reading's block at fifty (G-csf's truth the full cocktail's: that pair's denominator not above 0
    for every entrant; FateCompass without a run on M-csf)."""
    rng = np.random.default_rng(7)
    n = 160
    rows = np.arange(n)
    keys = [f'c{i // 2}' for i in range(n)]
    ends = ['Ba', 'Er', 'Mo', 'Neu']
    T = {m: RR.a_medium(rng, rows, keys, ends) for m in SC.MEDIA}
    T['G-csf'] = dict(T['full cocktail'], scored_clones=50)
    T['Epo'] = dict(T['Epo'], scored_clones=49)
    T['SCF'] = dict(T['SCF'], ends=['Ba'])
    P = {m: rng.dirichlet(np.ones(4), n) for m in SC.MEDIA}
    if patch:
        real = SC.media_pair
        monkeypatch.setattr(SC, 'media_pair', lambda ta, tb, Pa, Pb: patch(real(ta, tb, Pa, Pb), ta, tb))
    return RR.block(monkeypatch, tmp, T, P, runs_missing={('fatecompass', 'M-csf')})


def test_P04_a_pair_without_a_slope_for_one_entrant_only(monkeypatch):
    with tempfile.TemporaryDirectory() as tmp:
        out = fifty(monkeypatch, tmp)
    # FateCompass lacks a slope on every pair, scrl on one: only that one lacks it for every entrant
    assert out['pairs_without_a_slope_for_every_entrant'] == ['full cocktail | G-csf']
    assert out['note'].startswith('full cocktail | G-csf: no slope for any entrant')


def test_P03_a_slope_of_zero_is_a_slope(monkeypatch):
    def zero(r, ta, tb):
        return dict(r, slope=0.0, why=None) if (ta['medium'], tb['medium']) == ('full cocktail', 'G-csf') else r
    with tempfile.TemporaryDirectory() as tmp:
        out = fifty(monkeypatch, tmp, zero)
    s = out['entrants']['scrl']
    assert s['pairs_with_a_slope'] == 3 and s['beside_pairs_with_a_slope']['without'] == {}
    assert np.isclose(s['R_P'], np.mean([p['slope'] for p in s['pairs'].values()]))


def test_P12_a_pair_without_a_slope_lacks_one_whatever_its_why(monkeypatch):
    def no_why(r, ta, tb):
        return dict(r, slope=None, why=None) if (ta['medium'], tb['medium']) == ('G-csf', 'M-csf') else r
    with tempfile.TemporaryDirectory() as tmp:
        out = fifty(monkeypatch, tmp, no_why)
    s = out['entrants']['scrl']
    assert s['R_P'] is None and 'G-csf | M-csf' in s['beside_pairs_with_a_slope']['without']


def test_P05_the_why_carries_the_uncorrected_slope():
    """A pair whose compositions differ in two cells only: the uncorrected denominator above 0, the corrected one not."""
    rng = np.random.default_rng(7)
    n = 160
    rows = np.arange(n)
    keys = [f'c{i // 2}' for i in range(n)]
    ta = RR.a_medium(rng, rows, keys, ['Ba', 'Er', 'Mo', 'Neu'])
    tb = copy.deepcopy(ta)
    st = tb['strata_counts']['4|w0']
    j = int(np.flatnonzero(st[0] >= 1)[0])
    st[[0, 1], j] -= 1                                       # clone c0's two cells: one count moved to another fate
    st[[0, 1], (j + 1) % 4] += 1
    tb['counts'] = sum(tb['strata_counts'].values())
    tb['n'] = tb['counts'].sum(1)
    Pa, Pb = rng.dirichlet(np.ones(4), n), rng.dirichlet(np.ones(4), n)
    r = SC.media_pair(dict(ta, medium='a'), dict(tb, medium='b'), Pa, Pb)
    assert r['slope'] is None and r['slope_uncorrected'] is not None              # precondition
    assert 'denominator not above 0' in r['why'] and str(r['slope_uncorrected']) in r['why']


def test_P08_P09_claim3_real_prints_the_beside_and_the_line():
    bs = dict(mean=0.25, pairs=2, of=3, without={'full cocktail | G-csf': 'the corrected denominator not above 0'})
    cy = dict(media_in=['full cocktail', 'G-csf', 'M-csf'], pairs=[['full cocktail', 'G-csf']], media_out={},
              entrants={'scrl': dict(R_P=None, pairs_with_a_slope=2, beside_pairs_with_a_slope=bs)},
              pairs_without_a_slope_for_every_entrant=['full cocktail | G-csf'],
              note='full cocktail | G-csf: no slope for any entrant, so no entrant has an R_P; ...')
    r = DN.claim3_real({'C2': {'cytokine': cy}}, [])
    assert r['R_P']['entrants']['scrl']['beside_pairs_with_a_slope'] == bs
    assert r['R_P']['pairs_note'] == cy['note']


# ------------------------------------------------------------------------------ rule 2: reading 3 amended
def test_Q02_Q05_Q06_cov_m_x_exactly_0(tmp_path):
    mb = TR.build(str(tmp_path))
    TR.write_all(mb)
    x = mb['m'].copy()
    x[mb['early']] = [0.5, 0.25, 0.25]          # constant (and exact) over the earliest third: Cov(m, x) = 0 there
    b = FR.run(mb, x)['bracket']
    assert b['cov_m_x'] == 0.0 and b['lambda_up'] is None                          # precondition
    assert b['reading'] == SC.NO_BRACKET and b['has_a_bracket'] is False
    assert b['bounds'] == dict(lambda_equals=0.0)


def fake_members(tmp, monkeypatch, recs):
    """simulations.claim2 over members whose claim2_simulated returns the record given: [(family, name, record)]."""
    mem, by = [], {}
    for fam, name, rec in recs:
        d = os.path.join(tmp, 'sims', name)
        os.makedirs(d)
        np.savez(os.path.join(d, 'truth.npz'), scored=np.arange(3), counts=np.ones((3, 2)),
                 clone_of_scored=np.arange(3), fates=np.array(['F0', 'F1']))
        with open(os.path.join(d, 'manifest.json'), 'w') as fh:
            json.dump(dict(ends=['F0', 'F1'], seed=0), fh)
        mem.append((fam, d))
        by[name] = rec
    monkeypatch.setattr(SIM.SC, 'claim2_simulated', lambda m, *a, **k: by[os.path.basename(os.path.normpath(m))])
    return SIM.claim2(mem, os.path.join(tmp, 'runs'))


def seed(D=0.3, E=0.3, cov=0.5, lo=1.0, up=1.0, flat=None, Dw=0.3, Ew=0.3):
    b = dict(lambda_low=lo, lambda_up=up if cov > 0 else None, cov_m_x=cov, var_x=1.0, var_m=1.0,
             lambda_low_is_a_lower_bound=cov > 0, has_a_bracket=cov > 0)
    if cov < 0:
        b['bounds'] = dict(lower=dict(value=1.0 / cov, is_='lambda_up'), upper=dict(value=lo, is_='lambda_low'))
    elif cov == 0:
        b['bounds'] = dict(lambda_equals=0.0)
    return dict(D=D, E=E, no_minimum=dict(D=D, E=E), bracket=b, c_ref_x={e: None for e in SC.CLAIM23},
                c_ref={e: None for e in SC.CLAIM23}, table1={k: None for k in SIM.TABLE1_COLUMNS},
                flat_beside=dict(flat=flat or {}, D_without_the_flat=Dw, E_without_the_flat=Ew))


def test_Q13_shown_at_an_upper_end_of_exactly_1(tmp_path, monkeypatch):
    _, _, beside = fake_members(str(tmp_path), monkeypatch, [('wf', f'w{i}', seed()) for i in range(3)])
    assert beside['known_answer']['wf']['conditioned']['lambda_up']['ci95'] == [1.0, 1.0]     # precondition
    assert beside['known_answer']['wf']['reading'] == 'shown'


def test_Q14_contradicted_needs_a_lower_end_above_1(tmp_path, monkeypatch):
    recs = [('wf', 'w0', seed(lo=1.0, up=1.5)), ('wf', 'w1', seed(lo=1.0, up=2.0))]
    _, _, beside = fake_members(str(tmp_path), monkeypatch, recs)
    assert beside['known_answer']['wf']['conditioned']['lambda_low']['ci95'] == [1.0, 1.0]    # precondition
    assert beside['known_answer']['wf']['reading'] == 'not shown by the bracket'


def test_Q15_Q17_a_seed_at_cov_0_and_one_below_have_no_bracket(tmp_path, monkeypatch):
    recs = [('wf', 'w0', seed(lo=2.0, up=2.0)), ('wf', 'w1', seed(lo=2.0, up=2.0)),
            ('wf', 'w2', seed(cov=0.0, lo=0.0, up=None)), ('wf', 'w3', seed(cov=-0.2, lo=-0.4, up=None))]
    _, per, beside = fake_members(str(tmp_path), monkeypatch, recs)
    ka = beside['known_answer']['wf']
    assert ka['seeds_with_a_bracket'] == 2 and ka['conditioned']['lambda_low']['n'] == 2
    assert [x['seed'] for x in ka['without_a_bracket']] == ['w2', 'w3']
    for x in ka['without_a_bracket']:
        assert x['bounds'] == per['wf'][x['seed']]['bracket']['bounds'] and x['bounds'] is not None
        assert x['cov_m_x'] == per['wf'][x['seed']]['bracket']['cov_m_x']
    assert ka['reading'] == 'not shown by the bracket'


def test_Q19_Q20_Q21_Q23_the_c_ref_difference_over_its_own_seeds_and_entrants(tmp_path):
    sims = os.path.join(str(tmp_path), 'sims')
    mem = []
    mb, _ = FR.constant_half(sims, name='w0', seed=21, on_half=('pba',))     # pba: c_ref none, c_ref with x (x = m)
    FR.truth_file(mb, mb['m'].copy())
    mem.append(('wf', mb['folder']))
    mb, _ = FR.constant_half(sims, name='w1', seed=22, on_half=tuple(SC.CLAIM23))   # no entrant with both (x = y)
    FR.truth_file(mb, mb['y'].copy())
    mem.append(('wf', mb['folder']))
    for name, s in (('w2', 1), ('w3', 2)):
        mb = TR.build(sims, name=name, seed=s)
        TR.write_all(mb)
        FR.truth_file(mb, FR.lin(2.0)(mb))
        mem.append(('wf', mb['folder']))
    _, per, beside = SIM.claim2(mem, os.path.join(sims, 'runs'))
    recs = [per['wf'][k] for k in ('w0', 'w1', 'w2', 'w3')]
    both = [[e for e in SC.CLAIM23 if r['c_ref_x'][e] is not None and r['c_ref'][e] is not None] for r in recs]
    assert recs[0]['c_ref']['pba'] is None and recs[0]['c_ref_x']['pba'] is not None and not both[1]   # preconditions
    g = beside['c_ref_with_x_less_with_y']['wf']
    defined = [i for i, b in enumerate(both) if b]
    assert g['seeds'] == len(defined) == 3 and len(g['D_with_x']['per_seed']) == len(g['D_with_y']['per_seed']) == 3
    for j, i in enumerate(defined):
        assert np.isclose(g['D_with_y']['per_seed'][j], 1 - np.median([recs[i]['c_ref'][e] for e in both[i]]))
        assert np.isclose(g['D_with_x']['per_seed'][j], 1 - np.median([recs[i]['c_ref_x'][e] for e in both[i]]))
    assert g['per_entrant']['pba']['seeds'] == sum('pba' in b for b in both) == 2


# ---------------------------------------------------------------------------------- rule 3: the flat entrants
def flat_P(n=60, d=0.0, nan_rows=()):
    P = np.tile([0.5, 0.5], (n, 1))
    P[0::2] += [d, -d]
    P[1::2] -= [d, -d]
    P[list(nan_rows)] = np.nan
    return P


def test_F01_the_threshold_is_strict(monkeypatch):
    monkeypatch.setattr(SC.DEC, 'FLAT', 2.0 ** -7)
    P = flat_P(d=2.0 ** -7)                                   # spread exactly 2^-7 over its covered cells
    assert SC.S.spread(P) == 2.0 ** -7                        # precondition
    b = SC.flat_beside({'pba': P}, {'pba': 0.4}, {'pba': 0.5}, ['pba'], ['pba'])
    assert b['flat'] == {}


def test_F02_F21_spread_over_the_covered_cells():
    rng = np.random.default_rng(0)
    other = rng.dirichlet(np.ones(2), 60)
    P = flat_P(nan_rows=range(0, 60, 3))                      # flat where it has an estimate, a third without one
    b = SC.flat_beside({'pba': P, 'scrl': other}, {'pba': 0.0, 'scrl': 0.4}, {'pba': 0.0, 'scrl': 0.5},
                       ['pba', 'scrl'], ['pba', 'scrl'])
    assert list(b['flat']) == ['pba'] and b['flat']['pba']['spread_all'] == 0.0


def test_F03_F04_F05_F09_only_the_medians_entrants_by_their_spread_named_with_their_ratio():
    rng = np.random.default_rng(1)
    sh = {e: rng.dirichlet(np.ones(2), 60) for e in ('cellrank', 'palantir', 'stemnet', 'statot')}
    sh.update(pba=flat_P(), scrl=flat_P(), fatecompass=flat_P(d=0.004))
    c_ref = dict(cellrank=0.3, palantir=0.4, stemnet=0.5, statot=0.6, pba=0.05, scrl=0.0, fatecompass=0.2)
    spread = dict(cellrank=0.004, palantir=0.5, stemnet=0.6, statot=0.7, pba=0.3, scrl=0.0, fatecompass=0.25)
    eD = ['cellrank', 'palantir', 'stemnet', 'statot']                  # scrl flat and in no median
    eE = ['cellrank', 'palantir', 'stemnet', 'statot', 'pba', 'fatecompass']     # pba, fatecompass flat in E only
    b = SC.flat_beside(sh, c_ref, spread, eD, eE)
    assert set(b['flat']) == {'pba', 'fatecompass'}          # cellrank's spread ratio is below 0.01, its shares not
    assert b['flat']['pba']['spread_ratio_early_third'] == 0.3 and b['flat']['fatecompass']['spread_ratio_early_third'] == 0.25
    restE = ['cellrank', 'palantir', 'stemnet', 'statot']
    assert b['entrants_E'] == 4 and np.isclose(b['E_without_the_flat'], 1 - np.median([spread[e] for e in restE]))
    assert b['entrants_D'] == 4 and np.isclose(b['D_without_the_flat'], 1 - np.median([c_ref[e] for e in eD]))


def test_F06_F07_F08_E_without_the_flat_in_claim2():
    acc = CD.synthetic()
    specs = dict(CD.SPECS, scrl=(0.0, 0.0, 9, 1.0))
    records, shares = CD.dataset(acc, specs)
    out = SC.claim2(acc, CD.HOLDS, records, shares, reps=20)
    b, eE = out['flat_beside'], out['decision']['entrants_E']
    rest = [e for e in eE if e != 'scrl']
    assert b['entrants_E'] == len(rest)
    assert np.isclose(b['E_without_the_flat'], 1 - np.median([out['spread'][e] for e in rest]))


def test_F10_F11_the_native_arm_from_its_own_shares_and_values():
    acc = CD.synthetic()
    specs = dict(CD.SPECS, scrl=(0.0, 0.0, 9, 1.0))           # scrl flat in the matched arm
    records, shares = CD.dataset(acc, specs)
    nat = dict(shares, scrl=shares['stemnet'])                # its native run is not flat (and moves the median)
    native = {e: CD.record_of(acc, nat[e], e + '_native') for e in CD.ENTS}
    out = SC.claim2(acc, CD.HOLDS, records, shares, native, reps=20, native_shares=nat)
    nb, eD = out['native_flat_beside'], out['decision']['entrants_D']
    assert out['flat_beside']['flat'].keys() == {'scrl'} and nb['flat'] == {}
    assert np.isclose(nb['D_without_the_flat'], 1 - np.median([out['native']['c_ref'][e] for e in eD]))


def test_F15_each_median_over_its_own_entrants_on_a_simulated_seed(tmp_path):
    mb, _ = FR.constant_half(str(tmp_path), on_half=('pba',))     # pba: a spread ratio and no c_ref
    r = FR.run(mb)
    assert 'pba' in r['entrants_E'] and 'pba' not in r['entrants_D']                  # precondition
    fb = r['flat_beside']
    assert fb['flat'] == {} and fb['entrants_E'] == len(r['entrants_E']) and fb['entrants_D'] == len(r['entrants_D'])
    assert np.isclose(fb['E_without_the_flat'], 1 - np.median([r['spread'][e] for e in r['entrants_E']]))


def test_F16_F17_F18_F23_F24_the_familys_counts(tmp_path, monkeypatch):
    recs = [('wf', 'a', seed(D=0.3, E=-0.1, flat={'pba': {}}, Dw=0.2, Ew=0.1)),
            ('wf', 'b', seed(D=0.3, E=0.2, Dw=0.3, Ew=0.2)),
            ('wf', 'c', seed(D=None, E=None, flat={'scrl': {}}, Dw=0.4, Ew=0.4)),
            ('wf', 'd', seed(D=0.2, E=0.1, flat={'stemnet': {}}, Dw=0.1, Ew=-0.2))]
    out, _, beside = fake_members(str(tmp_path), monkeypatch, recs)
    assert out['simulations']['wf'] == dict(D=[0.3, 0.3, None, 0.2], E=[-0.1, 0.2, None, 0.1])   # it decides nothing
    fl = beside['flat_entrants']['wf']
    assert fl['defined'] == 3 and fl['as_frozen'] == 2 and fl['without_the_flat'] == 2
    assert fl['seeds_with_a_flat_entrant'] == dict(a=['pba'], c=['scrl'], d=['stemnet'])


def test_F19_F20_decision_prints_each_arm_and_49116():
    sc, sims = TD.scores(), TD.simulations()
    m = dict(flat={'scrl': {}}, D_without_the_flat=0.3)
    nv = dict(flat={}, D_without_the_flat=0.2)
    lg = dict(flat={'pba': {}}, D_without_the_flat=0.1)
    sc['C1']['claim2'].update(flat_beside=m, native_flat_beside=nv, larger_detail=dict(flat_beside=lg))
    got = DN.decision(sc, sims)['beside']['claim2_flat']['C1']
    # point 3 (the coordinating session, 2026-11-29): at 49,116 cells the line follows the comparison (decide's)
    assert {k: got[k] for k in ('matched', 'native', 'at_49116')} == dict(matched=m, native=nv,
                                                                          at_49116=DN.AT_49116_FLAT)


def test_point3_the_flat_line_at_49116_follows_the_comparison():
    """Point 3 (the coordinating session, 2026-11-29): at 49,116 cells the flat line follows the comparison: per effect
    over the entrants with a value at both sizes, each size by its own run (the entrants flat at L and those flat at
    49,116 named), and D or E at each size without the entrants flat at that size, with their number, beside the
    comparison's D and E. An entrant with a value at 49,116 alone is in no line; one without a recorded spread is named
    apart; without spreads the comparison prints that none was given."""
    E = SC.CLAIM23
    c_L = dict(zip(E, (0.3, 0.4, 0.5, 0.6, 0.7, 0.2, None)))               # scrl: no value at L
    c_B = dict(zip(E, (0.35, 0.45, 0.55, None, 0.75, 0.25, 0.9)))          # fatecompass: none at 49,116
    sp_L = dict(zip(E, (0.004, 0.2, 0.3, 0.3, 0.3, 0.3, 0.3)))            # cellrank flat at L
    sp_B = dict(zip(E, (0.2, 0.2, 0.009, 0.3, 0.3, None, 0.001)))         # pba flat at 49,116; scrl flat (no L value)
    limit = dict(c_ref=c_L, spread=dict(c_L), spread_all=sp_L)
    larger = dict(c_ref=c_B, spread=dict(c_B), spread_all=sp_B)
    out = SC.DEC._snapshot_size({'C1': (limit, larger)})
    ents = ['cellrank', 'palantir', 'pba', 'statot', 'stemnet']             # a value at both sizes
    for eff in ('D', 'E'):
        fb = out['effects'][eff]['flat_beside']['datasets']['C1']
        assert fb['entrants'] == 5
        assert np.isclose(fb['at_L'], 1 - np.median([c_L[e] for e in ents]))
        assert np.isclose(fb['at_49116'], 1 - np.median([c_B[e] for e in ents]))
        assert fb['flat_at_L'] == {'cellrank': 0.004} and fb['flat_at_49116'] == {'pba': 0.009}    # scrl in neither
        assert fb['spread_not_recorded_at_49116'] == ['stemnet'] and fb['spread_not_recorded_at_L'] == []
        assert fb['entrants_at_L'] == 4 and np.isclose(fb['at_L_without_the_flat'],
                                                       1 - np.median([c_L[e] for e in ents if e != 'cellrank']))
        assert fb['entrants_at_49116'] == 4 and np.isclose(      # stemnet, its spread not recorded, is kept (R6)
            fb['at_49116_without_the_flat'], 1 - np.median([c_B[e] for e in ('cellrank', 'palantir', 'statot',
                                                                               'stemnet')]))
        assert out['effects'][eff]['datasets'] == 1                          # the comparison itself unchanged
        # K6: over the same entrants at both sizes, without those flat at either: palantir, statot, stemnet
        both = ['palantir', 'statot', 'stemnet']
        assert fb['entrants_without_the_flat_at_either'] == 3
        assert np.isclose(fb['at_L_without_the_flat_at_either'], 1 - np.median([c_L[e] for e in both]))
        assert np.isclose(fb['at_49116_without_the_flat_at_either'], 1 - np.median([c_B[e] for e in both]))
    # every entrant flat at one size: no value there without the flat, with its number 0
    flat_all = dict(larger, spread_all={e: 0.001 for e in E})
    fb = SC.DEC._snapshot_size({'C1': (limit, flat_all)})['effects']['D']['flat_beside']['datasets']['C1']
    assert fb['at_49116_without_the_flat'] is None and fb['entrants_at_49116'] == 0
    assert fb['entrants_without_the_flat_at_either'] == 0 and fb['at_L_without_the_flat_at_either'] is None
    # no spreads given (an older scorer's output): the comparison says so and decides as before
    bare = SC.DEC._snapshot_size({'C1': (dict(c_ref=c_L, spread=dict(c_L)), dict(c_ref=c_B, spread=dict(c_B)))})
    assert 'no spread' in bare['effects']['D']['flat_beside']['datasets']['C1']['note']
    assert bare['effects']['D']['limit'] == out['effects']['D']['limit']


def test_point3_the_spreads_reach_decide(monkeypatch):
    """The scorer gives each entrant's spread of its run on all cells at L (claim2) and at 49,116 (claim2_values_at,
    with no line of its own there); decision.claim2_datasets hands both to decide, which takes them as optional."""
    import types
    rng = np.random.default_rng(0)
    monkeypatch.setattr(SC, 'Snapshot', lambda inputs: types.SimpleNamespace(n=10))
    monkeypatch.setattr(SC, 'reference', lambda *a, **k: None)
    monkeypatch.setattr(SC, 'Accuracy', lambda *a, **k: None)
    monkeypatch.setattr(SC, 'claim2_condition', lambda acc: dict(cov_my=0.1, holds=True, cov_my_ci95=[0.01, 0.2]))
    monkeypatch.setattr(SC, 'run_folders', lambda runs: [])
    monkeypatch.setattr(SC, 'rows_with_verdict', lambda *a, **k: None)
    P = {tl: rng.dirichlet(np.ones(3), 30) for tl in SC.CLAIM23}
    P['scrl'] = np.full((30, 3), 0.2)                                       # flat
    P['pba'] = None                                                         # no run with an estimate
    monkeypatch.setattr(SC, 'shares_at', lambda inputs, runs, tl, rows, ends: dict(P=P[tl], run=tl))
    monkeypatch.setattr(SC, 'entrant_choice', lambda res, ch: dict(run=ch['run']))
    monkeypatch.setattr(SC, 'claim2_values', lambda rec: (0.5, 0.5, None))
    _, detail = SC.claim2_values_at(dict(rows=np.arange(30), ends=['a', 'b', 'c']), 'in', 'runs')
    assert 'flat_beside' not in detail and detail['spread_all']['pba'] is None
    assert np.isclose(detail['spread_all']['scrl'], 0, atol=1e-12) and np.isclose(detail['spread_all']['cellrank'],
                                                              SC.S.spread(P['cellrank']))
    sc = TD.scores()
    c2 = sc['C1']['claim2']
    c2['spread_all'] = {e: 0.3 for e in SC.CLAIM23}
    c2['larger'] = dict(c_ref=dict(c2['c_ref']), spread=dict(c2['spread']))
    c2['larger_detail'] = dict(spread_all=detail['spread_all'])
    d2, _ = DN.claim2_datasets(sc, ['C1'])
    assert d2['C1']['spread_all'] == c2['spread_all'] and d2['C1']['larger']['spread_all'] == detail['spread_all']
    assert set(d2['C1']['larger']) == {'c_ref', 'spread', 'spread_all'}


def test_a_seed_without_a_truth_apart(monkeypatch, tmp_path):
    """The second reading's issue 1: a seed whose truth.npz has no p_true (its bracket None) is named apart, never as
    'Cov(m, x) not above 0'; the family is labelled 'no reading: a seed without its truth' (the coordinating session,
    2026-11-29), not 'not shown by the bracket'."""
    recs = {'w0': 0.5, 'w1': 0.5, 'w2': None}
    def fake(m, rows, counts, clone, runs, truths=None):
        lam = recs[os.path.basename(m)]
        b = None if lam is None else dict(lambda_low=1 / lam, lambda_up=1 / lam, cov_m_x=0.01, var_x=0.02, var_m=0.02,
                                          lambda_low_is_a_lower_bound=True, has_a_bracket=True, reading='shown')
        return dict(D=0.2, E=0.1, no_minimum=dict(D=0.2, E=0.1), bracket=b, c_ref={}, c_ref_x={},
                    table1={k: 0.0 for k in SIM.TABLE1_COLUMNS},
                    flat_beside=dict(flat={}, D_without_the_flat=0.2, E_without_the_flat=0.1), left_by_the_floor=[])
    monkeypatch.setattr(SIM.SC, 'claim2_simulated', fake)
    mem = []
    for k in recs:
        d = tmp_path / k
        d.mkdir()
        np.savez(d / 'truth.npz', scored=np.arange(3), counts=np.ones((3, 2)), clone_of_scored=np.arange(3),
                 fates=np.array(['F0', 'F1']))
        (d / 'manifest.json').write_text(json.dumps(dict(ends=['F0', 'F1'])))
        mem.append(('wf', str(d)))
    _, _, beside = SIM.claim2(mem + [('diffusion', str(tmp_path / 'w0'))], str(tmp_path))
    ka = beside['known_answer']['wf']
    assert ka['seeds_without_a_truth'] == ['w2'] and ka['without_a_bracket'] == [] and ka['seeds_with_a_bracket'] == 2
    assert ka['reading'] == 'no reading: a seed without its truth' == SIM.NO_TRUTH_READING
    assert ka['cov_m_x_over_every_seed']['of'] == 3
    assert beside['known_answer']['diffusion']['reading'] != SIM.NO_TRUTH_READING     # its one seed has its truth
