"""Claim 2 on one dataset in the confirmation scorer (benchmark/confirm/score.py: claim2_condition, claim2_values,
claim2_bootstrap, claim2; sections 5.7, 7 and 9.2), on synthetic arrays only: no dataset and no run is read.
- the reference condition from the reference and the truth alone: an interval above 0 holds, one starting at 0 or
  undefined does not;
- an entrant's values: rule 2, coverage of the earliest third below one half (exactly one half keeps them), an
  undefined quantity;
- the bootstrap: one set of draws of the earliest third's clones for every entrant (clones without a cell there are
  never drawn), each entrant's quantities over its covered cells of the drawn clones (a cell missing one fate is not
  covered), each copy of a clone with its own weights, checked against a brute-force computation written here from
  section 5.7's definitions; undefined draws exactly where a draw holds none of an entrant's covered cells, at the
  default seed;
- the dataset: decide.claim2_dataset's D, E and eligibility, the variances against ((q97.5 - q2.5) / 3.92)^2 of the
  per-draw medians computed here, each over its own median's entrants (an entrant with a spread ratio and no c_ref),
  no variance with 50 or more undefined draws of 2,000, the native arm over the matched arm's entrants and under the
  dataset's condition, and a row whose value is not that of the shares given refused;
- confirmation() computes the condition before any run is scored and claim 2 at both minima (the other beside), on
  tier 1 only, with the default 2,000 draws."""
import inspect
import os
import sys
import types

import numpy as np
import pytest

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'benchmark', 'confirm'))
import score as SC  # noqa: E402

SD, DEC = SC.SD, SC.DEC
ENTS = SC.CLAIM23


def brute_quantities(P, y, m, cells):
    """Section 5.7 written out: over the multiset of cells (copies repeated), each copy weighted by 1 over its
    clone's number of covered cells in the earliest third (the weight carried with it), the shares, truth and
    reference each centred within each fate, then (cell, fate) pairs pooled. Returns (c_ref, spread ratio)."""
    if not cells:
        return np.nan, np.nan
    idx = np.array([c for c, _ in cells])
    w = np.array([wt for _, wt in cells], float)
    W = w.sum()

    def centre(A):
        A = A[idx]
        return A - (w[:, None] * A).sum(0) / W
    pc, yc, mc = centre(P), centre(y), centre(m)
    cov_py = (w[:, None] * pc * yc).sum() / W
    cov_my = (w[:, None] * mc * yc).sum() / W
    var_p = (w[:, None] * pc * pc).sum() / W
    var_m = (w[:, None] * mc * mc).sum() / W
    return (cov_py / cov_my if cov_my > 0 else np.nan), (np.sqrt(var_p / var_m) if var_m > 0 else np.nan)


def synthetic(n_clones=40, per=4, k=3, seed=1, early_cells=None, no_early_every=None):
    """A dataset-like object: clones of `per` cells, truth y from each clone's composition, a reference m near it;
    in the earliest third one or two cells of each clone (so clones differ in their early cells), or early_cells;
    every no_early_every-th clone with none there."""
    rng = np.random.default_rng(seed)
    clone = np.repeat(np.arange(n_clones), per)
    comp = rng.dirichlet(np.ones(k), n_clones)
    y = comp[clone]
    m = 0.6 * y + 0.4 * rng.dirichlet(np.ones(k), len(clone))
    early = np.zeros(len(clone), bool)
    for c in range(n_clones):
        if no_early_every and c % no_early_every == 0:
            continue
        cells = np.flatnonzero(clone == c)
        early[cells[: early_cells or 1 + (c % 3 != 0)]] = True
    return types.SimpleNamespace(clone=clone, y=y, mhat=m, early=early)


def shares_like(acc, a, noise, seed, cover=1.0):
    """Shares p = mean + a (y - mean) + noise, NaN on a random 1 - cover of the cells."""
    rng = np.random.default_rng(seed)
    P = acc.y.mean(0) + a * (acc.y - acc.y.mean(0)) + noise * rng.normal(size=acc.y.shape)
    P = np.clip(P, 1e-3, None)
    P = P / P.sum(1, keepdims=True)
    if cover < 1:
        P[rng.random(len(P)) > cover] = np.nan
    return P


def record_of(acc, P, run='x'):
    """An entrant_choice record whose row's block is as Accuracy.score makes it (score.c2_block_text: the draws of D and
    E, finding F4)."""
    cov = np.all(np.isfinite(P), 1)
    blk = SC.c2_block_text(P, acc.y, acc.mhat, acc.clone, acc.early)
    return dict(run=run, row=dict(coverage_early_third=float(cov[acc.early].mean()), c2_early_third=blk))


HOLDS = dict(holds=True, cov_my_ci95=[0.01, 0.2])
FAILS = dict(holds=False, cov_my_ci95=[-0.01, 0.2])


def test_condition_from_the_reference_alone(monkeypatch):
    acc = synthetic(n_clones=60)
    c = SC.claim2_condition(acc)
    blk = SD.c2_block(acc.mhat, acc.y, acc.mhat, acc.clone, acc.early)
    assert c['cov_my_ci95'] == blk['cov_my_ci95'] and c['holds'] is (blk['cov_my_ci95'][0] > 0) and c['holds']
    for lo, holds in ((0.0, False), (1e-9, True), (-np.inf, False), (float('nan'), False)):
        monkeypatch.setattr(SC, 'c2_block_text', lambda *a, lo=lo: dict(cov_my=0.1, cov_my_ci95=[lo, 0.2], cells=50,
                                                                        clones=20, draws_undefined=dict(cov_my=0.0)))
        assert SC.claim2_condition(acc)['holds'] is holds, lo


def test_values():
    assert SC.claim2_values(dict(run=None)) == (None, None, 'no run with an estimate for a scored cell (rule 2)')
    row = lambda cov, c, s: dict(run='x', row=dict(coverage_early_third=cov, c2_early_third=dict(c_ref=c, sd_ratio=s)))
    assert SC.claim2_values(row(0.49, 0.5, 0.6))[:2] == (None, None)
    assert SC.claim2_values(row(0.5, 0.5, 0.6)) == (0.5, 0.6, None)          # exactly one half keeps its values
    c, s, why = SC.claim2_values(row(0.9, float('nan'), 0.6))
    assert c is None and s == 0.6 and 'c_ref undefined' in why
    c, s, why = SC.claim2_values(row(0.9, 0.5, float('nan')))
    assert c == 0.5 and s is None and 'spread ratio' in why
    assert SC.claim2_values(dict(run='x', row=dict(coverage_early_third=0.9, c2_early_third=None)))[:2] == (None, None)


def brute_check(acc, shares, reps, seed=0):
    boot = SC.claim2_bootstrap(acc, shares, reps=reps, seed=seed)
    early = np.flatnonzero(acc.early)
    uc = np.unique(acc.clone[early])                    # the earliest third's clones only
    draws = np.random.default_rng(seed).integers(0, len(uc), (reps, len(uc)))     # one set of draws for all
    for e, P in shares.items():
        cov = [i for i in early if np.all(np.isfinite(P[i]))]
        n_of = {c: sum(1 for i in cov if acc.clone[i] == c) for c in uc}
        point = brute_quantities(P, acc.y, acc.mhat, [(i, 1 / n_of[acc.clone[i]]) for i in cov])
        assert np.allclose(boot[e][0][[1, 2]], point, rtol=1e-12, atol=0)
        for i in range(reps):
            cells = [(j, 1 / n_of[uc[d]]) for d in draws[i] for j in cov if acc.clone[j] == uc[d]]
            want = brute_quantities(P, acc.y, acc.mhat, cells)
            got = (boot[e][1][i], boot[e][2][i])
            assert np.allclose(got, want, rtol=1e-10, atol=0, equal_nan=True), (e, i, got, want)


def test_bootstrap_against_brute_force():
    acc = synthetic(no_early_every=4)                    # clones without a cell in the earliest third are not drawn
    full = shares_like(acc, 0.5, 0.05, 2)
    part = shares_like(acc, 0.8, 0.05, 3, cover=0.6)
    one_fate = full.copy()
    one_fate[np.flatnonzero(acc.early)[::5], 1] = np.nan  # a cell missing one fate is not covered
    brute_check(acc, {'cellrank': full, 'pba': part, 'statot': one_fate}, reps=60)


def test_one_set_of_draws_for_every_entrant():
    acc = synthetic()
    P = shares_like(acc, 0.5, 0.05, 2)
    boot = SC.claim2_bootstrap(acc, {'cellrank': P, 'statot': P.copy()}, reps=50)
    assert np.array_equal(boot['cellrank'][1], boot['statot'][1])
    assert np.array_equal(boot['cellrank'][2], boot['statot'][2])


def test_a_draw_without_covered_cells_is_undefined():
    acc = synthetic(early_cells=3, per=4)
    P = np.full(acc.y.shape, np.nan)
    one = np.flatnonzero((acc.clone == 5) & acc.early)
    rng = np.random.default_rng(3)
    P[one] = rng.dirichlet(np.ones(3), len(one))          # one clone covered: its spread ratio defined when drawn
    boot = SC.claim2_bootstrap(acc, {'pba': P}, reps=200)  # the default seed
    nc = len(np.unique(acc.clone[acc.early]))
    hit = np.random.default_rng(0).integers(0, nc, (200, nc))
    missing = ~(hit == 5).any(1)                          # clone 5 is index 5 in the sorted clones
    assert missing.any() and (~missing).any()
    assert np.isnan(boot['pba'][2][missing]).all() and np.isfinite(boot['pba'][2][~missing]).all()


def dataset(acc, specs):
    """records and shares for the seven entrants from {entrant: (a, noise, seed, cover)}; an entrant not in specs
    has no run."""
    records, shares = {}, {}
    for e in ENTS:
        if e in specs:
            P = shares_like(acc, *specs[e])
            records[e], shares[e] = record_of(acc, P, e), P
        else:
            records[e], shares[e] = dict(run=None, verdicts={}), None
    return records, shares


SPECS = {e: (a, 0.05, s, 1.0) for s, (e, a) in enumerate(zip(ENTS, (0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8)))}


def interval_by_hand(acc, shares, ents, j, reps):
    boot = SC.claim2_bootstrap(acc, {e: shares[e] for e in ents}, reps=reps)
    per = 1 - np.median(np.array([boot[e][j] for e in ents]), axis=0)
    return np.percentile(per, [2.5, 97.5])


def variances_by_hand(acc, shares, ents, j, reps):
    lo, hi = interval_by_hand(acc, shares, ents, j, reps)
    return ((hi - lo) / 3.92) ** 2


def test_dataset_decision_and_variance():
    acc = synthetic(n_clones=60)
    records, shares = dataset(acc, SPECS)
    reps = 400
    out = SC.claim2(acc, HOLDS, records, shares, reps=reps)
    vals = {e: SC.claim2_values(records[e]) for e in ENTS}
    c = {e: v[0] for e, v in vals.items()}
    s = {e: v[1] for e, v in vals.items()}
    assert out['condition'] is True and out['decision']['eligible']
    assert np.isclose(out['decision']['D'], 1 - np.median([c[e] for e in ENTS]))
    assert np.isclose(out['decision']['E'], 1 - np.median([s[e] for e in ENTS]))
    assert np.isclose(out['variance']['var_D'], variances_by_hand(acc, shares, ENTS, 1, reps), rtol=1e-9)
    assert np.isclose(out['variance']['var_E'], variances_by_hand(acc, shares, ENTS, 2, reps), rtol=1e-9)
    assert out['variance']['draws_undefined'] == dict(D=0, E=0)
    # each effect's percentile interval (section 7), the one its variance comes from
    assert np.allclose(out['variance']['ci95_D'], interval_by_hand(acc, shares, ENTS, 1, reps), rtol=1e-12)
    assert np.allclose(out['variance']['ci95_E'], interval_by_hand(acc, shares, ENTS, 2, reps), rtol=1e-12)
    lo, hi = out['variance']['ci95_D']
    assert lo < out['decision']['D'] < hi


def test_each_median_over_its_own_entrants():
    acc = synthetic(n_clones=60)
    records, shares = dataset(acc, SPECS)
    rec = records['scrl']                                # scrl: a spread ratio and no c_ref
    rec['row'] = dict(rec['row'], c2_early_third=dict(rec['row']['c2_early_third'], c_ref=float('nan')))
    native = {e: record_of(acc, shares_like(acc, 0.9, 0.05, 20 + i), e + '_native') for i, e in enumerate(ENTS)}
    out = SC.claim2(acc, HOLDS, records, shares, native, reps=300)
    eD, eE = out['decision']['entrants_D'], out['decision']['entrants_E']
    assert 'scrl' not in eD and 'scrl' in eE
    assert np.isclose(out['variance']['var_D'], variances_by_hand(acc, shares, eD, 1, 300), rtol=1e-9)
    assert np.isclose(out['variance']['var_E'], variances_by_hand(acc, shares, eE, 2, 300), rtol=1e-9)
    assert np.allclose(out['variance']['ci95_D'], interval_by_hand(acc, shares, eD, 1, 300), rtol=1e-12)
    assert np.allclose(out['variance']['ci95_E'], interval_by_hand(acc, shares, eE, 2, 300), rtol=1e-12)
    nb = out['native_beside']
    assert nb['entrants_D'] == eD and nb['entrants_E'] == eE
    nc = {e: SC.claim2_values(native[e])[0] for e in ENTS}
    ns = {e: SC.claim2_values(native[e])[1] for e in ENTS}
    assert out['native']['c_ref'] == nc and out['native']['spread'] == ns
    assert np.isclose(nb['D'], 1 - np.median([nc[e] for e in eD]))
    assert np.isclose(nb['E'], 1 - np.median([ns[e] for e in eE]))
    # under the dataset's condition
    out = SC.claim2(acc, FAILS, records, shares, native, reps=20)
    assert out['native_beside']['condition'] is False and not out['decision']['eligible']


def test_condition_and_five_entrants():
    acc = synthetic()
    records, shares = dataset(acc, SPECS)
    out = SC.claim2(acc, FAILS, records, shares, reps=20)
    assert out['condition'] is False and not out['decision']['eligible']
    assert out['decision']['why_not'] == 'the reference condition does not hold'
    four = {e: SPECS[e] for e in ENTS[:4]}
    records, shares = dataset(acc, four)
    out = SC.claim2(acc, HOLDS, records, shares, reps=20)
    assert not out['decision']['eligible'] and 'fewer than five' in out['decision']['why_not']
    assert out['why_no_value'] == {e: 'no run with an estimate for a scored cell (rule 2)' for e in ENTS[4:]}
    low = dict(SPECS, scrl=(0.5, 0.05, 9, 0.3))         # scrl covers about 30% of the earliest third
    records, shares = dataset(acc, low)
    out = SC.claim2(acc, HOLDS, records, shares, reps=20)
    assert 'scrl' not in out['decision']['entrants_D'] and out['decision']['eligible']
    assert 'less than one half' in out['why_no_value']['scrl']


def test_no_variance_with_50_undefined_draws():
    acc = synthetic(n_clones=60, per=8, early_cells=4)
    records, shares = dataset(acc, SPECS)
    # one entrant covers three clones' early cells only (12 cells): it is undefined in every draw holding none of
    # them, about exp(-3) of the draws, and its values are kept (the rule under test is the draws')
    P = np.full(acc.y.shape, np.nan)
    few = np.flatnonzero(np.isin(acc.clone, [3, 4, 5]) & acc.early)
    P[few] = shares['scrl'][few]
    rec = record_of(acc, P, 'scrl')
    assert rec['row']['c2_early_third'] is not None
    rec['row'] = dict(rec['row'], coverage_early_third=0.9)
    records['scrl'], shares['scrl'] = rec, P
    out = SC.claim2(acc, HOLDS, records, shares, reps=2000)
    n_undef = out['variance']['draws_undefined']
    assert n_undef['D'] >= 50 and out['variance']['var_D'] is None, n_undef
    assert n_undef['E'] >= 50 and out['variance']['var_E'] is None, n_undef
    assert out['variance']['ci95_D'] is None and out['variance']['ci95_E'] is None      # no interval either
    records, shares = dataset(acc, SPECS)                # every entrant covering every clone: both variances
    out = SC.claim2(acc, HOLDS, records, shares, reps=2000)
    assert out['variance']['draws_undefined'] == dict(D=0, E=0) and out['variance']['var_D'] > 0


def test_native_over_the_matched_entrants():
    acc = synthetic()
    records, shares = dataset(acc, SPECS)
    native = {e: record_of(acc, shares_like(acc, 0.9, 0.05, 20 + i), e + '_native') for i, e in enumerate(ENTS)}
    native['scrl'] = dict(run=None)                       # a native run without an estimate
    out = SC.claim2(acc, HOLDS, records, shares, native, reps=20)
    assert out['native']['c_ref']['scrl'] is None and out['native_runs']['scrl'] is None
    assert out['native_beside']['entrants_D'] == out['decision']['entrants_D']
    assert out['native_beside']['D'] is None             # a fixed entrant without a native value: no native D


def test_the_native_arm_not_run():
    """Finding F6: claim 2's native arm is 'not run' where no native run's record exists on the dataset (decide then
    names it among the datasets without the arm), never a dict of None; where some native runs were made, the fixed
    medians' entrants without a native value are named."""
    acc = synthetic()
    records, shares = dataset(acc, SPECS)
    none = {e: dict(run=None, verdicts={e + '_native': 'no run'}, verdict=f'{e}_native: no run') for e in ENTS}
    out = SC.claim2(acc, HOLDS, records, shares, none, reps=20)
    assert out['native'] == SC.DEC.NOT_RUN and 'no native run' in out['native_why'] and 'native_beside' not in out
    out = SC.claim2(acc, HOLDS, records, shares, {}, reps=20)
    assert out['native'] == SC.DEC.NOT_RUN
    assert 'native' not in SC.claim2(acc, HOLDS, records, shares, reps=20)       # not asked: not written
    native = {e: record_of(acc, shares_like(acc, 0.9, 0.05, 20 + i), e + '_native') for i, e in enumerate(ENTS)}
    native['scrl'] = dict(run=None, verdicts={'scrl_native': 'failed (exit 1)'})  # made, without an estimate
    out = SC.claim2(acc, HOLDS, records, shares, native, reps=20)
    assert isinstance(out['native'], dict) and out['native']['c_ref']['scrl'] is None
    eD, eE = out['decision']['entrants_D'], out['decision']['entrants_E']
    assert out['native_without_a_value'] == dict(D=['scrl'] if 'scrl' in eD else [], E=['scrl'] if 'scrl' in eE else [])
    assert SC.native_made(native['scrl']) and not SC.native_made(none['pba']) and not SC.native_made(None)


def test_a_row_not_from_the_shares_is_refused():
    acc = synthetic()
    records, shares = dataset(acc, SPECS)
    shares['pba'] = shares_like(acc, 0.1, 0.05, 99)        # not the shares its row was computed from
    with pytest.raises(SC.ScorerError):
        SC.claim2(acc, HOLDS, records, shares, reps=5)


def test_wired_before_the_runs_at_both_minima_on_tier_1():
    src = inspect.getsource(SC.confirmation)
    i_cond = src.index('cond = claim2_condition(acc) if man[\'tier\'] in C2_TIERS else None')
    assert i_cond < src.index('res = rows_with_verdict(acc')        # before any entrant's run is scored
    assert "key = 'claim2' if ml == PRIMARY else f'claim2_min{ml}'" in src
    assert "beside=man['tier'] != '1' or ml != PRIMARY" in src
    assert ("acc, cond, out[f'min{ml}']['entrants'], {tl: choice[tl]['P'] for tl in CLAIM23},\n"
            "                    out[f'min{ml}']['native'], native_shares={tl: choice[tl + '_native']['P'] for tl in "
            "NATIVE}))") in src                             # the native shares for the flat entrants' beside
    assert SC.C2_TIERS == ('1', '1 beside')
    assert inspect.signature(SC.claim2).parameters['reps'].default == SC.REPS == 2000
    assert inspect.signature(SC.claim2_bootstrap).parameters['seed'].default == 0
    tr = inspect.getsource(SC.truth_report)
    assert "acc = Accuracy(t, snap, reference(t, snap, t['rows']))" in tr and 'claim2_condition(acc)' in tr
    body = inspect.getsource(SC.claim2) + inspect.getsource(SC.claim2_bootstrap) + inspect.getsource(SC.claim2_values)
    assert 'open(' not in body and 'np.load' not in body and 'run_of(' not in body   # its shares are given


if __name__ == '__main__':
    sys.exit(pytest.main([__file__, '-q', '-p', 'no:cacheprovider']))


def test_the_entrants_intervals_from_the_draws_of_D_and_E():
    """Finding F4 (the coordinating session, 2026-11-29): every entrant's reading, c_ref, spread ratio and b take their
    intervals from the draws that give D and E (all of the earliest third's clones, score.claim2_bootstrap), not from
    stage B's resample of the covered clones only; the point estimates are c2_block's; the floor of 10 covered cells
    is the fixed version's."""
    acc = synthetic()
    records, shares = dataset(acc, dict(SPECS, pba=(0.4, 0.05, 2, 0.6)))     # pba covers part of the clones there
    boot = SC.claim2_bootstrap(acc, shares, reps=SC.REPS)
    partial = None
    for e, P in shares.items():
        if P is None:
            continue
        blk = SC.c2_block_text(P, acc.y, acc.mhat, acc.clone, acc.early)
        assert records[e]['row']['c2_early_third'] == blk
        if blk is None:
            continue
        point, cr, sr = boot[e]
        assert np.allclose(blk['c_ref_ci95'], SC.S.percentile_interval(cr, 0.95, 'unbounded'), equal_nan=True), e
        assert np.allclose(blk['sd_ratio_ci95'], SC.S.percentile_interval(sr, 0.95, 'unbounded'), equal_nan=True), e
        assert np.isclose(blk['c_ref'], point[1]) and np.isclose(blk['sd_ratio'], point[2])
        old = SC.SD.c2_block(np.asarray(P, float)[np.arange(len(acc.y))], acc.y, acc.mhat, acc.clone,
                             np.all(np.isfinite(P), 1) & acc.early)
        assert np.isclose(old['c_ref'], blk['c_ref']) and np.isclose(old['b'], blk['b'])      # the same points
        if blk['clones'] < blk['clones_drawn']:
            partial = (e, old, blk)
    assert partial is not None, 'an entrant covering part of the earliest third\'s clones'
    e, old, blk = partial                                  # there the covered-clone resample differs
    assert old['c_ref_ci95'] != blk['c_ref_ci95']
    P = np.full_like(np.asarray(shares[e], float), np.nan)
    P[np.flatnonzero(acc.early)[:9]] = 1 / P.shape[1]      # nine covered cells: no block (the fixed floor)
    assert SC.c2_block_text(P, acc.y, acc.mhat, acc.clone, acc.early) is None


def test_the_flat_entrants_beside():
    """Claim 2 keeps no flatness floor (the coordinating session, 2026-11-29); beside D and E, deciding nothing: the
    entrants entering a median whose shares are flat by section 6.1's measure (spread below 0.01), named with their
    spread ratio in the earliest third, and D and E over the remaining entrants with their number; in both arms."""
    acc = synthetic()
    specs = dict(SPECS, scrl=(0.0, 0.0, 9, 1.0))          # shares equal on every cell: spread 0, c_ref and ratio 0
    records, shares = dataset(acc, specs)
    native = {e: record_of(acc, shares[e], e + '_native') for e in ENTS}
    out = SC.claim2(acc, HOLDS, records, shares, native, reps=20, native_shares=shares)
    eD, eE = out['decision']['entrants_D'], out['decision']['entrants_E']
    assert 'scrl' in eD and 'scrl' in eE                    # it enters the medians as frozen
    b = out['flat_beside']
    assert list(b['flat']) == ['scrl'] and b['flat']['scrl']['spread_all'] < SC.DEC.FLAT
    assert b['flat']['scrl']['spread_ratio_early_third'] == out['spread']['scrl']
    rest = [e for e in eD if e != 'scrl']
    assert b['entrants_D'] == len(rest) and np.isclose(b['D_without_the_flat'],
                                                        1 - np.median([out['c_ref'][e] for e in rest]))
    assert out['native_flat_beside']['flat'].keys() == {'scrl'} and out['decision']['D'] != b['D_without_the_flat']
    out2 = SC.claim2(acc, HOLDS, records, shares, reps=20)
    assert out2['decision'] == out['decision']              # it decides nothing


def test_where_the_floor_leaves_an_entrant_out():
    """The floor of 10 covered cells in the earliest third stays, as the fixed version has it (the coordinating
    session, 2026-11-29), printed beside: the entrants it leaves out and not section 9.2's coverage."""
    acc = synthetic()
    records, shares = dataset(acc, SPECS)
    P = np.full_like(np.asarray(shares['pba'], float), np.nan)
    ea = np.flatnonzero(acc.early)
    P[ea[:9]] = 1 / P.shape[1]                              # nine covered cells there
    records['pba'] = dict(record_of(acc, P, 'pba'), row=dict(coverage_early_third=0.9, c2_early_third=None))
    shares['pba'] = P
    out = SC.claim2(acc, HOLDS, records, shares, reps=20)
    assert out['left_by_the_floor'] == ['pba'] and out['c_ref']['pba'] is None
    assert 'not section 9.2' in out['why_no_value']['pba']
    records['pba'] = dict(records['pba'], row=dict(coverage_early_third=0.3, c2_early_third=None))
    out = SC.claim2(acc, HOLDS, records, shares, reps=20)
    assert out['left_by_the_floor'] == [] and 'less than one half' in out['why_no_value']['pba']   # the coverage


def test_the_native_flat_line_needs_the_native_shares():
    """The second reading (2026-11-29): without the native shares the native arm's flat line is 'not computed', never an
    empty list of flat entrants."""
    acc = synthetic()
    specs = dict(SPECS, scrl=(0.0, 0.0, 9, 1.0))
    records, shares = dataset(acc, specs)
    native = {e: record_of(acc, shares[e], e + '_native') for e in ENTS}
    out = SC.claim2(acc, HOLDS, records, shares, native, reps=20)
    assert out['native_flat_beside']['flat'] is None and 'not computed' in out['native_flat_beside']['note']
