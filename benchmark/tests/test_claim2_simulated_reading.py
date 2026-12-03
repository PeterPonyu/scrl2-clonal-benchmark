"""The independent reading's tests of claim 2 on one simulated seed (benchmark/confirm/score.py: claim2_simulated;
benchmark/confirm/simulations.py: claim2), adopted from the reading of 2026-11-29 (its 22 surviving faults of 47
are caught by these), on synthetic members in temporary folders only. Each test pins one rule of sections 5.7, 9
and 9.2 (or the piece's proposed reading, marked so, written before the coordinating session's readings (a) and
(b), which it has since given) with
inputs where the faulty and the right computation differ, and checks that they do differ (so that the test can
fail)."""
import json
import os
import sys
import tempfile

import numpy as np
import pandas as pd

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'benchmark', 'confirm'))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import score as SC  # noqa: E402
import simulations as SIM  # noqa: E402
import test_confirm_score as TC  # noqa: E402

ENDS = ['F0', 'F1', 'F2']
N_END = 90


# ------------------------------------------------------------------------------------------- the reader's brute force
def wts(cells, clone):
    """1 over each cell's clone's number among `cells`."""
    cells = np.asarray(cells)
    cl = clone[cells]
    return np.array([1.0 / (cl == c).sum() for c in cl])


def wcov(A, B, cells, w):
    """Section 5.7: over `cells`, weights w, each column centred (weighted), the (cell, fate) pairs pooled."""
    A, B = A[cells], B[cells]
    W = w.sum()
    Ac = A - (w[:, None] * A).sum(0) / W
    Bc = B - (w[:, None] * B).sum(0) / W
    return float((w[:, None] * Ac * Bc).sum() / W)


def values(P, y, m, cells, clone):
    w = wts(cells, clone)
    cmy = wcov(m, y, cells, w)
    c = wcov(P, y, cells, w) / cmy if cmy > 0 else None
    vm = wcov(m, m, cells, w)
    s = float(np.sqrt(wcov(P, P, cells, w) / vm)) if vm > 0 else None
    return c, s


# ------------------------------------------------------------------------------------------------ synthetic member
def build(tmp, name='m_base_b040', n_clones=60, per=3, seed=0, lead=40, dpt_scored=None, counts=None, X_scored=None,
          informative=True):
    """A member whose scored cells are rows lead .. lead + n_clones * per - 1 (not the first rows), then 90 end cells."""
    rng = np.random.default_rng(seed)
    n_sc = n_clones * per
    n = lead + n_sc + N_END
    rows = np.arange(lead, lead + n_sc)
    clone = np.repeat(np.arange(n_clones), per)
    if counts is None:
        comp = rng.dirichlet(np.ones(3), n_clones)
        counts = np.vstack([rng.multinomial(8, c) for c in comp])[clone].astype(float)
    y = counts / counts.sum(1, keepdims=True)
    folder = os.path.join(tmp, name)
    os.makedirs(folder)
    end = [''] * (lead + n_sc) + [ENDS[i % 3] for i in range(N_END)]
    pd.DataFrame(dict(cell=np.arange(n), end=end)).to_csv(os.path.join(folder, 'obs.csv'), index=False)
    with open(os.path.join(folder, 'manifest.json'), 'w') as fh:
        json.dump(dict(ends=ENDS, seed=seed), fh)
    X = rng.normal(size=(n, 5))
    if informative:
        X[rows, :3] = 4 * y + 0.3 * rng.normal(size=(n_sc, 3))
    if X_scored is not None:
        X[rows] = X_scored
    dpt = rng.random(n)
    if dpt_scored is not None:
        dpt[rows] = dpt_scored
    np.save(os.path.join(folder, 'pca50.npy'), X.astype(np.float32))
    np.save(os.path.join(folder, 'dpt.npy'), dpt)
    m = SC.T.clone_reference(X.astype(np.float32).astype(float)[rows], y, clone)
    d = dpt[rows]
    early = np.flatnonzero(d <= np.quantile(d, 1 / 3))
    return dict(folder=folder, rows=rows, counts=counts, clone=clone, y=y, X=X, dpt=dpt, n=n, m=m, early=early,
                runs=os.path.join(tmp, 'runs', name), rng=rng)


def informative_shares(mb, k, noise=0.05):
    rng = np.random.default_rng(100 + k)
    n_sc = len(mb['rows'])
    return 0.3 / 3 + (0.3 + 0.1 * k) * mb['y'] + noise * rng.random((n_sc, 3))


def write(mb, tool, Q, verdict='finished', log=None):
    """Q: the shares at the scored cells (NaN where none); the other cells get random shares."""
    if Q is None:
        TC.write_run(mb['runs'], tool, verdict, None, None, log=log)
        return
    rng = np.random.default_rng(7)
    P = rng.dirichlet(np.ones(3), mb['n'])
    P[mb['rows']] = Q
    TC.write_run(mb['runs'], tool, verdict, P, ENDS, log=log)


def write_all(mb, skip=()):
    out = {}
    for k, t in enumerate(SC.CLAIM23):
        if t in skip:
            continue
        Q = informative_shares(mb, k)
        Q = Q / Q.sum(1, keepdims=True)
        write(mb, t, Q)
        out[t] = Q
    return out


def run(mb, truths=None):
    return SC.claim2_simulated(mb['folder'], mb['rows'], mb['counts'], mb['clone'], mb['runs'], truths)


def grouped_dpt(n_clones, per, early_clones, seed=3):
    """Pseudotimes with the cells of `early_clones` in [0, 0.1) and the others in [0.5, 1): with a third of the clones
    early, the earliest third is exactly their cells."""
    rng = np.random.default_rng(seed)
    clone = np.repeat(np.arange(n_clones), per)
    return np.where(np.isin(clone, early_clones), 0.1 * rng.random(len(clone)), 0.5 + 0.5 * rng.random(len(clone)))


# ------------------------------------------------------------------------------------------------------------ tests
def test_the_truths_rows_not_the_first_cells():
    """pca_positions, dpt_positions: the principal components and the pseudotime are read at the truth's rows."""
    with tempfile.TemporaryDirectory() as tmp:
        mb = build(tmp, lead=40)
        sh = write_all(mb)
        r = run(mb)
        early, clone = mb['early'], mb['clone']
        assert r['earliest_third_cells'] == len(early)
        cr = {}
        for t, Q in sh.items():
            c, s = values(Q, mb['y'], mb['m'], early, clone)
            assert np.isclose(r['c_ref'][t], c, rtol=1e-9) and np.isclose(r['spread'][t], s, rtol=1e-9), t
            cr[t] = c
        assert np.isclose(r['D'], 1 - np.median(list(cr.values())), rtol=1e-9)


def test_the_tertile_includes_the_cells_on_it():
    """early_strict: 'at or below the first tertile': with tied pseudotimes the cells at the tertile are in it."""
    with tempfile.TemporaryDirectory() as tmp:
        d = np.random.default_rng(5).integers(0, 10, 180).astype(float)
        q = np.quantile(d, 1 / 3)
        assert (d <= q).sum() > (d < q).sum()                       # the test can tell the two apart
        mb = build(tmp, dpt_scored=d)
        write_all(mb)
        r = run(mb)
        assert r['earliest_third_cells'] == int((d <= q).sum())


def test_cov_my_is_the_earliest_thirds_with_its_clone_weights():
    """covmy_all_cells, covmy_weights_all, covmy_unweighted: the seed's Cov(m, y) over the earliest third, each cell
    weighted by 1 over its clone's cells there."""
    with tempfile.TemporaryDirectory() as tmp:
        mb = build(tmp)
        write_all(mb)
        r = run(mb)
        early, clone, y, m = mb['early'], mb['clone'], mb['y'], mb['m']
        right = wcov(m, y, early, wts(early, clone))
        allw = SC.S.clone_weights(clone)[early]
        others = (wcov(m, y, early, np.ones(len(early))), wcov(m, y, early, allw),
                  wcov(m, y, np.arange(len(y)), wts(np.arange(len(y)), clone)))
        assert all(abs(o - right) > 1e-6 for o in others)           # the test can tell them apart
        assert np.isclose(r['cov_my'], right, rtol=1e-10)


def test_cov_my_zero_is_undefined():
    """defined_ge: Cov(m, y) exactly 0 over the earliest third (every clone there with the same composition) is not
    above 0: the seed is undefined, with neither D nor E (although the spread ratios have values)."""
    with tempfile.TemporaryDirectory() as tmp:
        n_clones, per = 60, 3
        early_clones = np.arange(20)
        rng = np.random.default_rng(11)
        comp = rng.dirichlet(np.ones(3), n_clones)
        counts = np.vstack([rng.multinomial(8, c) for c in comp]).astype(float)
        counts[early_clones] = [3, 3, 2]
        counts = counts[np.repeat(np.arange(n_clones), per)]
        y = counts / counts.sum(1, keepdims=True)
        Xs = rng.normal(size=(n_clones * per, 5))
        Xs[:, :3] = 4 * y + 0.3 * rng.normal(size=(n_clones * per, 3))
        early_cells = np.flatnonzero(np.isin(np.repeat(np.arange(n_clones), per), early_clones))
        Xs[early_cells, :3] = 4 * rng.dirichlet(np.ones(3), len(early_cells))   # spread among the other clones
        mb = build(tmp, counts=counts, X_scored=Xs, dpt_scored=grouped_dpt(n_clones, per, early_clones))
        write_all(mb)
        r = run(mb)
        assert r['earliest_third_cells'] == len(early_cells)
        assert r['cov_my'] == 0.0
        assert any(v is not None for v in r['spread'].values())      # E would have a value if the seed were defined
        assert r['eligible'] is False and r['D'] is None and r['E'] is None
        assert r['why_not'] == 'the reference condition does not hold'


def test_partial_coverage_weights_are_the_covered_cells():
    """entrant_weights_early: an entrant covering part of a clone's cells in the earliest third weighs each covered
    cell by 1 over its clone's covered cells there (section 5.7 over the cells the quantity uses; c2_block's)."""
    with tempfile.TemporaryDirectory() as tmp:
        mb = build(tmp)
        sh = write_all(mb, skip=('pba',))
        early, clone = mb['early'], mb['clone']
        multi = [i for i in early if (clone[early] == clone[i]).sum() >= 2]
        drop = multi[::2][:max(1, len(early) // 5)]                 # one cell of several clones with 2+ there
        Q = informative_shares(mb, 2)
        Q = Q / Q.sum(1, keepdims=True)
        Q[drop] = np.nan
        write(mb, 'pba', Q)
        r = run(mb)
        cov = [i for i in early if i not in set(drop)]
        assert len(cov) >= 0.5 * len(early)
        c, s = values(Q, mb['y'], mb['m'], cov, clone)
        w_bad = SC.S.clone_weights(clone[early])[np.isin(early, cov)]
        cm_bad = wcov(mb['m'], mb['y'], np.array(cov), w_bad)
        assert abs(wcov(Q, mb['y'], np.array(cov), w_bad) / cm_bad - c) > 1e-6     # the test can tell them apart
        assert np.isclose(r['c_ref']['pba'], c, rtol=1e-9) and np.isclose(r['spread']['pba'], s, rtol=1e-9)


def test_coverage_of_exactly_one_half_has_a_value():
    """coverage_strict: coverage of the earliest third at least one half: exactly half has a value, one cell fewer
    has none."""
    with tempfile.TemporaryDirectory() as tmp:
        n_clones, per = 60, 3
        early_clones = np.arange(20)
        mb = build(tmp, dpt_scored=grouped_dpt(n_clones, per, early_clones))
        sh = write_all(mb, skip=('pba', 'statot'))
        early = mb['early']
        assert len(early) == 60
        for t, k, n_cov in (('pba', 2, 30), ('statot', 4, 29)):
            Q = informative_shares(mb, k)
            Q = Q / Q.sum(1, keepdims=True)
            Q[early[n_cov:]] = np.nan
            write(mb, t, Q)
        r = run(mb)
        assert r['c_ref']['pba'] is not None and r['spread']['pba'] is not None
        assert r['c_ref']['statot'] is None and 'less than one half' in r['why_no_value']['statot']


def test_coverage_is_over_the_earliest_third():
    """coverage_all_scored: an entrant covering every later cell and 40% of the earliest third has no value; one
    covering the earliest third and nothing else (a third of the scored cells) has one."""
    with tempfile.TemporaryDirectory() as tmp:
        n_clones, per = 60, 3
        mb = build(tmp, dpt_scored=grouped_dpt(n_clones, per, np.arange(20)))
        write_all(mb, skip=('pba', 'statot'))
        early = mb['early']
        late = np.setdiff1d(np.arange(len(mb['rows'])), early)
        Qa = informative_shares(mb, 2)
        Qa = Qa / Qa.sum(1, keepdims=True)
        Qa[early[24:]] = np.nan                                      # 24 of 60 early cells; 144 of 180 overall
        write(mb, 'pba', Qa)
        Qb = informative_shares(mb, 4)
        Qb = Qb / Qb.sum(1, keepdims=True)
        Qb[late] = np.nan                                            # 60 of 60 early cells; 60 of 180 overall
        write(mb, 'statot', Qb)
        r = run(mb)
        assert r['c_ref']['pba'] is None and 'less than one half' in r['why_no_value']['pba']
        assert r['spread']['statot'] is not None


def test_a_row_with_a_fate_missing_is_not_covered():
    """coverage_any_fate: a row with one fate NaN is a cell without an estimate; the entrant's values are over its
    complete rows."""
    with tempfile.TemporaryDirectory() as tmp:
        mb = build(tmp)
        write_all(mb, skip=('pba',))
        early, clone = mb['early'], mb['clone']
        Q = informative_shares(mb, 2)
        Q = Q / Q.sum(1, keepdims=True)
        part = early[::5]
        Q[part, 1] = np.nan
        write(mb, 'pba', Q)
        r = run(mb)
        cov = np.setdiff1d(early, part)
        c, s = values(Q, mb['y'], mb['m'], cov, clone)
        assert r['c_ref']['pba'] is not None and np.isclose(r['c_ref']['pba'], c, rtol=1e-9)
        assert np.isclose(r['spread']['pba'], s, rtol=1e-9)


def test_fewer_than_ten_covered_cells_give_no_value():
    """min_cells_off: a value needs 10 covered cells in the earliest third (c2_block's floor)."""
    with tempfile.TemporaryDirectory() as tmp:
        mb = build(tmp, n_clones=9, per=3)                           # 27 scored cells, 9 in the earliest third
        write_all(mb)
        r = run(mb)
        assert r['earliest_third_cells'] < 10
        for t in SC.CLAIM23:
            assert r['c_ref'][t] is None and r['spread'][t] is None, t
            assert 'fewer than 10' in r['why_no_value'][t], t


def test_rule_1_and_deviation_7():
    """rule1_bypassed, rule1_dev7_bypassed: CellRank's default stopped by its own check (the remedy stands), Palantir's
    default finished without an estimate for an end (rule 3: the fallback stands), PBA's stored rows zero at 60% of the
    earliest third (deviation 7: no estimate there, so less than one half covered)."""
    with tempfile.TemporaryDirectory() as tmp:
        mb = build(tmp)
        write_all(mb, skip=('cellrank', 'palantir', 'pba'))
        early, clone = mb['early'], mb['clone']
        Qc = informative_shares(mb, 0)
        Qc = Qc / Qc.sum(1, keepdims=True)
        write(mb, 'cellrank', None, verdict='failed (exit 1)', log=TC.tb(TC.NEGATIVE))
        write(mb, 'cellrank_remedy_direct', Qc)
        Qp = informative_shares(mb, 1)
        Qp = Qp / Qp.sum(1, keepdims=True)
        no_end = Qp.copy()
        no_end[:, 0] = np.nan
        rng = np.random.default_rng(2)
        P = rng.dirichlet(np.ones(3), mb['n'])
        P[:, 0] = np.nan                                             # F0 estimated in no cell
        P[mb['rows']] = no_end
        TC.write_run(mb['runs'], 'palantir', 'finished', P, ENDS)
        write(mb, 'palantir_fallback', Qp)
        Qz = informative_shares(mb, 2)
        Qz = Qz / Qz.sum(1, keepdims=True)
        zero = early[: int(0.6 * len(early))]
        Qz[zero] = 0.0
        TC.write_run(mb['runs'], 'pba', 'finished',
                     np.vstack([np.random.default_rng(4).dirichlet(np.ones(3), mb['rows'][0]), Qz,
                                np.random.default_rng(5).dirichlet(np.ones(3), N_END)]), ENDS)
        r = run(mb)
        for t, Q in (('cellrank', Qc), ('palantir', Qp)):
            c, s = values(Q, mb['y'], mb['m'], early, clone)
            assert r['c_ref'][t] is not None and np.isclose(r['c_ref'][t], c, rtol=1e-9), t
        assert r['c_ref']['pba'] is None and 'less than one half' in r['why_no_value']['pba']


def test_only_the_seven_claim_entrants():
    """entrants_all: a run of another entrant (Slingshot's, whose curve weights make claim 2 true by construction,
    section 12) in the member's runs enters no median."""
    with tempfile.TemporaryDirectory() as tmp:
        mb = build(tmp)
        sh = write_all(mb)
        flat = np.full((len(mb['rows']), 3), 1 / 3) + 1e-3 * mb['y']
        write(mb, 'slingshot', flat / flat.sum(1, keepdims=True))
        r = run(mb)
        assert set(r['c_ref']) == set(SC.CLAIM23) and set(r['spread']) == set(SC.CLAIM23)
        cr = [values(Q, mb['y'], mb['m'], mb['early'], mb['clone'])[0] for Q in sh.values()]
        assert np.isclose(r['D'], 1 - np.median(cr), rtol=1e-9)


def test_each_median_over_its_own_entrants():
    """median_both: an entrant with a spread ratio and no c_ref (Cov(m, y) not above 0 over its covered cells, the
    seed being defined) is in E's median and not in D's."""
    with tempfile.TemporaryDirectory() as tmp:
        n_clones, per = 60, 3
        early_clones = np.arange(20)
        const = np.arange(10)                                        # half the early clones with one composition
        rng = np.random.default_rng(21)
        comp = rng.dirichlet(np.ones(3), n_clones)
        counts = np.vstack([rng.multinomial(8, c) for c in comp]).astype(float)
        counts[const] = [3, 3, 2]
        cl = np.repeat(np.arange(n_clones), per)
        counts = counts[cl]
        y = counts / counts.sum(1, keepdims=True)
        Xs = rng.normal(size=(len(cl), 5))
        Xs[:, :3] = 4 * y + 0.3 * rng.normal(size=(len(cl), 3))
        cc = np.flatnonzero(np.isin(cl, const))
        Xs[cc, :3] = 4 * rng.dirichlet(np.ones(3), len(cc))
        mb = build(tmp, counts=counts, X_scored=Xs, dpt_scored=grouped_dpt(n_clones, per, early_clones))
        sh = write_all(mb, skip=('pba',))
        Q = informative_shares(mb, 2)
        Q = Q / Q.sum(1, keepdims=True)
        Q[np.setdiff1d(mb['early'], cc)] = np.nan                    # pba covers the constant half of the earliest third
        write(mb, 'pba', Q)
        r = run(mb)
        assert r['cov_my'] > 0 and r['c_ref']['pba'] is None and r['spread']['pba'] is not None
        assert 'pba' in r['entrants_E'] and 'pba' not in r['entrants_D']
        sp = [r['spread'][e] for e in SC.CLAIM23 if r['spread'][e] is not None]
        sp_both = [r['spread'][e] for e in r['entrants_D']]
        assert abs(np.median(sp) - np.median(sp_both)) > 1e-9       # the test can tell them apart
        assert np.isclose(r['E'], 1 - np.median(sp), rtol=1e-12)


def test_five_of_seven_on_a_seed():
    """DEVIATIONS, reading 2 (ruled 2026-11-29; the reader's test pinned the reading first proposed): a seed whose
    Cov(m, y) is above 0 with three entrants with a value is undefined (fewer than five of seven), and the reading
    without a minimum beside it has the medians over those three."""
    with tempfile.TemporaryDirectory() as tmp:
        mb = build(tmp)
        sh = write_all(mb, skip=('cellrank', 'palantir', 'fatecompass', 'scrl'))
        for t in ('cellrank', 'palantir', 'fatecompass', 'scrl'):    # K4: a run the plan names has its folder; these
            write(mb, t, None, verdict='failed (exit 1)')              # four did not finish (no value)
        r = run(mb)
        assert r['cov_my'] > 0 and len(r['entrants_D']) == 3
        assert r['D'] is None and r['E'] is None and not r['eligible'] and 'fewer than five' in r['why_not']
        cr = [values(Q, mb['y'], mb['m'], mb['early'], mb['clone'])[0] for Q in sh.values()]
        assert np.isclose(r['no_minimum']['D'], 1 - np.median(cr), rtol=1e-9)


def write_truth(mb, p_true, expected):
    np.savez(os.path.join(mb['folder'], 'truth.npz'), scored=mb['rows'].astype(np.int64), counts=mb['counts'],
             expected_counts=expected, clone_of_scored=mb['clone'], p_true=p_true,
             p_propensity=np.full_like(p_true, 1 / 3), fates=np.array(ENDS))


def test_simulations_claim2_from_the_truth_files():
    """sims_skip_undefined, sims_zero_for_undefined, sims_expected_counts, sims_truth_unindexed, sims_truth_first_rows:
    simulations.claim2 on members written with truth.npz: every seed counted, None at an undefined seed, each seed's
    values from the observed counts, the known-answer bracket against p_true at the scored rows (reading 3)."""
    with tempfile.TemporaryDirectory() as tmp:
        sims, runs_root = os.path.join(tmp, 'sims'), os.path.join(tmp, 'runs')
        os.makedirs(sims)
        A = build(sims, name='wfA', lead=40, seed=0)
        A['runs'] = os.path.join(runs_root, 'wfA')
        write_all(A)
        n_clones, per = 60, 3
        rng = np.random.default_rng(11)
        comp = rng.dirichlet(np.ones(3), n_clones)
        counts = np.vstack([rng.multinomial(8, c) for c in comp]).astype(float)
        counts[:20] = [3, 3, 2]
        counts = counts[np.repeat(np.arange(n_clones), per)]
        B = build(sims, name='wfB', counts=counts, dpt_scored=grouped_dpt(n_clones, per, np.arange(20)), seed=1)
        B['runs'] = os.path.join(runs_root, 'wfB')
        write_all(B)
        C = build(sims, name='lsC', lead=25, seed=2)
        C['runs'] = os.path.join(runs_root, 'lsC')
        write_all(C)
        for mb, s in ((A, 0), (B, 1), (C, 2)):
            pt = np.random.default_rng(50 + s).dirichlet(np.ones(3), mb['n'])
            pt[mb['rows'], :] = 0.7 * mb['y'] + 0.3 * np.random.default_rng(60 + s).dirichlet(np.ones(3), len(mb['rows']))
            write_truth(mb, pt, mb['counts'] + 1.0 + np.random.default_rng(70 + s).integers(0, 3, mb['counts'].shape))
            mb['p_true'] = pt
        out, per_seed, beside = SIM.claim2([('wf', A['folder']), ('wf', B['folder']), ('diffusion', C['folder'])],
                                           runs_root)
        assert out['seeds'] == dict(wf=2, diffusion=1)
        rA = SC.claim2_simulated(A['folder'], A['rows'], A['counts'], A['clone'], A['runs'], {'p_true': A['p_true'][A['rows']]})
        rB = per_seed['wf']['wfB']
        assert not rB['eligible']
        assert out['simulations']['wf']['D'] == [rA['D'], None] and out['simulations']['wf']['E'] == [rA['E'], None]
        e = A['counts'] + 1.0 + np.random.default_rng(70).integers(0, 3, A['counts'].shape)
        rX = SC.claim2_simulated(A['folder'], A['rows'], e, A['clone'], A['runs'])
        assert abs(rX['D'] - rA['D']) > 1e-9                         # the test can tell the readouts apart
        early, clone = A['early'], A['clone']
        M = A['p_true'][A['rows']]
        w = wts(early, clone)
        lo, up = wcov(A['m'], M, early, w) / wcov(M, M, early, w), wcov(A['m'], A['m'], early, w) / wcov(A['m'], M, early, w)
        b = per_seed['wf']['wfA']['bracket']
        assert np.isclose(b['lambda_low'], lo, rtol=1e-9) and np.isclose(b['lambda_up'], up, rtol=1e-9) and lo <= up
