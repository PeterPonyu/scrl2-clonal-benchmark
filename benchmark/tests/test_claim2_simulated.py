"""Claim 2 on one simulated seed (benchmark/confirm/score.py: claim2_simulated; benchmark/confirm/simulations.py:
claim2), by the coordinating session's readings 2 and 3 (DEVIATIONS, 2026-11-29), on a synthetic member in a temporary
folder: no run of stage D and no confirmation data is read.
- each entrant's c_ref and spread ratio over the earliest third (its covered cells there, each clone once), with the
  reference trained on the simulated clones, against section 5.7 written out here; D and E the medians over the
  entrants with a value; coverage below one half gives none;
- the seed undefined exactly where Cov(m, y) is not above 0 at the point estimate, with neither D nor E;
- the known-answer bracket by hand: lambda_low = Cov(m, x) / Var(x) and lambda_up = Var(m) / Cov(m, x), the seed's
  reading, and each entrant's c_ref with x in place of y;
- the calibrated level's members, 30 seeds of each family (reading 1)."""
import json
import os
import sys
import tempfile

import numpy as np
import pandas as pd
import pytest

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'benchmark', 'confirm'))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import score as SC  # noqa: E402
import simulations as SIM  # noqa: E402
import test_confirm_score as TC  # noqa: E402
from test_claim2_dataset import brute_quantities  # noqa: E402

ENDS = ['F0', 'F1', 'F2']


def member(tmp, n_clones=60, per=3, seed=0, informative=True):
    rng = np.random.default_rng(seed)
    n_sc = n_clones * per
    n = n_sc + 90
    clone = np.repeat(np.arange(n_clones), per)
    comp = rng.dirichlet(np.ones(3), n_clones)
    counts = np.vstack([rng.multinomial(8, c) for c in comp])[clone].astype(float)
    y = counts / counts.sum(1, keepdims=True)
    folder = os.path.join(tmp, 'm_base_b040')
    os.makedirs(folder)
    end = [''] * n_sc + [ENDS[i % 3] for i in range(90)]
    pd.DataFrame(dict(cell=np.arange(n), end=end)).to_csv(os.path.join(folder, 'obs.csv'), index=False)
    with open(os.path.join(folder, 'manifest.json'), 'w') as fh:
        json.dump(dict(ends=ENDS, seed=seed), fh)
    X = rng.normal(size=(n, 5))
    if informative:
        X[:n_sc, :3] = 4 * y + 0.3 * rng.normal(size=(n_sc, 3))
    np.save(os.path.join(folder, 'pca50.npy'), X.astype(np.float32))
    np.save(os.path.join(folder, 'dpt.npy'), rng.random(n))
    rows = np.arange(n_sc)
    runs = os.path.join(tmp, 'runs', 'm_base_b040')
    P = {}
    for k, t in enumerate(SC.CLAIM23):
        Q = np.vstack([0.3 / 3 + (0.3 + 0.1 * k) * y + 0.05 * rng.random((n_sc, 3)), rng.dirichlet(np.ones(3), 90)])
        if t == 'scrl':
            Q[:n_sc][rng.random(n_sc) < 0.7] = np.nan     # about 30% covered: no value
        P[t] = Q / np.nansum(Q, 1, keepdims=True)
        TC.write_run(runs, t, 'finished', P[t], ENDS)
    return folder, runs, rows, counts, clone, y, P


def test_values_and_the_medians():
    with tempfile.TemporaryDirectory() as tmp:
        folder, runs, rows, counts, clone, y, P = member(tmp)
        M = 0.8 * y + 0.2 / 3
        r = SC.claim2_simulated(folder, rows, counts, clone, runs, {'p_true': M})
        snap = SC.Snapshot(folder)
        m = SC.T.clone_reference(snap.array('pca50.npy')[rows], y, clone)
        dpt = snap.array('dpt.npy')[rows]
        early = np.flatnonzero(dpt <= np.quantile(dpt, 1 / 3))
        assert r['eligible'] and r['cov_my'] > 0 and r['earliest_third_cells'] == len(early)
        c, s = {}, {}
        for t in SC.CLAIM23:
            cov = [i for i in early if np.all(np.isfinite(P[t][i]))]
            if len(cov) < 0.5 * len(early):
                assert r['c_ref'][t] is None and 'less than one half' in r['why_no_value'][t]
                continue
            n_of = {k: sum(1 for i in cov if clone[i] == k) for k in set(clone[cov])}
            c[t], s[t] = brute_quantities(P[t][:len(rows)], y, m, [(i, 1 / n_of[clone[i]]) for i in cov])
            assert np.isclose(r['c_ref'][t], c[t], rtol=1e-10) and np.isclose(r['spread'][t], s[t], rtol=1e-10)
        assert np.isclose(r['D'], 1 - np.median(list(c.values()))) and np.isclose(r['E'], 1 - np.median(list(s.values())))
        n_of = {k: int((clone[early] == k).sum()) for k in set(clone[early])}
        we = [(i, 1 / n_of[clone[i]]) for i in early]
        lo, _ = brute_quantities(m, M, M, we)                      # Cov(m, x) / Var(x)
        cmx = brute_quantities(m, M, m, we)                        # c_ref of m against x: Cov(m, x) / Cov(m, x)
        vm, _ = brute_quantities(m, m, m, we)                      # Var(m) / Var(m) = 1: the covariances by hand below
        def wc(A, B):
            w = np.array([v for _, v in we]); idx = [i for i, _ in we]
            Ac = A[idx] - (w[:, None] * A[idx]).sum(0) / w.sum(); Bc = B[idx] - (w[:, None] * B[idx]).sum(0) / w.sum()
            return float((w[:, None] * Ac * Bc).sum() / w.sum())
        b = r['bracket']
        assert np.isclose(b['lambda_low'], wc(m, M) / wc(M, M), rtol=1e-10) and np.isclose(b['lambda_low'], lo, rtol=1e-10)
        assert np.isclose(b['lambda_up'], wc(m, m) / wc(m, M), rtol=1e-10) and b['lambda_low'] <= b['lambda_up']
        assert b['reading'] == ('shown' if b['lambda_up'] <= 1 else 'contradicted' if b['lambda_low'] > 1 else
                                'not shown by the bracket')
        for t in SC.CLAIM23:                                       # c_ref with x in place of y, over its own cells
            cov = [i for i in early if np.all(np.isfinite(P[t][i]))]
            if r['c_ref'][t] is None:
                continue
            n_t = {k: sum(1 for i in cov if clone[i] == k) for k in set(clone[cov])}
            cx, _ = brute_quantities(P[t][:len(rows)], M, m, [(i, 1 / n_t[clone[i]]) for i in cov])
            assert np.isclose(r['c_ref_x'][t], cx, rtol=1e-10)
        # without the truth: no bracket, no c_ref against it
        r0 = SC.claim2_simulated(folder, rows, counts, clone, runs)
        assert r0['bracket'] is None and all(v is None for v in r0['c_ref_x'].values()) and r0['D'] == r['D']


def test_an_undefined_seed():
    for seed in range(6):
        with tempfile.TemporaryDirectory() as tmp:
            folder, runs, rows, counts, clone, y, P = member(tmp, seed=seed, informative=False)
            r = SC.claim2_simulated(folder, rows, counts, clone, runs)
            if not r['cov_my'] > 0:                         # undefined (reading 2), whatever the entrants
                assert r['D'] is None and r['E'] is None
                return
    raise AssertionError('no seed with Cov(m, y) not above 0 among six uninformative ones')


def test_the_calibrated_members():
    m = SIM.claim2_members('/x')
    assert len(m) == 60 and m[0] == ('wf', '/x/wf/wf_M100_K3_r1001_base_s039')     # reading 1: 1001-1030 each
    assert m[-1] == ('diffusion', '/x/diffusion/diff_K2_r1030_base_v059')      # section 2.8: not LineageSim
    assert {f for f, _ in m} == set(SIM.DEC.CLAIM2_FAMILIES) == {'wf', 'diffusion'}
    # ruling R10: seed 1031 is not a member (1001-1030); the first and last of each family are
    assert 1031 not in SIM.CLAIM2_SEEDS['wf'] and 1031 not in SIM.CLAIM2_SEEDS['diffusion']
    assert not any('r1031_' in x for _, x in m) and not any('r1000_' in x for _, x in m)
    assert sum('r1030_' in x for _, x in m) == 2 and sum('r1001_' in x for _, x in m) == 2


def test_table1_beside_from_the_reference_and_the_truth():
    """Beside claim 2's condition, conditioning nothing (the coordinating session, 2026-11-29): table 1's columns per
    seed from the reference and the truth alone, and their means per family in simulations.claim2's beside."""
    with tempfile.TemporaryDirectory() as tmp:
        folder, runs, rows, counts, clone, y, P = member(tmp)
        M = y * 0.8 + 0.2 / 3
        r = SC.claim2_simulated(folder, rows, counts, clone, runs, {'p_true': M})
        t = r['table1']
        snap = SC.Snapshot(folder)
        mhat = SC.T.clone_reference(snap.array('pca50.npy')[rows], y, clone)
        dpt = snap.array('dpt.npy')[rows]
        early = dpt <= np.quantile(dpt, 1 / 3)
        w = SC.S.clone_weights(clone[early])
        assert np.isclose(t['cov_m_y_early'], SC.SD.c2_quantities(mhat[early], y[early], mhat[early], w)[0])
        assert np.isclose(t['cov_m_x_all'], SC.SD.c2_quantities(mhat, M, mhat, SC.S.clone_weights(clone))[0])
        assert np.isclose(t['sd_x_early'], np.sqrt(SC.SD.c2_quantities(M[early], M[early], M[early], w)[0]))
        assert t['earliest_third_clones'] == len(np.unique(clone[early])) and t['skill_all'] is not None
        r0 = SC.claim2_simulated(folder, rows, counts, clone, runs)
        assert r0['table1']['cov_m_x_early'] is None and r0['table1']['cov_m_y_early'] == t['cov_m_y_early']


def test_the_snapshots_cells():
    """Snapshot's full_cell: obs.csv's column where it has one (a full_cell.npy beside it is not read), else the file of
    a simulated input, else the rows themselves; a file of another length refused."""
    with tempfile.TemporaryDirectory() as tmp:
        a = os.path.join(tmp, 'a')
        os.makedirs(a)
        pd.DataFrame(dict(cell=np.arange(4), full_cell=[7, 8, 9, 10], end=[''] * 4)).to_csv(os.path.join(a, 'obs.csv'),
                                                                                         index=False)
        np.save(os.path.join(a, 'full_cell.npy'), np.array([0, 1, 2, 3]))
        assert SC.Snapshot(a).full_cell.tolist() == [7, 8, 9, 10]
        b = os.path.join(tmp, 'b')
        os.makedirs(b)
        pd.DataFrame(dict(cell=np.arange(4), end=[''] * 4)).to_csv(os.path.join(b, 'obs.csv'), index=False)
        assert SC.Snapshot(b).full_cell.tolist() == [0, 1, 2, 3]
        np.save(os.path.join(b, 'full_cell.npy'), np.array([5, 6, 7, 8]))
        assert SC.Snapshot(b).full_cell.tolist() == [5, 6, 7, 8]
        np.save(os.path.join(b, 'full_cell.npy'), np.array([5, 6, 7]))
        import pytest
        with pytest.raises(SC.ScorerError):
            SC.Snapshot(b)


def test_the_fates_order_and_the_reasons():
    """simulations.claim2 refuses a member whose truth.npz fates are not the manifest's ends in order (its counts' and
    truths' columns are read against the runs' shares over the ends); an entrant whose c_ref alone is undefined says
    so."""
    import pytest
    with tempfile.TemporaryDirectory() as tmp:
        folder, runs, rows, counts, clone, y, P = member(tmp)
        np.savez(os.path.join(folder, 'truth.npz'), scored=rows, counts=counts, clone_of_scored=clone,
                 p_true=np.vstack([y, np.full((90, 3), 1 / 3)]), fates=np.array(['F1', 'F0', 'F2']))
        with pytest.raises(ValueError, match='not the manifest'):
            SIM.claim2([('wf', folder)], os.path.dirname(runs))
        np.savez(os.path.join(folder, 'truth.npz'), scored=rows, counts=counts, clone_of_scored=clone,
                 p_true=np.vstack([y, np.full((90, 3), 1 / 3)]), fates=np.array(ENDS))
        out, per, beside = SIM.claim2([('wf', folder)], os.path.dirname(runs))
        assert out['seeds'] == {'wf': 1, 'diffusion': 0} and per['wf'][os.path.basename(folder)]['eligible']
        # constant counts within the earliest third's clones of one entrant's covered cells: no c_ref, a spread
        r = SC.claim2_simulated(folder, rows, np.ones_like(counts), clone, runs)
        assert all(r['c_ref'][t] is None for t in SC.CLAIM23)
        for t in SC.CLAIM23:
            if r['spread'][t] is not None:
                assert r['why_no_value'][t] == 'c_ref undefined: Cov(m, y) not above 0 over its covered cells'


def test_the_higher_level_beside():
    m = SIM.claim2_beside_members('/x')
    assert len(m) == 20 and m[0] == ('wf', '/x/wf/wf_M100_K3_r1001_base_s100')
    assert m[-1] == ('diffusion', '/x/diffusion/diff_K2_r1010_base_v100')



def test_lambda_low_a_lower_bound_only_where_cov_m_x_is_above_0():
    """lambda_low = Cov(m, x) / Var(x) is below lambda only where Cov(m, x) > 0 (lambda >= 0); where it is not, lambda
    <= lambda_low < 0 (the independent reading of 2026-11-29). Each seed says which; each family's lambda_low is
    summarised over every seed, as ruled, and beside over the seeds where it is a lower bound, on which "contradicted"
    is read."""
    with tempfile.TemporaryDirectory() as tmp:
        mems, flags = [], {}
        for k, (fam, informative, seed) in enumerate((('wf', True, 0), ('wf', True, 1), ('diffusion', True, 2),
                                                      ('diffusion', False, 3), ('diffusion', False, 4),
                                                      ('diffusion', False, 5))):
            sub = os.path.join(tmp, f'm{k}')
            os.makedirs(sub)
            folder, runs, rows, counts, clone, y, P = member(sub, seed=seed, informative=informative)
            n = len(SC.Snapshot(folder).end)
            xs = 0.6 * y + 0.4 * np.random.default_rng(seed).dirichlet(np.ones(3), len(rows))
            if k == 4:                                  # a truth anti-correlated with the reference: Cov(m, x) < 0
                m = SC.T.clone_reference(SC.Snapshot(folder).array('pca50.npy')[rows], y, clone)
                xs = np.clip(1 / 3 - 0.5 * (m - m.mean(0)), 1e-3, None)
                xs = xs / xs.sum(1, keepdims=True)
            x = np.vstack([xs, np.full((n - len(rows), 3), 1 / 3)])
            np.savez(os.path.join(folder, 'truth.npz'), scored=rows, counts=counts, clone_of_scored=clone, p_true=x,
                     fates=np.array(ENDS))
            dest = os.path.join(tmp, 'runs_all', os.path.basename(folder) + f'_{k}')
            os.rename(folder, folder + f'_{k}')
            os.makedirs(os.path.dirname(dest), exist_ok=True)
            os.rename(runs, dest)
            mems.append((fam, folder + f'_{k}'))
        out, per, beside = SIM.claim2(mems, os.path.join(tmp, 'runs_all'))
        for fam in ('wf', 'diffusion'):
            recs = list(per[fam].values())
            for r in recs:
                b = r['bracket']
                assert b['lambda_low_is_a_lower_bound'] is (b['cov_m_x'] > 0)
                assert (b['lambda_up'] is None) is (b['cov_m_x'] <= 0)
            # reading 3 as amended (2026-11-29): the summaries over the seeds with Cov(m, x) > 0 alone, conditioned so;
            # the all-seeds mean is Cov(m, x)'s; a seed without a bracket named with its two numbers and their bounds
            ka = beside['known_answer'][fam]
            lows = [r['bracket']['lambda_low'] for r in recs if r['bracket']['lambda_low_is_a_lower_bound']]
            assert ka['conditioned']['lambda_low']['n'] == len(lows) == ka['seeds_with_a_bracket']
            assert ka['conditioned']['of'] == len(recs) and 'conditioned on the sign' in ka['conditioned']['note']
            assert ka['cov_m_x_over_every_seed']['n'] == len(recs)
            assert np.isclose(ka['cov_m_x_over_every_seed']['mean'], np.mean([r['bracket']['cov_m_x'] for r in recs]))
            if lows:
                assert np.isclose(ka['conditioned']['lambda_low']['mean'], np.mean(lows))
                assert np.isclose(ka['conditioned']['lambda_low']['median'], np.median(lows))
        neg = [r for r in per['diffusion'].values() if not r['bracket']['lambda_low_is_a_lower_bound']]
        assert neg and all(r['bracket']['lambda_low'] < 0 for r in neg)        # an upper bound there: lambda <= it < 0
        for r in neg:
            b = r['bracket']
            assert b['reading'] == SC.NO_BRACKET and b['has_a_bracket'] is False
            assert np.isclose(b['bounds']['upper']['value'], b['lambda_low']) and 'lambda_low' in b['bounds']['upper']['is_']
            assert np.isclose(b['bounds']['lower']['value'], b['var_m'] / b['cov_m_x']) and b['bounds']['lower']['value'] < 0
        nb = beside['known_answer']['diffusion']['without_a_bracket']
        assert len(nb) == len(neg) and all(x['reading'] == SC.NO_BRACKET for x in nb)


def test_the_flat_entrants_beside_each_seed_and_family():
    """Claim 2 keeps no flatness floor (the coordinating session, 2026-11-29); beside each seed, the flat entrants and D
    and E without them; beside each family's condition, the defined seeds in the claim's direction as frozen and without
    the flat entrants."""
    with tempfile.TemporaryDirectory() as tmp:
        folder, runs, rows, counts, clone, y, P = member(tmp)
        TC.write_run(runs, 'pba', 'finished', np.full_like(P['pba'], 1 / 3), ENDS)      # pba flat on every cell
        r = SC.claim2_simulated(folder, rows, counts, clone, runs)
        fb = r['flat_beside']
        if 'pba' in r['entrants_D']:
            assert list(fb['flat']) == ['pba'] and fb['flat']['pba']['spread_all'] < SC.DEC.FLAT
            rest = [e for e in r['entrants_D'] if e != 'pba']
            assert np.isclose(fb['D_without_the_flat'], 1 - np.median([r['c_ref'][e] for e in rest]))
        else:
            assert fb['flat'] == {}
        np.savez(os.path.join(folder, 'truth.npz'), scored=rows, counts=counts, clone_of_scored=clone,
                 fates=np.array(ENDS))
        name = os.path.basename(folder)
        dest = os.path.join(tmp, 'runs_all', name)
        os.makedirs(os.path.dirname(dest))
        os.rename(runs, dest)
        out, per, beside = SIM.claim2([('wf', folder), ('diffusion', folder)], os.path.join(tmp, 'runs_all'))
        fl = beside['flat_entrants']['wf']
        assert fl['defined'] == int(r['D'] is not None and r['E'] is not None)
        assert fl['as_frozen'] == int(r['D'] is not None and r['D'] > 0 and r['E'] > 0)
        assert set(fl) >= {'as_frozen', 'without_the_flat', 'defined', 'seeds_with_a_flat_entrant'}


def test_the_floor_per_seed():
    """The floor of 10 covered cells stays (the coordinating session, 2026-11-29), printed per seed and entrant where it
    and not the coverage leaves an entrant out."""
    with tempfile.TemporaryDirectory() as tmp:
        folder, runs, rows, counts, clone, y, P = member(tmp, n_clones=8, per=3)
        r = SC.claim2_simulated(folder, rows, counts, clone, runs)
        floor = [e for e, w in r['why_no_value'].items() if w.startswith(SC.FLOOR_WHY)]
        assert r['left_by_the_floor'] == sorted(floor)
        assert all(not w.startswith(SC.FLOOR_WHY) for e, w in r['why_no_value'].items() if e not in floor)
        assert floor, 'eight clones of three cells: fewer than 10 covered cells in the earliest third for some entrant'


def test_k4_an_entrant_not_made_on_the_member_raises():
    """K4 (the coordinating session, 2026-11-30): every run claim 2 reads on a simulated member is named by sims.sh (its
    seven entrants): an absent one is not made (NotAResultYet), never rule 2's 'no run with an estimate'; a run made
    and failed is still rule 2's."""
    import shutil
    with tempfile.TemporaryDirectory() as tmp:
        folder, runs, rows, counts, clone, y, P = member(tmp)
        TC.write_run(runs, 'pba', 'failed (exit 1)')               # made: rule 2
        r = SC.claim2_simulated(folder, rows, counts, clone, runs)
        assert r['c_ref']['pba'] is None and 'rule 2' in r['why_no_value']['pba']
        shutil.rmtree(os.path.join(runs, 'pba'))
        with pytest.raises(SC.NotAResultYet, match='pba: not made'):
            SC.claim2_simulated(folder, rows, counts, clone, runs)
