"""The independent reading of 2026-11-29 (d158b8c1 and 96670ede, 78 planted faults): its suggested tests, one per surviving
fault or group of them, adopted on stage-e-claim2 (this file: the tests of that branch's code). Two were brought to
later rulings: H5 (a cap recorded as '' is unreadable) and reading 3's amendment (the seeds without a bracket)."""
import json
import os
import sys
import tempfile
import types

import numpy as np
import pandas as pd
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'benchmark', 'confirm'))
sys.path.insert(0, os.path.join(ROOT, 'benchmark'))
sys.path.insert(0, HERE)
import score as SC  # noqa: E402
import test_confirm_score as TC  # noqa: E402
import test_result_yet_refused as TR  # noqa: E402


# ------------------------------------------------------------------ F1: the paths the reader found untested
def test_grid_marks_a_setting_not_yet():
    """F1: grid_rows marks a setting whose run is not yet a result as not yet (no score, result False), naming it."""
    import test_grid_scores as TG
    ends = ['E1', 'E2']
    with tempfile.TemporaryDirectory() as tmp:
        inputs = os.path.join(tmp, 'inputs')
        TC.toy_inputs(inputs, 20, {'E1': 5, 'E2': 5})
        defaults, grid = os.path.join(tmp, 'defaults'), os.path.join(tmp, 'grid')
        TC.write_run(defaults, 'pba', 'finished', np.random.default_rng(0).dirichlet(np.ones(2), 30), ends)
        TR.record(grid, 'pba_PBA-A1', TR.NOT_YET['over time sharing, alone 0'])
        out = SC.grid_rows(TG.StubAccuracy(np.arange(20), ends), inputs, defaults, grid, entrants=('pba',))['pba']
        by = {r['setting']: r for r in out}
        assert by['PBA-A1']['result'] is False and by['PBA-A1']['scores'] is None
        assert os.path.join(grid, 'pba_PBA-A1') in by['PBA-A1']['not_yet']
        assert by['PBA-1']['result'] is True


def test_rows_with_verdict_refuses():
    """F1: the table of the runs at the defaults (rows_with_verdict) refuses a record not yet a result."""
    with tempfile.TemporaryDirectory() as tmp:
        inputs, runs, ends, rows = TC.runs_tree(tmp)
        TR.record(runs, 'floor_abundance', TR.NOT_YET['killed at 12 GiB'])
        acc = types.SimpleNamespace(ends=ends, snap=types.SimpleNamespace(n=len(rows)), r=rows)
        TR.refused(lambda: SC.rows_with_verdict(acc, runs, inputs, ['floor_abundance']),
                   os.path.join(runs, 'floor_abundance'))


def test_the_defaults_through_the_dataset_refuse():
    """F1: Dataset.at(None) (the runs at the defaults through the dataset: claim 1, stability, the method's seeds'
    reference) refuses."""
    with tempfile.TemporaryDirectory() as tmp:
        D, P = TR.toy_dataset(tmp)
        TR.record(D.defaults, 'scrl', TR.NOT_YET['killed at 4 GiB'])
        TR.refused(lambda: D.at(None, 'scrl'), os.path.join(D.defaults, 'scrl'))


def test_claim_3_does_not_swallow_a_refusal():
    """F1: claim 3's loop over the draws lets the scorer's refusal through (no draw counted as failed instead)."""
    tool = SC.CLAIM23[0]

    class Refusing(TC.FakeDS3):
        def perturbed(self, tag, t):
            if tag == 'deplete_A_0.5_1@pca':
                raise SC.NotAResultYet(f'{os.path.join(self.runs_root, tag, t)}: not a result yet')
            return super().perturbed(tag, t)
    recs = {(f'deplete_A_0.5_{s}@pca', tool): dict(response_index=0.1, covered_in_both=1.0, response_index_covered=1.0)
            for s in range(3)}
    with tempfile.TemporaryDirectory() as tmp:
        ds = Refusing(os.path.join(tmp, 'runs'), recs)
        with pytest.raises(SC.NotAResultYet):
            SC.claim3(ds, [('deplete', 'A')])


def test_claim_1_and_its_simulated_seeds_do_not_swallow_a_refusal():
    """F1: claim 1's draws (Dataset.at on a draw) and claim1_simulated let the refusal through."""
    with tempfile.TemporaryDirectory() as tmp:
        D, P = TR.toy_dataset(tmp, tags=('keep_0.9_0@pca',))
        for t in SC.CLAIM1:
            TC.write_run(D.defaults, t, 'finished', P, D.ends)
        D.space_refs = {'umap2': 'full@umap2'}
        orig = D.at

        def at(tag, tool):
            if tag == 'keep_0.9_0@pca':
                raise SC.NotAResultYet(f'{tag}/{tool}: not a result yet')
            return dict(P=P[:len(D.rows)], kept=np.ones(len(D.rows), bool), run=tool, verdict='finished')
        D.at = at
        with pytest.raises(SC.NotAResultYet):
            SC.claim1(D, draws=(0,))
        D.at = orig


def larger_toy(tmp):
    """test_claim2_larger's toy at 49,116 cells: the truth, the input and the seven entrants' runs."""
    t = TC.toy_truth(n_clones=120, seed=6)
    n = len(t['rows'])
    inputs, runs = os.path.join(tmp, f'X_{SC.LARGER}'), os.path.join(tmp, 'runs')
    TC.toy_inputs(inputs, n, {'E1': 50, 'E2': 30, 'E3': 20})
    rng = np.random.default_rng(1)
    y = t['counts'] / t['n'][:, None]
    X = rng.normal(size=(n + 100, 5))
    X[:n, :3] = 5 * y + 0.2 * rng.normal(size=(n, 3))
    np.save(os.path.join(inputs, 'pca50.npy'), X.astype(np.float32))
    for tool in SC.CLAIM23:
        Q = np.vstack([0.4 / 3 + 0.5 * y + 0.05 * rng.random((n, 3)), rng.dirichlet(np.ones(3), 100)])
        TC.write_run(runs, tool, 'finished', Q / Q.sum(1, keepdims=True), t['ends'])
    return t, inputs, runs


def test_cov_my_exactly_0_gives_no_value(monkeypatch):
    """R7: a value only where Cov(m, y) at 49,116 cells is ABOVE 0 at the point estimate (0 itself is not)."""
    with tempfile.TemporaryDirectory() as tmp:
        t, inputs, runs = larger_toy(tmp)
        real = SC.claim2_condition
        monkeypatch.setattr(SC, 'claim2_condition', lambda acc: dict(real(acc), cov_my=0.0, holds=False))
        larger, detail = SC.claim2_values_at(t, inputs, runs)
        assert detail['compared'] is False and all(v is None for v in larger['c_ref'].values())


def test_run_folders_where_the_scorer_lists_runs():
    """F1: claim2_values_at lists its runs with run_folders (a hidden folder and an earlier attempt are no runs)."""
    with tempfile.TemporaryDirectory() as tmp:
        t, inputs, runs = larger_toy(tmp)
        os.makedirs(os.path.join(runs, '.omc', 'state'))
        TR.record(runs, 'pba_run1_superseded', TR.NOT_YET['not started'])
        larger, detail = SC.claim2_values_at(t, inputs, runs)          # neither is refused as a run not yet made
        assert detail['runs']['pba'] == 'pba'


# ------------------------------------------------------------------ F6
def test_native_made_without_verdicts():
    """F6: a native record with no run and no verdict (shares_at's 'no input') was not made."""
    assert not SC.native_made(dict(run=None, verdict='no input', verdicts={}))


def test_native_without_a_value_reads_each_quantity(monkeypatch):
    """F6: E's entrants without a native value are read from the spread ratio, D's from c_ref."""
    import test_claim2_dataset as T2
    acc = T2.synthetic()
    records, shares = T2.dataset(acc, T2.SPECS)
    native = {e: T2.record_of(acc, T2.shares_like(acc, 0.9, 0.05, 20 + i), e + '_native')
              for i, e in enumerate(T2.ENTS)}
    real = SC.claim2_values
    monkeypatch.setattr(SC, 'claim2_values', lambda rec: (None,) + tuple(real(rec)[1:])
                        if rec.get('run') == 'scrl_native' else real(rec))
    out = SC.claim2(acc, T2.HOLDS, records, shares, native, reps=20)
    assert out['native']['c_ref']['scrl'] is None and out['native']['spread']['scrl'] is not None
    assert out['native_without_a_value']['E'] == []


def test_the_coincidence_at_exactly_half():
    """perturb.py's rule: a branch reaches beyond its end only through a cluster MORE than half of whose cells are the
    end; at exactly half the forms coincide. R14: 'of' counts the conditions R_B is over (a coinciding branch once)."""
    tool = SC.CLAIM23[0]
    conds = [('deplete', 'A'), ('branch', 'A')]
    recs = {(f'{f}_A_0.5_{s}@pca', tool): dict(response_index=0.1, covered_in_both=1.0, response_index_covered=1.0)
            for f in ('deplete', 'branch') for s in range(3)}
    with tempfile.TemporaryDirectory() as tmp:
        ds = TC.FakeDS3(os.path.join(tmp, 'runs'), recs)
        ds.inputs_root = os.path.join(tmp, 'inputs')
        for s in range(3):
            d = os.path.join(ds.inputs_root, f'branch_A_0.5_{s}@pca')
            os.makedirs(d)
            with open(os.path.join(d, 'manifest.json'), 'w') as fh:
                json.dump(dict(coincides_with=f'deplete:A:0.5:{s}'), fh)
        snap = os.path.join(tmp, 'snap')
        os.makedirs(snap)
        pd.DataFrame(dict(cell=range(6), end=['A', 'A', '', '', 'B', ''])).to_csv(os.path.join(snap, 'obs.csv'),
                                                                                 index=False)
        pd.DataFrame(dict(cell=range(6), leiden=[0, 0, 0, 0, 1, 1])).to_csv(os.path.join(snap, 'partition.csv'),
                                                                           index=False)
        ds.snapshot = snap
        out = SC.claim3(ds, conds)[tool]
        assert out['coincide'] == [('branch', 'A')]
        assert out['beside_conditions_with_an_index']['of'] == len(out['condition_values']) == 1


# ------------------------------------------------------------------ R15
def test_flat_named_among_the_entrants_with_a_value_and_the_spread_of_any_draw():
    import test_stability as TS

    def r(tag, tool, v, spread):
        return dict(TS.rec(tag, tool, v), spread_all=spread)
    pert = [r(f'keep_0.9_{s}@pca', 'pba', 0.2, 0.2) for s in range(9)] + [TS.rec('keep_0.9_9@pca', 'pba', 0.2)]
    pert += [r(f'keep_0.9_{s}@pca', 'statot', 0.4, 0.3) for s in range(10)]
    pert += [dict(r(f'keep_0.9_{s}@pca', 'palantir', None, 0.004), note='no finished run') for s in range(10)]
    b = SC.stability(pert, '1')['keep 0.9 @pca']['beside_spread_at_least_0_01']
    assert 'pba' in b['entrants'] and b['spread_not_recorded'] == []      # the spread of a draw that records it
    assert 'palantir' not in b['flat']                                   # no value: not in the median, not named


# ------------------------------------------------------------------ R2, R3, R7, R6
def test_the_reason_of_each_effect():
    """R2: each effect's dataset without a variance named with that effect's reason."""
    import decision as DN
    import test_decision as TD
    sc, sims = TD.scores(), TD.simulations()
    ds = DN.decision(sc, sims)['claim2']['eligible'][0]
    sc[ds]['claim2']['variance'] = dict(var_D=0.1, var_E=None, draws_undefined=dict(D=0, E=7))
    b = DN.decision(sc, sims)['beside']
    assert b['claim2_E']['without_a_variance_why'] == {ds: '7 of the bootstrap draws undefined: no interval, so no '
                                                           'variance'}
    assert b['claim2_D']['without_a_variance_why'] == {} and DN.variance_why(sc, ds, 'claim2', 'D') is None


def test_cov_my_above_0_is_the_interval(monkeypatch):
    t = TC.toy_truth()
    y = t['counts'] / t['n'][:, None]
    with tempfile.TemporaryDirectory() as tmp:
        TC.toy_inputs(tmp, len(t['rows']), {'E1': 50, 'E2': 30, 'E3': 20})
        snap = SC.Snapshot(tmp)
        acc = SC.Accuracy(t, snap, 0.7 * y + 0.3 * snap.floor(t['ends']))
        real = SC.claim2_condition
        monkeypatch.setattr(SC, 'claim2_condition',
                            lambda a: dict(real(a), cov_my=0.02, cov_my_ci95=[-0.01, 0.05], holds=False))
        assert SC.inclusion(acc)['beside_cov_my']['above_0'] is False


def test_a_failing_datasets_D_and_E_beside():
    import decision as DN
    import test_decision as TD
    sc, sims = TD.scores(), TD.simulations()
    for d in sc:
        sc[d]['claim3'] = {e: dict(R_B=0.5, per_condition={'deplete:E1': [0.5]}) for e in SC.CLAIM23}
    sc['C3']['inclusion'] = dict(condition_met=False, skill=-0.01, ci95=[-0.05, 0.03])
    sc['C3']['claim2']['spread'] = {e: 0.37 for e in SC.CLAIM23}
    o = DN.decision(sc, sims)['beside']['outside_every_verdict']['C3']
    c2 = SC.DEC.claim2_dataset(sc['C3']['claim2']['c_ref'], sc['C3']['claim2']['spread'],
                               sc['C3']['claim2']['condition'])
    assert o['D'] == c2['D'] and o['E'] == c2['E'] and o['D'] != o['E']


def test_the_shared_fates_keep_the_half_coverage_rule():
    import test_claim2_dataset as T2
    acc = T2.synthetic(n_clones=120)
    acc.ends = ['F0', 'F1', 'F2']
    early = np.flatnonzero(acc.early)
    e0 = SC.CLAIM23[0]
    P = np.full(acc.y.shape, np.nan)
    keep = early[:max(10, len(early) // 3)]
    assert 10 <= len(keep) < 0.5 * len(early)
    P[keep] = acc.y[keep]
    r = SC.claim2_over_fates(acc, {e0: P}, list(acc.ends))
    assert r['c_ref'][e0] is None and r['spread'][e0] is None


# ------------------------------------------------------------------ G6, G7, F4
def test_the_runner_up_and_an_exact_tie():
    import test_grid_scores as TG
    t = SC.grid_tuned({'cellrank': [TG.row('CR-1', 0.5), TG.row('CR-2', 0.3), TG.row('CR-3', 0.3)],
                       'pba': [TG.row('PBA-1', 0.3), TG.row('PBA-A1', 0.3 + 1e-9)]})
    assert t['cellrank']['runner_up'] == 'CR-2'               # the first of the tied runner-ups in the grid's order
    assert t['pba']['setting'] == 'PBA-A1' and t['pba']['tie'] is False and t['pba']['margin_to_the_runner_up'] > 0


def test_statots_last_stamp(tmp_path):
    d = tmp_path / 'statot'
    d.mkdir()
    (d / 'run.log').write_text('[ 1.0 s] coupling done; marginal errors 0.5 0.4\n'
                               '[ 9.0 s] coupling done; marginal errors 2.5e-14 2.1e-07\n')
    assert SC.statot_marginal_errors(str(tmp_path), 'statot') == dict(rows=2.5e-14, columns=2.1e-07)


def test_ten_covered_cells_give_a_block():
    import test_claim2_dataset as T2
    acc = T2.synthetic()
    P = np.full(acc.y.shape, np.nan)
    P[np.flatnonzero(acc.early)[:10]] = acc.y[np.flatnonzero(acc.early)[:10]]
    assert SC.c2_block_text(P, acc.y, acc.mhat, acc.clone, acc.early) is not None


# ------------------------------------------------------------------ families: R4, R8, table 1, the simulations
def test_alone_zero_in_any_spelling_and_the_cap():
    """F1: 'alone' 0 as a number or a string in any spelling of zero is no result (H5: a spelling the wrapper does not
    write is unreadable, refused all the same); a cap recorded as '' or unreadable is no result (H5)."""
    with tempfile.TemporaryDirectory() as runs:
        for k, a in enumerate((0, '0', 0.0, '0.0', ' 0 ')):
            TR.record(runs, f'r{k}', dict(verdict='exceeded 30 minutes', alone=a))
            assert SC.result_yet(runs, f'r{k}')[0] is False, a
        TR.record(runs, 'a', dict(verdict=TR.OOM, scheduling_cap_gib=''))
        TR.record(runs, 'b', dict(verdict=TR.OOM, scheduling_cap_gib='twelve'))
        assert SC.result_yet(runs, 'a')[0] is False and 'unreadable' in SC.result_yet(runs, 'a')[1]     # H5
        assert SC.result_yet(runs, 'b')[0] is False and 'unreadable' in SC.result_yet(runs, 'b')[1]


def test_the_grid_stops_at_a_superseded_link(monkeypatch):
    """F1 keeps the guard: a setting's folder linked under real_superseded stops grid_rows (not 'not yet')."""
    import test_grid_scores as TG
    ends = ['E1', 'E2']
    with tempfile.TemporaryDirectory() as tmp:
        monkeypatch.setitem(SC.PATHS, 'superseded', os.path.join(tmp, 'real_superseded'))
        inputs = os.path.join(tmp, 'inputs')
        TC.toy_inputs(inputs, 20, {'E1': 5, 'E2': 5})
        defaults, grid = os.path.join(tmp, 'defaults'), os.path.join(tmp, 'grid')
        TC.write_run(defaults, 'pba', 'finished', np.random.default_rng(0).dirichlet(np.ones(2), 30), ends)
        TC.write_run(SC.PATHS['superseded'], 'pba_PBA-A1', 'finished', np.random.default_rng(1).dirichlet(np.ones(2), 30),
                     ends)
        os.makedirs(grid)
        os.symlink(os.path.join(SC.PATHS['superseded'], 'pba_PBA-A1'), os.path.join(grid, 'pba_PBA-A1'))
        with pytest.raises(SC.ScorerError) as e:
            SC.grid_rows(TG.StubAccuracy(np.arange(20), ends), inputs, defaults, grid, entrants=('pba',))
        assert not isinstance(e.value, SC.NotAResultYet)


def test_transfer_check_another_source_fails_even_with_every_gene():
    """F5: the premise holds only from the same source: another source with every snapshot gene and equal counts
    fails ('premise' 'fails', listed in 'fail')."""
    import scipy.sparse as sp  # noqa: F401
    import test_transfer_check as TT
    import transfer_check as TRC
    rng = np.random.default_rng(0)
    n, g = 40, 12
    X = rng.poisson(2.0, (n, g)).astype(float)
    G = [f'g{i}' for i in range(g)]
    with tempfile.TemporaryDirectory() as tmp:
        snap = os.path.join(tmp, 'snap')
        TT.write(snap, np.arange(n), X, G)
        root = os.path.join(tmp, 'pert')
        TT.write(os.path.join(root, 'deplete_E_0.5_0@pca'), np.arange(n), X, G, src='other.h5ad')
        r = TRC.check(snap, root, np.arange(10))
        x = r['inputs'][0]
        assert x['premise'] == 'fails' and not x['response_0_by_construction'] and r['fail'] == [x['input']]


def test_claim1_simulated_lets_the_refusal_through(monkeypatch, tmp_path):
    m = tmp_path / 'wf_M100_K3_r1001_base_s039'
    m.mkdir()
    (m / 'manifest.json').write_text(json.dumps(dict(ends=['F0', 'F1'], seed=1001)))

    def refuse(*a, **k):
        raise SC.NotAResultYet('x: not a result yet')
    monkeypatch.setattr(SC, 'claim1', refuse)
    with pytest.raises(SC.NotAResultYet):
        SC.claim1_simulated(str(m), np.arange(3), str(tmp_path / 'defaults'), str(tmp_path / 'inputs'),
                            str(tmp_path / 'runs'))


def test_a_draw_without_a_covered_clone_is_undefined():
    """F4: in the draws of all the earliest third's clones, a draw holding none of the entrant's covered cells is
    undefined (not its point estimate)."""
    import test_claim2_dataset as T2
    acc = T2.synthetic(n_clones=40, early_cells=4)
    P = np.full(acc.y.shape, np.nan)
    cells = np.flatnonzero(np.isin(acc.clone, [0, 1, 2]) & acc.early)
    P[cells] = acc.y[cells] * 0.9 + 0.1 / 3
    blk = SC.c2_block_text(P, acc.y, acc.mhat, acc.clone, acc.early)
    assert blk['clones'] == 3 and blk['clones_drawn'] == 40
    d = np.random.default_rng(0).integers(0, 40, (SC.REPS, 40))
    none = ~np.isin(d, [0, 1, 2]).any(1)
    assert none.mean() > 0.01 and np.isclose(blk['draws_undefined']['sd_ratio'], none.mean())
