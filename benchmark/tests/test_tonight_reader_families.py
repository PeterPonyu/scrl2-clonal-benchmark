"""The independent reading of 2026-11-29 (d158b8c1 and 96670ede, 78 planted faults): its suggested tests, one per surviving
fault or group of them, adopted on stage-e-claim2-families (this file: the tests of that branch's code). Two were brought to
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


def test_the_native_arm_names_only_the_fixed_entrants():
    """F6 (decide): only the fixed median's entrants without a native value take a dataset out of that mean."""
    import decision as DN
    import test_decide_findings as TF
    import test_decision as TD
    sc = TD.scores()
    for ds in DN.TIER1:
        sc[ds]['claim2']['native'] = dict(c_ref=dict(sc[ds]['claim2']['c_ref']), spread=dict(sc[ds]['claim2']['spread']))
    sc['C1']['claim2']['c_ref']['pba'] = None             # not one of C1's fixed entrants for D
    sc['C1']['claim2']['native']['c_ref']['pba'] = None
    res = TF.run(sc)
    assert 'pba' not in res['claim2']['datasets']['C1']['entrants_D']
    assert 'C1' not in res['claim2']['pipeline']['left_by_an_entrant_without_a_native_value'].get('D', {})


# ------------------------------------------------------------------ the coincidence and R14
def test_the_snapshot_size_over_the_eligible_datasets_alone():
    import test_decide_findings as TF
    import test_decision as TD
    import decide as DEC
    sc = TD.scores()
    for ds in ('C1', 'C2'):
        sc[ds]['claim2']['larger'] = dict(c_ref=dict(sc[ds]['claim2']['c_ref']), spread=dict(sc[ds]['claim2']['spread']))
    sc['C2']['claim2']['larger'] = dict(c_ref={e: 5.0 for e in DEC.CLAIM23}, spread={e: 5.0 for e in DEC.CLAIM23})
    for e in DEC.CLAIM23[:3]:                            # C2 compared, not eligible: its D and E far below 0 there
        sc['C2']['claim2']['c_ref'][e] = None
    size = TF.run(sc)['claim2']['snapshot_size']
    alone = size['over_the_eligible_datasets_alone']
    assert alone['datasets'] == ['C1'] and alone['label'] is False and size['label'] and alone['differs']


def test_the_record_names_the_checks_departing_entrants(tmp_path, monkeypatch):
    import decision as DN
    import test_decide_findings as TF
    import test_decision as TD
    sims = TF.departing(TD.simulations())
    monkeypatch.setattr(DN, 'CLAIM3_RECORD', str(tmp_path / 'r.json'))
    (tmp_path / 'r.json').write_text(json.dumps(dict(departs=[], fault_found=False, rerun=False)))
    with pytest.raises(ValueError, match='names'):
        DN.decision(TD.scores(), sims)
    (tmp_path / 'r.json').write_text(json.dumps(dict(departs=['pba'], fault_found=False)))
    with pytest.raises(ValueError, match='rerun'):
        DN.decision(TD.scores(), sims)


def test_the_records_committed_path():
    import decision as DN
    assert DN.CLAIM3_RECORD == os.path.join(DN.ROOT, 'notes', 'benchmark', 'claim3_check_record.json')


def test_table1_every_column():
    import test_claim2_simulated as TS
    with tempfile.TemporaryDirectory() as tmp:
        folder, runs, rows, counts, clone, y, P = TS.member(tmp)
        M = y * 0.8 + 0.2 / 3
        t = SC.claim2_simulated(folder, rows, counts, clone, runs, {'p_true': M})['table1']
        snap = SC.Snapshot(folder)
        mhat = SC.T.clone_reference(snap.array('pca50.npy')[rows], y, clone)
        w = SC.S.clone_weights(clone)
        assert np.isclose(t['cov_m_y_all'], SC.SD.c2_quantities(mhat, y, mhat, w)[0])
        assert np.isclose(t['sd_x_all'], np.sqrt(SC.SD.c2_quantities(M, M, M, w)[0]))
        dpt = snap.array('dpt.npy')[rows]
        early = dpt <= np.quantile(dpt, 1 / 3)
        cl = np.unique(clone[early])
        assert np.isclose(t['their_later_cells'], sum(counts[clone == c][0].sum() for c in cl))
        assert t['skill_all'] != t['skill_early']


def test_claim2_members_read_staged_when_called(monkeypatch):
    import simulations as SIM
    monkeypatch.setattr(SIM, 'STAGED', '/elsewhere')
    assert SIM.claim2_members()[0][1].startswith('/elsewhere/sims/')
    assert SIM.claim2_beside_members()[0][1].startswith('/elsewhere/sims/')


def test_main_no_longer_holds_claim_2(monkeypatch):
    import simulations as SIM
    with tempfile.TemporaryDirectory() as tmp:
        monkeypatch.setattr(SIM, 'OUT', os.path.join(tmp, 'simulations.json'))
        monkeypatch.setattr(SIM, 'PARTIAL', os.path.join(tmp, 'simulations_partial.json'))
        monkeypatch.setattr(SIM, 'STAGED', tmp)
        monkeypatch.setattr(SIM, 'claim1', lambda *a: (dict(simulations={'wf': [], 'lineagesim': []},
                                                            seeds=dict(wf=0, lineagesim=0)), {}))
        SIM.main()
        missing = json.load(open(SIM.PARTIAL))['missing']
        assert any(x.startswith('claim 2: ') and 'members not generated' in x for x in missing)
        assert not any('held' in x for x in missing)


def test_the_known_answer_counts_the_seeds_without_lambda_up(tmp_path):
    import simulations as SIM
    import test_claim2_families_reading2 as F2
    plan = [('wf', 'w0', 0, F2.lin(2.5, 0.003, 1), 'all'), ('wf', 'w3', 3, F2.lin(-1.0, 0.003, 4), 'all'),
            ('diffusion', 'd0', 4, F2.lin(1 / 0.3), 'all'), ('diffusion', 'd1', 5, F2.lin(1 / 0.9), 'all')]
    mem, runs_root, _ = F2.members(str(tmp_path), plan)
    _, per, beside = SIM.claim2(mem, runs_root)
    ka = beside['known_answer']
    # reading 3 as amended: the seeds without a bracket (Cov(m, x) not above 0), named
    assert ka['wf']['seeds_without_a_bracket'] == 1 and 'not above 0' in ka['wf']['why_without']
    assert ka['diffusion']['seeds_without_a_bracket'] == 0 and ka['diffusion']['why_without'] is None


def test_main_scores_the_calibrated_level_apart_from_the_higher(monkeypatch, tmp_path):
    import simulations as SIM
    monkeypatch.setattr(SIM, 'OUT', str(tmp_path / 'simulations.json'))
    monkeypatch.setattr(SIM, 'PARTIAL', str(tmp_path / 'simulations_partial.json'))
    monkeypatch.setattr(SIM, 'STAGED', str(tmp_path))
    monkeypatch.setattr(SIM, 'claim1', lambda *a: (dict(simulations={'wf': [], 'lineagesim': []},
                                                        seeds=dict(wf=0, lineagesim=0)), {}))
    for _, m in SIM.claim2_members() + SIM.claim2_beside_members():
        os.makedirs(m)
        open(os.path.join(m, 'truth.npz'), 'w').close()
    calls = []
    monkeypatch.setattr(SIM, 'claim2', lambda members, runs: (calls.append([m for _, m in members]), ({}, {}, {}))[1])
    SIM.main()
    assert calls == [[m for _, m in SIM.claim2_members()], [m for _, m in SIM.claim2_beside_members()]]


