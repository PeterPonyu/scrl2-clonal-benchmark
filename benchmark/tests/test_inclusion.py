"""Section 2.3, point 4, in the confirmation scorer and the decision (benchmark/confirm/score.py: inclusion;
benchmark/confirm/decision.py: outside_every_verdict), computed where ruling R3 puts it (at L, before any run is
read), on a synthetic truth in a temporary folder and synthetic per-dataset results: no dataset and no run is read.
- the reference trained on clones scored as its own row (Accuracy.score of the reference), its 95% interval above 0 or
  not, an undefined interval not;
- computed at the primary minimum before any entrant's run is read, and by score.py truth for the ledger;
- a dataset with clones that fails it is outside every verdict (claims 1 and 2 and claim 3's estimates beside), named
  with why; one without the record stops the decision; tier 2 needs none."""
import inspect
import os
import sys
import tempfile

import numpy as np
import pytest

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'benchmark', 'confirm'))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import score as SC  # noqa: E402
import test_confirm_score as TC  # noqa: E402
import decision as _DN  # noqa: E402
_DN.INCLUSION_DIR = None  # synthetic results: the scorer's recomputation stands in for the ledgered record (H8)


def test_the_reference_as_its_own_row():
    t = TC.toy_truth()
    y = t['counts'] / t['n'][:, None]
    with tempfile.TemporaryDirectory() as tmp:
        TC.toy_inputs(tmp, len(t['rows']), {'E1': 50, 'E2': 30, 'E3': 20})
        snap = SC.Snapshot(tmp)
        floor = snap.floor(t['ends'])
        good = 0.7 * y + 0.3 * floor                      # informative: its interval above 0
        acc = SC.Accuracy(t, snap, good)
        r, want = SC.inclusion(acc), acc.score(good)
        assert r['condition_met'] and r['ci95'][0] > 0 and r['skill'] == want['skill']
        assert r['ci95'] == [float(x) for x in want['skill_ci95']] and r['clones'] == want['clones'] == 150
        flat = SC.Accuracy(t, snap, np.tile(floor, (len(t['rows']), 1)))   # the floor itself: skill 0, not above
        r = SC.inclusion(flat)
        assert not r['condition_met'] and abs(r['skill']) < 1e-12
        rng = np.random.default_rng(0)
        noise = SC.Accuracy(t, snap, rng.dirichlet(np.ones(3), len(t['rows'])))      # worse than the floor
        assert not SC.inclusion(noise)['condition_met']
        t3 = TC.toy_truth(n_clones=30)                    # a positive skill whose interval includes 0: not met
        TC.toy_inputs(os.path.join(tmp, 'c'), len(t3['rows']), {'E1': 50, 'E2': 30, 'E3': 20})
        snap3 = SC.Snapshot(os.path.join(tmp, 'c'))
        f3 = snap3.floor(t3['ends'])
        y3 = t3['counts'] / t3['n'][:, None]
        n3 = np.random.default_rng(3).dirichlet(np.ones(3) * 3, len(t3['rows']))
        r3 = SC.inclusion(SC.Accuracy(t3, snap3, 0.01 * y3 + 0.2 * n3 + 0.79 * f3))
        assert r3['skill'] > 0 and r3['ci95'][0] < 0 < r3['ci95'][1] and not r3['condition_met']
        t0 = TC.toy_truth(vary=False)                     # the floor is the truth: draws undefined, no interval
        TC.toy_inputs(os.path.join(tmp, 'b'), len(t0['rows']), {'E1': 50, 'E2': 30, 'E3': 20})
        snap0 = SC.Snapshot(os.path.join(tmp, 'b'))
        acc0 = SC.Accuracy(t0, snap0, np.tile(snap0.floor(t0['ends']), (len(t0['rows']), 1)))
        r0 = SC.inclusion(acc0)
        if r0['ci95'][0] is None:
            assert not r0['condition_met']


def test_wired_before_any_run():
    src = inspect.getsource(SC.confirmation)
    i = src.index("out['inclusion'] = inclusion(acc)")
    assert src.index('if ml == PRIMARY:                   # section 2.3, point 4') < i < src.index('res = rows_with_verdict(acc')
    assert "out['inclusion'] = inclusion(acc)" in inspect.getsource(SC.truth_report)


def test_outside_every_verdict():
    import decision as DN
    import test_decision as TD
    sc, sims = TD.scores(), TD.simulations()
    for d in sc:
        sc[d]['claim3'] = {e: dict(R_B=0.5, per_condition={'deplete:E1': [0.5]}) for e in SC.CLAIM23}
    sc['C3']['inclusion'] = dict(condition_met=False, skill=-0.01, ci95=[-0.05, 0.03])
    res = DN.decision(sc, sims)
    assert 'C3' not in res['claim1']['datasets'] and 'C3' not in res['claim2']['datasets']
    assert 'C3' in res['datasets']['outside_every_verdict'] and 'point 4' in res['datasets']['outside_every_verdict']['C3']
    assert 'C3' not in res['datasets']['absent'] and 'C3' not in res['claim3_real']['datasets']
    assert 'C4' in res['claim1']['datasets'] and res['datasets']['left_out'] == DN.LEFT_OUT and 'T3' in DN.LEFT_OUT
    del sc['C4']['inclusion']
    with pytest.raises(KeyError, match='C4'):
        DN.decision(sc, sims)
    sc['C4']['inclusion'] = dict(condition_met='False')               # not a bool: refused
    with pytest.raises(KeyError, match='C4'):
        DN.decision(sc, sims)
    sc['C4']['inclusion'] = dict(condition_met=True)
    for d in DN.TIER2:
        assert 'inclusion' not in sc[d]                                 # tier 2 holds no clones: none needed
    wb = DN.decision(sc, sims, with_beside=True)
    assert 'C7' in wb['claim1']['datasets']
    sc['C7']['inclusion'] = dict(condition_met=False)
    wb = DN.decision(sc, sims, with_beside=True)
    assert 'C7' in wb['datasets']['outside_every_verdict'] and 'C7' not in wb['claim2']['datasets']


def test_cov_my_beside_from_the_same_reference():
    """R3 (the coordinating session, 2026-11-29): beside the skill, section 9.2's interval of Cov(m, y) over the
    earliest third from the same reference (claim2_condition on the same Accuracy), for every dataset with clones."""
    t = TC.toy_truth()
    y = t['counts'] / t['n'][:, None]
    with tempfile.TemporaryDirectory() as tmp:
        TC.toy_inputs(tmp, len(t['rows']), {'E1': 50, 'E2': 30, 'E3': 20})
        snap = SC.Snapshot(tmp)
        acc = SC.Accuracy(t, snap, 0.7 * y + 0.3 * snap.floor(t['ends']))
        r, c = SC.inclusion(acc), SC.claim2_condition(acc)
        b = r['beside_cov_my']
        assert b['cov_my'] == c['cov_my'] and b['cov_my_ci95'] == c['cov_my_ci95'] and b['above_0'] == c['holds']
        assert 'claim 2' in b['note'] and set(r) >= {'skill', 'ci95', 'condition_met'}


def test_the_protocols_script_reads_no_run(monkeypatch):
    """benchmark/confirm/inclusion.py: the condition per dataset from the truth and the snapshot alone (any run read
    stops the test), score.inclusion's record with the dataset's tier, and its ledger line; tier 2 refused."""
    import json
    import inclusion as INC
    m = TC.toy_reading()
    rng = np.random.default_rng(5)

    def no_run(*a, **k):
        raise AssertionError('a run was read')
    monkeypatch.setattr(SC, 'run_of', no_run)
    monkeypatch.setattr(SC, 'shares_at', no_run)
    with tempfile.TemporaryDirectory() as tmp, TC.Toy(m):
        paths0 = dict(SC.PATHS)
        try:
            SC.PATHS['inputs'] = os.path.join(tmp, 'inputs')
            snapf = os.path.join(SC.PATHS['inputs'], f'T0_{SC.L}')
            TC.toy_snapshot(m, 1500, snapf)
            n = len(SC.read_obs(snapf))
            np.save(os.path.join(snapf, 'pca50.npy'), rng.normal(size=(n, 6)).astype(np.float32))
            np.save(os.path.join(snapf, 'dpt.npy'), rng.random(n))
            r = INC.compute('T0')
            t = SC.truth('T0', SC.PRIMARY, snapf)
            snap = SC.Snapshot(snapf)
            want = SC.inclusion(SC.Accuracy(t, snap, SC.reference(t, snap, t['rows'])))
            assert r['skill'] == want['skill'] and r['ci95'] == want['ci95'] and r['minimum'] == SC.PRIMARY
            assert r['beside_cov_my'] == want['beside_cov_my'] and 'point 4' in INC.ledger_line(r)
            man = json.load(open(os.path.join(snapf, 'manifest.json')))
            man['tier'] = '2'
            json.dump(man, open(os.path.join(snapf, 'manifest.json'), 'w'))
            with pytest.raises(SystemExit, match='tier 2'):
                INC.compute('T0')
        finally:
            SC.PATHS.update(paths0)


def test_a_failing_datasets_own_estimates_beside():
    """R3: a dataset that fails point 4 is outside every verdict and every summary over datasets; its own L, D, E and
    R_B are printed beside, named; no summary is formed with it included."""
    import decision as DN
    import test_decision as TD
    sc, sims = TD.scores(), TD.simulations()
    for d in sc:
        sc[d]['claim3'] = {e: dict(R_B=0.5, per_condition={'deplete:E1': [0.5]}) for e in SC.CLAIM23}
    sc['C3']['inclusion'] = dict(condition_met=False, skill=-0.01, ci95=[-0.05, 0.03])
    res = DN.decision(sc, sims)
    o = res['beside']['outside_every_verdict']
    assert list(o) == ['C3'] and o['C3']['inclusion']['condition_met'] is False and 'point 4' in o['C3']['why']
    full = DN.decision({d: r for d, r in sc.items() if d != 'C3'}, sims)    # C3 neither in the verdicts nor beside
    assert o['C3']['L'] is not None and o['C3']['R_B']['palantir'] == 0.5
    assert res['beside']['claim1']['k_test'] == full['beside']['claim1']['k_test']
    assert 'C3' not in res['beside']['claim1']['datasets'] and 'C3' not in res['claim3_real']['datasets']


def test_the_ledgered_record_decides(tmp_path, monkeypatch):
    """H8 (the coordinating session, 2026-11-29): the decision reads section 2.3's point 4 from its ledgered record
    (inclusion/<id>.json, benchmark/confirm/inclusion.py's) and stops where the scorer's recomputation differs or the
    record is missing."""
    import json
    import decision as DN
    import test_decision as TD
    sc, sims = TD.scores(), TD.simulations()
    monkeypatch.setattr(DN, 'INCLUSION_DIR', str(tmp_path))
    for ds, r in sc.items():
        if 'inclusion' in r:
            (tmp_path / f'{ds}.json').write_text(json.dumps(dict(r['inclusion'], dataset=ds)))
    res = DN.decision(sc, sims)
    assert res['datasets']['outside_every_verdict'] == {}
    (tmp_path / 'C3.json').write_text(json.dumps(dict(sc['C3']['inclusion'], skill=0.2999)))
    with pytest.raises(ValueError, match='differs from its ledgered record'):
        DN.decision(sc, sims)
    (tmp_path / 'C3.json').unlink()
    with pytest.raises(KeyError, match='no ledgered record'):
        DN.decision(sc, sims)


def test_an_outside_datasets_R_P_and_mixing_named(monkeypatch):
    """H7: a dataset outside every verdict keeps its R_P (the cytokine experiment) and its mixing index, printed beside
    and named as outside; never 'no R_P scored'."""
    import decision as DN
    import test_decision as TD
    sc, sims = TD.scores(), TD.simulations()
    sc['C2']['cytokine'] = dict(entrants={'scrl': dict(R_P=0.3, beside_pairs_with_a_slope=dict(mean=0.3))},
                                pairs=[['a', 'b']])
    sc['C1']['mixing'] = dict(entrants={'scrl': dict(index=0.1)})
    for d in ('C1', 'C2'):
        sc[d]['inclusion'] = dict(condition_met=False, skill=-0.01, ci95=[-0.05, 0.03])
    res = DN.decision(sc, sims)
    o = res['beside']['outside_every_verdict']
    assert o['C2']['R_P']['scrl']['R_P'] == 0.3 and o['C1']['mixing_index'] == sc['C1']['mixing']
    assert 'outside every verdict' in res['claim3_real']['R_P'] and 'no R_P scored' not in res['claim3_real']['R_P']
    assert 'outside every verdict' in res['claim3_real']['mixing_index']
