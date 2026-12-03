"""The independent reading of point 3 (2026-11-30, stage-e-claim2-families at ab403208, brought to 3b111d7b: K4, K6, R6 and
the scorer check's point 3): its suggested tests, each written against a planted fault that test_flat_reader,
test_claim2_larger and the rest of the suite let pass (the faults named in each test's docstring). Synthetic arrays and
stubs only: no dataset, no run and no result of stage B or C is read."""
import json
import os
import sys
import types

import numpy as np
import pytest

W = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))
for sub in (('benchmark',), ('benchmark', 'confirm'), ('benchmark', 'tests')):
    sys.path.insert(0, os.path.join(W, *sub))
import score as SC  # noqa: E402
import decision as DN  # noqa: E402
import test_claim2_dataset as CD  # noqa: E402
import test_decision as TD  # noqa: E402

E = SC.CLAIM23


def test_point3_E_reads_the_spread_ratios_and_0_01_is_not_flat():
    """decide's line beside the comparison: E's from the spread ratios at each size (here unlike c_ref, which
    test_flat_reader's point-3 test gives E as its spread ratios), and a spread of exactly 0.01 not below the floor
    (faults: E's line over c_ref; flat read as <= 0.01)."""
    c_L = dict(zip(E, (0.3, 0.4, 0.5, 0.6, 0.7, 0.2, 0.8)))
    s_L = dict(zip(E, (1.3, 0.9, 1.6, 0.7, 1.1, 1.8, 0.6)))
    c_B = dict(zip(E, (0.35, 0.45, 0.55, 0.65, 0.75, 0.25, 0.85)))
    s_B = dict(zip(E, (1.2, 1.0, 1.7, 0.8, 1.4, 1.9, 0.5)))
    sp_L = {e: 0.3 for e in E}
    sp_L['cellrank'] = 0.004                                    # flat at L
    sp_B = {e: 0.3 for e in E}
    sp_B['pba'] = 0.01                                          # at the floor: not below it
    sp_B['stemnet'] = 0.0099                                    # flat at 49,116
    out = SC.DEC._snapshot_size({'C1': (dict(c_ref=c_L, spread=s_L, spread_all=sp_L),
                                         dict(c_ref=c_B, spread=s_B, spread_all=sp_B))})
    for eff, at_L, at_B in (('D', c_L, c_B), ('E', s_L, s_B)):
        fb = out['effects'][eff]['flat_beside']['datasets']['C1']
        assert fb['entrants'] == 7
        assert np.isclose(fb['at_L'], 1 - np.median(list(at_L.values())))
        assert np.isclose(fb['at_49116'], 1 - np.median(list(at_B.values())))
        assert fb['flat_at_L'] == {'cellrank': 0.004} and fb['flat_at_49116'] == {'stemnet': 0.0099}
        assert fb['entrants_at_L'] == 6 and fb['entrants_at_49116'] == 6
        assert np.isclose(fb['at_L_without_the_flat'], 1 - np.median([at_L[e] for e in E if e != 'cellrank']))
        assert np.isclose(fb['at_49116_without_the_flat'], 1 - np.median([at_B[e] for e in E if e != 'stemnet']))
        # K6 (0e362f12's families head): the same entrants at both sizes, without those flat at either, from E's own
        # values (fault: the both-sizes line over c_ref for E)
        both = [e for e in E if e not in ('cellrank', 'stemnet')]
        assert fb['entrants_without_the_flat_at_either'] == 5
        assert np.isclose(fb['at_L_without_the_flat_at_either'], 1 - np.median([at_L[e] for e in both]))
        assert np.isclose(fb['at_49116_without_the_flat_at_either'], 1 - np.median([at_B[e] for e in both]))


def test_point3_claim2_gives_the_spread_of_each_entrants_matched_run_at_L():
    """score.claim2's spread_all: each of the seven, from the matched arm's shares given (not the native arm's), over
    each run's covered scored cells, None without shares; an entrant without a value still has its run's spread
    (faults: spread_all over the medians' entrants only; from the native shares; over every cell; None for a run with
    a row not covered). No test of the suite reads claim2's own spread_all."""
    acc = CD.synthetic()
    specs = dict(CD.SPECS, scrl=(0.0, 0.0, 9, 1.0), stemnet=(0.7, 0.05, 5, 0.3))   # scrl flat; stemnet covers ~30%
    specs.pop('fatecompass')                                                       # fatecompass: no run
    records, shares = CD.dataset(acc, specs)
    nat = {e: (shares['palantir'] if e == 'scrl' else shares[e]) for e in CD.ENTS}  # scrl's native run is not flat
    native = {e: (CD.record_of(acc, nat[e], e + '_native') if nat[e] is not None else dict(run=None, verdicts={}))
              for e in CD.ENTS}
    out = SC.claim2(acc, CD.HOLDS, records, shares, native, reps=20, native_shares=nat)
    assert 'stemnet' not in out['decision']['entrants_D'] and np.isnan(shares['stemnet']).any()    # preconditions
    assert set(out['spread_all']) == set(E) and out['spread_all']['fatecompass'] is None
    for e in E:
        if shares[e] is None:
            continue
        cov = np.all(np.isfinite(shares[e]), 1)
        assert np.isclose(out['spread_all'][e], SC.S.spread(shares[e][cov])), e
    assert out['spread_all']['scrl'] < SC.DEC.FLAT                                 # the matched run's: flat


def test_point3_each_entrants_spread_at_49116_with_or_without_a_value_there(monkeypatch):
    """claim2_values_at's spread_all: each of the seven with shares at 49,116 cells, over its covered scored cells,
    whether or not it has a value there (faults: spreads given for the entrants with a value only; a run with a row
    not covered given none). test_claim2_larger leaves out its one entrant without a value (scrl)."""
    rng = np.random.default_rng(3)
    monkeypatch.setattr(SC, 'Snapshot', lambda inputs: types.SimpleNamespace(n=10))
    monkeypatch.setattr(SC, 'reference', lambda *a, **k: None)
    monkeypatch.setattr(SC, 'Accuracy', lambda *a, **k: None)
    monkeypatch.setattr(SC, 'claim2_condition', lambda acc: dict(cov_my=0.1, holds=True, cov_my_ci95=[0.01, 0.2]))
    monkeypatch.setattr(SC, 'run_folders', lambda runs: [])
    monkeypatch.setattr(SC, 'rows_with_verdict', lambda *a, **k: None)
    P = {tl: rng.dirichlet(np.ones(3), 30) for tl in E}
    P['scrl'][rng.random(30) < 0.7] = np.nan                    # covers about 30%: no value here
    P['scrl'][:3] = rng.dirichlet(np.ones(3), 3)                # at least three covered cells
    P['fatecompass'] = None
    monkeypatch.setattr(SC, 'shares_at', lambda inputs, runs, tl, rows, ends: dict(P=P[tl], run=tl if P[tl] is not None
                                                                                   else None))
    monkeypatch.setattr(SC, 'entrant_choice', lambda res, ch: dict(run=ch['run']))
    monkeypatch.setattr(SC, 'claim2_values', lambda rec: ((0.5, 0.5, None) if rec['run'] not in (None, 'scrl') else
                                                          (None, None, 'covers 0.3 of the earliest third, less than '
                                                                       'one half')))
    _, detail = SC.claim2_values_at(dict(rows=np.arange(30), ends=['a', 'b', 'c']), 'in', 'runs')
    assert set(detail['spread_all']) == set(E) and detail['spread_all']['fatecompass'] is None
    cov = np.all(np.isfinite(P['scrl']), 1)
    assert np.isclose(detail['spread_all']['scrl'], SC.S.spread(P['scrl'][cov]))
    assert detail['why_no_value']['scrl'].startswith('covers')


def test_point3_the_decision_carries_each_sizes_spreads_to_the_comparison():
    """decision.decision on claim-2 results with both sizes' spreads, end to end: decide takes the 49,116-cell runs'
    spread_all as an optional key of 'larger' and hands it to the comparison, whose line beside names the entrant flat
    at each size by that size's own run (faults: decide's _given keeping the required keys only, so that the line says
    no spread was given; the 49,116-cell line fed L's spreads; decide refusing spread_all in 'larger').
    test_point3_the_spreads_reach_decide stops at claim2_datasets, and the tests that run the decision with a
    49,116-cell dict assert nothing of the line."""
    sc, sims = TD.scores(), TD.simulations()
    c2 = sc['C1']['claim2']
    c2['spread_all'] = {e: 0.3 for e in E}
    c2['spread_all']['statot'] = 0.004                                      # flat at L
    c2['larger'] = dict(c_ref={e: v + 0.01 for e, v in c2['c_ref'].items()},
                        spread={e: v + 0.01 for e, v in c2['spread'].items()})
    c2['larger_detail'] = dict(spread_all={e: 0.3 for e in E}, left_by_the_floor=[])
    c2['larger_detail']['spread_all']['pba'] = 0.002                         # flat at 49,116
    res = DN.decision(sc, sims)
    size = res['claim2']['snapshot_size']
    assert 'C1' in size['datasets_run']
    for eff in ('D', 'E'):
        fb = size['effects'][eff]['flat_beside']['datasets']['C1']
        assert fb['flat_at_L'] == {'statot': 0.004} and fb['flat_at_49116'] == {'pba': 0.002}
        assert fb['entrants'] == 7 and fb['entrants_at_L'] == 6 and fb['entrants_at_49116'] == 6


# ------------------------------------------------------------- K4 and the scorer check's point 3 (3b111d7b's head)
def test_k4_claim2_simulated_names_claim3s_seven():
    """K4 on claim 2's members: claim2_simulated names claim 2's seven (sims.sh's TOOLS7), not claim 1's four: scRL
    absent on a member is not made (fault: the list claim 1's four). test_claim2_simulated asks for PBA alone."""
    import shutil
    import tempfile
    import test_claim2_simulated as TS
    with tempfile.TemporaryDirectory() as tmp:
        folder, runs, rows, counts, clone, y, P = TS.member(tmp)
        for tool in ('scrl', 'stemnet', 'fatecompass'):
            shutil.move(os.path.join(runs, tool), os.path.join(runs, f'{tool}_moved'))
            try:
                with pytest.raises(SC.NotAResultYet, match=f'{tool}: not made'):
                    SC.claim2_simulated(folder, rows, counts, clone, runs)
            finally:
                shutil.move(os.path.join(runs, f'{tool}_moved'), os.path.join(runs, tool))


def check_module(monkeypatch):
    """benchmark/confirm/score_check.py, its import's settings of the scorer (guard 1's EXPECTED_REFUSALS and ATTEMPT)
    restored after the test."""
    monkeypatch.setattr(SC, 'EXPECTED_REFUSALS', SC.EXPECTED_REFUSALS)
    monkeypatch.setattr(SC, 'ATTEMPT', SC.ATTEMPT)
    import score_check as CK
    return CK


def test_point3_in_the_check_beside_no_group_and_the_exit_kept(monkeypatch, tmp_path):
    """The scorer check's point 3 (score_check.main with its steps stubbed, claim2_larger_culture real, no data read):
    the culture's flat line from both sizes' own spreads (claim 2's spread_all at L, claim2_values_at's at 49,116),
    printed beside the comparison with POINT3_NOTE, in no group of the check, and the check's exit unchanged (faults:
    the 49,116 runs' spreads not passed, or L's passed for them; point 3 made a group; the exit tied to it; the note
    dropped from its line). No test of the suite runs claim2_larger_culture or main."""
    import io
    CK = check_module(monkeypatch)
    c_L = {e: 0.3 + 0.05 * i for i, e in enumerate(E)}
    s_L = {e: 1.3 - 0.05 * i for i, e in enumerate(E)}
    sp_L = dict({e: 0.3 for e in E}, statot=0.004)                        # flat at L
    sp_B = dict({e: 0.3 for e in E}, pba=0.002)                           # flat at 49,116
    for name in ('at_limit', 'full_size', 'perturbed_full', 'draws', 'mixing_culture', 'claim1_at_limit',
                 'claim1_simulated_dev', 'claim2_values_full_size', 'inclusion_full_size', 'claim3_variance_culture',
                 'claim1_beside_full'):
        monkeypatch.setattr(CK, name, lambda *a, **k: None)

    def limit(tally, beside):
        beside.setdefault('claim2_limit_values', {})['larry'] = dict(c_ref=c_L, spread=s_L, spread_all=sp_L)
    monkeypatch.setattr(CK, 'claim2_at_limit', limit)
    monkeypatch.setattr(CK.T, 'load', lambda ds, ml: dict(rows=np.arange(5), ends=['a', 'b']))
    monkeypatch.setattr(CK.SC, 'claim2_values_at', lambda t, inputs, runs, **k: (
        dict(c_ref={e: v + 0.02 for e, v in c_L.items()}, spread={e: v + 0.02 for e, v in s_L.items()}),
        dict(spread_all=dict(sp_B), runs={e: e for e in E}, why_no_value={})))
    real_open = open

    def fake_open(path, mode='r', *a, **k):
        if str(path).endswith('scores_min2.json'):                       # stage B's dry run: nothing read
            return io.StringIO(json.dumps(dict(results=[])))
        return real_open(path, mode, *a, **k)
    monkeypatch.setattr(CK, 'open', fake_open, raising=False)
    monkeypatch.setattr(CK, 'OUT', str(tmp_path / 'scorer_check'))
    assert CK.main() == 0                                                 # the exit: kept
    with real_open(str(tmp_path / 'scorer_check.json')) as fh:
        out = json.load(fh)
    assert set(out['groups']) == {'perturbed at full size (score_perturbed.py)'}     # point 3: no group
    p3 = out['variances_beside']['claim2_larger_culture']['point3']
    assert p3['note'] == CK.POINT3_NOTE
    for eff in ('D', 'E'):
        f = p3['by_effect'][eff]
        assert f['flat_at_L'] == {'statot': 0.004} and f['flat_at_49116'] == {'pba': 0.002}, eff
        assert f['entrants'] == 7 and f['entrants_without_the_flat_at_either'] == 5, eff
    with real_open(str(tmp_path / 'scorer_check.md')) as fh:
        md = fh.read()
    assert md.count(f'({CK.POINT3_NOTE}): over 7 entrants with a value at both sizes') == 2


def test_point3_the_checks_values_at_l_carry_their_spreads(monkeypatch):
    """claim2_at_limit hands claim 2's spread_all at L on with the culture's values (fault: the values at L without
    their spreads, which leaves the culture's line 'no spread given'). A source check: the step reads stage B's data."""
    import inspect
    CK = check_module(monkeypatch)
    src = inspect.getsource(CK.claim2_at_limit)
    assert "spread_all=c2.get('spread_all')" in src and "beside.setdefault('claim2_limit_values', {})[ds]" in src
