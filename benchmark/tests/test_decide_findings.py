"""Findings F3 and F6 in benchmark/decide.py (the coordinating session's reading of ef0be37a, 2026-11-29; ruling R4,
with correction C13):
- F3/R4: "not robust to the snapshot size" over the datasets run at 49,116 cells that are claim 2's datasets at the
  limit (section 2.3's point 4, section 9.2's reference condition), each with at least three entrants with a value at
  both sizes for the effect, five of seven not required; whether the label would differ over the eligible datasets
  alone printed beside;
- F6: a dataset that leaves the native arm's means because one of the fixed median's entrants has no native value is
  named, with that entrant."""
import os
import sys

import numpy as np

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'benchmark', 'confirm'))
sys.path.insert(0, os.path.join(ROOT, 'benchmark'))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import decide as DEC  # noqa: E402
import decision as DN  # noqa: E402
import test_decision as TD  # noqa: E402


def run(sc):
    c2, _ = DN.claim2_datasets(sc, DN.TIER1)
    c1, _ = DN.claim1_datasets(sc, DN.TIER1 + DN.TIER2)
    sims = TD.simulations()
    return DEC.decide(claim1=dict(datasets=c1, **sims['claim1']), claim2=dict(datasets=c2, **sims['claim2']),
                      claim3=sims['claim3'])


def test_the_snapshot_size_over_claim_2s_datasets_at_the_limit():
    sc = TD.scores()
    big = dict(c_ref={e: 1.4 for e in DEC.CLAIM23}, spread={e: 1.4 for e in DEC.CLAIM23})   # D and E below 0 there
    for ds in ('C1', 'C2', 'C3'):
        sc[ds]['claim2']['larger'] = big
    sc['C3']['claim2']['condition'] = False             # run at 49,116 cells, its condition at L not met: not compared
    for e in DEC.CLAIM23[:3]:                            # C2: four of seven with a value at L: not eligible, compared
        sc['C2']['claim2']['c_ref'][e] = None
    res = run(sc)
    size = res['claim2']['snapshot_size']
    assert 'C3' not in size['datasets_run'] and size['run_there_without_the_condition_at_L'] == ['C3']
    assert sorted(size['datasets_run']) == ['C1', 'C2'] and size['effects']['D']['datasets'] == 2
    assert 'C2' not in res['claim2']['eligible'] and size['label']
    alone = size['over_the_eligible_datasets_alone']
    assert alone['datasets'] == ['C1'] and alone['label'] and alone['differs'] is False
    # a dataset with fewer than three entrants with a value at both sizes is not compared for that effect
    sc['C2']['claim2']['larger'] = dict(c_ref={e: (1.4 if e in DEC.CLAIM23[3:5] else None) for e in DEC.CLAIM23},
                                        spread=big['spread'])
    size = run(sc)['claim2']['snapshot_size']
    assert size['effects']['D']['not_compared'] == ['C2'] and size['effects']['E']['datasets'] == 2


def test_the_native_arm_names_a_dataset_left_by_an_entrant():
    sc = TD.scores()
    for ds in DN.TIER1:
        sc[ds]['claim2']['native'] = dict(c_ref=dict(sc[ds]['claim2']['c_ref']), spread=dict(sc[ds]['claim2']['spread']))
    sc['C1']['claim2']['native']['c_ref']['scrl'] = None   # a fixed median's entrant without a native value
    res = run(sc)
    p = res['claim2']['pipeline']
    assert p['left_by_an_entrant_without_a_native_value'] == {'D': {'C1': ['scrl']}}
    assert 'C1 leaves the native D mean: no native value for scrl' == p['left_note']
    assert p['effects']['D']['datasets'] == len(res['claim2']['eligible']) - 1
    assert p['effects']['E']['datasets'] == len(res['claim2']['eligible'])


def departing(sims, who='pba'):
    """The check with one entrant departing: its R_P - R_B about 0.6 on every hidden seed."""
    h = sims['claim3']['hidden'][who]
    h['R_P'] = [x + 0.6 for x in h['R_B']]
    return sims


def test_claim3_with_the_record_of_the_search_for_a_fault(tmp_path, monkeypatch):
    """R8 (the coordinating session, 2026-11-29): fault_found and rerun come from a committed record that decision.py
    reads (CLAIM3_RECORD); with an entrant departing and no record, claim 3 has no verdict and says why; a record
    naming other departing entrants is refused; with none departing and no record, the verdict as before."""
    import json
    import pytest
    sc = TD.scores()
    sims = departing(TD.simulations())
    monkeypatch.setattr(DN, 'CLAIM3_RECORD', str(tmp_path / 'claim3_check_record.json'))
    res = DN.decision(sc, sims)
    assert res['claim3']['check']['departs'] == ['pba']
    assert res['verdicts'][2] == 'no verdict' and 'no committed record' in res['reasons'][2]
    (tmp_path / 'claim3_check_record.json').write_text(json.dumps(dict(departs=['pba'], fault_found=False,
                                                                       rerun=False)))
    res = DN.decision(sc, sims)
    assert res['claim3']['verdict']['set_aside'] == ['pba'] and res['verdicts'][2] != 'no verdict'
    (tmp_path / 'claim3_check_record.json').write_text(json.dumps(dict(departs=['pba'], fault_found=True,
                                                                       rerun=False, test='x::y')))
    res = DN.decision(sc, sims)
    assert res['verdicts'][2] == 'no verdict' and 'rerun once' in res['reasons'][2]
    (tmp_path / 'claim3_check_record.json').write_text(json.dumps(dict(departs=['stemnet'], fault_found=False,
                                                                       rerun=False)))
    with pytest.raises(ValueError, match='names'):
        DN.decision(sc, sims)
    (tmp_path / 'claim3_check_record.json').unlink()
    res = DN.decision(sc, TD.simulations())                  # none departing, no record: as before
    assert res['claim3']['check']['departs'] == [] and res['verdicts'][2] != 'no verdict'
