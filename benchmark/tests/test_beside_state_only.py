"""Claim 3's state-only references beside its entrants (benchmark/beside/state_only.py), on the committed files.

- The entrants, read from the triplets' score files as simulations.main reads them and put through
  decide.claim3_entrant, equal the frozen decision; a decision that differs is refused.
- Each reference's value per seed is its triplet file's at the place recorded, over the protocol's seeds.
- Each reference's means are decide.claim3_entrant's over the seeds where both values are defined, and the reader of
  the truth's R_B is 0 on every seed.
- The written state_only.json is what the code builds now.
- A seed scored twice, or outside the protocol's, is refused.
"""
import copy
import json
import os
import shutil
import sys

import numpy as np
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'benchmark', 'beside'))
import state_only as SO  # noqa: E402

DEC, SIM = SO.DEC, SO.SIM


@pytest.fixture(scope='module')
def decision():
    with open(SO.DECISION) as fh:
        return json.load(fh)


@pytest.fixture(scope='module')
def built(decision):
    return SO.build(decision)


def test_the_entrants_equal_the_frozen_decision(decision):
    got = SO.check_entrants(decision)
    assert set(got) == set(DEC.FAMILIES)
    for f in DEC.FAMILIES:
        assert set(got[f]) == set(DEC.CLAIM23)
        for v in got[f].values():
            for key in SO.CHECKED:
                a, b = v['rebuilt'][key], v['frozen'][key]
                assert (a == b) if (a is None or b is None or not isinstance(a, float)) else abs(a - b) <= SO.TOL


def test_a_decision_that_differs_is_refused(decision):
    d = copy.deepcopy(decision)
    rec = d
    for k in SO.CLAIM3 + ('verdict', 'per_family', 'wf', 'cellrank'):
        rec = rec[k]
    rec['mean_R_P'] += 1e-6
    with pytest.raises(SO.Mismatch):
        SO.check_entrants(d)


def test_where_the_decision_holds_claim3(decision):
    sys.path.insert(0, os.path.join(ROOT, 'benchmark', 'confirm'))
    import plots as FG
    assert FG.dplace(decision, None, 'claim3') == SO.CLAIM3


def test_each_value_per_seed_is_its_files(built):
    cache = {}
    for f in DEC.FAMILIES:
        seeds = [int(s) for s in SIM.CLAIM3_SEEDS[f]]
        for r in SO.REFS:
            ps = built[f]['references'][r]['per_seed']
            assert ps['seed'] == seeds
            for k, s in enumerate(seeds):
                if ps['file'][k] is None:
                    assert ps['R_P'][k] is None and ps['R_B'][k] is None and not ps['evaluated'][k]
                    continue
                path = os.path.join(ROOT, ps['file'][k])
                if path not in cache:
                    with open(path) as fh:
                        cache[path] = json.load(fh)
                d = cache[path]
                assert int(d['seed']) == s and SIM.level_of(d['base']) == (f, 'calibrated')
                row = d
                for key in ps['place'][k]:
                    row = row[key]
                assert row['tool'] == r
                assert ps['R_P'][k] == row['R_P'] and ps['R_B'][k] == row['R_B']
                assert ps['evaluated'][k] == (row['R_P'] is not None and row['R_B'] is not None)
    assert len(cache) == sum(len(SIM.CLAIM3_SEEDS[f]) for f in DEC.FAMILIES)


def test_the_means_are_claim3_entrants(built):
    for f in DEC.FAMILIES:
        for r in SO.REFS:
            rec = built[f]['references'][r]
            ps = rec['per_seed']
            ev = np.array(ps['evaluated'])
            assert rec['evaluated'] == int(ev.sum()) and rec['seeds'] == len(ev)
            if not rec['evaluable']:
                assert 'mean_R_P' not in rec
                continue
            B = np.array([v for v, e in zip(ps['R_B'], ev) if e], float)
            P = np.array([v for v, e in zip(ps['R_P'], ev) if e], float)
            assert np.isclose(rec['mean_abs_R_B'], np.abs(B).mean(), rtol=0, atol=1e-12)
            assert np.isclose(rec['mean_R_P'], P.mean(), rtol=0, atol=1e-12)
        reader = built[f]['references'][SO.READER]
        assert reader['evaluated'] == reader['seeds'] and reader['abs_R_B_max'] == 0


def test_the_written_file_is_what_the_code_builds(built):
    path = os.path.join(SO.OUT, 'state_only.json')
    if not os.path.exists(path):
        pytest.skip('state_only.json not written in this checkout')
    with open(path) as fh:
        written = json.load(fh)
    assert written['families'] == json.loads(json.dumps(SO.C.jsonable(built)))


def test_a_seed_twice_or_outside_is_refused(tmp_path):
    src = os.path.join(SO.CALIBRATED, 'wf_M100_K3_r1001_base_s039.json')
    shutil.copy(src, tmp_path / 'a.json')
    shutil.copy(src, tmp_path / 'b.json')
    with pytest.raises(ValueError, match='scored twice'):
        SO.read_references(str(tmp_path))
    with pytest.raises(ValueError, match='outside'):
        SO.over_seeds({999: dict(R_P=0.1, R_B=0.0, file='x', place=['entrants', 0])}, [1001, 1002], 'wf, a reference')
