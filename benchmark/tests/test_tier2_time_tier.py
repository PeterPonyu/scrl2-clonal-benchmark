"""Deviation 5 on the built tier-2 snapshots (results/benchmark/confirm/inputs/T*_12000; the coordinating session's
conditions of 2026-11-27): the three records without sampling times (setty T1, pancreas T2, hemato T5) hold a single
day in their inputs and their manifests say the time tier is not run, so hemato's ages and samples reach the time tier
under no name; lung (T4) keeps its days as recorded; and the tier-2 run list (benchmark/staged/real_plan.py tier2,
nothing written) has no row of moscot or Waddington-OT on T1, T2 or T5, and has both on lung. The run list is made
against an empty runs tree in a scratch folder, so that it does not depend on which runs of the matrix are made.
Usage  env/matrix/bin/python -I benchmark/tests/test_tier2_time_tier.py
"""
import json
import os
import sys
import tempfile

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'benchmark', 'staged'))
import real_plan as RP  # noqa: E402

INPUTS = os.path.join(ROOT, 'results', 'benchmark', 'confirm', 'inputs')


def test_days_and_run_list():
    for ds in ('T1', 'T2', 'T5'):
        obs = pd.read_csv(os.path.join(INPUTS, f'{ds}_12000', 'obs.csv'), keep_default_na=False)
        man = json.load(open(os.path.join(INPUTS, f'{ds}_12000', 'manifest.json')))
        assert obs['day'].nunique() == 1 and len(man['days']) == 1, ds
        assert man['time_tier']['status'] == 'not run: no sampling times (deviation 5)', ds
    obs = pd.read_csv(os.path.join(INPUTS, 'T4_12000', 'obs.csv'), keep_default_na=False)
    man = json.load(open(os.path.join(INPUTS, 'T4_12000', 'manifest.json')))
    assert obs['day'].nunique() == 13 and man['time_tier']['status'].startswith('run on the record')
    paths0 = dict(RP.PATHS)
    try:
        with tempfile.TemporaryDirectory() as tmp:            # no run made: every run on all cells is listed
            # every path set here (another test may have left real_plan's pointing elsewhere)
            RP.PATHS.update(inputs=INPUTS, perturbed=os.path.join(ROOT, 'results', 'benchmark', 'confirm', 'perturbed'),
                            timed=os.path.join(tmp, 'timed'), runs=os.path.join(tmp, 'real'),
                            superseded=os.path.join(tmp, 'real_superseded'))
            RP._INPUTS.clear()
            plan = RP.Plan(dry=True, read=True)
            RP.tier2(plan, RP.TIER2)
    finally:
        RP.PATHS.clear()
        RP.PATHS.update(paths0)
    tt = {(ds, t) for ds, _, _, t in plan.lines if t in ('moscot', 'wot')}
    assert tt == {('T4', 'moscot'), ('T4', 'wot')}, tt
    assert {ds for ds, _, _, _ in plan.lines} == set(RP.TIER2)


if __name__ == '__main__':
    test_days_and_run_list()
    print('ok  test_days_and_run_list')
