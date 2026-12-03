"""The second independent reading's tests (2026-11-29) of claim 2's families (decide.CLAIM2_FAMILIES, simulations.claim2_members,
stage C's decide_dryrun), adopted from the reading: its surviving faults are caught by these. Written on the branch
stage-e-claim2-families before the coordinating session's correction (C13), and installed with it on 2026-11-30."""
import inspect
import os
import sys

import numpy as np

P7 = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))   # the repository
sys.path.insert(0, os.path.join(P7, 'benchmark'))
sys.path.insert(0, os.path.join(P7, 'benchmark', 'stagec'))
import decide as D  # noqa: E402


SIMS = {'wf': dict(D=[0.3, 0.4, 0.5], E=[0.3, 0.4, 0.5]), 'diffusion': dict(D=[0.3, 0.4, 0.5], E=[-0.1, 0.0, 0.1])}
N3 = {'wf': 3, 'diffusion': 3}
Dv, Ev, SRC = [0.1, 0.2, 0.3, 0.4], [0.0, 0.1, 0.2, 0.3], ['a', 'b', 'c', 'd']


def test_H03_both_D_and_E_in_each_family():
    out = D.claim2_across(Dv, Ev, SRC, SIMS, N3)            # E not above 0 in the diffusion
    assert not out['simulations']['met'] and out['p_supported'] is None


def test_H10_E_tested_on_E():
    sims = {f: dict(D=[0.3, 0.4, 0.5], E=[0.3, 0.4, 0.5]) for f in ('wf', 'diffusion')}
    out = D.claim2_across([0.4, 0.4, 0.4, 0.4], [-0.1, -0.1, -0.1, -0.1], SRC, sims, N3)
    assert out['p_supported'] == 1.0                      # E all at -0.1: p = 1 for "above 0"


def test_H05_the_diffusion_named():
    assert D.FAMILY_NAMES['diffusion'] == 'the diffusion' and len(set(D.FAMILY_NAMES.values())) == 3


def test_H09_the_dry_runs_claim2_over_claim2s_families():
    import decide_dryrun as DD
    src = inspect.getsource(DD.main)
    assert 'for f in D.CLAIM2_FAMILIES}' in src and src.count('D.CLAIM2_FAMILIES') >= 2
