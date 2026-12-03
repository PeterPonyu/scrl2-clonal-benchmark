"""Correction C14 (the coordinating session's ruling R5, 2026-11-29): one rule 1 everywhere. Claim 3's triplets, and
every other stage E reader of a remedied run, take a remedy only as correction C8 does (score.remedy_stands, through
score.shares_at): where the tool's own check stopped the default with the message that names the remedy, or where
Palantir's default finished without an estimate for an end (rule 3). The triplets' scorer took it after any stop
(score_perturbed.entrant_run): a default over its time limit alone, or failed at another error, with its remedy
finished, read the remedy; it now leaves the entrant without a value there (rule 2), and a record not yet a result
stops it (finding F1)."""
import glob
import os
import sys
import tempfile

import numpy as np
import pandas as pd
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'benchmark', 'stagec'))
sys.path.insert(0, os.path.join(ROOT, 'benchmark', 'confirm'))
sys.path.insert(0, HERE)
import score as SC  # noqa: E402
import score_triplet as ST  # noqa: E402
import test_confirm_score as TC  # noqa: E402
import test_result_yet_refused as TR  # noqa: E402

ENDS = ['F0', 'F1']


def member(tmp, name='m_base_s039', n=12):
    folder = os.path.join(tmp, 'members', name)
    os.makedirs(folder)
    pd.DataFrame(dict(cell=np.arange(n), end=[''] * n)).to_csv(os.path.join(folder, 'obs.csv'), index=False)
    M = ST.Member.__new__(ST.Member)                 # the parts shares() reads; truth.npz is not needed here
    M.folder, M.name, M.n, M.ends = folder, name, n, list(ENDS)
    return M


def test_the_triplets_take_a_remedy_only_as_c8(monkeypatch):
    rng = np.random.default_rng(0)
    with tempfile.TemporaryDirectory() as tmp:
        monkeypatch.setattr(ST, 'RUNS', os.path.join(tmp, 'runs'))
        M = member(tmp)
        runs = os.path.join(tmp, 'runs', M.name)
        rows = np.arange(6)
        Q = rng.dirichlet(np.ones(2), M.n)
        # CellRank stopped by its own check: the remedy stands, as before
        TC.write_run(runs, 'cellrank', 'failed (exit 1)', log=TC.tb(TC.NEGATIVE))
        TC.write_run(runs, 'cellrank_remedy_direct', 'finished', Q, ENDS)
        P, name = M.shares('cellrank', rows)
        assert name == 'cellrank_remedy_direct' and np.allclose(P[rows], Q[rows]) and np.isnan(P[6:]).all()
        # Palantir failed at another error, its fallback finished: entrant_run took the fallback; C8 does not
        TC.write_run(runs, 'palantir', 'failed (exit 1)', log=TC.tb('MemoryError: Unable to allocate 3.2 GiB'))
        TC.write_run(runs, 'palantir_fallback', 'finished', Q, ENDS)
        P, why = M.shares('palantir', rows)
        assert P is None and 'made and not used' in why and 'rule 1 does not apply' in why
        # CellRank over its time limit alone (a result): no remedy follows a time limit
        TR.record(runs, 'cellrank', TR.RESULTS['over time alone'])
        P, why = M.shares('cellrank', rows)
        assert P is None and 'made and not used' in why
        # over its limit while sharing the machine: not a result yet, so the scorer stops (finding F1)
        TR.record(runs, 'cellrank', TR.NOT_YET['over time sharing, alone 0'])
        with pytest.raises(SC.NotAResultYet):
            M.shares('cellrank', rows)
        # a member whose cells keep the base member's numbering (full_cell.npy): the rows are its own
        T = member(tmp, 'm_thinned_s039', n=8)
        np.save(os.path.join(T.folder, 'full_cell.npy'), np.array([0, 2, 3, 5, 7, 8, 10, 11]))
        Q8 = rng.dirichlet(np.ones(2), 8)
        TC.write_run(os.path.join(tmp, 'runs', T.name), 'pba', 'finished', Q8, ENDS)
        P, name = T.shares('pba', np.array([1, 4, 6]))
        assert name == 'pba' and np.allclose(P[[1, 4, 6]], Q8[[1, 4, 6]])


def test_every_stage_e_reader_of_a_remedy():
    """The readers of a remedied run in stage E's code: score.py (every path through shares_at, which asks
    remedy_stands), the triplets' scorer (shares_at), simulations.py (the triplets' JSON and score.py's claim1_simulated
    and claim2_simulated), decision.py (the scorer's results only); none reads score_perturbed.entrant_run."""
    files = sorted(glob.glob(os.path.join(ROOT, 'benchmark', 'confirm', '*.py'))) + \
        [os.path.join(ROOT, 'benchmark', 'stagec', 'score_triplet.py')]
    for f in files:
        src = open(f).read()
        assert 'entrant_run(' not in src, f
    src = open(os.path.join(ROOT, 'benchmark', 'confirm', 'score.py')).read()
    body = src[src.index('def shares_at('):src.index('def reference(')]
    assert 'remedy_stands(' in body and src.count('remedy_stands(') == 2      # its definition and shares_at's call
