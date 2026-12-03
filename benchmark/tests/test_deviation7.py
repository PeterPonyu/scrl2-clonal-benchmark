"""Deviation 7 (the coordinating session's ruling of 2026-11-28; notes/benchmark/DEVIATIONS.md): for every tool, a
stored row whose values are finite and zero for every end is a cell without an estimate (PROTOCOL.md, section 5.4),
read so by stage D's readers through one function (benchmark/stageb/score_dryrun.py's no_estimate_zero_rows); the
stored files are not touched and no run is repeated. With planted rows:
- the function: a zero row (and one of -0.0) becomes NaN; a row with one positive value, a row summing to 6 and a row
  with a NaN stay as they are; its input is not changed;
- the confirmation scorer (benchmark/confirm/score.py, through run_of and read_shares): a zero row among the scored
  cells is not covered and takes the floor's shares (the skill of the same shares with the row NaN, or with the floor's
  row in its place; the coverage one cell less); the rows with one positive value and summing to 6 are scored as
  returned; the stored file is unchanged; a run whose every scored cell is a zero row is "no estimate for any scored
  cell" in the rows of a table (no score) and in shares_at (rule 2); whether a remedy follows is asked of the rows as
  stored (the coordinating session, 2026-11-28): a Palantir default with a terminal state for every end and zero rows
  on the scored cells is "no estimate for any scored cell" and its fallback is not used, while a default with an end
  missing as stored gives way to its fallback, which is read under the rule;
- the simulated triplets' scorer (benchmark/stagec/score_triplet.py, through score_perturbed's entrant_run with
  zero_rows_none): whether the default stopped is asked of its rows as stored, and the run so chosen is read under the
  rule; stage B's and C's own reading (zero_rows_none False) takes the rows as stored;
- the frozen reading (no_estimate_zero_rows' flag frozen, for the deviations table at stage E): off by default, the
  rows as stored with it, through read_shares and run_of too;
- the source: score.py's read_shares and score_triplet.py's reading go through the function.
Usage  env/matrix/bin/python -I -W ignore benchmark/tests/test_deviation7.py
"""
import os
import sys
import tempfile

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(ROOT, 'benchmark', 'confirm'))
sys.path.insert(0, os.path.join(ROOT, 'benchmark', 'stageb'))
import test_confirm_score as TC  # noqa: E402
import score as SC  # noqa: E402
import score_dryrun as SD  # noqa: E402
import score_perturbed as SPB  # noqa: E402


def test_function():
    P = np.array([[0.0, 0.0, 0.0], [-0.0, 0.0, 0.0], [0.0, 0.3, 0.0], [6.0, 0.0, 0.0], [np.nan, 0.0, 0.0],
                  [0.2, 0.3, 0.5]])
    before = P.copy()
    Q = SD.no_estimate_zero_rows(P)
    assert np.array_equal(P, before, equal_nan=True)                       # the input is not changed
    assert np.isnan(Q[:2]).all()                                           # zero rows: no estimate
    assert np.array_equal(Q[2:], P[2:], equal_nan=True)                    # every other row as returned
    assert SD.no_estimate_zero_rows(None) is None
    assert SD.no_estimate_zero_rows(np.zeros((0, 3))).shape == (0, 3)
    F = SD.no_estimate_zero_rows(P, frozen=True)                         # the frozen code's reading: as stored
    assert np.array_equal(F, P, equal_nan=True) and F is not P
    import inspect
    assert inspect.signature(SD.no_estimate_zero_rows).parameters['frozen'].default is False   # the rule by default


def toy(tmp):
    t = TC.toy_truth()
    n_rows = len(t['rows'])
    inputs, runs = os.path.join(tmp, 'inputs'), os.path.join(tmp, 'runs')
    TC.toy_inputs(inputs, n_rows, {'E1': 50, 'E2': 30, 'E3': 20})
    snap = SC.Snapshot(inputs)
    floor = snap.floor(t['ends'])
    acc = SC.Accuracy(t, snap, np.tile(floor, (n_rows, 1)))
    full = np.tile(floor, (snap.n, 1))                                     # every cell of the input
    full[:n_rows] = t['counts'] / t['n'][:, None]                           # the scored cells: their truth
    return t, inputs, runs, snap, floor, acc, full


def test_confirmation_scorer():
    with tempfile.TemporaryDirectory() as tmp:
        t, inputs, runs, snap, floor, acc, full = toy(tmp)
        ends, n_rows = t['ends'], len(t['rows'])
        planted = full.copy()
        planted[3] = 0.0                                                   # a zero row among the scored cells
        planted[5] = [0.0, 0.4, 0.0]                                       # one positive value
        planted[7] = [6.0, 0.0, 0.0]                                       # a row summing to 6
        TC.write_run(runs, 'tool', 'finished', planted, fates=ends)
        stored = os.path.join(runs, 'tool', 'shares.npz')
        before = open(stored, 'rb').read()
        P, v = SC.run_of(runs, 'tool', ends, snap.n)
        assert v == 'finished'
        assert np.isnan(P[3]).all()
        assert np.array_equal(np.delete(P, 3, 0), np.delete(planted, 3, 0))  # rows 5 and 7 among them, as returned
        assert open(stored, 'rb').read() == before                         # the stored file is not touched
        Pf, vf = SC.run_of(runs, 'tool', ends, snap.n, frozen=True)        # the frozen reading, on request only
        assert vf == v and np.array_equal(Pf, planted)
        assert np.array_equal(SC.read_shares(os.path.join(runs, 'tool'), ends, snap.n)[0], P, equal_nan=True)
        r = acc.score(P[acc.r])
        with_nan = planted.copy()
        with_nan[3] = np.nan
        r_nan = acc.score(with_nan[acc.r])
        assert r['coverage'] == r_nan['coverage'] == (n_rows - 1) / n_rows
        assert r['skill'] == r_nan['skill'] and r['skill_ci95'] == r_nan['skill_ci95']
        with_floor = planted.copy()
        with_floor[3] = floor                                              # the floor's shares in its place
        r_floor = acc.score(with_floor[acc.r])
        assert abs(r['skill'] - r_floor['skill']) < 1e-12 and r_floor['coverage'] == 1.0
        # as stored, the zero row would have been scored as a forecast of zeros
        as_stored = acc.score(planted[acc.r])
        assert as_stored['coverage'] == 1.0 and abs(as_stored['skill'] - r['skill']) > 1e-6
        # a run whose every scored cell is a zero row: no estimate for any scored cell (rule 2, section 5.4)
        zeros = full.copy()
        zeros[:n_rows] = 0.0
        TC.write_run(runs, 'zeros', 'finished', zeros, fates=ends)
        P, v = SC.run_of(runs, 'zeros', ends, snap.n)
        assert acc.score(P[acc.r]) is None
        res = SC.rows_with_verdict(acc, runs, inputs, ['zeros', 'tool'])
        assert res['zeros']['verdict'] == 'finished; no estimate for any scored cell' and 'skill' not in res['zeros']
        assert res['tool']['coverage'] == (n_rows - 1) / n_rows
        out = SC.shares_at(inputs, runs, 'zeros', t['rows'], ends)
        assert out['P'] is None and out['verdicts']['zeros'] == 'finished; no estimate for any scored cell'
        # whether a remedy follows is asked of the rows as stored: Palantir's default with every row zero has a
        # terminal state for every end (each column finite as stored), so no fallback follows (rule 3 does not apply)
        # and, under the rule, it gives no estimate for any scored cell; its fallback, made, is not used
        TC.write_run(runs, 'palantir', 'finished', np.zeros_like(full), fates=ends)
        TC.write_run(runs, 'palantir_fallback', 'finished', full, fates=ends)
        out = SC.shares_at(inputs, runs, 'palantir', t['rows'], ends)
        assert out['P'] is None and out['run'] is None and not out['remedy']['stands'], out
        assert out['verdicts']['palantir'] == 'finished; no estimate for any scored cell'
        assert out['verdicts']['palantir_fallback'].startswith('finished; made and not used'), out['verdicts']
        # a default with an end missing as stored (no terminal state there) gives way to its fallback, read under the
        # rule (its zero rows no estimate)
        missing_end = full.copy()
        missing_end[:, 2] = np.nan
        TC.write_run(runs, 'palantir_native', 'finished', missing_end, fates=ends)
        fb = full.copy()
        fb[4] = 0.0
        TC.write_run(runs, 'palantir_native_fallback', 'finished', fb, fates=ends)
        out = SC.shares_at(inputs, runs, 'palantir_native', t['rows'], ends)
        assert out['run'] == 'palantir_native_fallback' and out['remedy']['stands']
        assert out['remedy']['why'].endswith('(rule 3)') and np.isnan(out['P'][4]).all()
        assert np.array_equal(np.delete(out['P'], 4, 0), np.delete(full[:n_rows], 4, 0))
        # beside an "as returned" entrant's row (request (g)): its stored zero rows among the scored cells and the
        # range of its other rows' sums; none beside a tool whose runner divides by the sum
        TC.write_run(runs, 'stemnet', 'finished', planted, fates=ends)
        res = SC.rows_with_verdict(acc, runs, inputs, ['stemnet', 'palantir', 'palantir_fallback', 'tool'])
        y_sums = (full[:n_rows]).sum(1)
        s = np.delete(planted[:n_rows], 3, 0).sum(1)
        assert res['stemnet']['stored_zero_rows_scored'] == 1
        assert res['stemnet']['stored_other_rows_sum_range'] == [float(s.min()), float(s.max())] and s.max() == 6.0
        assert res['palantir']['verdict'] == 'finished; no estimate for any scored cell'
        assert res['palantir']['stored_zero_rows_scored'] == n_rows and res['palantir']['stored_other_rows_sum_range'] \
            is None
        assert res['palantir_fallback']['stored_zero_rows_scored'] == 0
        assert res['palantir_fallback']['stored_other_rows_sum_range'] == [float(y_sums.min()), float(y_sums.max())]
        assert 'stored_zero_rows_scored' not in res['tool']                # 'tool' is no entrant as returned


def test_triplets_reading():
    with tempfile.TemporaryDirectory() as tmp:
        ends, n = ['E1', 'E2'], 6
        P = np.array([[0, 0], [0, 0], [0.5, 0.5], [0.5, 0.5], [0.2, 0.8], [0.9, 0.1]], float)
        Q = np.tile([0.3, 0.7], (n, 1))
        TC.write_run(tmp, 'palantir', 'finished', P, fates=ends)
        TC.write_run(tmp, 'palantir_fallback', 'finished', Q, fates=ends)
        # every scored row zero: estimates as stored, so the default is not stopped; read under the rule, none left
        name, R, _ = SPB.entrant_run(tmp, 'palantir', ends, n, np.array([0, 1]), zero_rows_none=True)
        assert name == 'palantir' and np.isnan(R[:2]).all() and np.array_equal(R[2:], P[2:])
        name, R, _ = SPB.entrant_run(tmp, 'palantir', ends, n, np.array([0, 1]))
        assert name == 'palantir' and np.array_equal(R, P)                # stage B's and C's reading: as stored
        # a default with no estimate for the scored rows as stored (NaN) is stopped: its remedy, under the rule
        P2 = P.copy()
        P2[[0, 1]] = np.nan
        TC.write_run(tmp, 'cellrank', 'finished', P2, fates=ends)
        Q2 = Q.copy()
        Q2[5] = 0.0
        TC.write_run(tmp, 'cellrank_remedy_direct', 'finished', Q2, fates=ends)
        name, R, _ = SPB.entrant_run(tmp, 'cellrank', ends, n, np.array([0, 1]), zero_rows_none=True)
        assert name == 'cellrank_remedy_direct' and np.isnan(R[5]).all() and np.array_equal(R[:5], Q2[:5])
        name, R, _ = SPB.entrant_run(tmp, 'palantir', ends, n, np.array([0, 2]), zero_rows_none=True)
        assert name == 'palantir' and np.isnan(R[:2]).all() and np.array_equal(R[2:], P[2:])
        R, _ = SPB.read_run(tmp, 'palantir', ends, n, zero_rows_none=True)
        assert np.isnan(R[:2]).all() and np.array_equal(R[2:], P[2:])
        R, _ = SPB.read_run(tmp, 'palantir', ends, n)
        assert np.array_equal(R, P)


def test_readers_go_through_the_function():
    score_src = open(os.path.join(ROOT, 'benchmark', 'confirm', 'score.py')).read()
    body = score_src[score_src.index('def read_shares('):score_src.index('def _read_shares_as_stored(')]
    assert 'return SD.no_estimate_zero_rows(P, frozen), missing' in body
    # the rows as stored are read by read_shares (then the rule) and, for the counts beside a row only, by
    # stored_rows_note and near_singular_note; by nothing else
    assert score_src.count('_read_shares_as_stored(') == 4
    note = score_src[score_src.index('def stored_rows_note('):score_src.index('def rows_with_verdict(')]
    assert note.count('_read_shares_as_stored(') == 1 and 'score(' not in note
    ns = score_src[score_src.index('def near_singular_note('):score_src.index('def stored_rows_note(')]
    assert ns.count('_read_shares_as_stored(') == 1 and 'score(' not in ns
    tri = open(os.path.join(ROOT, 'benchmark', 'stagec', 'score_triplet.py')).read()
    # correction C14 (ruling R5): the triplets' scorer reads each member through score.shares_at (read_shares)
    assert 'SC.shares_at(self.folder, base, tool,' in tri
    assert tri.count('entrant_run(') == 0 and tri.count('read_run(') == 0


# The drivers' readings of shares to decide a run. Rule 1's and rule 3's (remedy_real, remedy_needed, remedy_input)
# read the rows as stored, whether a remedy follows being asked of them (the coordinating session, 2026-11-28); rule
# 2's estimate at L (real_plan.estimates) reads under the rule: deviation 7's driver part
AS_STORED = {('remedy_real.py', 'read_run'), ('remedy_needed.py', 'read_run'), ('remedy_input.py', 'read_run')}
UNDER_THE_RULE = {('real_plan.py', 'read_run')}       # the triplets' scorer: score.shares_at (correction C14)


def test_no_other_reader_of_stored_shares():
    """Stage D's code (benchmark/confirm, benchmark/staged and the triplets' scorer) names a shares file in score.py
    only, which reads one through _read_shares_as_stored alone (the rule then applied by read_shares); every other
    reading of stored shares there goes through score_perturbed's read_run or entrant_run: the triplets' scorer with
    zero_rows_none=True and rule 2's estimate at L (UNDER_THE_RULE), rule 1's and rule 3's readings as stored
    (AS_STORED). A reader written later (the grid's table,
    the mixing index, the cytokine slope, the comparison at 49,116 cells) fails this test unless it reads so."""
    import glob
    import re
    files = (sorted(glob.glob(os.path.join(ROOT, 'benchmark', 'confirm', '*.py'))) +
             sorted(glob.glob(os.path.join(ROOT, 'benchmark', 'staged', '*.py'))) +
             sorted(glob.glob(os.path.join(ROOT, 'benchmark', 'staged', '*.sh'))) +
             [os.path.join(ROOT, 'benchmark', 'stagec', 'score_triplet.py')])
    named = [os.path.basename(f) for f in files if re.search(r'shares\.(npz|csv)', open(f).read())]
    assert named == ['score.py'], named
    src = open(os.path.join(ROOT, 'benchmark', 'confirm', 'score.py')).read()
    stored = src[src.index('def _read_shares_as_stored('):src.index('def run_of(')]
    assert src.count('SD.read_shares(') == stored.count('SD.read_shares(') == 1
    assert src.count('np.load(') == stored.count('np.load(') + src.count("np.load(os.path.join(self.folder")
    seen = set()
    for f in files:
        for m in re.finditer(r'\b(read_run|entrant_run)\(((?:[^()]|\([^()]*\))*)\)', open(f).read()):
            fn, args = m.group(1), m.group(2)
            if 'def ' in open(f).read()[max(0, m.start() - 4):m.start()]:
                continue
            key = (os.path.basename(f), fn)
            seen.add(key)
            if key in UNDER_THE_RULE:
                assert 'zero_rows_none=True' in args, (key, args)
            else:
                assert key in AS_STORED and 'zero_rows_none' not in args, (key, args)
    assert AS_STORED | UNDER_THE_RULE == seen, seen


def test_the_drivers_part():
    """Rule 2's estimate at L (real_plan.estimates) reads under the rule, through the scorer's own function: false for a
    run whose every scored cell is a zero row, true where one scored row is not; rule 3 (remedy_real.rule1) is asked of
    the rows as stored: no fallback after a Palantir default with a terminal state for every end and zero rows on the
    scored cells, a fallback after one with an end missing."""
    import inspect
    import types
    sys.path.insert(0, os.path.join(ROOT, 'benchmark', 'staged'))
    import real_plan as RP
    import remedy_real as RR
    assert RP.read_run is SPB.read_run and SPB.no_estimate_zero_rows is SD.no_estimate_zero_rows   # not a second copy
    assert 'zero_rows_none=True' in inspect.getsource(RP.estimates)
    with tempfile.TemporaryDirectory() as tmp:
        ends, n, scored = ['A', 'B'], 8, np.array([2, 5])
        inp = types.SimpleNamespace(ends=ends, n=n, rows=scored)
        P = np.tile([0.4, 0.6], (n, 1))
        P[scored] = 0.0
        TC.write_run(tmp, 'palantir', 'finished', P, fates=ends)
        assert not RP.estimates(inp, tmp, 'palantir')               # every scored cell a zero row: no estimate
        assert RR.rule1(tmp, 'palantir', ends, n)[0] is False        # every end estimated as stored: no rule 3
        P[5] = [0.1, 0.9]
        TC.write_run(tmp, 'palantir', 'finished', P, fates=ends)
        assert RP.estimates(inp, tmp, 'palantir')
        TC.write_run(tmp, 'palantir', 'finished', np.zeros((n, 2)), fates=ends)
        assert RR.rule1(tmp, 'palantir', ends, n)[0] is False        # all zero: every end has a value as stored
        Q = np.tile([0.4, 0.6], (n, 1))
        Q[:, 1] = np.nan                                              # an end missing as stored: rule 3
        TC.write_run(tmp, 'palantir', 'finished', Q, fates=ends)
        need, why = RR.rule1(tmp, 'palantir', ends, n)
        assert need is True and why.endswith('(rule 3)'), why


if __name__ == '__main__':
    for t in (test_function, test_confirmation_scorer, test_triplets_reading, test_readers_go_through_the_function,
              test_no_other_reader_of_stored_shares, test_the_drivers_part):
        t()
        print('ok ', t.__name__, flush=True)
