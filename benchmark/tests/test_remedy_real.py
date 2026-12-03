"""Rule 1 on a real dataset (benchmark/staged/remedy_real.py; correction C8), on synthetic run folders:
- the remedied run is made only where the default was stopped by the tool's own check with the message that names the
  remedy (CellRank: "value(s) are negative", "value(s) do not sum to 1"; Palantir: "No cells provided for run_palantir
  terminal_states"), or where Palantir's default finished without an estimate for an end in any cell (rule 3), and only
  once;
- never after a cap, the time limit, a run recorded as not run, any other error (another message, or none), a run not
  started or no record; a default that finished otherwise is its own result (CellRank's without an estimate for any
  scored cell among them: before C8 its remedy was made);
- on every case the decision is the confirmation scorer's (benchmark/confirm/score.py: REMEDY_MESSAGES and
  remedy_stands, on its own reader run_of), the message read in the run's final exception only (a phrase printed
  elsewhere in the log, chained exceptions, no traceback; Palantir's message whole);
- under a setting of the grid, the method's own seed and the native arm's names; with read=False (the plan before every
  default at L has its verdict, deviation 4) no shares are read;
- the discovery snapshots' scored cells (correction C6), as the plan and the pre-flight read them.

Usage  env/matrix/bin/python -I benchmark/tests/test_remedy_real.py
       env/matrix/bin/python -I -m pytest -q benchmark/tests/test_remedy_real.py
"""
import json
import os
import sys
import tempfile

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
MAIN = '/home/zeyufu/Desktop/labs/active/scrl2-paper'
sys.path.insert(0, os.path.join(ROOT, 'benchmark', 'staged'))
import remedy_real as R  # noqa: E402

ENDS = ['A', 'B/C']
N = 6
SCORED = [1, 4]
NEGATIVE = ("ValueError: `3` value(s) are negative. Try decreasing the tolerance as `tol=...`, specifying a "
            "preconditioner as `preconditioner=...` or use a direct solver as `solver='direct'`")
NOT_ONE = "ValueError: `2` value(s) do not sum to 1 (rtol=0.001). Try ... or use a direct solver as `solver='direct'`"
NO_TERMINAL = 'ValueError: No cells provided for run_palantir terminal_states'
ARPACK = 'scipy.sparse.linalg.ArpackError: ARPACK error -9999: Could not build an Arnoldi factorization.'
SINGULAR = 'numpy.linalg.LinAlgError: Matrix is singular.'
TIMEOUT = 'exceeded 30 minutes'
CAPPED = 'killed by the memory limit (journal: OOM at the cap)'
BUSY = 'not started: machine busy (30 GiB available, below the cap plus 8 GiB)'
RULE2 = 'not run: rule 2 (deviation 4: its run at the defaults on the snapshot at L did not finish)'


def inputs(tmp, scored=True, dataset='C3'):
    d = os.path.join(tmp, 'inputs')
    os.makedirs(d, exist_ok=True)
    obs = pd.DataFrame(dict(cell=np.arange(N), full_cell=np.arange(N)))
    if scored:
        obs['scored'] = np.isin(np.arange(N), SCORED)
    obs.to_csv(os.path.join(d, 'obs.csv'), index=False)
    with open(os.path.join(d, 'manifest.json'), 'w') as fh:
        json.dump(dict(dataset=dataset, ends=ENDS, cells=N), fh)
    return d


def shares(kind):
    """'all': every cell, every end; 'scored': one scored cell only; 'other': one cell that is not scored only (every
    end has an estimate, no scored cell has one); 'end': no estimate for the end B/C in any cell (Palantir without a
    terminal cell there); 'none': no estimate at all."""
    P = np.full((N, len(ENDS)), np.nan)
    if kind == 'all':
        P[:] = [0.4, 0.6]
    elif kind == 'scored':
        P[SCORED[0]] = [0.4, 0.6]
    elif kind == 'other':
        P[0] = [0.4, 0.6]
    elif kind == 'end':
        P[:, 0] = 1.0
    elif kind == 'zero':                        # every row zero for every end (deviation 7: no estimate, as stored
        P[:] = 0.0                              # a terminal state for every end)
    elif kind == 'zero_scored':                 # the scored cells' rows zero, every other row an estimate
        P[:] = [0.4, 0.6]
        P[SCORED] = 0.0
    return P


def run(runs, name, verdict, kind=None, log=None, raw=False):
    d = os.path.join(runs, name)
    os.makedirs(d, exist_ok=True)
    with open(os.path.join(d, 'run_status.json'), 'w') as fh:
        # the wrapper's fields as run_capped.sh writes them (alone, the cap): the scorer refuses a record without them
        # (H5, 2026-11-29); the drivers' rule1 reads the verdict alone
        json.dump(dict(tool=name, verdict=verdict, started='2000-01-01 00:00:00', alone=1, scheduling_cap_gib=32), fh)
    if kind is not None:
        np.savez(os.path.join(d, 'shares.npz'), shares=shares(kind), fates=np.array(ENDS))
    if log is not None:                         # the log's last line, after a traceback; raw: the log as given
        with open(os.path.join(d, 'run.log'), 'w') as fh:
            fh.write(log if raw else 'INFO     Computing fate probabilities\nTraceback (most recent call last):\n'
                     '  File "run.py", line 69, in <module>\n    main()\n' + log + '\n')


# (default run, its verdict, its shares, its log's last line, whether the remedy is made, why (a part of it))
CASES = [
    ('cellrank', 'failed (exit 1)', None, NEGATIVE, True, 'stopped by its own check (value(s) are negative'),
    ('cellrank', 'failed (exit 1)', None, NOT_ONE, True, 'stopped by its own check (value(s) do not sum to 1'),
    ('cellrank', 'failed (exit 1)', None, ARPACK, False, 'not at the check that names the remedy'),
    ('cellrank', 'failed (exit 1)', None, SINGULAR, False, 'not at the check that names the remedy'),
    ('cellrank', 'failed (exit 1)', None, None, False, 'not at the check that names the remedy'),
    ('cellrank', TIMEOUT, None, None, False, 'exceeded 30 minutes (rule 2: did not finish'),
    ('cellrank', CAPPED, None, NEGATIVE, False, 'killed by the memory limit'),       # a message, but the cap's kill
    ('cellrank', 'finished', 'other', None, False, 'finished'),     # no estimate for a scored cell: C6 made the remedy
    ('cellrank', 'finished', 'none', None, False, 'finished'),
    ('cellrank', 'finished', 'all', None, False, 'finished'),
    ('cellrank', RULE2, None, None, False, 'not run: rule 2'),
    ('palantir', 'failed (exit 1)', None, NO_TERMINAL, True, 'stopped by its own check (ValueError: No cells provided'),
    ('palantir', 'failed (exit 1)', None, NEGATIVE, False, 'not at the check'),      # CellRank's message
    ('palantir', 'failed (exit 1)', None, None, False, 'not at the check'),
    ('palantir', 'finished', 'end', None, True, 'without an estimate for B/C (rule 3)'),
    ('palantir', 'finished', 'none', None, True, 'without an estimate for A, B/C (rule 3)'),
    ('palantir', 'finished', 'other', None, False, 'an estimate for every end'),     # C6 made the remedy
    ('palantir', 'finished', 'scored', None, False, 'an estimate for every end'),
    ('palantir', 'finished', 'zero', None, False, 'an estimate for every end'),        # deviation 7: asked as stored
    ('palantir', 'finished', 'zero_scored', None, False, 'an estimate for every end'),
    ('cellrank', 'finished', 'zero', None, False, 'finished'),
    ('palantir', 'finished', None, None, False, 'finished without shares'),
    ('palantir', TIMEOUT, None, NO_TERMINAL, False, 'exceeded 30 minutes'),
    ('palantir', CAPPED, None, None, False, 'killed by the memory limit'),
]
REMEDY = {'cellrank': 'cellrank_remedy_direct', 'palantir': 'palantir_fallback'}


def tb(exc, before=''):
    return (before + 'Traceback (most recent call last):\n  File "run.py", line 69, in <module>\n    main()\n'
            + exc + '\n')


WARNED = 'WARNING  ' + NEGATIVE[len('ValueError: '):] + '\n'
CHAIN = '\nDuring handling of the above exception, another exception occurred:\n\n'
# the run's final exception, not the phrase anywhere in its log (the coordinating session's second reading): raw logs
RAW = [
    ('cellrank', tb('MemoryError: Unable to allocate 3.2 GiB', before=WARNED), False, 'not at the check'),
    ('cellrank', tb('KeyError: 0', before=tb(NEGATIVE) + 'retried\n'), False, 'not at the check'),
    ('cellrank', tb(NEGATIVE) + CHAIN + tb('KeyError: 0'), False, 'not at the check'),
    ('cellrank', tb('KeyError: 0') + CHAIN + tb(NEGATIVE), True, 'stopped by its own check'),
    ('cellrank', WARNED + 'Killed\n', False, 'not at the check'),
    ('palantir', tb('ValueError: No cells provided for run_palantir early_cell'), False, 'not at the check'),
    ('palantir', tb(NO_TERMINAL + ' (and more)'), False, 'not at the check'),
    ('palantir', tb('ValueError: x', before=NO_TERMINAL + '\n'), False, 'not at the check'),
    ('palantir', tb(NO_TERMINAL, before='UserWarning: No valid component found: Goblet\n'), True,
     'stopped by its own check'),
]


def one(tool, verdict, kind, log, remedy=None, remedy_verdict=None, name=None):
    """(decide's answer, rule1's, the scorer's remedy_stands or None where the scorer is not asked) on one tree."""
    with tempfile.TemporaryDirectory() as tmp:
        inp = inputs(tmp)
        runs = os.path.join(tmp, 'runs')
        os.makedirs(runs)
        if verdict is not None:
            run(runs, tool, verdict, kind, log)
        if remedy_verdict is not None:
            run(runs, remedy, remedy_verdict, 'all' if remedy_verdict == 'finished' else None)
        need, why = R.decide(inp, runs, remedy or REMEDY[tool])
        got = R.rule1(runs, tool, ENDS, N) if verdict is not None else None
        stands = None
        if verdict is not None and not verdict.startswith('not started') and name is None:
            sys.path.insert(0, os.path.join(ROOT, 'benchmark', 'confirm'))
            import score as SC
            P, v = SC.run_of(runs, tool, ENDS, N, frozen=True)     # rules 1 and 3 are asked of the rows as stored
            stands = SC.remedy_stands(runs, tool, P, v, ENDS)
        return (need, why), got, stands


def test_rule1_by_message():
    for tool, verdict, kind, log, want, part in CASES:
        (need, why), got, stands = one(tool, verdict, kind, log)
        case = (tool, verdict, kind, (log or '')[:30])
        assert need is want and part in why, (case, need, why)
        assert got[0] is want and part in got[1], (case, got)
        assert stands[0] is want, (case, 'the scorer', stands)     # the same condition as the confirmation scorer's


def test_final_exception():
    """The run's final exception, by remedy_real's reader and the scorer's, on raw logs: the same decision either
    way."""
    sys.path.insert(0, os.path.join(ROOT, 'benchmark', 'confirm'))
    import score as SC
    for tool, log, want, part in RAW:
        assert R.final_exception(log) == SC.final_exception(log), log
        with tempfile.TemporaryDirectory() as tmp:
            inp, runs = inputs(tmp), os.path.join(tmp, 'runs')
            run(runs, tool, 'failed (exit 1)', log=log, raw=True)
            need, why = R.decide(inp, runs, REMEDY[tool])
            assert need is want and part in why, (tool, log, why)
            P, v = SC.run_of(runs, tool, ENDS, N)
            assert SC.remedy_stands(runs, tool, P, v, ENDS)[0] is want, (tool, log)


def test_the_scorers_messages():
    sys.path.insert(0, os.path.join(ROOT, 'benchmark', 'confirm'))
    import score as SC
    assert R.REMEDY_MESSAGES == SC.REMEDY_MESSAGES and R.WHOLE_MESSAGE == SC.WHOLE_MESSAGE
    assert R.EXCEPTION.pattern == SC.EXCEPTION.pattern
    for name in ('cellrank', 'palantir', 'cellrank_native', 'palantir_native_seed3', 'cellrank_remedy_direct_seed1',
                 'palantir_native_fallback', 'scrl', 'stemnet_seed2'):
        assert R.entrant_of(name) == SC.tool_of(name), name
    assert R.entrant_of('cellrank_CR-3_seed2') == 'cellrank' and R.entrant_of('palantir_fallback_PAL-2') == 'palantir'


def test_once_and_the_records():
    need, why = one('palantir', 'finished', 'end', None, 'palantir_fallback', 'finished')[0]
    assert not need and 'has been made (finished)' in why, why
    need, why = one('cellrank', 'failed (exit 1)', None, NEGATIVE, 'cellrank_remedy_direct', 'failed (exit 1)')[0]
    assert not need and 'has been made (failed (exit 1))' in why, why
    need, why = one('palantir', 'finished', 'end', None, 'palantir_fallback', BUSY)[0]
    assert need, why                                  # a remedy not started is made on a later try
    need, why = one('palantir', BUSY, None, None)[0]
    assert not need and 'was not started' in why, why
    need, why = one('cellrank', None, None, None)[0]
    assert not need and 'has no record' in why, why
    try:
        with tempfile.TemporaryDirectory() as tmp:
            R.decide(inputs(tmp), os.path.join(tmp, 'runs'), 'stemnet')
    except SystemExit as e:
        assert 'not a remedied run' in str(e)
    else:
        raise AssertionError('a tool without a remedy must stop the decision')
    try:
        with tempfile.TemporaryDirectory() as tmp:
            R.scored_rows(inputs(tmp, scored=False))
    except SystemExit as e:
        assert 'not a discovery dataset' in str(e)
    else:
        raise AssertionError('inputs without scored cells, not a discovery dataset\'s, must stop the reader')


def test_names():
    """Under a setting of the grid, the method's own seed and the native arm: the default run of the same name."""
    for default, remedy, verdict, kind, log, want in (
            ('cellrank_CR-3', 'cellrank_remedy_direct_CR-3', 'failed (exit 1)', None, NEGATIVE, True),
            ('cellrank_CR-3', 'cellrank_remedy_direct_CR-3', TIMEOUT, None, None, False),
            ('palantir_PAL-2_seed1', 'palantir_fallback_PAL-2_seed1', 'finished', 'end', None, True),
            ('palantir_seed2', 'palantir_fallback_seed2', 'finished', 'end', None, True),
            ('palantir_seed2', 'palantir_fallback_seed2', 'finished', 'all', None, False),
            ('cellrank_native', 'cellrank_native_remedy_direct', 'failed (exit 1)', None, NOT_ONE, True),
            ('cellrank_native', 'cellrank_native_remedy_direct', CAPPED, None, None, False),
            ('palantir_native', 'palantir_native_fallback', 'failed (exit 1)', None, NO_TERMINAL, True)):
        (need, why), got, _ = one(default, verdict, kind, log, remedy, name=default)
        assert need is want and got[0] is want, (default, verdict, need, why)
        assert why.split('the default run of ', 1)[1].split()[0].rstrip(':') == default, why
    # the remedy is decided against its own default only: another seed's or setting's record is not read
    with tempfile.TemporaryDirectory() as tmp:
        inp, runs = inputs(tmp), os.path.join(tmp, 'runs')
        run(runs, 'cellrank', 'failed (exit 1)', log=NEGATIVE)
        need, why = R.decide(inp, runs, 'cellrank_remedy_direct_CR-2')
        assert not need and 'cellrank_CR-2 has no record' in why, why


def test_read_false():
    """The plan before every default at L has its verdict (deviation 4): the verdict and the log's message, no
    shares."""
    with tempfile.TemporaryDirectory() as tmp:
        runs = os.path.join(tmp, 'runs')
        run(runs, 'palantir', 'finished', 'end')
        run(runs, 'cellrank', 'failed (exit 1)', log=NEGATIVE)
        run(runs, 'cellrank_seed1', TIMEOUT)
        read, real = [], R.read_run
        R.read_run = lambda *a, **kw: read.append(a) or real(*a, **kw)
        try:
            assert R.rule1(runs, 'palantir', read=False)[0] is None
            assert R.rule1(runs, 'cellrank', read=False)[0] is True
            assert R.rule1(runs, 'cellrank_seed1', read=False)[0] is False
            assert not read
            assert R.rule1(runs, 'palantir', ENDS, N)[0] is True and len(read) == 1
        finally:
            R.read_run = real


def test_discovery_snapshots():
    """Correction C6: the snapshots at L of the culture and CellTag (no scored column): their scored cells are the
    discovery truth's at the primary minimum, found by full_cell, as score_limit.py places them (the plan's reader and
    the pre-flight's); the decision reads no scored cell (correction C8) and is made on either."""
    import truth as T                                       # the module remedy_real reads (through score_perturbed)
    T.ROOT = MAIN                                           # the data are the checkout's (a worktree has none)
    for ds in ('larry', 'celltag'):
        inp = os.path.join(MAIN, 'results', 'benchmark', 'stageb', 'perturbed', ds, 'limit_12000_0@pca')
        obs = pd.read_csv(os.path.join(inp, 'obs.csv'))
        rows = R.scored_rows(inp)
        pos = np.full(int(obs['full_cell'].max()) + 1, -1)
        pos[obs['full_cell'].to_numpy()] = np.arange(len(obs))
        want = np.sort(pos[T.load(ds, T.PRIMARY_MIN_LATER)['rows']])
        assert (want >= 0).all() and np.array_equal(rows, want), ds
        with open(os.path.join(inp, 'manifest.json')) as fh:
            man = json.load(fh)
        with tempfile.TemporaryDirectory() as tmp:
            runs = os.path.join(tmp, 'runs')
            P = np.full((len(obs), len(man['ends'])), 1.0 / len(man['ends']))
            P[:, 0] = np.nan                                    # an end without a terminal cell
            d = os.path.join(runs, 'palantir')
            os.makedirs(d)
            with open(os.path.join(d, 'run_status.json'), 'w') as fh:
                json.dump(dict(tool='palantir', verdict='finished', started='2000-01-01 00:00:00'), fh)
            np.savez(os.path.join(d, 'shares.npz'), shares=P, fates=np.array(man['ends']))
            need, why = R.decide(inp, runs, 'palantir_fallback')
            assert need and f'without an estimate for {man["ends"][0]} (rule 3)' in why, (ds, why)
            P[:, 0] = 1.0 / len(man['ends'])
            np.savez(os.path.join(d, 'shares.npz'), shares=P, fates=np.array(man['ends']))
            need, why = R.decide(inp, runs, 'palantir_fallback')
            assert not need and 'an estimate for every end' in why, (ds, why)


if __name__ == '__main__':
    for t in (test_rule1_by_message, test_final_exception, test_the_scorers_messages, test_once_and_the_records,
              test_names, test_read_false,
              test_discovery_snapshots):
        t()
        print('ok ', t.__name__, flush=True)
