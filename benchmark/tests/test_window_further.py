"""The window's further part's run list (benchmark/staged/window_further.py), on planted further lists and records in a
folder of its own, and the window's acceptance of the part (benchmark/stagec/window.sh):
- a run over its time limit while sharing (verdict 'exceeded ...', alone 0) is a row under the cap it ran at, its hours
  the full 30 minutes; a run that needs the 32 GiB cap is a row at 32 GiB, its hours the size model's time, or the full
  30 minutes where the model or one of its records comes to the limit;
- "already made" is run_real.sh's own rule in a window, checked against run_real.sh itself (BENCH_WINDOW=1,
  BENCH_DRY_RUN=1) on every kind of record; such a row has no hours, is not written and does not block, so that a
  second night's list is written from the same lists: two rows, the first made alone, give a list of the second alone;
- the fifth source: B6/cellrank_native_remedy_direct (correction C10), with the timed part's cap and command, its hours
  its set-aside record's time; already made once its record is a result; its absence from the timed part's list blocks;
- the lists are read in the stages' order (tier 1, tier 2, the grid, the media), each line once; a record that is none
  of the kinds, or a stage's list missing, keeps the run list from being written;
- --max-hours takes the rows to make in order up to the bound;
- the run list is the window's format (run_id, cap_gib, command), the command run_real.sh's;
- window.sh accepts the part 'further' (it stops at the missing run list, before anything) and refuses an unknown one.
Usage  env/matrix/bin/python -I benchmark/tests/test_window_further.py
"""
import contextlib
import io
import json
import os
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'benchmark', 'staged'))
import window_further as WF  # noqa: E402

STAGED = os.path.join('results', 'benchmark', 'staged')
OVER = dict(verdict='exceeded 30 minutes', elapsed='30:00.03', alone=0, scheduling_cap_gib=4)
BIG = dict(verdict=WF.FURTHER + ' (refused outside a window)')
INP = 'results/benchmark/confirm/inputs/C5_12000'
B6_IN = 'results/benchmark/confirm/inputs/B6_12000'
B6_RUNS = f'{STAGED}/timed/B6'
B6_CMD = f'bash benchmark/staged/run_real.sh B6 {B6_IN} {B6_RUNS} cellrank_native_remedy_direct'


def put(path, obj):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, 'w') as fh:
        if isinstance(obj, str):
            fh.write(obj)
        else:
            json.dump(obj, fh)


def plant(root, lists, records, cells=12000):
    """lists: {stage: [(ds, folder, runs, tool)]}; records: {(runs, tool): [record, earlier attempt, ...]}."""
    for stage, path in WF.LISTS:
        if stage in lists:
            put(os.path.join(root, path), ''.join(' '.join(x) + '\n' for x in lists[stage]))
    for (runs, tool), recs in records.items():
        d = os.path.join(root, runs, tool)
        put(os.path.join(d, 'run_status.json'), recs[0])
        for k, r in enumerate(recs[1:]):
            put(os.path.join(d, f'run_status.attempt_2026112{k}-000000.json'), r)
    for stage in lists.values():
        for _, folder, _, _ in stage:
            put(os.path.join(root, folder, 'manifest.json'), dict(cells=cells))


def plant_timed(root, current=None, aside=dict(verdict='failed (exit 1)', elapsed='0:20.51', alone=1), listed=True):
    """The timed part's run list with B6's native CellRank remedy (or without it), its set-aside record, and its current
    record if one is given."""
    rows = ['run_id\tcap_gib\tcommand', f'B6/cellrank_native\t4\tbash benchmark/staged/run_real.sh B6 {B6_IN} {B6_RUNS} '
            'cellrank_native']
    if listed:
        rows.append(f'B6/cellrank_native_remedy_direct\t4\t{B6_CMD}')
    put(os.path.join(root, WF.TIMED), '\n'.join(rows) + '\n')
    if aside is not None:
        put(os.path.join(root, B6_RUNS, 'cellrank_native_remedy_direct_superseded_c10', 'run_status.json'), aside)
    if current is not None:
        put(os.path.join(root, B6_RUNS, 'cellrank_native_remedy_direct', 'run_status.json'), current)


def quiet(fn, *a):
    out = io.StringIO()
    with contextlib.redirect_stdout(out), contextlib.redirect_stderr(out):
        rc = fn(*a)
    return rc, out.getvalue()


def written(root):
    with open(os.path.join(root, WF.OUT)) as fh:
        body = [x.rstrip('\n') for x in fh if not x.startswith('#')]
    assert body[0] == 'run_id\tcap_gib\tcommand'
    return [x.split('\t') for x in body[1:]]


def test_the_two_kinds():
    with tempfile.TemporaryDirectory() as root:
        grid = f'{STAGED}/grid/C5'
        real = f'{STAGED}/real/C5/keep_0.9_1@pca'
        plant(root, {'tier1': [('C5', INP, real, 'cellrank')], 'tier2': [], 'media': [],
                     'grid': [('C5', INP, grid, 'slingshot_SL-2'), ('C5', INP, grid, 'palantir_fallback_PAL-2'),
                              ('C5', INP, grid, 'pba_PBA-A1')]},
              {(real, 'cellrank'): [OVER], (grid, 'slingshot_SL-2'): [dict(OVER, scheduling_cap_gib=8)],
               (grid, 'palantir_fallback_PAL-2'): [BIG],
               (grid, 'pba_PBA-A1'): [BIG, dict(verdict='stopped at the scheduling cap (12 GiB)', elapsed='31:00.00')]})
        plant_timed(root, current=dict(verdict='finished', alone=1))
        keep = WF.model_seconds
        WF.model_seconds = lambda tool, cells: (600.0, 'finishes')
        try:
            rs, missing = WF.rows(root)
        finally:
            WF.model_seconds = keep
        assert missing == []
        by = {r['run_id']: r for r in rs}
        assert list(by) == ['real/C5/keep_0.9_1@pca/cellrank', 'grid/C5/slingshot_SL-2', 'grid/C5/palantir_fallback_PAL-2',
                            'grid/C5/pba_PBA-A1', 'B6/cellrank_native_remedy_direct'], list(by)   # the sources' order
        r = by['real/C5/keep_0.9_1@pca/cellrank']
        assert (r['kind'], r['cap'], r['seconds']) == (WF.OVER, 4, 1800.0)
        assert r['command'] == f'bash benchmark/staged/run_real.sh C5 {INP} {real} cellrank'
        assert by['grid/C5/slingshot_SL-2']['cap'] == 8                     # the cap it ran at
        r = by['grid/C5/palantir_fallback_PAL-2']
        assert (r['kind'], r['cap'], r['seconds']) == (WF.NEEDS_32, 32, 600.0)  # the model's time
        r = by['grid/C5/pba_PBA-A1']
        assert (r['kind'], r['cap'], r['seconds']) == (WF.NEEDS_32, 32, 1800.0)  # a record came to the limit
        assert by['B6/cellrank_native_remedy_direct']['kind'] == WF.MADE       # made: no row


KINDS = [dict(verdict='finished', alone=1), dict(verdict='finished', alone=0), dict(verdict='failed (exit 1)', alone=0),
         dict(verdict='killed by the memory limit (32 GiB)', alone=1), dict(verdict='exceeded 30 minutes', alone=1),
         dict(verdict='exceeded 30 minutes', alone=0), dict(verdict='exceeded 30 minutes'),
         dict(verdict='stopped at the scheduling cap (8 GiB)', alone=0), dict(verdict=WF.FURTHER),
         dict(verdict='not started: GPU memory in use (5000 MiB)'), dict(verdict='finished (by hand)', alone=1)]


def test_made_in_window_is_run_real_s_rule():
    """made_in_window against run_real.sh's own "already made" branch in a window, record by record."""
    with tempfile.TemporaryDirectory() as root:
        inp = os.path.join(root, 'inputs')
        put(os.path.join(inp, 'manifest.json'), dict(cells=1000))
        put(os.path.join(inp, 'partition.csv'), 'cell,part\n')
        env = dict(os.environ, BENCH_WINDOW='1', BENCH_DRY_RUN='1')
        for k, rec in enumerate(KINDS):
            runs = os.path.join(root, f'runs{k}')
            put(os.path.join(runs, 'statot', 'run_status.json'), rec)
            p = subprocess.run(['bash', 'benchmark/staged/run_real.sh', 'X', inp, runs, 'statot'], cwd=ROOT, env=env,
                               capture_output=True, text=True, timeout=120)
            assert p.returncode == 0, (rec, p.stderr)
            assert ('already made' in p.stdout) == WF.made_in_window(rec), (rec, p.stdout)
        assert [WF.made_in_window(r) for r in KINDS] == [True, True, True, True, True, False, True, False, False, False,
                                                        False]


def test_a_second_night():
    """Two rows, the first made alone on an earlier night: the list of the second alone, the first printed as made."""
    with tempfile.TemporaryDirectory() as root:
        grid = f'{STAGED}/grid/C5'
        plant(root, {'tier1': [], 'tier2': [], 'media': [],
                     'grid': [('C5', INP, grid, 'slingshot_SL-2'), ('C5', INP, grid, 'slingshot_SL-3')]},
              {(grid, 'slingshot_SL-2'): [dict(verdict='exceeded 30 minutes', elapsed='30:00.01', alone=1), OVER],
               (grid, 'slingshot_SL-3'): [OVER]})
        plant_timed(root, current=dict(verdict='finished', alone=1))
        rc, out = quiet(WF.main, ['--root', root, '--write'])
        assert rc == 0, out
        assert [x[0] for x in written(root)] == ['grid/C5/slingshot_SL-3']
        assert 'grid/C5/slingshot_SL-2\t- GiB\t0.0 min\talready made' in out and 'not written' in out
        assert '1 rows to make, 0.50 h in all' in out and '2 rows already made' in out


def test_none_of_the_kinds_and_a_missing_list_keep_it_unwritten():
    with tempfile.TemporaryDirectory() as root:
        grid = f'{STAGED}/grid/C2'
        plant(root, {'tier1': [], 'tier2': [], 'media': [],
                     'grid': [('C2', INP, grid, 'stemnet_STEM-2'), ('C2', INP, grid, 'stemnet_STEM-3')]},
              {(grid, 'stemnet_STEM-2'): [OVER],
               (grid, 'stemnet_STEM-3'): [dict(verdict='stopped at the scheduling cap (8 GiB)', alone=0)]})
        plant_timed(root, current=dict(verdict='finished', alone=1))
        rc, out = quiet(WF.main, ['--root', root, '--write'])
        assert rc == 1 and 'not written' in out and 'none of the kinds' in out
        assert not os.path.exists(os.path.join(root, WF.OUT))
        os.remove(os.path.join(root, WF.LISTS[0][1]))                         # tier 1's list missing
        put(os.path.join(root, WF.LISTS[2][1]), f'C2 {INP} {grid} stemnet_STEM-2\n')
        rc, out = quiet(WF.main, ['--root', root, '--write'])
        assert rc == 1 and 'missing: results/benchmark/staged/real_further.txt' in out
        assert not os.path.exists(os.path.join(root, WF.OUT))
        rc, out = quiet(WF.main, ['--root', root])                             # printed, nothing written
        assert rc == 0 and '1 rows to make, 0.50 h in all' in out and not os.path.exists(os.path.join(root, WF.OUT))


def test_written_in_order_once_and_bounded():
    with tempfile.TemporaryDirectory() as root:
        grid = f'{STAGED}/grid/C5'
        line = ('C5', INP, grid, 'slingshot_SL-3')
        plant(root, {'tier1': [], 'tier2': [], 'media': [],
                     'grid': [('C5', INP, grid, 'slingshot_SL-2'), line, line, ('C5', INP, grid, 'slingshot_SL-5')]},
              {(grid, t): [OVER] for t in ('slingshot_SL-2', 'slingshot_SL-3', 'slingshot_SL-5')})
        plant_timed(root, current=dict(verdict='finished', alone=1))
        rc, out = quiet(WF.main, ['--root', root, '--write'])
        assert rc == 0, out
        rows = written(root)
        assert [x[0] for x in rows] == ['grid/C5/slingshot_SL-2', 'grid/C5/slingshot_SL-3',
                                        'grid/C5/slingshot_SL-5']            # each line once
        assert all(x[1] == '4' for x in rows)
        rc, out = quiet(WF.main, ['--root', root, '--write', '--max-hours', '1'])
        assert rc == 0 and 'within 1 h: 2 rows; 1 left for another night' in out
        assert len(written(root)) == 2


def test_the_ruled_row():
    """B6/cellrank_native_remedy_direct (C10): a row with the timed part's cap and command while its record is set
    aside; already made once its record is a result; its absence from the timed part's list blocks."""
    with tempfile.TemporaryDirectory() as root:
        grid = f'{STAGED}/grid/C5'
        plant(root, {'tier1': [], 'tier2': [], 'media': [], 'grid': [('C5', INP, grid, 'slingshot_SL-2')]},
              {(grid, 'slingshot_SL-2'): [OVER]})
        plant_timed(root)                                                     # set aside, no current record
        rc, out = quiet(WF.main, ['--root', root, '--write'])
        assert rc == 0, out
        rows = written(root)
        assert rows == [['grid/C5/slingshot_SL-2', '4', f'bash benchmark/staged/run_real.sh C5 {INP} {grid} slingshot_SL-2'],
                        ['B6/cellrank_native_remedy_direct', '4', B6_CMD]], rows
        r = [x for x in WF.rows(root)[0] if x['run_id'] == 'B6/cellrank_native_remedy_direct'][0]
        assert (r['kind'], r['seconds']) == (WF.BY_RULING, 20.51) and 'C10' in r['ruling']
        assert 'timed (ruled): 1 rows made again by a ruling' in out
    with tempfile.TemporaryDirectory() as root:                               # made again: a result, no row
        plant(root, {'tier1': [], 'tier2': [], 'media': [], 'grid': []}, {})
        plant_timed(root, current=dict(verdict='failed (exit 1)', elapsed='0:21.00', alone=1))
        rc, out = quiet(WF.main, ['--root', root, '--write'])
        assert rc == 0 and written(root) == [] and 'B6/cellrank_native_remedy_direct' in out and 'not written' in out
    with tempfile.TemporaryDirectory() as root:                               # not in the timed part's list: blocks
        plant(root, {'tier1': [], 'tier2': [], 'media': [], 'grid': []}, {})
        plant_timed(root, listed=False)
        rc, out = quiet(WF.main, ['--root', root, '--write'])
        assert rc == 1 and "not in the timed part's run list" in out and not os.path.exists(os.path.join(root, WF.OUT))


def test_the_window_accepts_the_part():
    with tempfile.TemporaryDirectory() as d:
        env = dict(os.environ, BENCH_WINDOW='1', WINDOW_RUNLIST=os.path.join(d, 'none.tsv'))
        p = subprocess.run(['bash', 'benchmark/stagec/window.sh', 'further'], cwd=ROOT, env=env,
                           capture_output=True, text=True, timeout=60)
        assert p.returncode == 2 and 'no run list' in p.stderr, (p.returncode, p.stderr)
        p = subprocess.run(['bash', 'benchmark/stagec/window.sh', 'nosuch'], cwd=ROOT, env=env,
                           capture_output=True, text=True, timeout=60)
        assert p.returncode == 2 and '<timed|scale|further>' in p.stderr, p.stderr


if __name__ == '__main__':
    for t in (test_the_two_kinds, test_made_in_window_is_run_real_s_rule, test_a_second_night,
              test_none_of_the_kinds_and_a_missing_list_keep_it_unwritten, test_written_in_order_once_and_bounded,
              test_the_ruled_row, test_the_window_accepts_the_part):
        t()
        print('ok ', t.__name__, flush=True)
