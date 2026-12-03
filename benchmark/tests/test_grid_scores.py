"""The settings grid's scores in the confirmation scorer (benchmark/confirm/score.py: split_setting and the names of a
setting's runs, grid_rows, grid_tuned, grid_range, development_rows, grid_block; notes/benchmark/SETTINGS_GRID.md).
- a setting's run names: its remedy by its own name, its entrant, the same as benchmark/staged/remedy_real.py's; a name
  without a setting of the grid at its end left whole (every run folder of the discovery data's);
- the grid's datasets and settings are benchmark/staged/real_plan.py's, in SETTINGS_GRID.md's order, the defaults
  setting 1;
- the tuned setting: the highest skill, ties to the first in the grid's order (exact: no rounding), a setting without a
  skill never, its coverage not a condition;
- grid_rows on a synthetic tree: setting 1 from the defaults' folder, every other from the grid's under its own name,
  rule 1 by that name (a setting stopped at CellRank's own check scored on its remedy, with the tool's message kept;
  Palantir's fallback by the setting's own run in both directions), a setting not run unscored; the scorer given every
  row and the rows asked for, a cell without an estimate left to it; each row's result yet or not (grid_final);
- result_yet reads a run's record as benchmark/staged/real_plan.py's made and over_time_sharing do;
- the development half of the culture's clones (section 3.5) is the dry runs' (score_check's complement of the held-out
  clones), positions into the truth's rows whose clones are the split's, on the culture's truth (discovery data);
- grid_dev: the culture over its development half at the primary minimum, CellTag over every scored cell, each from
  real_plan's snapshot at L, its runs at the defaults (stage B's dry run there) and the grid's folder; the tuned
  settings from the culture's rows;
- write_grid_tuned: refused while a culture's setting has no result yet, the time written, the same choice kept, a
  different one refused;
- grid_block reads its runs at the defaults from the window's timed part and the grid's folder by the dataset's id, the
  culture's frozen tuned settings, or says they are not yet chosen; confirmation() calls it on the grid's datasets."""
import inspect
import json
import os
import re
import sys
import tempfile
import types

import numpy as np
import pytest

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'benchmark', 'confirm'))
sys.path.insert(0, os.path.join(ROOT, 'benchmark', 'staged'))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import score as SC  # noqa: E402
import test_confirm_score as TC  # noqa: E402


def test_names_of_a_settings_runs():
    import remedy_real as R
    assert SC.SETTING.pattern == R.SETTING.pattern
    cases = {'cellrank_CR-2': ('cellrank_remedy_direct_CR-2', 'cellrank'),
             'palantir_PAL-3': ('palantir_fallback_PAL-3', 'palantir'),
             'statot_STOT-A1': (None, 'statot'), 'pba_PBA-A2': (None, 'pba'), 'slingshot_SL-9': (None, 'slingshot'),
             'cellrank': ('cellrank_remedy_direct', 'cellrank'), 'palantir_native_seed2':
             ('palantir_native_fallback_seed2', 'palantir'), 'scrl_seed1': (None, 'scrl')}
    for name, (rem, tool) in cases.items():
        assert SC.remedy_of(name) == rem, name
        assert SC.tool_of(name) == tool == R.entrant_of(name), name
        if rem:
            assert SC.default_of(rem) == name and SC.tool_of(rem) == tool == R.entrant_of(rem), rem
    assert SC.split_setting('cellrank_remedy_direct_CR-3') == ('cellrank_remedy_direct', '_CR-3')
    assert SC.split_setting('floor_absorption') == ('floor_absorption', '')
    for name in ('lineageot_run1', 'wot_v2', 'cellrank_XY-2', 'moscot_MOS', 'scrl_seed1', 'palantir_native_seed2',
                 'cellrank_remedy_direct', 'statot_A1', 'pba_PBA', 'slingshot_SL-'):
        assert SC.split_setting(name) == (name, ''), name
    for tool, ids in SC.GRID_IDS.items():
        for sid in ids:
            assert SC.split_setting(f'{tool}_{sid}') == (tool, '_' + sid)
            rem = SC.remedy_of(f'{tool}_{sid}')
            if rem:
                assert SC.split_setting(rem) == (rem[:-len(sid) - 1], '_' + sid)
    import real_plan as RP
    names = set()
    for top in ('stageb', 'stagec', 'gate1b', 'staged/grid/larry', 'staged/grid/celltag'):
        base = os.path.join(ROOT, 'results', 'benchmark', top)
        for dirpath, dirs, files in os.walk(base):
            if 'run_status.json' in files:
                names.add(os.path.basename(dirpath))
                dirs[:] = []
    assert len(names) > 50
    for name in names:
        m = RP.SETTING_ID.match(name)
        assert SC.split_setting(name) == ((m.group(1), '_' + m.group(2)) if m else (name, '')), name


def test_the_grids_datasets_and_order():
    import real_plan as RP
    assert SC.GRID_DATASETS == RP.GRID and SC.GRID_IDS == RP.GRID_IDS
    text = open(os.path.join(ROOT, 'notes', 'benchmark', 'SETTINGS_GRID.md')).read()
    for tool, ids in SC.GRID_IDS.items():
        code = SC.GRID_DEFAULT[tool].split('-')[0]
        rows = re.findall(r'^\| (' + code + r'-A?[0-9]+)', text, flags=re.M)     # the tables' rows, in order
        assert rows == [SC.GRID_DEFAULT[tool]] + list(ids), (tool, rows)


def row(sid, skill, coverage=1.0):
    return dict(setting=sid, run=sid, verdict='finished', verdicts={}, result=True, not_yet=None,
                scores=None if skill is None else dict(skill=skill, coverage=coverage))


def test_tuned_and_range():
    rows = {'cellrank': [row('CR-1', 0.10), row('CR-2', 0.12), row('CR-3', 0.12), row('CR-4', None)],
            'slingshot': [row('SL-1', -0.26), row('SL-2', -0.26)],
            'statot': [row('STOT-1', None), row('STOT-2', float('nan'))]}
    t = SC.grid_tuned(rows)
    assert t['cellrank']['setting'] == 'CR-2' and t['cellrank']['settings_with_a_skill'] == 3   # ties: the first
    assert t['slingshot']['setting'] == 'SL-1'                                                   # the defaults first
    assert t['statot']['setting'] is None                                                         # no skill: none
    t = SC.grid_tuned({'palantir': [row('PAL-1', 0.10), row('PAL-2', 0.30, coverage=0.2)],
                       'stemnet': [row('STEM-1', 0.2316), row('STEM-2', 0.2344)]})
    assert t['palantir']['setting'] == 'PAL-2'          # its coverage is no condition of the tuned setting
    assert t['stemnet']['setting'] == 'STEM-2'          # skills 0.003 apart: no rounding makes them a tie
    # G6: the margin between the tuned setting and the runner-up, exact ties kept (the first in the grid's order)
    assert t['stemnet']['runner_up'] == 'STEM-1' and np.isclose(t['stemnet']['margin_to_the_runner_up'], 0.0028)
    assert t['stemnet']['tie'] is False and t['palantir']['runner_up'] == 'PAL-1'
    t = SC.grid_tuned(rows)
    assert t['cellrank']['runner_up'] == 'CR-3' and t['cellrank']['margin_to_the_runner_up'] == 0.0
    assert t['cellrank']['tie'] and t['slingshot']['runner_up'] == 'SL-2' and t['slingshot']['tie']
    one = SC.grid_tuned({'wot': [row('WOT-1', 0.2), row('WOT-2', None)]})['wot']
    assert one['runner_up'] is None and one['margin_to_the_runner_up'] is None and one['tie'] is False
    r = SC.grid_range(rows)
    assert np.isclose(r['cellrank']['range'], 0.02) and r['cellrank']['low'] == ('CR-1', 0.10)
    assert r['statot']['range'] is None


class StubAccuracy:
    """The part of Accuracy that grid_rows uses: the truth's rows and ends, and a score (here the mean share of the
    first end over the rows used, None where no row has an estimate); each call's shares and rows recorded."""

    def __init__(self, rows, ends, n=30):
        self.t, self.ends = dict(rows=np.asarray(rows)), list(ends)
        self.calls = []
        self.r, self.snap = np.asarray(rows), types.SimpleNamespace(n=n)   # the rows' positions, the snapshot's cells

    def score(self, P, sel=None):
        self.calls.append((np.array(P, copy=True), None if sel is None else np.array(sel, copy=True)))
        Q = P if sel is None else P[sel]
        ok = np.all(np.isfinite(Q), 1)
        return dict(skill=float(Q[ok, 0].mean()), _per_clone_score=None) if ok.any() else None


NEGATIVE = TC.NEGATIVE


def test_rows_from_their_folders_with_rule_1():
    ends = ['E1', 'E2']
    with tempfile.TemporaryDirectory() as tmp:
        inputs = os.path.join(tmp, 'inputs')
        TC.toy_inputs(inputs, 20, {'E1': 5, 'E2': 5})
        n = 30
        defaults, grid = os.path.join(tmp, 'defaults'), os.path.join(tmp, 'grid')
        rng = np.random.default_rng(0)
        P = {}
        for name, folder in (('cellrank', defaults), ('cellrank_remedy_direct_CR-2', grid), ('cellrank_CR-3', grid),
                             ('cellrank_CR-4', grid), ('cellrank_remedy_direct_CR-4', grid)):
            P[name] = rng.dirichlet(np.ones(2), n)
            if name == 'cellrank_CR-3':
                P[name][[3, 4]] = np.nan                  # two scored cells without an estimate
            TC.write_run(folder, name, 'finished', P[name], ends)
        # CR-2 stopped at CellRank's own check: its remedy by its own name stands
        TC.write_run(grid, 'cellrank_CR-2', 'failed (exit 1)', log=TC.tb(NEGATIVE))
        # CR-4 finished: its remedy, made, is not used (rule 1 does not apply)
        rows = np.arange(20)
        acc = StubAccuracy(rows, ends)
        out = SC.grid_rows(acc, inputs, defaults, grid, entrants=('cellrank',))['cellrank']
        by = {r['setting']: r for r in out}
        assert [r['setting'] for r in out] == ['CR-1', 'CR-2', 'CR-3', 'CR-4', 'CR-5']
        assert by['CR-1']['run'] == 'cellrank' and np.isclose(by['CR-1']['scores']['skill'], P['cellrank'][rows, 0].mean())
        assert by['CR-2']['run'] == 'cellrank_remedy_direct_CR-2'
        assert np.isclose(by['CR-2']['scores']['skill'], P['cellrank_remedy_direct_CR-2'][rows, 0].mean())
        rem = by['CR-2']['remedy']                                   # rule 1's record, the tool's own message kept
        assert rem['run'] == 'cellrank_remedy_direct_CR-2' and rem['stands']
        assert 'stopped by its own check' in rem['why'] and 'value(s) are negative' in rem['why']
        assert by['CR-4']['run'] == 'cellrank_CR-4'                 # its remedy, made, is not the run used
        assert np.isclose(by['CR-4']['scores']['skill'], P['cellrank_CR-4'][rows, 0].mean())
        assert by['CR-5']['scores'] is None and by['CR-5']['run'] is None       # not run: no score
        assert [by[s]['result'] for s in ('CR-1', 'CR-2', 'CR-3', 'CR-4', 'CR-5')] == [True] * 4 + [False]
        assert by['CR-5']['not_yet'] == 'cellrank_CR-5: no run' and by['CR-1']['not_yet'] is None
        # G7: each row the notes of every other as-returned row, beside
        assert by['CR-1']['stored_rows'] == SC.stored_rows_note(defaults, 'cellrank', ends, 30, rows)
        assert by['CR-2']['stored_rows'] == SC.stored_rows_note(grid, 'cellrank_remedy_direct_CR-2', ends, 30, rows)
        assert 'near_singular' in by['CR-1'] and 'stored_rows' not in by['CR-5']
        # the scorer is given every row of the truth, a cell without an estimate as NaN (the floor fills it there)
        calls = {nm: c for nm, c in zip([r['run'] for r in out if r['scores'] is not None], acc.calls)}
        Q, s = calls['cellrank_CR-3']
        assert Q.shape == (20, 2) and s is None and np.isnan(Q[[3, 4]]).all() and np.isfinite(np.delete(Q, [3, 4], 0)).all()
        assert all(c[0].shape == (20, 2) and c[1] is None for c in acc.calls)
        sel = np.arange(5)
        acc.calls = []
        out = SC.grid_rows(acc, inputs, defaults, grid, sel, entrants=('cellrank',))['cellrank']
        assert np.isclose(out[0]['scores']['skill'], P['cellrank'][rows[sel], 0].mean())
        assert acc.calls and all(c[0].shape == (20, 2) and np.array_equal(c[1], sel) for c in acc.calls)


def test_palantirs_fallback_by_the_settings_own_run():
    """Rule 3 by each setting's own run: setting 1 without an estimate for an end takes its fallback while a setting
    whose own run has every end keeps it, and the reverse; a setting stopped with no terminal state whose fallback is
    not made has no result yet."""
    ends = ['E1', 'E2']
    with tempfile.TemporaryDirectory() as tmp:
        inputs = os.path.join(tmp, 'inputs')
        TC.toy_inputs(inputs, 20, {'E1': 5, 'E2': 5})
        n = 30
        defaults, grid = os.path.join(tmp, 'defaults'), os.path.join(tmp, 'grid')
        rng = np.random.default_rng(1)
        P = {nm: rng.dirichlet(np.ones(2), n) for nm in ('palantir', 'palantir_fallback', 'palantir_PAL-2',
                                                          'palantir_fallback_PAL-2', 'palantir_PAL-3',
                                                          'palantir_fallback_PAL-3')}
        one_end = lambda X: X[:, :1] / X[:, :1]            # noqa: E731  shares for E1 alone (E2 not estimated)
        TC.write_run(defaults, 'palantir', 'finished', one_end(P['palantir']), ['E1'])
        TC.write_run(defaults, 'palantir_fallback', 'finished', P['palantir_fallback'], ends)
        TC.write_run(grid, 'palantir_PAL-2', 'finished', P['palantir_PAL-2'], ends)
        TC.write_run(grid, 'palantir_fallback_PAL-2', 'finished', P['palantir_fallback_PAL-2'], ends)
        TC.write_run(grid, 'palantir_PAL-3', 'finished', one_end(P['palantir_PAL-3']), ['E1'])
        TC.write_run(grid, 'palantir_fallback_PAL-3', 'finished', P['palantir_fallback_PAL-3'], ends)
        TC.write_run(grid, 'palantir_PAL-4', 'failed (exit 1)', log=TC.tb(TC.NO_TERMINAL))
        rows = np.arange(20)
        out = SC.grid_rows(StubAccuracy(rows, ends), inputs, defaults, grid, entrants=('palantir',))['palantir']
        by = {r['setting']: r for r in out}
        assert by['PAL-1']['run'] == 'palantir_fallback' and by['PAL-1']['remedy']['stands']
        assert by['PAL-2']['run'] == 'palantir_PAL-2'
        assert np.isclose(by['PAL-2']['scores']['skill'], P['palantir_PAL-2'][rows, 0].mean())
        assert by['PAL-3']['run'] == 'palantir_fallback_PAL-3' and 'rule 3' in by['PAL-3']['remedy']['why']
        assert np.isclose(by['PAL-3']['scores']['skill'], P['palantir_fallback_PAL-3'][rows, 0].mean())
        assert by['PAL-4']['run'] is None and by['PAL-4']['remedy']['stands'] and not by['PAL-4']['result']
        assert 'palantir_fallback_PAL-4' in by['PAL-4']['not_yet'] and 'no run' in by['PAL-4']['not_yet']
        assert [by[s]['result'] for s in ('PAL-1', 'PAL-2', 'PAL-3', 'PAL-5')] == [True, True, True, False]


def test_result_yet_is_the_drivers():
    import real_plan as RP
    cases = {'a': dict(verdict='finished'), 'b': dict(verdict='failed (exit 1)'),
             'c': dict(verdict='exceeded 30 min', alone=0), 'd': dict(verdict='exceeded 30 min', alone=1),
             'e': dict(verdict='exceeded 30 min'), 'f': dict(verdict='killed by the memory limit'),
             'g': dict(verdict='not run: no input'), 'h': dict(verdict='not started: a run under the 32 GiB cap'),
             'i': dict(verdict='running'), 'j': dict(), 'k': dict(verdict='exceeded', alone='0'),
             'l': dict(verdict=None), 'm': dict(verdict='finished', alone=0),
             'n': dict(verdict='killed by the memory limit (journal: OOM at the cap)', scheduling_cap_gib=12),
             'o': dict(verdict='killed by the memory limit (journal: OOM at the cap)', scheduling_cap_gib=32)}
    with tempfile.TemporaryDirectory() as runs:
        for nm, st in cases.items():
            os.makedirs(os.path.join(runs, nm))
            with open(os.path.join(runs, nm, 'run_status.json'), 'w') as fh:
                json.dump(st, fh)
        os.makedirs(os.path.join(runs, 'no_status'))
        os.makedirs(os.path.join(runs, 'unreadable'))
        with open(os.path.join(runs, 'unreadable', 'run_status.json'), 'w') as fh:
            fh.write('{"verdict": "finished", ')
        names = list(cases) + ['no_status', 'unreadable', 'no_folder']
        got = {nm: SC.result_yet(runs, nm)[0] for nm in names}
        # the drivers' reading, but for a kill below 32 GiB, which they make again under the next cap within the same
        # run (benchmark/stageb/caps.sh) and the scorer refuses as not a result (section 8.3; finding F1), and for a
        # record whose alone ('e') or cap ('f') is not as the wrapper writes it, which the scorer refuses as
        # unreadable (H5)
        want = {nm: RP.made(RP.verdict(runs, nm)) and not RP.over_time_sharing(runs, nm) and nm not in ('n', 'e', 'f')
                for nm in names}
        assert got == want
        assert [nm for nm in names if got[nm]] == ['a', 'b', 'd', 'g', 'm', 'o']
        assert 'next cap' in SC.result_yet(runs, 'n')[1]
        assert 'while sharing' in SC.result_yet(runs, 'c')[1] and SC.result_yet(runs, 'no_folder')[1] == 'no run'


def test_development_half_is_the_dry_runs(monkeypatch):
    # the check sets stage B's expectations in the scorer when imported (guard 1): restored after this test, so that no
    # later test's confirmation path runs with them
    monkeypatch.setattr(SC, 'EXPECTED_REFUSALS', SC.EXPECTED_REFUSALS)
    monkeypatch.setattr(SC, 'ATTEMPT', SC.ATTEMPT)
    import score_check as CK
    t = SC.T.load('larry', SC.PRIMARY)
    dev = SC.development_rows(t)
    held = CK.dev_held('larry', t, SC.PRIMARY)
    assert len(dev) and len(np.intersect1d(dev, held)) == 0 and len(dev) + len(held) == len(t['rows'])
    t5 = SC.T.load('larry', 5)
    assert len(np.intersect1d(SC.development_rows(t5), CK.dev_held('larry', t5, 5))) == 0
    clone = np.asarray(SC.T.read_obs('larry')['clone'])
    for tt, f in ((t, SC.SD.DEV_CLONES_EXTENDED['larry']), (t5, SC.SD.DEV_CLONES['larry'])):
        d = SC.development_rows(tt)
        with open(f) as fh:
            split = set(int(c) for c in json.load(fh)['development'])
        assert d.max() < len(tt['rows'])                              # positions into the truth's rows
        at = np.zeros(len(tt['rows']), bool)
        at[d] = True
        c = clone[tt['rows']]
        assert all(int(x) in split for x in c[at]) and not any(int(x) in split for x in c[~at])
    assert len(dev) == 694 and len(np.unique(clone[t['rows'][dev]])) == 491    # the reading's count


def test_grid_dev_calls():
    """grid_dev's inputs, runs and rows for each dataset, and the tuned settings from the culture's rows alone."""
    import real_plan as RP
    calls = {}

    def record(acc, inputs, defaults, grid, sel=None, entrants=SC.ENTRANTS, named=None):
        ds = os.path.basename(os.path.dirname(inputs))
        calls.setdefault(ds, []).append(dict(acc=acc, inputs=inputs, defaults=defaults, grid=grid, sel=sel,
                                             named=named))
        best = 'CR-3' if ds == 'larry' else 'CR-2'
        return {'cellrank': [row(s, 0.5 if s == best else 0.1) for s in ('CR-1', 'CR-2', 'CR-3', 'CR-4', 'CR-5')]}
    orig = SC.grid_rows
    try:
        SC.grid_rows = record
        res = SC.grid_dev()
    finally:
        SC.grid_rows = orig
    assert sorted(calls) == ['celltag', 'larry'] and len(calls['larry']) == 2 and len(calls['celltag']) == 1
    for ds, cs in calls.items():
        c = cs[0]
        assert c['inputs'] == RP.grid_inputs(ds) == os.path.join(ROOT, 'results', 'benchmark', 'stageb', 'perturbed', ds,
                                                                  f'limit_{SC.L}_0@pca')
        assert c['defaults'] == os.path.join(ROOT, 'results', 'benchmark', 'stageb', 'dryrun', ds, 'perturbed',
                                             f'limit_{SC.L}_0@pca')
        assert c['grid'] == os.path.join(RP.PATHS['grid'], ds)
        assert c['acc'].t['rule']['min_later'] == SC.PRIMARY
        assert all(x['named'] == SC.grid_runs(ds) for x in cs)            # the plan's list (2026-11-30)
        assert all(len(x['named']) == 42 for x in cs)                      # M3: the 42 settings, never None
    t = SC.T.load('larry', SC.PRIMARY)
    dev = SC.development_rows(t)
    assert np.array_equal(calls['larry'][0]['sel'], dev) and calls['celltag'][0]['sel'] is None
    assert np.array_equal(calls['larry'][1]['sel'], np.setdiff1d(np.arange(len(t['rows'])), dev))   # G5: the other
    assert res['larry']['scored_cells'] == 694 and res['larry']['other_half']['scored_cells'] == len(t['rows']) - 694
    assert res['celltag']['scored_cells'] == len(calls['celltag'][0]['acc'].t['rows'])
    assert res['tuned']['cellrank']['setting'] == 'CR-3'                  # the culture's rows, not CellTag's


def test_write_grid_tuned():
    rows = {'cellrank': [row('CR-1', 0.1), row('CR-2', 0.3)]}
    res = dict(larry=dict(rows=rows), tuned=SC.grid_tuned(rows))
    with tempfile.TemporaryDirectory() as tmp:
        path = os.path.join(tmp, 'grid_tuned.json')
        waiting = dict(larry=dict(rows={'cellrank': [row('CR-1', 0.1), dict(row('CR-2', None), result=False,
                                                                            not_yet='cellrank_CR-2: no run')]}),
                       tuned=res['tuned'])
        with pytest.raises(SC.ScorerError, match='cellrank CR-2: cellrank_CR-2: no run'):
            SC.write_grid_tuned(waiting, path)
        assert not os.path.exists(path)
        rec = SC.write_grid_tuned(res, path)
        assert rec['tuned']['cellrank']['setting'] == 'CR-2' and rec['chosen_at']
        before = open(path).read()
        assert SC.write_grid_tuned(res, path)['chosen_at'] == rec['chosen_at'] and open(path).read() == before
        other = {'cellrank': [row('CR-1', 0.4), row('CR-2', 0.3)]}
        with pytest.raises(SC.ScorerError, match='not replaced'):
            SC.write_grid_tuned(dict(larry=dict(rows=other), tuned=SC.grid_tuned(other)), path)
        assert open(path).read() == before


def test_the_block_and_its_call():
    rows = {'cellrank': [row('CR-1', 0.1), row('CR-4', 0.2)]}
    with tempfile.TemporaryDirectory() as tmp:
        f0 = SC.GRID_TUNED
        import real_plan as RP
        seen = []
        try:
            SC.GRID_TUNED = os.path.join(tmp, 'grid_tuned.json')
            orig = SC.grid_rows

            def record(*a, **k):
                seen.append((a, k))
                return rows
            SC.grid_rows = record
            acc = types.SimpleNamespace()
            assert SC.grid_block(acc, tmp, 'C2')['tuned'] == 'not yet chosen (score.py grid)'
            (a_acc, a_inputs, a_defaults, a_grid, *rest), k = seen[0]
            assert a_acc is acc and a_inputs == tmp and not rest and k.get('sel') is None
            assert k.get('named') == SC.grid_runs('C2') and len(k['named']) == 42     # the plan's list (2026-11-30)
            assert a_defaults == os.path.join(SC.PATHS['timed'], 'C2') == os.path.join(RP.PATHS['timed'], 'C2')
            assert a_grid == os.path.join(RP.PATHS['grid'], 'C2')
            with open(SC.GRID_TUNED, 'w') as fh:
                json.dump(dict(tuned={'cellrank': dict(setting='CR-4', skill=0.3)}), fh)
            b = SC.grid_block(acc, tmp, 'C2')
            assert b['tuned']['cellrank']['setting'] == 'CR-4' and b['tuned']['cellrank']['row']['setting'] == 'CR-4'
        finally:
            SC.GRID_TUNED, SC.grid_rows = f0, orig
    src = inspect.getsource(SC.confirmation)
    assert "if ml == PRIMARY and ds in GRID_DATASETS:" in src and "grid_block(acc, inputs, ds)" in src


# ------------------------------------------------------------------ the plan's list (the coordinating session, 2026-11-30)
def test_the_grid_list_is_the_plans(tmp_path, monkeypatch):
    """score.grid_runs names, on each of the grid's datasets, the runs benchmark/staged/real_plan.py's grid lists there
    (every setting not yet made: all of them, on an empty tree), and nothing on a dataset outside the grid."""
    import real_plan as RP
    for k in ('inputs', 'discovery', 'grid'):
        monkeypatch.setitem(RP.PATHS, k, str(tmp_path / k))
    for ds in RP.GRID:
        snap = RP.grid_inputs(ds)
        os.makedirs(snap, exist_ok=True)
        with open(os.path.join(snap, 'manifest.json'), 'w') as fh:
            fh.write('{}')
    assert set(RP.GRID) == set(SC.GRID_DATASETS)
    for ds in SC.GRID_DATASETS:
        plan = RP.Plan(dry=True, read=False)
        RP.grid(plan, [ds])
        assert not plan.waiting and not plan.further
        assert {t for _, _, _, t in plan.lines} == SC.grid_runs(ds), ds
        assert {r for _, _, r, _ in plan.lines} == {os.path.join(RP.PATHS['grid'], ds)}
    assert SC.grid_runs('C1') is None and SC.grid_runs('T1') is None and SC.grid_runs('B6') is None


def grid_toy(tmp, made, cr2_failed=False, remedy_made=True, begun=()):
    """CellRank on one toy snapshot: its run at the defaults, and the grid's settings in `made`, each finished; CR-2
    stopped at CellRank's own check where cr2_failed (its remedy made where remedy_made); a setting in `begun` a folder
    without its record yet (a run going)."""
    ends = ['E1', 'E2']
    inputs = os.path.join(tmp, 'inputs')
    TC.toy_inputs(inputs, 20, {'E1': 5, 'E2': 5})
    defaults, grid = os.path.join(tmp, 'defaults'), os.path.join(tmp, 'grid')
    rng = np.random.default_rng(0)
    TC.write_run(defaults, 'cellrank', 'finished', rng.dirichlet(np.ones(2), 30), ends)
    for sid in made:
        name = f'cellrank_{sid}'
        if sid in begun:
            os.makedirs(os.path.join(grid, name))
        elif sid == 'CR-2' and cr2_failed:
            TC.write_run(grid, name, 'failed (exit 1)', log=TC.tb(NEGATIVE))
            if remedy_made:
                TC.write_run(grid, f'cellrank_remedy_direct_{sid}', 'finished', rng.dirichlet(np.ones(2), 30), ends)
        else:
            TC.write_run(grid, name, 'finished', rng.dirichlet(np.ones(2), 30), ends)
    return StubAccuracy(np.arange(20), ends), inputs, defaults, grid


def test_a_named_setting_without_a_folder_raises():
    """With the plan's list, a named setting's run without a folder is not made (NotAResultYet), never a row; without
    a list it is a row with no score, as before; with every setting made, nothing is refused."""
    with tempfile.TemporaryDirectory() as tmp:
        acc, inputs, defaults, grid = grid_toy(tmp, ('CR-2', 'CR-3', 'CR-4'))          # CR-5 not made
        named = SC.grid_runs('C2')
        with pytest.raises(SC.NotAResultYet, match=r'cellrank_CR-5: not made'):
            SC.grid_rows(acc, inputs, defaults, grid, entrants=('cellrank',), named=named)
        out = SC.grid_rows(acc, inputs, defaults, grid, entrants=('cellrank',))['cellrank']
        assert out[-1]['setting'] == 'CR-5' and out[-1]['result'] is False and out[-1]['scores'] is None
        TC.write_run(grid, 'cellrank_CR-5', 'finished', np.full((30, 2), 0.5), ['E1', 'E2'])
        out = SC.grid_rows(acc, inputs, defaults, grid, entrants=('cellrank',), named=named)['cellrank']
        assert [r['setting'] for r in out] == ['CR-1', 'CR-2', 'CR-3', 'CR-4', 'CR-5']
        assert [r['result'] for r in out] == [True] * 5 and all(r['scores'] is not None for r in out)


def test_a_standing_remedy_without_a_folder_raises():
    """With the plan's list, rule 1's remedy of a setting stopped at the tool's own check, not made, raises (it stands:
    the plan names it); without a list it is a row not yet a result, as before; once made, the setting is scored on
    it."""
    with tempfile.TemporaryDirectory() as tmp:
        acc, inputs, defaults, grid = grid_toy(tmp, ('CR-2', 'CR-3', 'CR-4', 'CR-5'), cr2_failed=True,
                                               remedy_made=False)
        with pytest.raises(SC.NotAResultYet, match=r'cellrank_remedy_direct_CR-2'):
            SC.grid_rows(acc, inputs, defaults, grid, entrants=('cellrank',), named=SC.grid_runs('C2'))
        by = {r['setting']: r for r in SC.grid_rows(acc, inputs, defaults, grid, entrants=('cellrank',))['cellrank']}
        assert by['CR-2']['result'] is False and 'remedy stands' in by['CR-2']['not_yet']
        TC.write_run(grid, 'cellrank_remedy_direct_CR-2', 'finished', np.full((30, 2), 0.5), ['E1', 'E2'])
        by = {r['setting']: r for r in SC.grid_rows(acc, inputs, defaults, grid, entrants=('cellrank',),
                                                    named=SC.grid_runs('C2'))['cellrank']}
        assert by['CR-2']['run'] == 'cellrank_remedy_direct_CR-2' and by['CR-2']['result'] is True


def test_a_record_not_yet_a_result_stays_a_row():
    """With the plan's list, a named setting whose folder holds no record yet (a run going) is a row not yet a result
    (finding F1), and its entrant has no range (H4): the list refuses only what has no folder."""
    with tempfile.TemporaryDirectory() as tmp:
        acc, inputs, defaults, grid = grid_toy(tmp, ('CR-2', 'CR-3', 'CR-4', 'CR-5'), begun=('CR-3',))
        out = SC.grid_rows(acc, inputs, defaults, grid, entrants=('cellrank',), named=SC.grid_runs('C2'))
        by = {r['setting']: r for r in out['cellrank']}
        assert by['CR-3']['result'] is False and by['CR-3']['scores'] is None and by['CR-3']['run'] is None
        assert all(by[s]['result'] for s in ('CR-1', 'CR-2', 'CR-4', 'CR-5'))
        assert SC.grid_range(out)['cellrank']['range'] is None and 'CR-3' in SC.grid_range(out)['cellrank']['why']


def test_the_dev_grid_reads_through_the_list():
    """grid_dev and grid_halves pass the plan's list to every grid_rows call (the culture's and CellTag's grids),
    grid_dev's through the guard (M3, 2026-11-30: never None)."""
    src = inspect.getsource(SC.grid_dev)
    assert src.count("named=matrix_listed(f'{ds}: the settings grid', grid_runs(ds))") == 2
    src = inspect.getsource(SC.grid_halves)
    assert src.count('named=named)') == 2 and 'def grid_halves(acc, inputs, defaults, grid, dev, named=None)' in src


if __name__ == '__main__':
    for t in (test_names_of_a_settings_runs, test_the_grids_datasets_and_order, test_tuned_and_range,
              test_rows_from_their_folders_with_rule_1, test_palantirs_fallback_by_the_settings_own_run,
              test_result_yet_is_the_drivers, test_development_half_is_the_dry_runs, test_grid_dev_calls,
              test_write_grid_tuned, test_the_block_and_its_call):
        t()
        print('ok ', t.__name__, flush=True)


def test_statots_marginal_errors_and_the_two_halves():
    """G7: StaTOT's grid rows carry its own marginal errors (its log's stamp); G5: the culture's grid over the
    development half (the tuned setting chosen there) and over the other half from the same runs, with the tuned
    setting's skill on the other half."""
    ends = ['E1', 'E2']
    with tempfile.TemporaryDirectory() as tmp:
        inputs = os.path.join(tmp, 'inputs')
        TC.toy_inputs(inputs, 20, {'E1': 5, 'E2': 5})
        defaults, grid = os.path.join(tmp, 'defaults'), os.path.join(tmp, 'grid')
        rng = np.random.default_rng(2)
        P = {nm: rng.dirichlet(np.ones(2), 30) for nm in ['statot'] + [f'statot_{x}' for x in SC.GRID_IDS['statot']]}
        P['statot'][:10, 0], P['statot'][10:20, 0] = 0.9, 0.1        # the defaults: best on the first half only
        P['statot'][:20, 1] = 1 - P['statot'][:20, 0]
        for nm, X in P.items():
            folder = defaults if nm == 'statot' else grid
            TC.write_run(folder, nm, 'finished', X, ends)
            with open(os.path.join(folder, nm, 'run.log'), 'w') as fh:
                fh.write('[   9.1 s] coupling done; marginal errors 2.5e-14 2.1e-07\n' if nm != 'statot_STOT-2' else
                         '[ 286.9 s] coupling done; marginal errors 1.0 0.5199276871726736\n')
        acc = StubAccuracy(np.arange(20), ends)
        out = SC.grid_rows(acc, inputs, defaults, grid, entrants=('statot',))['statot']
        by = {r['setting']: r for r in out}
        assert by['STOT-1']['marginal_errors'] == dict(rows=2.5e-14, columns=2.1e-07)
        assert by['STOT-2']['marginal_errors'] == dict(rows=1.0, columns=0.5199276871726736)
        assert 'stored_rows' not in by['STOT-1']                         # StaTOT's shares are not as returned
        dev = np.arange(10)
        block, tuned = SC.grid_halves(acc, inputs, defaults, grid, dev)
        assert 'chosen on' in block['over'] and block['scored_cells'] == 10 and block['other_half']['scored_cells'] == 10
        assert tuned['statot']['setting'] == 'STOT-1' and np.isclose(tuned['statot']['skill'], 0.9)
        assert np.isclose(tuned['statot']['skill_on_the_other_half'], 0.1)
        assert np.isclose(block['other_half']['range']['statot']['low'][1], 0.1)


def test_no_range_or_margin_while_a_setting_is_not_yet():
    """H4 (the coordinating session, 2026-11-29): a tool with a setting not yet its result has no range and no tuned
    margin printed, with the reason; write_grid_tuned's refusal stays."""
    rows = {'cellrank': [row('CR-1', 0.10), row('CR-2', 0.30), dict(row('CR-3', None), result=False,
                                                                     not_yet='cellrank_CR-3: no run')],
            'pba': [row('PBA-1', 0.2), row('PBA-A1', 0.1)]}
    r, t = SC.grid_range(rows), SC.grid_tuned(rows)
    assert r['cellrank']['range'] is None and 'CR-3 not yet a result' in r['cellrank']['why']
    assert t['cellrank']['setting'] is None and t['cellrank']['margin_to_the_runner_up'] is None
    assert 'CR-3' in t['cellrank']['why'] and np.isclose(r['pba']['range'], 0.1) and t['pba']['setting'] == 'PBA-1'
