"""Finding F1 (the coordinating session, 2026-11-29): a run's record that is not yet its result (over its time limit
while sharing the machine, 'alone' 0 as a number or a string; killed at a cap below 32 GiB, repeated under the next
cap; not started; a folder without a readable record) is never scored as rule 2. The scorer refuses it with
NotAResultYet, a ScorerError naming the run, in every path: the runs at the defaults and their remedies, the draws and
the method's seeds, the depletions, the mixing draws, the media, the simulated seeds; the grid marks such a setting as
not yet its result. One test of "a result yet" (score.result_yet) serves all of them."""
import json
import os
import sys
import tempfile
import time

import numpy as np
import pandas as pd
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'benchmark', 'confirm'))
sys.path.insert(0, HERE)
import score as SC  # noqa: E402
import test_confirm_score as TC  # noqa: E402

OOM = 'killed by the memory limit (journal: OOM at the cap)'
NOT_YET = {
    'over time sharing, alone 0': dict(verdict='exceeded 30 minutes', alone=0),
    "over time sharing, alone '0'": dict(verdict='exceeded 30 minutes', alone='0'),
    'killed at 12 GiB': dict(verdict=OOM, scheduling_cap_gib=12),
    'killed at 4 GiB': dict(verdict=OOM, scheduling_cap_gib=4),
    'not started': dict(verdict='not started: machine busy (9 GiB available, below the cap plus 8 GiB)'),
    'killed below its cap': dict(verdict='killed by an out-of-memory kill below the cap (journal: OOM; scope peak 3G)'),
    'no record': None,
    # H5: an 'exceeded' record's alone, and a kill's cap, as the wrapper writes them; anything else unreadable
    'over time, no alone (stage B)': dict(verdict='exceeded 30 minutes'),
    'over time, alone false': dict(verdict='exceeded 30 minutes', alone=False),
    'over time, alone null': dict(verdict='exceeded 30 minutes', alone=None),
    'killed, no cap (stage B)': dict(verdict=OOM),
    'killed, cap null': dict(verdict=OOM, scheduling_cap_gib=None),
}
RESULTS = {
    'over time alone': dict(verdict='exceeded 30 minutes', alone=1),
    "over time alone '1'": dict(verdict='exceeded 30 minutes', alone='1'),
    'killed at 32 GiB': dict(verdict=OOM, scheduling_cap_gib=32),
    "killed at '32' GiB": dict(verdict=OOM, scheduling_cap_gib='32'),
    'failed': dict(verdict='failed (exit 1)'),
    'not run': dict(verdict='not run: rule 2 (deviation 4)'),
}


def record(runs, name, rec):
    d = os.path.join(runs, name)
    os.makedirs(d, exist_ok=True)
    if rec is None:
        return
    rec = dict(rec, tool=name, elapsed='0:30:00',
               started=time.strftime('%Y-%m-%d %H:%M:%S', time.localtime(time.time() - 60)))
    with open(os.path.join(d, 'run_status.json'), 'w') as fh:
        json.dump(rec, fh)


def refused(fn, run_dir):
    with pytest.raises(SC.ScorerError) as e:
        fn()
    assert isinstance(e.value, SC.NotAResultYet) and run_dir in str(e.value), str(e.value)


def test_the_one_test():
    with tempfile.TemporaryDirectory() as runs:
        for k, (label, rec) in enumerate(list(NOT_YET.items()) + list(RESULTS.items())):
            record(runs, f'r{k}', rec)
        got = {label: SC.result_yet(runs, f'r{k}')[0]
               for k, label in enumerate(list(NOT_YET) + list(RESULTS))}
        assert got == {**{x: False for x in NOT_YET}, **{x: True for x in RESULTS}}, got
        assert SC.result_yet(runs, 'none') == (False, 'no run')
        # a floor without its own record reads the floors run's
        os.makedirs(os.path.join(runs, 'floor_abundance'))
        record(runs, 'floors', NOT_YET['killed at 12 GiB'])
        assert SC.result_yet(runs, 'floor_abundance')[0] is False
        record(runs, 'floors', dict(verdict='finished'))
        assert SC.result_yet(runs, 'floor_abundance') == (True, None)


@pytest.mark.parametrize('label', list(NOT_YET))
def test_the_defaults(label):
    with tempfile.TemporaryDirectory() as tmp:
        inputs, runs, ends, rows = TC.runs_tree(tmp)
        record(runs, 'pba', NOT_YET[label])
        refused(lambda: SC.shares_at(inputs, runs, 'pba', rows, ends), os.path.join(runs, 'pba'))
        refused(lambda: SC.run_of(runs, 'pba', ends, len(rows)), os.path.join(runs, 'pba'))


@pytest.mark.parametrize('label', list(RESULTS))
def test_a_result_is_read(label):
    with tempfile.TemporaryDirectory() as tmp:
        inputs, runs, ends, rows = TC.runs_tree(tmp)
        record(runs, 'pba', RESULTS[label])
        r = SC.shares_at(inputs, runs, 'pba', rows, ends)
        assert r['P'] is None and r['verdicts']['pba'] == RESULTS[label]['verdict']


def test_the_remedy_and_rule_1():
    with tempfile.TemporaryDirectory() as tmp:
        inputs, runs, ends, rows = TC.runs_tree(tmp)
        TC.write_run(runs, 'cellrank', 'failed (exit 1)', log=TC.tb(TC.NEGATIVE))      # stopped at its own check
        record(runs, 'cellrank_remedy_direct', NOT_YET['over time sharing, alone 0'])
        refused(lambda: SC.shares_at(inputs, runs, 'cellrank', rows, ends),
                os.path.join(runs, 'cellrank_remedy_direct'))
        record(runs, 'palantir', NOT_YET["over time sharing, alone '0'"])
        refused(lambda: SC.remedy_stands(runs, 'palantir', None, 'exceeded 30 minutes', ends),
                os.path.join(runs, 'palantir'))
        record(runs, 'palantir', RESULTS['over time alone'])
        assert SC.remedy_stands(runs, 'palantir', None, 'exceeded 30 minutes', ends)[0] is False


def toy_dataset(tmp, n=12, ends=('E1', 'E2'), tags=()):
    inputs, defaults, ends, rows = TC.runs_tree(tmp, n, ends)
    root_in, root_runs = os.path.join(tmp, 'perturbed'), os.path.join(tmp, 'pruns')
    for tag in tags:
        d = os.path.join(root_in, tag)
        os.makedirs(d)
        pd.DataFrame(dict(cell=np.arange(n), full_cell=np.arange(n), end=[''] * n)).to_csv(
            os.path.join(d, 'obs.csv'), index=False)
    P = np.tile([0.4, 0.6], (n, 1))
    TC.write_run(defaults, 'pba', 'finished', P, ends)
    return SC.Dataset(inputs, defaults, root_in, root_runs, rows, np.arange(n) // 2, ends,
                      seeds_runs=os.path.join(tmp, 'seeds')), P


def test_the_draws_seeds_and_depletions():
    tag, dep = 'keep_0.9_0@pca', 'deplete_E1_0.5_0@pca'
    with tempfile.TemporaryDirectory() as tmp:
        D, P = toy_dataset(tmp, tags=(tag, dep))
        record(os.path.join(tmp, 'pruns', tag), 'pba', NOT_YET['killed at 12 GiB'])
        refused(lambda: D.at(tag, 'pba'), os.path.join(tmp, 'pruns', tag, 'pba'))
        refused(lambda: D.perturbed(tag, 'pba'), os.path.join(tmp, 'pruns', tag, 'pba'))
        record(os.path.join(tmp, 'pruns', dep), 'pba', NOT_YET['over time sharing, alone 0'])
        refused(lambda: D.perturbed(dep, 'pba'), os.path.join(tmp, 'pruns', dep, 'pba'))
        record(os.path.join(tmp, 'seeds'), 'pba_seed2', NOT_YET['not started'])
        refused(lambda: D.seed('pba', 2), os.path.join(tmp, 'seeds', 'pba_seed2'))


def test_the_mixing_draws():
    import test_mixing_index as TM
    with tempfile.TemporaryDirectory() as tmp:
        t = TM.tree(tmp)
        TC.write_run(os.path.join(tmp, 'defaults'), 'pba', 'finished', t['rng'].dirichlet(np.ones(3), t['n']),
                     TM.ENDS)
        D = TM.dataset(tmp, t)
        tag = 'mix_0.5_0@pca'
        TM.mix_input(t, tmp, tag, 0.5, 0)
        record(os.path.join(tmp, 'runs', tag), 'pba', NOT_YET["over time sharing, alone '0'"])
        refused(lambda: SC.mixing_draw(D, tag, 'pba'), os.path.join(tmp, 'runs', tag, 'pba'))


def test_the_media(monkeypatch):
    import test_cytokine_slope as TY
    rng = np.random.default_rng(5)
    n = 160
    rows = np.arange(n)
    ends = ['Ba', 'Er', 'Mo', 'Neu']
    T = {m: TY.medium(rng, rows, [f'c{i // 2}' for i in range(n)], ends) for m in SC.MEDIA}
    with tempfile.TemporaryDirectory() as tmp:
        monkeypatch.setitem(SC.PATHS, 'inputs', os.path.join(tmp, 'inputs'))
        monkeypatch.setitem(SC.PATHS, 'runs', os.path.join(tmp, 'runs'))
        monkeypatch.setattr(SC, 'truth', lambda ds, ml, medium=None, **k: dict(T[medium], medium=medium))
        for m in SC.MEDIA:
            slug = m.replace(' ', '_')
            d = os.path.join(tmp, 'inputs', f'{SC.CYTOKINE}_{slug}_{SC.L}')
            os.makedirs(d)
            open(os.path.join(d, 'manifest.json'), 'w').write('{}')
            pd.DataFrame(dict(cell=rows, full_cell=rows, end=[''] * n)).to_csv(os.path.join(d, 'obs.csv'),
                                                                               index=False)
            TC.write_run(os.path.join(tmp, 'runs', SC.CYTOKINE, f'medium_{slug}'), 'scrl', 'finished',
                         rng.dirichlet(np.ones(4), n), ends)
        bad = os.path.join(tmp, 'runs', SC.CYTOKINE, 'medium_G-csf')
        record(bad, 'scrl', NOT_YET['killed at 4 GiB'])
        refused(lambda: SC.cytokine_block(entrants=('scrl',)), os.path.join(bad, 'scrl'))


def test_the_simulated_seeds():
    import test_claim2_simulated as TS
    with tempfile.TemporaryDirectory() as tmp:
        folder, runs, rows, counts, clone, y, P = TS.member(tmp)
        tool = SC.CLAIM23[1]
        record(runs, tool, NOT_YET['over time sharing, alone 0'])
        refused(lambda: SC.claim2_simulated(folder, rows, counts, clone, runs), os.path.join(runs, tool))


def test_a_hidden_folder_is_no_run():
    """A tool's hidden state folder (.omc) among the runs is not listed as a run, so F1 does not refuse it as one."""
    with tempfile.TemporaryDirectory() as runs:
        os.makedirs(os.path.join(runs, '.omc', 'state'))
        record(runs, 'pba', RESULTS['failed'])
        record(runs, 'pba_run1_superseded', NOT_YET['not started'])        # an earlier attempt kept beside it
        os.makedirs(os.path.join(runs, 'perturbed', 'keep_0.9_0'))          # stage B's layout
        record(runs, 'pba_native_remedy_direct_superseded_c10', RESULTS['failed'])   # set aside by a correction
        assert SC.run_folders(runs) == ['pba'] and SC.run_folders(os.path.join(runs, 'none')) == []


def test_the_completeness_pass():
    """The matrix's completeness test (the coordinating session, 2026-11-29): result_yet over every record the scorer
    reads (timed, real, scale, grid, the simulated members' runs), records only; complete at a count of 0."""
    with tempfile.TemporaryDirectory() as st:
        record(os.path.join(st, 'timed', 'T0'), 'pba', RESULTS['failed'])
        record(os.path.join(st, 'timed', 'T0'), 'scrl', NOT_YET['over time sharing, alone 0'])
        record(os.path.join(st, 'real', 'T0', 'keep_0.9_0@pca'), 'cellrank', NOT_YET['killed at 12 GiB'])
        record(os.path.join(st, 'real', 'T0', 'snapshot'), 'statot', RESULTS['not run'])
        record(os.path.join(st, 'scale', 'T0'), 'pba', RESULTS['killed at 32 GiB'])
        record(os.path.join(st, 'grid', 'T0'), 'pba_PBA-A1', RESULTS['over time alone'])
        record(os.path.join(st, 'grid', 'T0'), 'pba_PBA-A2_run1_superseded', NOT_YET['not started'])   # no run
        os.makedirs(os.path.join(st, 'grid', 'T0', '.omc', 'state'))                                  # no run
        record(os.path.join(st, 'runs', 'wf_M100_K3_r1001_base_s039'), 'moscot', NOT_YET['not started'])
        r = SC.records_not_yet(st)
        assert r['records'] == 7 and r['count'] == 3
        assert sorted(x['run'] for x in r['refused']) == ['real/T0/keep_0.9_0@pca/cellrank',
                                                          'runs/wf_M100_K3_r1001_base_s039/moscot', 'timed/T0/scrl']
        assert SC.records_not_yet(os.path.join(st, 'none')) == dict(records=0, count=0, refused=[])


def test_a_standing_remedy_not_made():
    """H2 (the coordinating session, 2026-11-29): where rule 1's remedy stands and the remedied run has no folder, there
    is no result yet: refused, never the entrant out of every median as 'no run'."""
    with tempfile.TemporaryDirectory() as tmp:
        inputs, runs, ends, rows = TC.runs_tree(tmp)
        TC.write_run(runs, 'cellrank', 'failed (exit 1)', log=TC.tb(TC.NEGATIVE))      # C8's message: it stands
        with pytest.raises(SC.NotAResultYet) as e:
            SC.shares_at(inputs, runs, 'cellrank', rows, ends)
        assert os.path.join(runs, 'cellrank_remedy_direct') in str(e.value) and e.value.remedy['stands']
        TC.write_run(runs, 'palantir', 'failed (exit 1)', log=TC.tb('MemoryError: no memory'))   # it does not stand
        r = SC.shares_at(inputs, runs, 'palantir', rows, ends)
        assert r['P'] is None and r['remedy']['stands'] is False


def test_unreadable_fields_and_exact_names():
    """H5: an 'exceeded' record without a readable alone, and a kill without a readable cap, are refused as unreadable
    (the reason says so); H6: the attempts and set-aside runs are matched by the drivers' exact naming, so that a real
    tag whose fate's name holds '_run' is kept."""
    with tempfile.TemporaryDirectory() as runs:
        record(runs, 'a', NOT_YET['over time, no alone (stage B)'])
        record(runs, 'b', NOT_YET['killed, no cap (stage B)'])
        assert "'alone' field unreadable" in SC.result_yet(runs, 'a')[1] and 'cap unreadable' in SC.result_yet(runs, 'b')[1]
        for name in ('deplete_Erythroid_runx_0.5_0@pca', 'branch_Ery_run2_0.5_1@pca', 'pba', 'pba_run1_superseded',
                     'cellrank_native_remedy_direct_superseded_c10', 'scrl_run2_superseded', '.omc'):
            os.makedirs(os.path.join(runs, 'tags', name))
        assert SC.run_folders(os.path.join(runs, 'tags')) == ['branch_Ery_run2_0.5_1@pca',
                                                              'deplete_Erythroid_runx_0.5_0@pca', 'pba']
        assert SC.not_a_run('pba_run1_superseded') and not SC.not_a_run('deplete_Erythroid_runx_0.5_0@pca')


def test_an_expected_refusal_only_under_stage_b(monkeypatch):
    """The scorer check's expected refusals (by path) are honoured only under stage B's results: elsewhere the scorer
    stops, so that no confirmation record is read past a refusal."""
    with tempfile.TemporaryDirectory() as tmp:
        inputs, runs, ends, rows = TC.runs_tree(tmp)
        record(runs, 'pba', NOT_YET['not started'])
        monkeypatch.setattr(SC, 'EXPECTED_REFUSALS', {os.path.realpath(os.path.join(runs, 'pba')): 'x'})
        with pytest.raises(SC.ScorerError, match='outside stage B'):
            SC.shares_at(inputs, runs, 'pba', rows, ends)
