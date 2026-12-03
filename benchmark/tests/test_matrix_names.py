"""H1 (the coordinating session, 2026-11-29): the scorer knows which runs the matrix names for the dataset, arm, entrant
and tag it is asked for (score.matrix_runs, its own list), kept equal to the drivers' plan here as GRID_IDS is
(benchmark/staged/real_plan.py's tier1, tier2 and media; window_timed.py's runs at the defaults; the mixing unit's list).
A run the matrix names with no folder raises NotAResultYet ("not made"): a missing default, a missing draw, a missing
depletion, a missing mixing run. A run it does not name is "not in the matrix", never "did not finish": a time-tier
entrant on tier 2 where deviation 5 applies. Guards 1 and 2 (the same ruling's evening): the scorer's confirmation
paths refuse in a process that imported the scorer check, and the decision's own entry refuses without the ledgered
inclusion records."""
import importlib.util
import json
import os
import sys

import numpy as np
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'benchmark', 'staged'))
sys.path.insert(0, os.path.join(ROOT, 'benchmark', 'confirm'))
sys.path.insert(0, HERE)
import score as SC  # noqa: E402
import real_plan as RP  # noqa: E402
import test_confirm_score as TC  # noqa: E402

ENDS = ('Ery/Meg', 'Neu', 'Mono', 'Ba')          # an end whose name is quoted in a tag
END_CELLS = {'Ery/Meg': 50, 'Neu': 40, 'Mono': 40, 'Ba': 10}


def manifest(folder, tier, time_tier=None):
    man = dict(tier=tier, ends=list(ENDS), end_cells=dict(END_CELLS), cells=140)
    if time_tier is not None:
        man['time_tier'] = dict(status=time_tier)
    os.makedirs(folder, exist_ok=True)
    with open(os.path.join(folder, 'manifest.json'), 'w') as fh:
        json.dump(man, fh)
    return man


def no_truth(monkeypatch):
    """The independent reading's R1: a test that asks confirmation() about a real id (C3, laid out as a toy) must never
    reach the loader's data: should H1's check or guard 1 regress, the test fails here instead of reading a truth."""
    def refuse(*a, **k):
        raise AssertionError('this test reads no dataset\'s truth')
    monkeypatch.setattr(SC, 'truth', refuse)
    monkeypatch.setattr(SC, 'Snapshot', lambda *a, **k: refuse())


def layout(monkeypatch, tmp):
    """The scorer's and the drivers' folders in one temporary tree."""
    paths = {k: os.path.join(tmp, k) for k in ('inputs', 'perturbed', 'timed', 'runs', 'superseded')}
    for k, v in paths.items():
        monkeypatch.setitem(SC.PATHS, k, v)
    for k in ('inputs', 'perturbed', 'timed', 'superseded'):
        monkeypatch.setitem(RP.PATHS, k, paths[k])
    monkeypatch.setitem(RP.PATHS, 'runs', paths['runs'])
    monkeypatch.setattr(RP, 'outcome', lambda *a, **k: True)      # every run it depends on finished: all listed
    return paths


def named_by_the_scorer(ds, man, paths, defaults=False):
    """The runs the scorer names on ds, less its defaults (unless asked for) and its runs at 49,116 cells (scale/<id>/:
    window_scale.py's, held equal to it by test_the_drivers_constants), which no plan of real_plan's lists."""
    out = set()
    scale = os.path.normpath(os.path.join(SC.STAGED, 'scale', ds))
    for folder, names in SC.matrix_runs(ds, man).items():
        if not defaults and os.path.normpath(folder) == os.path.normpath(SC.defaults_folder(ds, man['tier'])):
            continue
        if os.path.normpath(folder) == scale:
            continue
        out |= {(os.path.relpath(folder, paths['runs']), n) for n in names}
    return out


def listed_by_the_plan(plan, paths):
    return {(os.path.relpath(runs, paths['runs']), tool) for _, _, runs, tool in plan.lines}


def test_the_drivers_constants():
    import window_timed as WT
    sys.path.insert(0, os.path.join(ROOT, 'benchmark', 'stageb'))
    import matrix_size as M
    assert SC.RERUN == RP.RERUN and set(SC.CLAIM1) == set(RP.CLAIM1) and set(SC.CLAIM23) == set(RP.CLAIM3)
    assert SC.SEEDED == RP.SEEDED and SC.ROOTED == RP.ROOTED and SC.MEDIA == RP.MEDIA
    assert SC.MATRIX_TIER1 == RP.TIER1 and SC.MATRIX_TIER2 == RP.TIER2 and SC.MATRIX_TIER1B == WT.TIER1B
    assert set(WT.CONFIRM) == set(SC.MATRIX_TIER1)
    assert SC.SNAPSHOT_ENTRANTS == M.SNAPSHOT and set(SC.ENTRANTS) == set(M.ENTRANTS) and SC.NATIVE == WT.NATIVE
    import window_scale as WS                          # the runs at 49,116 cells: the confirmation datasets' eleven
    assert SC.MATRIX_SCALE == tuple(d for d, _, _ in WS.DATASETS if d != 'larry')
    by = {}
    for key, _, _ in WS.rows():
        d, name = key.split('/', 1)
        if name not in WS.REMEDIES.values():
            by.setdefault(d, set()).add(name)
    man = dict(tier='1', ends=list(ENDS), end_cells=dict(END_CELLS))
    for d in SC.MATRIX_SCALE:
        assert by[d] == SC.matrix_runs(d, man)[os.path.normpath(os.path.join(SC.STAGED, 'scale', d))]


def test_the_defaults_are_the_timed_parts():
    """window_timed.py's runs at the defaults on each confirmation dataset (its remedies aside: rule 1 names them)."""
    import window_timed as WT
    by = {ds: set(matched) | {f'{x}_native' for x in native} for ds, _, _, matched, native in WT.datasets()}
    for ds in WT.CONFIRM:
        assert by[ds] == SC.matrix_defaults('1 beside' if ds == 'C7' else '1'), ds
    for ds in WT.TIER1B:
        assert by[ds] == SC.matrix_defaults('1b'), ds


def test_tier1_is_the_plans(monkeypatch, tmp_path):
    """real_plan.tier1 (every default finished, the method's seeds listed) on the inputs the scorer names: the same
    runs, and no input the plan would wait for."""
    paths = layout(monkeypatch, str(tmp_path))
    ds = 'C3'
    man = manifest(os.path.join(paths['inputs'], f'{ds}_{SC.L}'), '1')
    for tag in SC.matrix_perturbed('1', man):
        manifest(os.path.join(paths['perturbed'], f'{ds}_{SC.L}', tag), '1')
    plan = RP.Plan(dry=True, read=False)
    RP.tier1(plan, [ds], seeds=True)
    assert not plan.waiting and not plan.further
    assert listed_by_the_plan(plan, paths) == named_by_the_scorer(ds, man, paths)
    # the kinds' draws are section 8.1's, as the stability block counts them
    tags = SC.matrix_perturbed('1', man)
    count = {k: 0 for k in SC.STABILITY_DRAWS['1']}
    for tag in tags:
        k = SC.stability_kind(dict(perturbation=tag))
        if k in count:
            count[k] += 1
    count['method seeds'] = 4
    assert count == SC.STABILITY_DRAWS['1']


@pytest.mark.parametrize('times', ['run (the record has sampling times)', 'not run: no sampling times'])
def test_tier2_is_the_plans(monkeypatch, tmp_path, times):
    paths = layout(monkeypatch, str(tmp_path))
    ds = 'T1'
    man = manifest(os.path.join(paths['inputs'], f'{ds}_{SC.L}'), '2', times)
    for tag in SC.matrix_perturbed('2', man):
        manifest(os.path.join(paths['perturbed'], f'{ds}_{SC.L}', tag), '2')
    plan = RP.Plan(dry=True, read=True)
    RP.tier2(plan, [ds])
    assert not plan.waiting
    assert listed_by_the_plan(plan, paths) == named_by_the_scorer(ds, man, paths, defaults=True)
    not_run = {r.split(': ')[0].split('/')[-1] for r in plan.records}       # deviation 5: recorded as not run
    assert not_run == ({'moscot', 'wot'} if times.startswith('not') else set())


def test_the_media_are_the_plans(monkeypatch, tmp_path):
    paths = layout(monkeypatch, str(tmp_path))
    man = manifest(os.path.join(paths['inputs'], f'C2_{SC.L}'), '1')
    for med in SC.MEDIA:
        manifest(os.path.join(paths['inputs'], f"C2_{med.replace(' ', '_')}_{SC.L}"), '1')
    plan = RP.Plan(dry=True, read=True)
    RP.media(plan)
    media = {x for x in named_by_the_scorer('C2', man, paths) if x[0].startswith('C2/medium_')}
    assert listed_by_the_plan(plan, paths) == media and len(media) == 35


def test_the_mixing_runs_are_the_units():
    """The mixing unit's 84 runs (deviation 6; results/benchmark/staged/mixing_runs_defaults.txt)."""
    path = os.path.join(ROOT, 'results', 'benchmark', 'staged', 'mixing_runs_defaults.txt')
    if not os.path.exists(path):
        pytest.skip('the mixing unit\'s list is not in this tree')
    unit = set()
    for line in open(path):
        if line.strip() and not line.startswith('#'):
            ds, _, runs, tool = line.split()
            assert ds == SC.MIX_DATASET
            unit.add((os.path.basename(runs), tool))
    man = dict(tier='1', ends=list(ENDS), end_cells=dict(END_CELLS))
    real = os.path.join(SC.PATHS['runs'], SC.MIX_DATASET)
    mine = {(os.path.basename(f), n) for f, names in SC.matrix_runs(SC.MIX_DATASET, man).items()
            if os.path.dirname(f) == os.path.normpath(real) and os.path.basename(f).startswith('mix_') for n in names}
    assert unit == mine and len(mine) == 84


# ------------------------------------------------------------------------------------------- not made, raising
def obs(folder, n=5):
    """An input's obs.csv (its cells, their file rows, ends and root) for the scorer's readers."""
    import pandas as pd
    os.makedirs(folder, exist_ok=True)
    pd.DataFrame(dict(cell=np.arange(n), full_cell=np.arange(n), end=['Neu'] * n,
                      is_root=np.arange(n) == 0)).to_csv(os.path.join(folder, 'obs.csv'), index=False)


def toy_dataset(paths, ds, tier='1', time_tier=None, defaults=True):
    """A dataset's snapshot (its manifest, its obs.csv) and, with defaults, every run at the defaults the matrix names,
    made (a record 'failed (exit 1)': a result without shares)."""
    snap = os.path.join(paths['inputs'], f'{ds}_{SC.L}')
    man = manifest(snap, tier, time_tier)
    obs(snap)
    matrix = SC.matrix_runs(ds, man)
    dflt = SC.defaults_folder(ds, tier)
    if defaults:
        for nm in matrix[os.path.normpath(dflt)]:
            TC.write_run(dflt, nm, 'failed (exit 1)')
    D = SC.Dataset(snap, dflt, os.path.join(paths['perturbed'], f'{ds}_{SC.L}'), os.path.join(paths['runs'], ds),
                   np.arange(5), None, list(ENDS), seeds_runs=os.path.join(paths['runs'], ds, 'snapshot'),
                   matrix=matrix)
    return D, man, matrix


def test_a_missing_default_raises(monkeypatch, tmp_path):
    """confirmation(): every run at the defaults the matrix names has its folder before any run is read."""
    paths = layout(monkeypatch, str(tmp_path))
    D, man, matrix = toy_dataset(paths, 'C3')
    dflt = SC.defaults_folder('C3', '1')
    import shutil
    shutil.rmtree(os.path.join(dflt, 'statot_native'))
    with monkeypatch.context() as mp:
        no_truth(mp)
        with pytest.raises(SC.NotAResultYet, match=r'statot_native: not made'):
            SC.confirmation('C3', cleared=True)
    # the same run read through the scorer's lookups
    with pytest.raises(SC.NotAResultYet, match=r'statot_native: not made'):
        SC.shares_named(D.snapshot, dflt, 'statot_native', D.rows, D.ends, D.named(dflt))


def test_a_missing_draw_raises(monkeypatch, tmp_path):
    paths = layout(monkeypatch, str(tmp_path))
    D, man, _ = toy_dataset(paths, 'C3')
    for s in (0, 1, 2):
        TC.write_run(os.path.join(paths['runs'], 'C3', f'keep_0.9_{s}@pca'), 'statot', 'failed (exit 1)')
        obs(os.path.join(paths['perturbed'], f'C3_{SC.L}', f'keep_0.9_{s}@pca'))
    assert D.perturbed('keep_0.9_2@pca', 'statot')['note']            # made (a failed draw): read as one
    with pytest.raises(SC.NotAResultYet, match=r'keep_0.9_3@pca/statot: not made'):
        D.perturbed('keep_0.9_3@pca', 'statot')
    # claim 1's draw on the 2-D UMAP, its run on all cells made (and its input built: M1)
    TC.write_run(os.path.join(paths['runs'], 'C3', 'full@umap2'), 'pba', 'failed (exit 1)')
    obs(os.path.join(paths['perturbed'], f'C3_{SC.L}', 'full@umap2'))
    with pytest.raises(SC.NotAResultYet, match=r'keep_0.9_0@umap2/pba: not made'):
        D.perturbed('keep_0.9_0@umap2', 'pba')
    # a method's own seed
    with pytest.raises(SC.NotAResultYet, match=r'snapshot/scrl_seed2: not made'):
        D.seed('scrl', 2)


def test_a_missing_depletion_raises(monkeypatch, tmp_path):
    paths = layout(monkeypatch, str(tmp_path))
    D, man, _ = toy_dataset(paths, 'C3')
    q = SC.quote_end('Ery/Meg')
    first = SC.CLAIM23[0]
    for s in (0, 1):                                    # draw 2 of the end cluster's depletion never made
        for tool in SC.CLAIM23:
            TC.write_run(os.path.join(paths['runs'], 'C3', f'deplete_{q}_0.5_{s}@pca'), tool, 'failed (exit 1)')
    with pytest.raises(SC.NotAResultYet, match=rf'deplete_{q}_0.5_2@pca/{first}: not made'):
        SC.claim3(D, [('deplete', 'Ery/Meg')])
    # without a list (the discovery data, stage B's expectation in the check) an absent draw is still read as before
    D.matrix = None
    assert SC.claim3(D, [('deplete', 'Neu')])[first]['left_out']['deplete:Neu'] == {0: 'no run', 1: 'no run',
                                                                                      2: 'no run'}


def test_a_missing_mixing_run_raises(monkeypatch, tmp_path):
    paths = layout(monkeypatch, str(tmp_path))
    D, man, matrix = toy_dataset(paths, SC.MIX_DATASET)
    for f, names in matrix.items():                     # every mixing run made but one
        if os.path.basename(f).startswith('mix_'):
            obs(os.path.join(paths['perturbed'], f'{SC.MIX_DATASET}_{SC.L}', os.path.basename(f)))
            for nm in names:
                TC.write_run(f, nm, 'failed (exit 1)')
    os.rename(os.path.join(paths['runs'], SC.MIX_DATASET, 'mix_0.25_1@pca', 'pba'),
              os.path.join(paths['runs'], SC.MIX_DATASET, 'mix_0.25_1@pca', 'pba_moved'))
    with pytest.raises(SC.NotAResultYet, match=r'mix_0.25_1@pca/pba: not made'):
        SC.mixing_block(D, D.snapshot, D.rows, None)
    with pytest.raises(SC.NotAResultYet, match=r'mix_0.25_1@pca/pba: not made'):
        SC.mixing_index(D)
    # no mixing input built at all: the matrix still names its runs
    import shutil
    for f in matrix:
        if os.path.basename(f).startswith('mix_'):
            shutil.rmtree(f)
    with pytest.raises(SC.NotAResultYet, match=r'mix_0.1_0@pca/cellrank: not made'):
        SC.mixing_block(D, D.snapshot, D.rows, None)


def test_a_time_tier_entrant_outside_the_matrix(monkeypatch, tmp_path):
    """Deviation 5: on tier 2 without sampling times, moscot and Waddington-OT are not in the matrix (the drivers
    record them as not run): with no folder, the scorer reads 'not in the matrix' and does not raise; with times they
    are named, and a missing one is not made."""
    paths = layout(monkeypatch, str(tmp_path))
    D, man, matrix = toy_dataset(paths, 'T1', '2', 'not run: no sampling times')
    rec = D.at(None, 'moscot')
    assert rec['P'] is None and rec['verdict'] == SC.NOT_IN_MATRIX and rec['verdicts'] == {'moscot': SC.NOT_IN_MATRIX}
    assert SC.absent(D.defaults, 'wot', D.named(D.defaults)) == SC.NOT_IN_MATRIX
    assert 'did not finish' not in json.dumps(SC.jsonable(rec))
    assert not [p for p in SC.runs_not_made('T1', man) if os.path.dirname(p) == os.path.normpath(D.defaults)]
    D2, man2, _ = toy_dataset(paths, 'T2', '2', 'run (the record has sampling times)', defaults=False)
    with pytest.raises(SC.NotAResultYet, match=r'snapshot/moscot: not made'):
        D2.at(None, 'moscot')
    assert os.path.join(D2.defaults, 'moscot') in SC.runs_not_made('T2', man2)
    # a run the matrix names nowhere on the dataset (tier 1b has no perturbed input): not in the matrix
    D3, _, _ = toy_dataset(paths, 'B1', '1b')
    assert D3.at('keep_0.9_0@pca', 'cellrank')['verdict'] == SC.NOT_IN_MATRIX
    out = SC.claim3(D3, [('deplete', 'Neu')])
    assert out['cellrank']['not_in_the_matrix'] == ['deplete:Neu'] and out['cellrank']['R_B'] is None


def test_stability_refuses_a_draw_without_its_record():
    pert = [dict(perturbation=f'keep_0.9_{s}@pca', tool='pba', scale_free_change=0.1, covered_in_both=1.0)
            for s in range(9)]
    assert SC.stability(pert, '1')['keep 0.9 @pca']['entrants']['pba']['draws'] == 10     # padded, without a list
    with pytest.raises(SC.NotAResultYet, match='a draw of the matrix without its record'):
        SC.stability(pert, '1', named=True)


# ------------------------------------------------------------------------------------------------ guards 1 and 2
def test_guard1_after_the_check_is_imported(monkeypatch, tmp_path):
    """The scorer check imported in the same process sets stage B's expectations; every confirmation path refuses
    (a confirmation dataset scored, the pass of records, the simulations' and the decision's entries)."""
    paths = layout(monkeypatch, str(tmp_path))
    toy_dataset(paths, 'C3')
    no_truth(monkeypatch)
    import shutil
    shutil.rmtree(os.path.join(SC.defaults_folder('C3', '1'), 'wot'))
    monkeypatch.setattr(SC, 'EXPECTED_REFUSALS', SC.EXPECTED_REFUSALS)       # restored after the test
    monkeypatch.setattr(SC, 'ATTEMPT', SC.ATTEMPT)
    with pytest.raises(SC.NotAResultYet, match='wot: not made'):     # before: the dataset is read, up to H1's check
        SC.confirmation('C3', cleared=True)
    spec = importlib.util.spec_from_file_location('score_check_guard1',
                                                  os.path.join(ROOT, 'benchmark', 'confirm', 'score_check.py'))
    spec.loader.exec_module(importlib.util.module_from_spec(spec))
    assert SC.EXPECTED_REFUSALS and SC.ATTEMPT.pattern != SC.DRIVERS_ATTEMPT
    for call in (lambda: SC.confirmation('C3', cleared=True), lambda: SC.records_not_yet(str(tmp_path))):
        with pytest.raises(SC.ScorerError, match='guard 1') as e:
            call()
        assert not isinstance(e.value, SC.NotAResultYet)
    import simulations
    import decision
    with pytest.raises(SC.ScorerError, match='guard 1'):
        simulations.main()
    monkeypatch.setattr(decision, 'INCLUSION_DIR', str(tmp_path))      # guard 2 passed (test_decision sets it None)
    with pytest.raises(SC.ScorerError, match='guard 1'):
        decision.main()


def test_guard2_the_decision_reads_the_ledgered_inclusion(monkeypatch):
    import decision
    monkeypatch.setattr(decision, 'INCLUSION_DIR', None)
    with pytest.raises(RuntimeError, match='INCLUSION_DIR is None'):
        decision.main()


# ------------------------------------------------- the coordinating session's findings K1-K4 (2026-11-30)
def test_k1_tier1b_claim1_not_in_the_matrix(monkeypatch, tmp_path):
    """K1: on tier 1b the matrix names no run on all cells in either UMAP: claim 1, its 3-D UMAP beside and the
    minimum of 5's claim 1 are written as not in the matrix, and decide.claim1_dataset is never called on them."""
    m = TC.toy_reading()
    rng = np.random.default_rng(5)
    with TC.Toy(m):
        paths = layout(monkeypatch, str(tmp_path))
        monkeypatch.setitem(SC.PATHS, 'out', os.path.join(str(tmp_path), 'out'))
        snapf = os.path.join(paths['inputs'], f'T0_{SC.L}')
        TC.toy_snapshot(m, 1500, snapf, tamper=lambda obs, man: man.update(tier='1b'))
        n = len(SC.read_obs(snapf))
        np.save(os.path.join(snapf, 'pca50.npy'), rng.normal(size=(n, 6)).astype(np.float32))
        np.save(os.path.join(snapf, 'dpt.npy'), rng.random(n))
        TC.fill_the_matrix('T0', snapf)                 # tier 1b: its 15 runs at the defaults, nothing under real/

        def never(*a, **k):
            raise AssertionError('decide.claim1_dataset called on a block outside the matrix')
        monkeypatch.setattr(SC.DEC, 'claim1_dataset', never)
        out = SC.confirmation('T0', cleared=True)
    for block in (out['claim1'], out['claim1_umap3_beside'], out['beside_min5']['claim1']):
        assert block['not_in_the_matrix'] is True and block['note'].startswith(SC.NOT_IN_MATRIX)
    assert out['perturbed'] == [] and out['not_in_the_matrix'] == []
    assert all(r['not_in_the_matrix'] and r['R_B'] is None for r in out['claim3'].values())


def test_k1_tier2_its_umap_seeds_and_3d_umap(monkeypatch, tmp_path):
    """K1 on tier 2: no 3-D UMAP and no UMAP seed 1-4 in the matrix. claim1_beside names the seeds as not in the
    matrix and counts none of them among those section 6.1 leaves out; its draws, named and made, are counted."""
    paths = layout(monkeypatch, str(tmp_path))
    D, man, matrix = toy_dataset(paths, 'T1', '2', 'not run: no sampling times')
    for tool in SC.CLAIM1:
        TC.write_run(os.path.join(paths['runs'], 'T1', 'full@umap2'), tool, 'failed (exit 1)')
        for d in range(10):
            TC.write_run(os.path.join(paths['runs'], 'T1', f'keep_0.9_{d}@umap2'), tool, 'failed (exit 1)')
    for tag in ['full@umap2'] + [f'keep_0.9_{d}@umap2' for d in range(10)]:     # their inputs built (M1)
        obs(os.path.join(paths['perturbed'], f'T1_{SC.L}', tag))
    out = SC.claim1_beside(D)
    for tool in SC.CLAIM1:
        r = out[tool]
        assert r['not_in_the_matrix']['seeds'] == [f'full@umap2_{k}' for k in SC.UMAP_SEEDS]
        assert r['not_in_the_matrix']['draws'] == [] and r['left_out']['seeds'] == {}
        assert r['seeds_with_a_value'] == 0 and len(r['left_out']['draws']) == 10        # made and failed: counted
    assert not any(D.in_matrix('full@umap3', t) for t in SC.CLAIM1)
    assert all(D.in_matrix('full@umap2', t) for t in SC.CLAIM1)


def test_k1_the_decision_reads_claim1_on_tiers_1_and_2_only():
    import copy
    import test_decision as TD
    import decision as DN
    sc, sims = TD.scores(), TD.simulations()
    one = next(d for d in DN.TIER1 if d in sc)
    sc['B1'] = copy.deepcopy(sc[one])                  # a tier-1b result with a claim 1 block: never read
    got = DN.decision(sc, sims)
    assert 'B1' not in got['claim1']['datasets']
    c1, _ = DN.claim1_datasets({'X': {'claim1': SC.outside_block('x')}}, ['X'])
    assert c1 == {}
    u = DN.claim1_umap3({'T1': {'claim1_umap3_beside': SC.outside_block('x')},
                         'C1': {'claim1_umap3_beside': {'decision': {'L': 0.5}}}}, ['T1', 'C1'])
    assert u['L'] == {'T1': None, 'C1': 0.5} and u['not_in_the_matrix'] == ['T1'] and u['datasets_with_an_L'] == 1


def test_k2_the_minimum_of_5_has_the_list():
    import inspect
    src = inspect.getsource(SC.confirmation)
    assert src.count("seeds_runs=os.path.join(PATHS['runs'], ds, 'snapshot'), matrix=matrix)") == 2      # D and D5


def test_k3_a_native_run_not_in_the_matrix_is_not_made():
    assert not SC.native_made(dict(run=None, verdicts={'cellrank_native': SC.NOT_IN_MATRIX}))
    assert not SC.native_made(dict(run=None, verdicts={'cellrank_native': 'no run'}))
    assert SC.native_made(dict(run=None, verdicts={'cellrank_native': 'failed (exit 1)'}))


def test_k4_claim1_simulated_raises_for_an_entrant_not_made(tmp_path):
    """K4: every run claim 1 reads on a simulated member is named by sims.sh; an absent one is not made."""
    name = 'wf_M100_K3_r1001_base_s039'
    member = tmp_path / 'sims' / name
    member.mkdir(parents=True)
    (member / 'manifest.json').write_text(json.dumps(dict(ends=['F0', 'F1'], seed=1001)))
    obs(str(member))
    defaults, runs = str(tmp_path / 'runs' / name), str(tmp_path / 'runs')
    with pytest.raises(SC.NotAResultYet, match=rf'{name}/cellrank: not made'):
        SC.claim1_simulated(str(member), np.arange(5), defaults, str(tmp_path / 'inputs'), runs)
    for tool in SC.CLAIM1:
        TC.write_run(defaults, tool, 'failed (exit 1)')
    with pytest.raises(SC.NotAResultYet, match=rf'{name}@umap2/cellrank: not made'):
        SC.claim1_simulated(str(member), np.arange(5), defaults, str(tmp_path / 'inputs'), runs)


def test_k4_the_triplets_raise_for_claim3s_entrant_not_made(monkeypatch, tmp_path):
    sys.path.insert(0, os.path.join(ROOT, 'benchmark', 'stagec'))
    import score_triplet as ST
    monkeypatch.setattr(ST, 'RUNS', str(tmp_path / 'runs'))
    M = ST.Member.__new__(ST.Member)
    M.folder, M.name, M.n, M.ends = str(tmp_path / 'member'), 'm_base_s039', 5, ['F0', 'F1']
    obs(M.folder)                                       # the member's cells (Snapshot's full_cell)
    os.makedirs(os.path.join(str(tmp_path / 'runs'), M.name))
    with pytest.raises(SC.NotAResultYet, match='m_base_s039/pba: not made'):
        M.shares('pba', np.arange(3))
    P, why = M.shares('moscot', np.arange(3))           # the time tier beside: named on the beside seeds only
    assert P is None and why


def sims_sh_plan():
    """sims.sh's own members by stage (its functions run in bash, its arrays and stage commands read from it)."""
    import re
    import subprocess
    src = open(os.path.join(ROOT, 'benchmark', 'staged', 'sims.sh')).read()
    block = src[src.index('TOOLS7=('):src.index('todo_of() {')]
    script = ('OUT=/x; SIMS=$OUT/sims; RUNS=$OUT/runs; LOG=/dev/null\n' + block +
              '\necho "#hidden"; hidden_members; echo "#calibrated"; calibrated_members; echo "#time"; time_tier_members'
              '\necho "#acc"; accuracy_bases "${ACC_SEEDS[@]}"; echo "#rest"; accuracy_bases "${ACC_REST[@]}"'
              '\necho "#c1"; claim1_inputs; echo "#tools"; echo "${TOOLS7[*]}"; echo "${TIME_TIER[*]}"; echo "${TOOLS_C1[*]}"')
    env = {k: v for k, v in os.environ.items() if k != 'STAGED_TRIAL_SEEDS'}
    out = subprocess.run(['bash', '-c', script], capture_output=True, text=True, env=env, check=True).stdout
    part, lines = None, {}
    for ln in out.splitlines():
        if ln.startswith('#'):
            part = ln[1:]
            lines[part] = []
        elif ln.strip():
            lines[part].append(ln.strip())
    tools7, time_tier, tools_c1 = (tuple(x.split()) for x in lines['tools'])
    # each stage's tools as sims.sh's case arms give them
    for arm in ('hidden_members | xargs -P 3 -I{} bash "$0" member {} "${TOOLS7[@]}"',
                'calibrated_members | xargs -P 3 -I{} bash "$0" member {} "${TOOLS7[@]}"',
                'time_tier_members | xargs -P 3 -I{} bash "$0" member {} "${TIME_TIER[@]}"',
                'accuracy_bases "${ACC_SEEDS[@]}" | xargs -P 3 -I{} bash "$0" member {} slingshot',
                'accuracy_bases "${ACC_REST[@]}" | xargs -P 3 -I{} bash "$0" member {} moscot wot',
                'accuracy_bases "${ACC_SEEDS[@]}" | xargs -P 1 -I{} bash "$0" member {} prescient',
                'claim1_inputs | xargs -P 3 -I{} bash "$0" member {} "${TOOLS_C1[@]}"'):
        assert arm in src, arm
    plan = {}
    for part, tools in (('hidden', tools7), ('calibrated', tools7), ('time', time_tier),
                        ('acc', ('slingshot', 'prescient')), ('rest', ('moscot', 'wot')), ('c1', tools_c1)):
        for ln in lines[part]:
            plan.setdefault(os.path.basename(ln), set()).update(tools)
    assert re.search(r'TOOLS7=\(([^)]*)\)', src).group(1).split() == list(SC.SIMS_TOOLS7) == list(tools7)
    return {k: frozenset(v) for k, v in plan.items()}, (tools7, time_tier, tools_c1)


def test_k4_the_simulated_members_plan_is_sims_sh():
    plan, (tools7, time_tier, tools_c1) = sims_sh_plan()
    assert tools7 == SC.SIMS_TOOLS7 and time_tier == SC.SIMS_TIME_TIER and tools_c1 == SC.SIMS_TOOLS_C1
    assert plan == SC.sims_plan()
    counts = {}
    for name, tools in plan.items():
        kind = 'input' if ('@' in name or '+' in name) else name.split('_')[-2]
        counts.setdefault(kind, set()).add(len(tools))
    assert counts == {'base': {7, 11}, 'changed': {7, 9}, 'thinned': {7, 9}, 'input': {4}}     # as the disk holds them


def test_k4_the_third_count(tmp_path):
    runs = tmp_path / 'runs'
    plan = SC.sims_plan()
    name = sorted(plan)[0]
    for tool in plan[name]:
        (runs / name / tool).mkdir(parents=True)
    missing = SC.sims_runs_not_made(str(tmp_path))
    assert not [p for p in missing if os.path.basename(os.path.dirname(p)) == name]
    assert len(missing) == sum(len(v) for v in plan.values()) - len(plan[name])



# ------------------------------------------------------------ the independent reading's findings (2026-11-30)
def test_the_runs_at_49116_are_read_through_the_list(monkeypatch, tmp_path):
    """The reading's finding: the runs at 49,116 cells are matrix runs (scale/<id>/, window_scale.py); with the list a
    missing one is not made, never an entrant leaving the comparison; without it, read as before."""
    import types
    monkeypatch.setattr(SC, 'Snapshot', lambda inputs: types.SimpleNamespace(n=10))
    monkeypatch.setattr(SC, 'reference', lambda *a, **k: None)
    monkeypatch.setattr(SC, 'Accuracy', lambda *a, **k: None)
    monkeypatch.setattr(SC, 'claim2_condition', lambda acc: dict(cov_my=0.1, holds=True, cov_my_ci95=[0.01, 0.2]))
    monkeypatch.setattr(SC, 'rows_with_verdict', lambda *a, **k: None)
    runs = str(tmp_path / 'scale' / 'C3')
    os.makedirs(runs)
    t = dict(rows=np.arange(5), ends=list(ENDS))
    with pytest.raises(SC.NotAResultYet, match='scale/C3/cellrank: not made'):
        SC.claim2_values_at(t, str(tmp_path / 'inputs'), runs, named=frozenset(SC.ENTRANTS))
    assert SC.shares_named(str(tmp_path / 'inputs'), runs, 'pba', np.arange(5), list(ENDS), None)['verdict'] == \
        'no input'


def test_r3_every_mediums_run_checked_first(monkeypatch, tmp_path):
    """R3: a medium entering no estimate (Epo, SCF) has its runs named too: each is checked before any truth is read."""
    paths = layout(monkeypatch, str(tmp_path))
    no_truth(monkeypatch)
    man = dict(tier='1', ends=list(ENDS), end_cells=dict(END_CELLS))
    matrix = SC.matrix_runs('C2', man)
    for f, names in matrix.items():
        if os.path.basename(f).startswith('medium_') and not f.endswith('medium_Epo'):
            for nm in names:
                TC.write_run(f, nm, 'failed (exit 1)')
    with pytest.raises(SC.NotAResultYet, match=f'medium_Epo/{sorted(SC.CLAIM23)[0]}: not made'):
        SC.cytokine_block(matrix=matrix)


def test_r5_a_stray_folder_outside_the_list(monkeypatch, tmp_path):
    """R5: claim 3 tells a run of the matrix by the list: a folder under a condition the list does not name (tier 1b)
    is outside the matrix and unread, never a 'partly named' condition."""
    paths = layout(monkeypatch, str(tmp_path))
    D, _, _ = toy_dataset(paths, 'B1', '1b')
    TC.write_run(os.path.join(paths['runs'], 'B1', 'deplete_Neu_0.5_1@pca'), SC.CLAIM23[0], 'finished')
    out = SC.claim3(D, [('deplete', 'Neu')])
    assert all(r['not_in_the_matrix'] == ['deplete:Neu'] for r in out.values())


# ------------------------------------------------------ the list's guard (the coordinating session, 2026-11-30, ask 3)
def test_the_list_guard():
    """matrix_listed: a list of None stops the scorer with the place named; a list, even one naming nothing, passes."""
    with pytest.raises(SC.ScorerError, match=r'here: no list of the runs the matrix names'):
        SC.matrix_listed('here', None)
    lst = frozenset({'a'})
    assert SC.matrix_listed('here', lst) is lst and SC.matrix_listed('here', frozenset()) == frozenset()


def tier1b_toy(monkeypatch, tmp_path):
    """test_k1_tier1b_claim1_not_in_the_matrix's toy: T0 laid out as tier 1b with every run the matrix names made."""
    m = TC.toy_reading()
    rng = np.random.default_rng(5)
    paths = layout(monkeypatch, str(tmp_path))
    monkeypatch.setitem(SC.PATHS, 'out', os.path.join(str(tmp_path), 'out'))
    snapf = os.path.join(paths['inputs'], f'T0_{SC.L}')
    return m, snapf, rng


@pytest.mark.parametrize('place', ['the matrix', 'the runs at the defaults and the native arm', 'D', 'D5'])
def test_confirmation_reads_through_no_dataset_without_its_list(monkeypatch, tmp_path, place):
    """The coordinating session's ask 3: confirmation() cannot read through a list of None. Planted at each place it
    builds or takes one (the matrix itself; the runs at the defaults, the native arm's among them; D; D5), the scorer
    stops there with the place named, before the runs that list would cover are read."""
    m, snapf, rng = tier1b_toy(monkeypatch, tmp_path)
    with TC.Toy(m):
        TC.toy_snapshot(m, 1500, snapf, tamper=lambda obs, man: man.update(tier='1b'))
        n = len(SC.read_obs(snapf))
        np.save(os.path.join(snapf, 'pca50.npy'), rng.normal(size=(n, 6)).astype(np.float32))
        np.save(os.path.join(snapf, 'dpt.npy'), rng.random(n))
        TC.fill_the_matrix('T0', snapf)
        orig = SC.matrix_runs
        if place == 'the matrix':
            monkeypatch.setattr(SC, 'matrix_runs', lambda ds, man: None)
        elif place.startswith('the runs at the defaults'):
            monkeypatch.setattr(SC, 'matrix_runs', lambda ds, man: {
                k: v for k, v in orig(ds, man).items()
                if os.path.normpath(k) != os.path.normpath(SC.defaults_folder(ds, man['tier']))})
        else:
            built = []
            base = SC.Dataset

            class NoList(base):
                def __init__(self, *a, **k):
                    super().__init__(*a, **k)
                    built.append(self)
                    if len(built) == (1 if place == 'D' else 2):
                        self.matrix = None            # planted: a Dataset whose list is gone
            monkeypatch.setattr(SC, 'Dataset', NoList)
        with pytest.raises(SC.ScorerError, match=rf'T0: {place}\b.*: no list of the runs the matrix names'):
            SC.confirmation('T0', cleared=True)
        monkeypatch.setattr(SC, 'matrix_runs', orig)
        monkeypatch.setattr(SC, 'Dataset', SC.Dataset if place in ('the matrix',) or
                            place.startswith('the runs') else base)
        assert SC.confirmation('T0', cleared=True)['dataset'] == 'T0'        # unplanted: read to the end


def test_the_runs_at_49116_need_their_list(monkeypatch, tmp_path):
    """The runs at 49,116 cells (larger_values): on a dataset the matrix runs there, its list must be given (a planted
    None stops the scorer), and with it a run it names without a folder is not made; on any other dataset the matrix
    runs nothing at that size, so nothing there is read (no list by design: NOT_RUN). No truth is read in either."""
    layout(monkeypatch, str(tmp_path))
    no_truth(monkeypatch)
    monkeypatch.setattr(SC, 'STAGED', str(tmp_path / 'staged'))
    man = dict(tier='1', ends=list(ENDS), end_cells=dict(END_CELLS))
    matrix = SC.matrix_runs('C3', man)
    scale = os.path.normpath(os.path.join(SC.STAGED, 'scale', 'C3'))
    assert matrix[scale]                                          # the list names the eleven there
    without = {k: v for k, v in matrix.items() if os.path.normpath(k) != scale}
    with pytest.raises(SC.ScorerError, match=r'C3: the runs at 49,116 cells: no list'):
        SC.larger_values('C3', without, None, {})
    with pytest.raises(SC.NotAResultYet, match=r'scale/C3/\w+: not made'):
        SC.larger_values('C3', matrix, None, {})
    os.makedirs(os.path.join(SC.STAGED, 'scale', 'C1', 'scrl'))   # a stray folder where the matrix runs nothing
    assert SC.larger_values('C1', SC.matrix_runs('C1', man), None, {}) == (SC.DEC.NOT_RUN, None)


def test_the_cytokine_block_and_the_grid_take_their_lists(monkeypatch):
    """The cytokine block is handed the dataset's matrix through the guard, and the settings grid its plan's list: a
    planted None stops the scorer there."""
    import inspect
    src = inspect.getsource(SC.confirmation)
    assert "out['cytokine'] = cytokine_block(matrix=matrix_listed(f'{ds}: the cytokine block', matrix))" in src
    assert src.index("matrix = matrix_listed(f'{ds}: the matrix', matrix_runs(ds, man))") < src.index('cytokine_block(')
    monkeypatch.setattr(SC, 'grid_runs', lambda ds: None)
    with pytest.raises(SC.ScorerError, match=r'C2: the settings grid: no list'):
        SC.grid_block(None, '/nonexistent', 'C2')


# ----------------------------------------------- M1 to M4 (the coordinating session's reading of the heads, 2026-11-30)
def test_m1_a_named_runs_input_not_built_stops_the_scorer(monkeypatch, tmp_path):
    """M1: under the list, a run the matrix names whose input is not built raises NotAResultYet with the input named,
    through Dataset.at and through claim 1: never 'no input' and a draw without a value."""
    paths = layout(monkeypatch, str(tmp_path))
    D, man, _ = toy_dataset(paths, 'C3')
    pert, runs = os.path.join(paths['perturbed'], f'C3_{SC.L}'), os.path.join(paths['runs'], 'C3')
    TC.write_run(os.path.join(runs, 'keep_0.9_0@pca'), 'statot', 'failed (exit 1)')     # made; its input not built
    with pytest.raises(SC.NotAResultYet, match=r'keep_0.9_0@pca/statot: its input \S*keep_0.9_0@pca is not built'):
        D.at('keep_0.9_0@pca', 'statot')
    obs(os.path.join(pert, 'keep_0.9_0@pca'))
    assert D.at('keep_0.9_0@pca', 'statot')['P'] is None                                  # built: read (a failed run)
    # claim 1: every run it reads made, every input built but one draw's
    for tool in SC.CLAIM1:
        TC.write_run(os.path.join(runs, 'full@umap2'), tool, 'failed (exit 1)')
        for s in SC.DRAWS_90:
            for sp in ('pca', 'umap2'):
                TC.write_run(os.path.join(runs, f'keep_0.9_{s}@{sp}'), tool, 'failed (exit 1)')
    obs(os.path.join(pert, 'full@umap2'))
    for s in SC.DRAWS_90:
        for sp in ('pca', 'umap2'):
            if (s, sp) != (4, 'umap2'):
                obs(os.path.join(pert, f'keep_0.9_{s}@{sp}'))
    with pytest.raises(SC.NotAResultYet, match=r'keep_0.9_4@umap2/\w+: its input \S*keep_0.9_4@umap2 is not built'):
        SC.claim1(D)
    obs(os.path.join(pert, 'keep_0.9_4@umap2'))
    ratios, runs_, detail = SC.claim1(D)                                                  # all built: read
    assert set(ratios) == set(SC.CLAIM1) and all(len(r) == len(SC.DRAWS_90) for r in ratios.values())


def test_m1_without_a_list_as_before(monkeypatch, tmp_path):
    """M1 applies under a list only: the discovery data (no list) read a missing input as before ('no input')."""
    paths = layout(monkeypatch, str(tmp_path))
    snap, runs = os.path.join(paths['inputs'], f'X_{SC.L}'), os.path.join(paths['runs'], 'X')
    obs(snap)
    TC.write_run(os.path.join(runs, 'keep_0.9_0@pca'), 'statot', 'failed (exit 1)')
    D = SC.Dataset(snap, os.path.join(runs, 'snapshot'), os.path.join(paths['perturbed'], f'X_{SC.L}'), runs,
                   np.arange(5), None, list(ENDS))
    r = D.at('keep_0.9_0@pca', 'statot')
    assert r['verdict'] == 'no input' and r['P'] is None


def test_m1_the_snapshot_at_49116_not_built_stops_the_scorer(monkeypatch, tmp_path):
    """M1 at the larger size: on a dataset the matrix runs at 49,116 cells, every run it names there made and the
    snapshot not built raises (never NOT_RUN, never the dataset left out in silence); NOT_RUN is only for a dataset
    outside MATRIX_SCALE. No truth is read."""
    layout(monkeypatch, str(tmp_path))
    no_truth(monkeypatch)
    monkeypatch.setattr(SC, 'STAGED', str(tmp_path / 'staged'))
    man = dict(tier='1', ends=list(ENDS), end_cells=dict(END_CELLS))
    for ds in SC.MATRIX_SCALE:
        matrix = SC.matrix_runs(ds, man)
        scale = os.path.join(SC.STAGED, 'scale', ds)
        for nm in matrix[os.path.normpath(scale)]:
            TC.write_run(scale, nm, 'failed (exit 1)')                 # every run the list names there made
        with pytest.raises(SC.NotAResultYet, match=rf'{ds}_49116: the snapshot at 49,116 cells .* is not built'):
            SC.larger_values(ds, matrix, None, {})
    for ds in ('C1', 'C4', 'C7', 'C8'):
        assert ds not in SC.MATRIX_SCALE
        assert SC.larger_values(ds, SC.matrix_runs(ds, man), None, {}) == (SC.DEC.NOT_RUN, None)


def test_m2_claim1_reads_only_the_draws_the_list_names(monkeypatch, tmp_path):
    """M2: under a list, a draw claim 1 is asked for that the list does not name stops the scorer before any read (a
    ScorerError naming the draw), never a draw without a ratio; without a list, as before."""
    paths = layout(monkeypatch, str(tmp_path))
    D, man, matrix = toy_dataset(paths, 'C3')
    runs = os.path.join(paths['runs'], 'C3')
    for s in SC.DRAWS_90:                                 # the plan names every draw claim 1 reads on tier 1
        for sp in ('pca', 'umap2'):
            assert all(D.in_matrix(f'keep_0.9_{s}@{sp}', t) for t in SC.CLAIM1)
    for s in SC.DRAWS_UMAP3:
        assert all(D.in_matrix(f'keep_0.9_{s}@umap3', t) for t in SC.CLAIM1)
    gone = os.path.normpath(os.path.join(runs, 'keep_0.9_3@umap2'))
    D.matrix = {k: v for k, v in D.matrix.items() if k != gone}         # one draw's folder taken out of the list
    with pytest.raises(SC.ScorerError, match=r'the draw keep_0.9_3@umap2 of \w+ is not one the matrix names \(M2\)'):
        SC.claim1(D)
    assert D._cache == {}                                                # nothing read before the check
    D.matrix = None                                                      # without a list: read as before
    ratios, _, _ = SC.claim1(D)
    assert set(ratios) == set(SC.CLAIM1)


def test_m2_claim1_simulated_passes_its_list(tmp_path):
    """M2 with K4: claim1_simulated's list names its one draw in its three folders, so the check passes; every run made
    and every input built, it is read; one input not built is not a result yet (M1)."""
    name = 'wf_M100_K3_r1001_base_s039'
    member = tmp_path / 'sims' / name
    member.mkdir(parents=True)
    (member / 'manifest.json').write_text(json.dumps(dict(ends=['F0', 'F1'], seed=1001)))
    obs(str(member))
    defaults, runs, inputs = str(tmp_path / 'runs' / name), str(tmp_path / 'runs'), str(tmp_path / 'inputs')
    tags = (f'{name}@umap2', f'{name}+keep_0.9_0@pca', f'{name}+keep_0.9_0@umap2')
    for tool in SC.CLAIM1:
        TC.write_run(defaults, tool, 'failed (exit 1)')
        for tag in tags:
            TC.write_run(os.path.join(runs, tag), tool, 'failed (exit 1)')
    for tag in tags[:2]:
        obs(os.path.join(inputs, tag))
    with pytest.raises(SC.NotAResultYet, match=rf'{name}\+keep_0.9_0@umap2/\w+: its input'):
        SC.claim1_simulated(str(member), np.arange(5), defaults, inputs, runs)
    obs(os.path.join(inputs, tags[2]))
    got = SC.claim1_simulated(str(member), np.arange(5), defaults, inputs, runs)
    assert got['seed'] == 1001 and set(got['entrants']) == set(SC.CLAIM1)


def test_m3_grid_dev_reads_its_list_through_the_guard():
    """M3: grid_dev hands grid_halves and grid_rows the plan's list through matrix_listed (never None); the 42 names on
    the culture and on CellTag."""
    import inspect
    src = inspect.getsource(SC.grid_dev)
    assert src.count("named=matrix_listed(f'{ds}: the settings grid', grid_runs(ds))") == 2
    assert 'named=grid_runs(ds)' not in src
    assert all(len(SC.grid_runs(ds)) == 42 for ds in ('larry', 'celltag'))


def test_m4_the_graph_overlap_by_the_list(monkeypatch, tmp_path):
    """M4: on tier 2 the 3-D UMAP and the 2-D UMAP's seed alone, which the list does not name, are written as not in
    the matrix (outside_block's form), not as nothing made; the principal components and the 2-D UMAP are read. On
    tier 1 nothing of the overlap is outside the matrix."""
    paths = layout(monkeypatch, str(tmp_path))
    D2, _, _ = toy_dataset(paths, 'T1', '2', 'not run: no sampling times')
    out = SC.graph_overlaps(D2)
    for k in ('umap3', 'umap2_seed_alone'):
        assert out[k]['not_in_the_matrix'] is True and out[k]['note'].startswith(SC.NOT_IN_MATRIX), k
    for k in ('pca', 'umap2'):
        assert 'not_in_the_matrix' not in out[k] and out[k]['draws'] == {} and out[k]['mean_over_draws'] is None
    assert out['inputs_without_a_graph'] == []
    D1, _, _ = toy_dataset(paths, 'C3')
    out = SC.graph_overlaps(D1)
    assert not any(isinstance(v, dict) and v.get('not_in_the_matrix') for v in out.values())
    assert set(out) == {'pca', 'umap2', 'umap3', 'umap2_seed_alone', 'inputs_without_a_graph'}
    out = SC.graph_overlaps(SC.Dataset(D1.snapshot, D1.defaults, D1.inputs_root, D1.runs_root, D1.rows, None,
                                       D1.ends))           # the discovery data: no list, every space read as before
    assert not any(isinstance(v, dict) and v.get('not_in_the_matrix') for v in out.values())
