"""The independent reading of H1 and guards 1 and 2 (2026-11-30, stage-e-claim2 at 8a27d802, brought to 0e362f12: K1-K4,
R1-R5, the runs at 49,116 cells, the grid's list, the list's guard, M1-M4): its suggested tests, each written against a
planted fault that benchmark/tests/test_matrix_names.py and the rest of the suite let pass (the faults named in each
test's docstring). Synthetic folders only: no real dataset id reaches score.truth() here (tier 1 and 1b use
test_confirm_score's toy file registered as T0; the tier-2 toy reads no truth; the C3 of the guard test stops at guard 1
or at its missing manifest). The reading's findings R2 and R3, strict xfails at 8a27d802, are fixed at 0e362f12 and
are plain tests here."""
import inspect
import json
import os
import re
import shutil
import sys

import numpy as np
import pandas as pd
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'benchmark', 'staged'))
sys.path.insert(0, os.path.join(ROOT, 'benchmark', 'confirm'))
sys.path.insert(0, HERE)
import score as SC  # noqa: E402
import real_plan as RP  # noqa: E402
import test_confirm_score as TC  # noqa: E402
import test_matrix_names as TM  # noqa: E402


# ------------------------------------------------------------------------------------------- the lists, by tier
def test_c7_beside_is_tier1s_plan(monkeypatch, tmp_path):
    """C7 (tier '1 beside') is in real_plan.TIER1: tier1() lists its perturbed runs and its method seeds as on any tier-1
    dataset, so the scorer's list names them on C7 too (faults: matrix_perturbed on tier '1' alone; matrix_runs' method
    seeds on tier '1' alone)."""
    paths = TM.layout(monkeypatch, str(tmp_path))
    ds = 'C7'
    man = TM.manifest(os.path.join(paths['inputs'], f'{ds}_{SC.L}'), '1 beside')
    tags = SC.matrix_perturbed('1 beside', man)
    assert tags and tags == SC.matrix_perturbed('1', man)
    for tag in tags:
        TM.manifest(os.path.join(paths['perturbed'], f'{ds}_{SC.L}', tag), '1 beside')
    plan = RP.Plan(dry=True, read=False)
    RP.tier1(plan, [ds], seeds=True)
    assert not plan.waiting and not plan.further
    assert TM.listed_by_the_plan(plan, paths) == TM.named_by_the_scorer(ds, man, paths)
    seeds = os.path.normpath(os.path.join(paths['runs'], ds, 'snapshot'))
    assert SC.matrix_runs(ds, man)[seeds] == {f'{t}_seed{k}' for t in SC.SEEDED for k in range(1, 5)}


def test_the_depleted_ends_break_a_tie_at_the_cut_by_name():
    """Three ends tie for the last two places: by name, as real_plan.depletion_tags (and perturb.py) take them, on tier
    1's both forms and tier 2's end cluster alone (fault: the three ends by their cells alone, the tie left in the
    manifest's order). test_confirm_score.test_depleted_ends has such a tie in its first line, but then reads every
    built snapshot's manifest, so it cannot run in a worktree without the confirmation inputs."""
    man = dict(tier='1', ends=['Neu', 'Mono', 'Ery', 'Ba'], end_cells=dict(Neu=40, Mono=40, Ery=40, Ba=50))
    assert SC.depleted_ends(man) == ['Ba', 'Ery', 'Mono']
    mine = {t for t in SC.matrix_perturbed('1', man) if t.startswith(('deplete_', 'branch_'))}
    assert mine == set(RP.depletion_tags(man))
    mine2 = {t for t in SC.matrix_perturbed('2', dict(man, tier='2')) if t.startswith(('deplete_', 'branch_'))}
    assert mine2 == {t for t in RP.depletion_tags(man) if t.startswith('deplete_')}


# --------------------------------------------------------------------- confirmation() reads through the list
def tier2_toy(paths, ds='T1', times='not run: no sampling times (deviation 5)'):
    """A tier-2 snapshot (no truth is read on tier 2) with every run at the defaults its list names made (failed
    records), and no perturbed input or run."""
    snap = os.path.join(paths['inputs'], f'{ds}_{SC.L}')
    man = TM.manifest(snap, '2', times)
    n = 8
    pd.DataFrame(dict(cell=np.arange(n), full_cell=np.arange(n), end=list(TM.ENDS) * 2, is_root=np.arange(n) == 0,
                      scored=np.arange(n) < 4)).to_csv(os.path.join(snap, 'obs.csv'), index=False)
    matrix = SC.matrix_runs(ds, man)
    dflt = SC.defaults_folder(ds, '2')
    for nm in matrix[os.path.normpath(dflt)]:
        TC.write_run(dflt, nm, 'failed (exit 1)')
    return man, matrix


def test_confirmation_refuses_a_perturbed_run_not_made(monkeypatch, tmp_path):
    """confirmation() itself refuses the first perturbed run of its list, in the list's order, that has no folder: the
    loop over the matrix's perturbed runs, not a later reader (faults: the loop passing over a run not made; the
    Dataset built without the list, which reads every such run as 'no run'). test_matrix_names reaches D.perturbed
    directly, and test_confirm_score's first refusal comes from the runs at the defaults."""
    paths = TM.layout(monkeypatch, str(tmp_path))
    man, _ = tier2_toy(paths)
    first = sorted(SC.matrix_perturbed('2', man))[0]
    assert first == 'deplete_Ery%2FMeg_0.5_0@pca'
    with pytest.raises(SC.NotAResultYet, match=re.escape(f'{first}/cellrank: not made')):
        SC.confirmation('T1', cleared=True)


def toy_confirmation(tmp_path, tier='1', drop=()):
    """confirmation() on test_confirm_score's toy file registered as T0, its manifest's tier `tier`, every run the
    matrix names made (fill_the_matrix: failed records) but those in `drop` (paths under real/T0/). Returns (the result,
    the snapshot's manifest)."""
    m = TC.toy_reading()
    rng = np.random.default_rng(5)
    folder = str(tmp_path / 'snap')
    with TC.Toy(m):
        TC.toy_snapshot(m, 1500, folder, tamper=None if tier == '1' else (lambda obs, man: man.update(tier=tier)))
        n = len(SC.read_obs(folder))
        np.save(os.path.join(folder, 'pca50.npy'), rng.normal(size=(n, 6)).astype(np.float32))
        np.save(os.path.join(folder, 'dpt.npy'), rng.random(n))
        paths0 = dict(SC.PATHS)
        try:
            for k in ('inputs', 'timed', 'runs', 'perturbed', 'superseded', 'out'):
                SC.PATHS[k] = str(tmp_path / k)
            os.makedirs(SC.PATHS['inputs'])
            snapf = os.path.join(SC.PATHS['inputs'], f'T0_{SC.L}')
            os.symlink(folder, snapf)
            TC.fill_the_matrix('T0', snapf)
            for rel in drop:
                shutil.rmtree(os.path.join(SC.PATHS['runs'], 'T0', rel))
            return SC.confirmation('T0', cleared=True), SC.read_manifest(folder)
        finally:
            SC.PATHS.clear()
            SC.PATHS.update(paths0)


def test_confirmation_refuses_a_method_seed_not_made(tmp_path):
    """Tier 1: a method seed the matrix names (real/<id>/snapshot/<tool>_seed<k>) without its folder is refused where the
    seeds are read, by name (fault: the seeds read from the folders that exist, so that the missing one surfaces only
    as stability's count, or not at all)."""
    with pytest.raises(SC.NotAResultYet, match=re.escape('snapshot/scrl_seed3: not made')):
        toy_confirmation(tmp_path, '1', drop=('snapshot/scrl_seed3',))


def test_tier1b_is_scored_with_its_list(tmp_path):
    """Tier 1b (no perturbed input in the matrix): confirmation() runs through without a refusal; no perturbed record;
    every claim-3 condition 'not in the matrix' with no draw (never a run that did not finish); the time tier and
    PRESCIENT, which tier 1b's list does not name, 'not in the matrix' in the accuracy table (faults: a condition outside
    the matrix read on as draws not made; a path raising on tier 1b)."""
    out, man = toy_confirmation(tmp_path, '1b')
    assert out['tier'] == '1b' and out['perturbed'] == [] and out['not_in_the_matrix'] == []
    ends3 = SC.depleted_ends(man)
    conds = [f'deplete:{e}' for e in ends3] + [f'branch:{e}' for e in ends3]
    for e in SC.CLAIM23:
        r = out['claim3'][e]
        assert r['not_in_the_matrix'] == conds and r['R_B'] is None
        assert r['per_condition'] == {} and r['condition_values'] == {} and r['left_out'] == {}
    assert 'no run' not in json.dumps(SC.jsonable(out['claim3']))
    for e in ('moscot', 'wot', 'prescient'):
        assert out['min2']['entrants'][e]['verdict'] == SC.NOT_IN_MATRIX, e


def test_a_condition_outside_the_matrix_reads_no_draw(monkeypatch, tmp_path):
    """claim3 on tier 1b's list, both forms: each condition named 'not in the matrix', with no draw, no value and no
    reason of a run (fault: the condition read on after it is named outside, its draws 'no run')."""
    paths = TM.layout(monkeypatch, str(tmp_path))
    D, _, _ = TM.toy_dataset(paths, 'B1', '1b')
    out = SC.claim3(D, [('deplete', 'Neu'), ('branch', 'Neu')])
    for e in SC.CLAIM23:
        r = out[e]
        assert r['not_in_the_matrix'] == ['deplete:Neu', 'branch:Neu'] and r['R_B'] is None
        assert r['per_condition'] == {} and r['condition_values'] == {} and r['left_out'] == {}
        assert 'no run' not in json.dumps(SC.jsonable(r))


# ------------------------------------------------------------------------------------- the media through the list
def media_fixture(monkeypatch, tmp_path, epo_clones=None):
    """C2's five media (test_rulings_reading's synthetic truths; truth and shares_at stubbed) under tmp_path, the list
    C2's own. Returns (the list, runs(missing): every run the list names made but `missing`, snapshots(no_obs):
    every medium's snapshot built (manifest and obs.csv), but the obs.csv of the media in `no_obs`)."""
    import test_rulings_reading as RR
    rng = np.random.default_rng(7)
    n = 160
    rows = np.arange(n)
    keys = [f'c{i // 2}' for i in range(n)]
    ends = ['Ba', 'Er', 'Mo', 'Neu']
    T = {m: RR.a_medium(rng, rows, keys, ends) for m in SC.MEDIA}
    if epo_clones is not None:
        T['Epo'] = dict(T['Epo'], scored_clones=epo_clones)
    P = {m: rng.dirichlet(np.ones(4), n) for m in SC.MEDIA}
    inputs, runs = tmp_path / 'inputs', tmp_path / 'runs'
    monkeypatch.setitem(SC.PATHS, 'inputs', str(inputs))
    monkeypatch.setitem(SC.PATHS, 'runs', str(runs))
    matrix = SC.matrix_runs('C2', dict(tier='1', ends=ends, end_cells={e: 10 for e in ends}))
    slug = {m: m.replace(' ', '_') for m in SC.MEDIA}
    med_of = {str(inputs / f'C2_{slug[m]}_{SC.L}'): m for m in SC.MEDIA}
    monkeypatch.setattr(SC, 'truth', lambda ds, ml, medium=None, **k: dict(T[medium], medium=medium))
    monkeypatch.setattr(SC, 'shares_at', lambda inp, r, tool, rw, e: dict(P=P[med_of[inp]], run=tool))

    def make_runs(missing=()):
        for m in SC.MEDIA:
            for tool in SC.CLAIM23:
                if (tool, m) not in missing:
                    (runs / 'C2' / f'medium_{slug[m]}' / tool).mkdir(parents=True, exist_ok=True)

    def snapshots(no_obs=()):
        for m in SC.MEDIA:
            d = inputs / f'C2_{slug[m]}_{SC.L}'
            d.mkdir(parents=True, exist_ok=True)
            (d / 'manifest.json').write_text('{}')
            if m not in no_obs:
                (d / 'obs.csv').write_text('cell\n0\n')
    return matrix, make_runs, snapshots


def test_the_media_are_read_through_the_list(monkeypatch, tmp_path):
    """cytokine_block with C2's list. Every run made and no snapshot built: the first medium is not made (its snapshot);
    without a list, 'its snapshot is not built' as before. Every snapshot built but one medium's obs.csv: that medium's
    runs, named, are not made (M1, the input named); without a list they are read as before. Every run made and built:
    read. confirmation() hands it its list through the guard (faults: the snapshot's refusal dropped; the media's runs
    read without the list; confirmation() calling it without the list). R3's pre-check is test_matrix_names'."""
    matrix, make_runs, snapshots = media_fixture(monkeypatch, tmp_path)
    make_runs()
    with pytest.raises(SC.NotAResultYet, match=r'medium_full_cocktail: not made: the snapshot of the medium'):
        SC.cytokine_block(entrants=('scrl',), matrix=matrix)
    assert SC.cytokine_block(entrants=('scrl',))['media_out']['full cocktail'] == 'its snapshot is not built'
    snapshots(no_obs=('G-csf',))
    with pytest.raises(SC.NotAResultYet, match=r'medium_G-csf/scrl: its input \S*C2_G-csf_12000 is not built'):
        SC.cytokine_block(entrants=('scrl',), matrix=matrix)
    assert SC.cytokine_block(entrants=('scrl',))['media_in'] == list(SC.MEDIA)          # no list: as before
    snapshots()
    assert SC.cytokine_block(entrants=('scrl', 'fatecompass'), matrix=matrix)['media_in'] == list(SC.MEDIA)
    assert ("out['cytokine'] = cytokine_block(matrix=matrix_listed(f'{ds}: the cytokine block', matrix))"
            in inspect.getsource(SC.confirmation))


# ------------------------------------------------------------------------------------- beside: outside the list
def test_the_folders_outside_the_matrix_are_named_beside(tmp_path):
    """outside_the_matrix: a folder the list does not name, whole; in a folder it names, each run it does not name, a
    remedied run counted as its default's; a hidden folder and an earlier attempt are no runs (faults: the remedy named
    outside; a folder outside the list dropped). No test of the suite calls it."""
    root = tmp_path / 'real' / 'C3'
    for p in ('keep_0.9_0@pca/cellrank_remedy_direct', 'keep_0.9_0@pca/palantir', 'keep_0.9_0@pca/slingshot',
              'keep_0.9_0@pca/.omc', 'keep_0.9_0@pca/palantir_run1_superseded', 'medium_x/scrl'):
        (root / p).mkdir(parents=True)
    matrix = {os.path.normpath(str(root / 'keep_0.9_0@pca')): frozenset({'cellrank', 'palantir'})}
    assert SC.outside_the_matrix(matrix, str(root)) == ['keep_0.9_0@pca/slingshot', 'medium_x/']


# ----------------------------------------------------------------------------------------------------- guard 1
@pytest.mark.parametrize('which', ['refusals', 'attempt'])
def test_guard1_either_setting_alone_refuses(monkeypatch, tmp_path, which):
    """Guard 1 stops on either of the check's two settings alone, and passes with neither (faults: the guard reading
    EXPECTED_REFUSALS alone, or ATTEMPT alone: test_matrix_names imports the check, which sets both)."""
    TM.layout(monkeypatch, str(tmp_path))
    SC.confirmation_guard('a test')                          # neither set: no refusal
    if which == 'refusals':
        monkeypatch.setattr(SC, 'EXPECTED_REFUSALS', {str(tmp_path / 'x'): 'stage B: no finished run'})
    else:
        monkeypatch.setattr(SC, 'ATTEMPT', re.compile(r'^.+_run\d+_[a-z][a-z0-9_]*$'))      # the check's own
    for call in (lambda: SC.confirmation('C3', cleared=True), lambda: SC.records_not_yet(str(tmp_path)),
                 lambda: SC.confirmation_guard('a test')):
        with pytest.raises(SC.ScorerError, match='guard 1') as e:
            call()
        assert not isinstance(e.value, SC.NotAResultYet)


# ---------------------------------------- the reading's findings R2 and R3 (fixed at 0e362f12: K2 and R3; were xfails)
def test_tier1b_beside_at_5_has_its_list_too(tmp_path):
    """R2/K2: the minimum of 5 (D5) reads through the list, so on tier 1b its claim 3 names each depletion condition not
    in the matrix, with no draw (fault: D5 built without the list, its guard gone with it)."""
    out, _ = toy_confirmation(tmp_path, '1b')
    for e in SC.CLAIM23:
        assert out['beside_min5']['claim3'][e]['per_condition'] == {}, e


def test_a_medium_below_the_minimum_has_its_runs_checked(monkeypatch, tmp_path):
    """R3: Epo, below the minimum (no estimate), has its named runs checked too."""
    matrix, make_runs, snapshots = media_fixture(monkeypatch, tmp_path, epo_clones=49)
    make_runs(missing=(('scrl', 'Epo'),))
    snapshots()
    with pytest.raises(SC.NotAResultYet, match='medium_Epo/scrl: not made'):
        SC.cytokine_block(entrants=('scrl',), matrix=matrix)


# --------------------------------------------- the new code at 0e362f12 (K4, M1, M2, the grid's list): survivors
def test_k4_the_triplets_name_claim3s_seven(monkeypatch, tmp_path):
    """K4: Member.shares names claim 3's seven (sims.sh's TOOLS7), not claim 1's four: FateCompass, STEMNET and scRL
    absent on a member are not made (fault: the triplets' list claim 1's four). test_matrix_names asks for PBA alone."""
    sys.path.insert(0, os.path.join(ROOT, 'benchmark', 'stagec'))
    import score_triplet as ST
    monkeypatch.setattr(ST, 'RUNS', str(tmp_path / 'runs'))
    M = ST.Member.__new__(ST.Member)
    M.folder, M.name, M.n, M.ends = str(tmp_path / 'member'), 'm_base_s039', 5, ['F0', 'F1']
    TM.obs(M.folder)
    os.makedirs(os.path.join(str(tmp_path / 'runs'), M.name))
    for tool in ('fatecompass', 'stemnet', 'scrl'):
        with pytest.raises(SC.NotAResultYet, match=f'm_base_s039/{tool}: not made'):
            M.shares(tool, np.arange(3))


def test_m2_every_entrant_and_both_spaces_are_checked(monkeypatch, tmp_path):
    """M2: the check covers the principal components' tag as well as the embedding's, and every entrant, not the first:
    claim 1's last entrant's draw keep_0.9_3@pca taken out of the list stops the scorer before any read (faults: only
    the embedding's tag checked; only the first entrant; only the first draw). test_matrix_names takes out the
    embedding's draw folder for every entrant."""
    paths = TM.layout(monkeypatch, str(tmp_path))
    D, _, _ = TM.toy_dataset(paths, 'C3')
    key = os.path.normpath(os.path.join(paths['runs'], 'C3', 'keep_0.9_3@pca'))
    last = SC.CLAIM1[-1]
    D.matrix = {k: (v - {last} if k == key else v) for k, v in D.matrix.items()}
    with pytest.raises(SC.ScorerError, match=rf'the draw keep_0.9_3@pca of {last} is not one the matrix names'):
        SC.claim1(D)
    assert D._cache == {}


def test_m1_a_run_outside_the_list_with_a_folder_reads_no_input(monkeypatch, tmp_path):
    """M1's three conditions: a list, the run named, no obs.csv. A stray run the list does not name (Slingshot in a draw
    of the nine), its folder made and its input not built, is read as before ('no input'), never refused as a named
    run's missing input (fault: M1 without 'the run named')."""
    paths = TM.layout(monkeypatch, str(tmp_path))
    D, _, _ = TM.toy_dataset(paths, 'C3')
    TC.write_run(os.path.join(paths['runs'], 'C3', 'keep_0.9_0@pca'), 'slingshot', 'failed (exit 1)')
    assert not D.in_matrix('keep_0.9_0@pca', 'slingshot')
    r = D.at('keep_0.9_0@pca', 'slingshot')
    assert r['verdict'] == 'no input' and r['P'] is None


def test_mixing_index_checks_its_named_runs_itself(monkeypatch, tmp_path):
    """R5 in mixing_index: called on its own (mixing_block's pre-check not run), a draw the list names whose folder is
    gone for every entrant is not made, never a draw 'no run' (faults: mixing_index's own check off, or its not_made call
    dropped; test_matrix_names' missing run sits in a folder other entrants made, so D.at refuses it either way)."""
    import shutil
    paths = TM.layout(monkeypatch, str(tmp_path))
    D, _, matrix = TM.toy_dataset(paths, SC.MIX_DATASET)
    for f, names in matrix.items():
        if os.path.basename(f).startswith('mix_'):
            TM.obs(os.path.join(paths['perturbed'], f'{SC.MIX_DATASET}_{SC.L}', os.path.basename(f)))
            for nm in names:
                TC.write_run(f, nm, 'failed (exit 1)')
    shutil.rmtree(os.path.join(paths['runs'], SC.MIX_DATASET, 'mix_0.25_1@pca'))
    with pytest.raises(SC.NotAResultYet, match=rf'mix_0.25_1@pca/{SC.CLAIM23[0]}: not made'):
        SC.mixing_index(D)


def test_the_grid_list_covers_the_settings_not_the_defaults(tmp_path):
    """The grid's list names the settings beyond the defaults (grid/<ds>/), not setting 1 (the run at the defaults):
    with the list, a default whose remedy stands and is not made stays a row not yet a result (rule 1's remedy of the
    defaults is the timed part's, refused where the matrix reads it), never re-raised by the grid (fault: the list's
    scope taken over setting 1 too)."""
    import test_grid_scores as TG
    ends = ['E1', 'E2']
    inputs = str(tmp_path / 'inputs')
    TC.toy_inputs(inputs, 20, {'E1': 5, 'E2': 5})
    defaults, grid = str(tmp_path / 'defaults'), str(tmp_path / 'grid')
    TC.write_run(defaults, 'cellrank', 'failed (exit 1)', log=TC.tb(TC.NEGATIVE))     # its remedy stands, not made
    rng = np.random.default_rng(0)
    for sid in SC.GRID_IDS['cellrank']:
        TC.write_run(grid, f'cellrank_{sid}', 'finished', rng.dirichlet(np.ones(2), 30), ends)
    acc = TG.StubAccuracy(np.arange(20), ends)
    rows = SC.grid_rows(acc, inputs, defaults, grid, entrants=('cellrank',), named=SC.grid_runs('C2'))['cellrank']
    assert rows[0]['setting'] == SC.GRID_DEFAULT['cellrank'] and rows[0]['result'] is False
    assert 'remedy stands' in rows[0]['not_yet'] and all(r['result'] for r in rows[1:])


# ------------------------------------------------------------------- correction C18 (2026-11-30): C7's beside table
def test_c7_beside_strata_table(tmp_path, monkeypatch):
    """confirmation() on a dataset with replicate strata (REPLICATE_STRATA: C7, Watermelon) prints beside each minimum
    the table at the strata that are not the protocol's: the strata, strata_purity's counts (its 'rows' the number of
    scored rows) and the entrants' accuracy there under 'entrants'. Before C18 the table was also called 'rows', and
    dict() refused the keyword given twice (the scoring's second part stopped at C7, 2026-11-30 20:04, a TypeError at
    score.py:3206 in confirmation). The toy registered as T0 takes the libraries' replicate (d4_1, d6_2: _1, _2)."""
    monkeypatch.setitem(SC.REPLICATE_STRATA, 'toy', (r'_\d+$', 'the library\'s replicate (a test)'))
    out, man = toy_confirmation(tmp_path, '1')
    for ml in (SC.PRIMARY, SC.SENSITIVITY):
        b = out[f'min{ml}'].get('beside_not_the_protocols_strata')
        if b is None:                                   # no scored cell at this minimum
            continue
        assert set(b) >= {'strata', 'pairs_of_two_or_more_cells', 'of_them_pure', 'rows_with_a_one_cell_stratum',
                          'rows', 'entrants'}
        assert isinstance(b['rows'], int) and set(b['entrants']) and all(isinstance(v, dict)
                                                                         for v in b['entrants'].values())
        assert set(b['strata']) == {'time point', "the library's replicate (a test)"}      # the strata's names


@pytest.mark.parametrize('status', ['not run: no sampling times (deviation 5)', "run on the record's sampling times"])
def test_tier2_is_scored_to_the_end(tmp_path, monkeypatch, status):
    """Beside C18: no other test runs confirmation() to its end on tier 2 (T1, T2, T4, T5: no clones, no truth). On the
    toy registered as T0 at tier 2, with the time tier not run or run, every run its list names made (failed records):
    it returns claim 1, claim 3, stability and the folders outside the matrix, and no accuracy (no truth)."""
    orig = TC.toy_snapshot

    def snap(m, L, folder, tamper=None):
        return orig(m, L, folder, tamper=lambda obs, man: man.update(tier='2', time_tier=dict(status=status)))
    monkeypatch.setattr(TC, 'toy_snapshot', snap)
    out, man = toy_confirmation(tmp_path, '2')
    assert out['tier'] == '2' and man['tier'] == '2'
    assert {'claim1', 'claim1_umap3_beside', 'claim3', 'claim3_variance', 'stability', 'not_in_the_matrix',
            'perturbed'} <= set(out)
    assert not any(k.startswith('min') for k in out) and 'truth' not in out
