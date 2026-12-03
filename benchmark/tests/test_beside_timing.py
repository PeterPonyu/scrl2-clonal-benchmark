"""The timing simulation beside the frozen verdicts (notes/benchmark/BESIDE_2026-12-01.md, item 4): the generators'
option of clone depth, the driver's plan and the scorer (benchmark/beside/timing.py).

- At --later-scale 1 each generator writes every file as without the option: a tiny member of each family, written to
  the same folder each time, every file byte for byte (manifest.json without its two times).
- A scale of 2 raises, and 0.5 lowers, the later samples' observed cells, and the early sample is the same cells with
  the same states and expression; a scale other than 1 is recorded in the manifest, and a scale that cannot be is
  refused.
- The plan: 240 datasets, each parameter and name as the design fixes them, no seed below 1101; the driver's plan is
  timing.py's, and its dry runs skip what is made and honour the stop file.
- The scorer on toy members: each seed's record is score.claim2_simulated's; the readings, the usable seeds and the
  medians per cell; a missing run, a missing member, a member off the plan or not the plan's, a block unlike
  claim2_simulated's and a remedy that stands without its run each stop it.
- The equal-clones readout: a draw keeps exactly n clones and only their cells; the same seeds give the same draw, by
  the rule the outputs name; n is the fewest scored clones over the depths; the depth with n clones is drawn whole (one
  record, the unequalised one, no spread); the unequalised reading is the scorer's before the readout (83c9dce0); the
  summary leads with the equal-clones readout.

Usage  env/matrix/bin/python -I -m pytest -q benchmark/tests/test_beside_timing.py
"""
import json
import os
import re
import shutil
import subprocess
import sys

import numpy as np
import pandas as pd
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
BENCH = os.path.abspath(os.path.join(HERE, '..'))
ROOT = os.path.abspath(os.path.join(BENCH, '..'))
sys.path.insert(0, os.path.join(BENCH, 'sims'))
sys.path.insert(0, os.path.join(BENCH, 'beside'))
import branching_diffusion as BD  # noqa: E402
import wf_clones as W  # noqa: E402
import timing as TM  # noqa: E402

C, SC, DEC = TM.C, TM.SC, TM.DEC
DRIVER = os.path.join(BENCH, 'beside', 'timing_sims.sh')
GEN = dict(wf=W, diffusion=BD)
TINY = dict(wf=['--seed', '5', '--founders', '150'], diffusion=['--seed', '5', '--founders', '200'])
TIMES = ('seconds_layout', 'seconds_simulation_all_members')


# ------------------------------------------------------------------------------------------- the generators' option
def differences(a, b):
    """The files of two members that differ: every file byte for byte, manifest.json but for its two times."""
    fa, fb = sorted(os.listdir(a)), sorted(os.listdir(b))
    if fa != fb:
        return [f'files {fa} against {fb}']
    out = []
    for f in fa:
        pa, pb = os.path.join(a, f), os.path.join(b, f)
        if f == 'manifest.json':
            with open(pa) as fh_a, open(pb) as fh_b:
                ma, mb = json.load(fh_a), json.load(fh_b)
            for k in TIMES:
                ma.pop(k, None)
                mb.pop(k, None)
            if ma != mb:
                out.append(f)
        else:
            with open(pa, 'rb') as fh_a, open(pb, 'rb') as fh_b:
                if fh_a.read() != fh_b.read():
                    out.append(f)
    return out


@pytest.fixture(scope='module')
def tiny(tmp_path_factory):
    """A tiny base member of each family (calibrated level, no UMAP) without the option and at the scales 1, 2 and 0.5,
    each written to the same folder and then moved aside, so that the manifests' source paths are the same."""
    root = tmp_path_factory.mktemp('timing_generators')
    out = {}
    for fam, mod in GEN.items():
        work = os.path.join(root, f'{fam}_out')
        for tag, extra in (('none', []), ('one', ['--later-scale', '1']), ('two', ['--later-scale', '2']),
                           ('half', ['--later-scale', '0.5'])):
            mod.main(TINY[fam] + ['--visibility', '0.39', '--members', 'base', '--no-umap', '--out', work] + extra)
            (name,) = os.listdir(work)
            out[fam, tag] = os.path.join(root, f'{fam}_{tag}')
            shutil.move(os.path.join(work, name), out[fam, tag])
    return out


def manifest(folder):
    with open(os.path.join(folder, 'manifest.json')) as fh:
        return json.load(fh)


@pytest.mark.parametrize('fam', ['wf', 'diffusion'])
def test_scale_one_writes_the_files_written_without_it(tiny, fam):
    assert differences(tiny[fam, 'none'], tiny[fam, 'one']) == []
    man = manifest(tiny[fam, 'one'])
    assert 'later_scale' not in man and man['params']['fractions'] == list(GEN[fam].DEFAULTS['fractions'])


@pytest.mark.parametrize('fam', ['wf', 'diffusion'])
def test_scale_moves_the_later_samples_only(tiny, fam):
    mod = GEN[fam]
    mans = {t: manifest(tiny[fam, t]) for t in ('none', 'two', 'half')}
    early = str(mans['none']['early_days'][0])
    later = [str(d) for d in mans['none']['later_days']]
    by_day = {t: m['cells_by_day'] for t, m in mans.items()}
    assert by_day['two'][early] == by_day['none'][early] == by_day['half'][early]
    for d in later:
        assert by_day['two'][d] > by_day['none'][d] > by_day['half'][d], (d, by_day)
    # the early sample: the same cells, with the same labels, clones, truth and expression, at every scale
    import scipy.sparse as sp
    obs = {t: pd.read_csv(os.path.join(tiny[fam, t], 'obs.csv'), keep_default_na=False) for t in mans}
    X = {t: sp.load_npz(os.path.join(tiny[fam, t], 'X_hvg_log1p.npz')).toarray() for t in mans}
    p = {t: np.load(os.path.join(tiny[fam, t], 'truth.npz'))['p_true'] for t in mans}
    n0 = by_day['none'][early]
    cols = ['state', 'day', 'clone', 'is_start', 'end']
    for t in ('two', 'half'):
        assert obs[t][cols].iloc[:n0].equals(obs['none'][cols].iloc[:n0])
        assert (obs[t]['day'].iloc[:n0] == int(early)).all() and (obs[t]['day'].iloc[n0:] != int(early)).all()
        assert np.array_equal(X[t][:n0], X['none'][:n0]) and np.array_equal(p[t][:n0], p['none'][:n0])
    # recorded: the scale and the later fractions; the early sample's fraction is the default's
    f0 = list(mod.DEFAULTS['fractions'])
    for t, s in (('two', 2.0), ('half', 0.5)):
        rec = mans[t]['later_scale']
        want = [f0[0]] + [f * s for f in f0[1:]]
        assert rec['scale'] == s and rec['fractions_at_scale_1'] == f0
        assert mans[t]['params']['fractions'] == rec['fractions'] == pytest.approx(want, rel=1e-15)
        assert mans[t]['params']['fractions'][0] == f0[0]


@pytest.mark.parametrize('fam', ['wf', 'diffusion'])
@pytest.mark.parametrize('bad', [['--later-scale', '0'], ['--later-scale', '-1'], ['--later-scale', 'nan'],
                                 ['--later-scale', '100'], ['--name', 'x', '--visibility', '0', '1'],
                                 ['--name', 'a/b']])
def test_a_scale_or_name_that_cannot_be_is_refused(tmp_path, fam, bad):
    with pytest.raises(SystemExit):
        GEN[fam].main(TINY[fam] + ['--members', 'base', '--no-umap', '--out', str(tmp_path)] +
                      (bad if '--visibility' in bad else bad + ['--visibility', '0.39']))
    assert os.listdir(tmp_path) == []


def test_later_scaled_keeps_the_early_fraction():
    from population import later_scaled
    assert later_scaled((0.5, 0.1, 0.028), 2) == (0.5, 0.2, 0.056)
    assert later_scaled((0.5, 0.025, 0.0135), 0.5) == (0.5, 0.0125, 0.00675)
    for s in (0, -0.5, float('inf'), float('nan')):
        with pytest.raises(ValueError):
            later_scaled((0.5, 0.1), s)
    with pytest.raises(ValueError):
        later_scaled((0.5, 0.6), 2)


# ------------------------------------------------------------------------------------------------------- the plan
NAME = re.compile(r'^(wf|diff)_([sv])(\d{4})_d(\d{3})_r(\d{4})$')


def test_the_plan_is_the_designs():
    rows = TM.plan()
    assert len(rows) == 240 == 2 * 4 * 3 * 10 and len({r['name'] for r in rows}) == 240
    assert min(r['seed'] for r in rows) >= 1101 and sorted({r['seed'] for r in rows}) == list(range(1101, 1111))
    want = dict(wf=dict(hidden=0.0, intermediate=0.195, calibrated=0.39, higher=1.0),
                diffusion=dict(hidden=0.0, intermediate=0.295, calibrated=0.59, higher=1.0))
    for f in ('wf', 'diffusion'):
        fr = [r for r in rows if r['family'] == f]
        assert len(fr) == 120 and {r['generator'] for r in fr} == {TM.GENERATOR[f]}
        assert {(r['level'], r['visibility']) for r in fr} == set(want[f].items())
        assert want[f]['intermediate'] == pytest.approx(want[f]['calibrated'] / 2, abs=1e-12)
        assert {r['later_scale'] for r in fr} == {0.5, 1.0, 2.0}
        # every (level, depth) once per seed: the cells of the grid, ten seeds each
        cells = {}
        for r in fr:
            cells.setdefault(r['cell'], []).append(r['seed'])
        assert len(cells) == 12 and all(sorted(s) == list(range(1101, 1111)) for s in cells.values())
    # the protocol's levels: hidden, calibrated and higher are sims.sh's and simulations.py's (section 2.8)
    for f, (pre, letter) in TM.PREFIX.items():
        for label, v in want[f].items():
            tag = f'{letter}{int(round(100 * v)):03d}'
            assert TM.SIM.LEVELS[f].get(tag, label) == label
    # names: family, level, depth and seed, decoded back to the row
    for r in rows:
        m = NAME.match(r['name'])
        assert m, r['name']
        pre, letter, lv, d, s = m.groups()
        assert (pre, letter) == TM.PREFIX[r['family']]
        assert int(lv) / 1000 == pytest.approx(r['visibility']) and int(d) / 100 == r['later_scale']
        assert int(s) == r['seed'] and r['cell'] == r['name'].rsplit('_r', 1)[0]


def test_the_seeds_are_new():
    """No seed of the protocol's simulations, nor of a rerun after a corrected fault (from 1046, the same numbers of
    seeds: at most 1090), reaches 1101."""
    used = [s for r in (TM.SIM.CLAIM1_SEEDS, TM.SIM.CLAIM2_SEEDS, TM.SIM.CLAIM3_SEEDS) for v in r.values() for s in v]
    used += [s for v in SC.SIMS_SEEDS.values() for s in v]
    assert max(used) == 1045 and 1046 + 45 - 1 < TM.FIRST_NEW_SEED == min(TM.SEEDS)


def driver(*args, **env):
    e = dict(os.environ)
    e.update({k: str(v) for k, v in env.items()})
    r = subprocess.run(['bash', DRIVER] + list(args), capture_output=True, text=True, env=e, cwd=ROOT, timeout=300)
    assert r.returncode == 0, r.stderr
    return [x for x in r.stdout.splitlines() if x.strip()]


def test_the_drivers_plan_is_timing_plan():
    assert driver('plan') == TM.plan_lines()


def test_generate_dry_run(tmp_path):
    out, stop = tmp_path / 'timing', tmp_path / 'STOP'
    lines = driver('generate', '--dry-run', TIMING_OUT=out, TIMING_STOP=stop)
    rows = TM.plan()
    assert len(lines) == 240
    for line, r in zip(lines, rows):
        want = (f"bash benchmark/stageb/slot.sh --cap 4 -- env/matrix/bin/python -I {r['generator']} "
                f"--seed {r['seed']} --visibility {r['visibility']:g} --members base "
                f"--later-scale {r['later_scale']:g} --name {r['name']} --out {out}/sims")
        assert line == want
    # a member whose manifest is written is skipped
    for r in rows[:3]:
        (out / 'sims' / r['name']).mkdir(parents=True)
        (out / 'sims' / r['name'] / 'manifest.json').write_text('{}')
    lines = driver('generate', '--dry-run', TIMING_OUT=out, TIMING_STOP=stop)
    assert len(lines) == 237 and not any(f"--name {r['name']} " in x for x in lines for r in rows[:3])
    # the stop file: nothing starts
    stop.write_text('')
    lines = driver('generate', '--dry-run', TIMING_OUT=out, TIMING_STOP=stop)
    assert lines == [f'the stop file ({stop}) is there: generate starts nothing more']
    assert driver('run', '--dry-run', TIMING_OUT=out, TIMING_STOP=stop) == [
        f'the stop file ({stop}) is there: run starts nothing more']
    assert sorted(os.listdir(out)) == ['sims']          # a dry run writes nothing (no log, no lock, no runs folder)


def test_run_dry_run(tmp_path):
    out = tmp_path / 'timing'
    sims, runs = str(out / 'sims'), str(out / 'runs')
    rows = TM.plan()
    lines = driver('run', '--dry-run', TIMING_OUT=out, TIMING_STOP=tmp_path / 'STOP')
    assert len(lines) == 240 * 7 and lines[0] == f"default {sims}/{rows[0]['name']} cellrank"
    # two members made with every default run; the first one's CellRank stopped by its own check
    for i, r in enumerate(rows[:2]):
        toy_member(sims, runs, r, seed=i)
    fail_run(runs, rows[0], 'cellrank')
    lines = driver('run', '--dry-run', TIMING_OUT=out, TIMING_STOP=tmp_path / 'STOP')
    assert len(lines) == 238 * 7 + 1 and not any(rows[0]['name'] in x or rows[1]['name'] in x for x in lines[:-1])
    assert lines[-1] == f"remedy {sims}/{rows[0]['name']} cellrank_remedy_direct"


# ------------------------------------------------------------------------------------------------- the scorer
COMP = dict(cellrank=0.3, palantir=0.5, pba=0.7, fatecompass=0.9, statot=1.0, stemnet=1.2, scrl=0.0)


def write_run(d, P, ends, verdict='finished', log=None):
    os.makedirs(d)
    with open(os.path.join(d, 'run_status.json'), 'w') as fh:
        json.dump(dict(tool=os.path.basename(d), verdict=verdict, started='2026-01-01 00:00:00', elapsed='0:01.00',
                       alone=1, scheduling_cap_gib=4), fh)
    if P is not None:
        np.savez_compressed(os.path.join(d, 'shares.npz'), shares=P, fates=np.array(ends))
    if log:
        with open(os.path.join(d, 'stderr.txt'), 'w') as fh:
            fh.write(log)


def toy_member(sims, runs, row, seed=0, n_scored=150, n_end=30, **change):
    """A member of the plan written by hand in the layout the scorer reads (each scored cell its own clone, its
    principal components its truth with noise), and the seven entrants' finished runs, each entrant's shares the truth
    pulled towards its mean by its factor (COMP). change: manifest fields to set otherwise."""
    rng = np.random.default_rng(seed)
    K = 3 if row['family'] == 'wf' else 2
    ends = [f'F{k}' for k in range(K)]
    n = n_scored + n_end
    p = np.zeros((n, K))
    p[:n_scored] = rng.dirichlet(np.ones(K), n_scored)
    p[n_scored:] = np.eye(K)[np.arange(n_end) % K]
    counts = np.array([rng.multinomial(d, q) for d, q in zip(rng.integers(2, 7, n_scored), p[:n_scored])], float)
    folder = os.path.join(sims, row['name'])
    os.makedirs(folder)
    end = np.array([''] * n_scored + [ends[k] for k in np.arange(n_end) % K], dtype=object)
    pd.DataFrame(dict(cell=np.arange(n), state=np.where(end == '', 'mid', end), day=[50] * n_scored + [325] * n_end,
                      clone=np.arange(n), is_start=np.zeros(n, bool), end=end, is_root=np.arange(n) == 0)).to_csv(
        os.path.join(folder, 'obs.csv'), index=False)
    np.save(os.path.join(folder, 'pca50.npy'), np.column_stack([p, rng.normal(0, 0.05, (n, 2))]).astype(np.float32))
    np.save(os.path.join(folder, 'dpt.npy'), np.concatenate([rng.random(n_scored), 1 + rng.random(n_end)]))
    np.savez_compressed(os.path.join(folder, 'truth.npz'), p_true=p, fates=np.array(ends), scored=np.arange(n_scored),
                        counts=counts, clone_of_scored=np.arange(n_scored))
    man = dict(dataset=row['name'], generator=row['generator'], member='base', visibility=row['visibility'],
               seed=row['seed'], ends=ends, cells=n, cells_by_day={'50': n_scored, '325': n_end}, early_days=[50],
               later_days=[325])
    if row['later_scale'] != 1:
        man['later_scale'] = dict(scale=row['later_scale'])
    man.update(change)
    with open(os.path.join(folder, 'manifest.json'), 'w') as fh:
        json.dump(man, fh)
    mean = p[:n_scored].mean(0)
    for t in DEC.CLAIM23:
        P = np.clip(mean + COMP[t] * (p - mean) + rng.normal(0, 0.01, p.shape), 1e-6, None)
        write_run(os.path.join(runs, row['name'], t), P / P.sum(1, keepdims=True), ends)
    return folder


REMEDY_LOG = ('Traceback (most recent call last):\n  File "run.py", line 1, in <module>\n'
              'ValueError: 3 value(s) are negative\n')


def fail_run(runs, row, tool):
    """The default run replaced by one stopped by its own check with the message that names rule 1's remedy."""
    d = os.path.join(runs, row['name'], tool)
    shutil.rmtree(d)
    write_run(d, None, None, verdict='failed (exit 1)', log=REMEDY_LOG)


def part(levels=('calibrated',), scales=(1.0,), seeds=(1101,)):
    return [r for r in TM.plan() if r['level'] in levels and r['later_scale'] in scales and r['seed'] in seeds]


def toy_set(tmp_path, rows):
    sims, runs, out = (str(tmp_path / x) for x in ('sims', 'runs', 'scores'))
    for i, r in enumerate(rows):
        toy_member(sims, runs, r, seed=i)
    return sims, runs, out


def test_the_scorer_reads_claim2_as_simulations_does(tmp_path):
    rows = part(scales=(1.0, 2.0), seeds=(1101, 1102))
    sims, runs, out = toy_set(tmp_path, rows)
    cells = TM.score(rows, sims, runs, out)
    assert sorted(c['cell'] for c in cells) == sorted({r['cell'] for r in rows}) and len(cells) == 4
    assert sorted(os.listdir(out)) == sorted([f"{c['cell']}.json" for c in cells] + ['record.md', 'summary.md'])
    for c in cells:
        with open(os.path.join(out, f"{c['cell']}.json")) as fh:
            top = json.load(fh)
        written = top['unequalised']
        assert top['seeds'] == written['seeds'] == [1101, 1102] and len(written['per_seed']) == 2
        # every member has 150 scored clones, so each is drawn whole: one draw, the unequalised reading's own record
        assert all(p['drawn_whole'] and len(p['draws']) == 1 for p in top['equal_clones']['per_seed'].values())
        for name, rec in written['per_seed'].items():
            m = os.path.join(sims, name)
            with np.load(os.path.join(m, 'truth.npz')) as z:
                rows_, counts, clone = np.asarray(z['scored'], int), z['counts'], z['clone_of_scored']
                truths = {'p_true': z['p_true'][rows_]}
            direct = SC.claim2_simulated(m, rows_, counts, clone, os.path.join(runs, name), truths)
            assert rec['claim2'] == json.loads(json.dumps(SC.jsonable(direct)))
            assert rec['readings']['cellrank']['reading'] == 'later'          # shares pulled to 0.3 of the truth
            assert all(rd['run'] == e for e, rd in rec['readings'].items())   # the defaults, every one finished
        for e in DEC.CLAIM23:
            assert sum(written['readings'][e].values()) == 2 and set(written['readings'][e]) == set(TM.READINGS)
        per = written['per_seed'].values()
        assert written['usable']['defined'] == sum(1 for p in per if p['claim2']['D'] is not None
                                                   and p['claim2']['E'] is not None)
        D = [p['claim2']['D'] for p in per if p['claim2']['D'] is not None]
        if D:
            assert written['medians']['claim2.D'] == dict(median=pytest.approx(float(np.median(D))), n=len(D))
        assert written['entrant_values']['cellrank']['both'] == sum(
            1 for p in per if 'cellrank' in p['claim2']['entrants_both'])
        assert written['condition_both_families']['met'] in (True, False)
    with open(os.path.join(out, 'record.md')) as fh:
        rec = fh.read()
    assert 'benchmark/beside/timing.py at ' in rec and '8 base members' in rec and '56 default run used' in rec
    assert 'the equal-clones readout, the main readout across depths' in rec and 'the unequalised reading' in rec
    assert TM.DRAW_RULE in rec and '8 of the 8 members drawn whole' in rec
    with open(os.path.join(out, 'summary.md')) as fh:
        assert fh.read().count('| calibrated |') == 5 * 4             # five tables per family, two depths each


def test_a_missing_run_member_or_folder_off_the_plan_stops_the_scorer(tmp_path):
    rows = part()
    sims, runs, out = toy_set(tmp_path, rows)
    pba = os.path.join(runs, rows[0]['name'], 'pba')
    shutil.rmtree(pba)
    with pytest.raises(TM.Missing, match='1 absent'):
        TM.score(rows, sims, runs, out)
    assert not os.path.exists(out)
    os.makedirs(pba)                                             # a folder without a record is no result yet (F1)
    with pytest.raises(SC.NotAResultYet, match='pba'):
        TM.score(rows, sims, runs, out)
    shutil.rmtree(pba)
    shutil.copytree(os.path.join(runs, rows[0]['name'], 'stemnet'), pba)
    os.remove(os.path.join(sims, rows[1]['name'], 'truth.npz'))   # a member without its truth
    with pytest.raises(TM.Missing, match='truth.npz'):
        TM.score(rows, sims, runs, out)
    os.makedirs(os.path.join(sims, 'wf_s0390_d100_r1001'))      # and a member off the plan
    with pytest.raises(TM.Missing, match='not on the plan'):
        TM.score(rows, sims, runs, out)
    assert not os.path.exists(out)


def test_a_member_that_is_not_the_plans_stops_the_scorer(tmp_path):
    rows = part()
    sims, runs, out = (str(tmp_path / x) for x in ('sims', 'runs', 'scores'))
    toy_member(sims, runs, rows[0], later_scale=dict(scale=2.0))
    toy_member(sims, runs, rows[1], seed=1)
    with pytest.raises(C.Mismatch, match='later scale'):
        TM.score(rows, sims, runs, out)


def test_a_block_unlike_claim2_simulated_stops_the_scorer(tmp_path, monkeypatch):
    rows = part()
    sims, runs, out = toy_set(tmp_path, rows)
    real = SC.claim2_simulated

    def off(*a, **k):
        r = real(*a, **k)
        r['c_ref']['pba'] = r['c_ref']['pba'] + 1e-6
        return r
    monkeypatch.setattr(SC, 'claim2_simulated', off)
    with pytest.raises(C.Mismatch, match='pba'):
        TM.score(rows, sims, runs, out)


def test_rule1_remedies_on_a_lone_member(tmp_path):
    rows = part()
    sims, runs, out = toy_set(tmp_path, rows)
    m = os.path.join(sims, rows[0]['name'])
    assert TM.remedies_needed(m, runs) == []
    fail_run(runs, rows[0], 'cellrank')
    # Palantir finished without an estimate for any scored cell: its remedy is made, as remedy_needed.py would
    d = os.path.join(runs, rows[0]['name'], 'palantir')
    with np.load(os.path.join(d, 'shares.npz')) as z:
        P, ends = z['shares'].copy(), list(z['fates'])
    P[:150] = np.nan
    shutil.rmtree(d)
    write_run(d, P, ends)
    assert TM.remedies_needed(m, runs) == [(m, 'cellrank_remedy_direct'), (m, 'palantir_fallback')]
    # CellRank's remedy stands (its default stopped at the check that names it) and is not made: no result yet (H2)
    with pytest.raises(SC.NotAResultYet, match='cellrank_remedy_direct'):
        TM.score(rows, sims, runs, out)
    with np.load(os.path.join(runs, rows[0]['name'], 'pba', 'shares.npz')) as z:
        write_run(os.path.join(runs, rows[0]['name'], 'cellrank_remedy_direct'), z['shares'], list(z['fates']))
    write_run(os.path.join(runs, rows[0]['name'], 'palantir_fallback'), None, None, verdict='failed (exit 1)')
    assert TM.remedies_needed(m, runs) == []
    cells = TM.score(rows, sims, runs, out)
    rd = cells[0]['unequalised']['per_seed'][rows[0]['name']]['readings']
    assert rd['cellrank']['run'] == 'cellrank_remedy_direct' and rd['palantir']['reading'] == TM.NO_READING
    assert cells[0]['unequalised']['readings']['palantir'][TM.NO_READING] == 1
    eq = cells[0]['equal_clones']['per_seed'][rows[0]['name']]['draws'][0]['readings']
    assert eq['cellrank']['run'] == 'cellrank_remedy_direct' and eq['palantir']['reading'] == TM.NO_READING


# ------------------------------------------------------------------------------------------ the equal-clones readout
DEPTH_CLONES = {0.5: 45, 1.0: 60, 2.0: 90}       # the toys' scored clones by depth: n = 45, depth 0.5 drawn whole


def test_a_draw_keeps_n_clones_and_only_their_cells():
    rng = np.random.default_rng(3)
    clone = np.repeat(np.arange(40) * 3 + 7, rng.integers(1, 4, 40))          # clones of one to three scored cells
    rng.shuffle(clone)
    for d in range(10):
        chosen = TM.draw_clones(clone, 15, 1101, 2.0, d)
        keep = np.isin(clone, chosen)
        assert len(chosen) == len(set(chosen.tolist())) == 15 and set(chosen.tolist()) <= set(clone.tolist())
        assert set(clone[keep].tolist()) == set(chosen.tolist())                # only the chosen clones' cells
        assert keep.sum() == sum(int((clone == c).sum()) for c in chosen)       # and every cell of each
    with pytest.raises(ValueError):
        TM.draw_clones(clone, 41, 1101, 2.0, 0)


def test_the_same_seeds_reproduce_the_same_draw():
    clone = np.arange(100) * 2 + 1
    a = [TM.draw_clones(clone, 30, 1104, 0.5, d) for d in range(10)]
    assert all(np.array_equal(x, TM.draw_clones(clone, 30, 1104, 0.5, d)) for d, x in enumerate(a))
    # the rule the outputs name: np.random.default_rng([seed, depth in hundredths, d]) on the sorted clones
    assert all(np.array_equal(x, np.sort(np.random.default_rng([1104, 50, d]).choice(np.unique(clone), 30,
                                                                                       replace=False)))
               for d, x in enumerate(a))
    assert len({tuple(x) for x in a}) == 10                                     # the ten draws differ
    assert not np.array_equal(a[0], TM.draw_clones(clone, 30, 1105, 0.5, 0))
    assert not np.array_equal(a[0], TM.draw_clones(clone, 30, 1104, 1.0, 0))
    assert np.array_equal(TM.draw_clones(clone, 100, 1104, 0.5, 3), np.unique(clone))   # n of n: the whole set


@pytest.fixture(scope='module')
def equal_set(tmp_path_factory):
    """Toy members of one level and seed at the three depths in both families, with 45, 60 and 90 scored clones, read
    by the scorer with its ten draws."""
    root = tmp_path_factory.mktemp('timing_equal')
    rows = part(scales=DEPTH_CLONES)
    sims, runs, out = (str(root / x) for x in ('sims', 'runs', 'scores'))
    for i, r in enumerate(rows):
        toy_member(sims, runs, r, seed=i, n_scored=DEPTH_CLONES[r['later_scale']])
    cells = TM.score(rows, sims, runs, out)
    return dict(rows=rows, sims=sims, runs=runs, out=out, cells={c['cell']: c for c in cells})


def test_n_is_the_minimum_over_depths(equal_set):
    t = TM.target_counts(equal_set['rows'], equal_set['sims'])
    assert sorted(t) == [('diffusion', 'calibrated', 1101), ('wf', 'calibrated', 1101)]
    for v in t.values():
        assert v['n'] == 45 == min(v['scored_clones'].values()) and v['scored_clones'] == DEPTH_CLONES
        assert v['drawn_whole'] == [0.5]
    for c in equal_set['cells'].values():
        q = c['equal_clones']
        assert q['target']['range'] == [45, 45] and q['target']['per_seed']['1101']['n'] == 45
        assert q['scored_clones']['median'] == DEPTH_CLONES[c['later_scale']]
        for p in q['per_seed'].values():
            assert p['n'] == 45 and p['scored_clones'] == DEPTH_CLONES[c['later_scale']]
            # each draw keeps n clones, and in these toys (one scored cell per clone) n cells
            assert all(x['clones'] == 45 and x['cells'] == 45 for x in p['draws'])


def test_the_depth_with_n_clones_is_drawn_whole(equal_set):
    for c in equal_set['cells'].values():
        q = c['equal_clones']
        (p,) = q['per_seed'].values()
        whole = c['later_scale'] == 0.5
        assert p['drawn_whole'] == whole and q['drawn_whole_seeds'] == ([1101] if whole else [])
        assert len(p['draws']) == (1 if whole else TM.DRAWS) and q['usable']['of'] == TM.DRAWS
        if whole:                     # one computation stands for the ten draws: no spread, the unequalised record
            assert p['draws'][0]['draw'] == '0-9' and p['note'] == TM.WHOLE_NOTE
            u = c['unequalised']['per_seed'][c['datasets'][0]]
            assert p['draws'][0]['claim2'] == {k: u['claim2'][k] for k in TM.DRAW_CLAIM2}
            assert all(p['draws'][0]['readings'][e]['reading'] == u['readings'][e]['reading'] for e in DEC.CLAIM23)
            for s in [q['usable'], q['median_D'], q['median_E']] + [v for r in q['readings'].values()
                                                                     for v in r.values()]:
                assert s['mean'] is None or (s['min'] == s['max'] and s['sd'] == 0)
        else:                         # ten draws of 45 of the member's clones: they differ
            assert [x['draw'] for x in p['draws']] == list(range(TM.DRAWS))
            assert len({json.dumps(x['claim2'], sort_keys=True) for x in p['draws']}) > 1
        for e in DEC.CLAIM23:
            per_draw = np.array([v['per_draw'] for v in q['readings'][e].values()])
            assert (per_draw.sum(0) == 1).all()                                  # one seed, one reading per draw


def test_the_unequalised_reading_is_unchanged(equal_set, tmp_path):
    """The scorer before the equal-clones readout (benchmark/beside/timing.py at 83c9dce0) writes, for every cell, what
    the scorer now writes under 'unequalised'; and each seed's records there are score.claim2_simulated's and
    score.c2_block_text's on all the member's scored clones."""
    for c in equal_set['cells'].values():
        for name, rec in c['unequalised']['per_seed'].items():
            m = os.path.join(equal_set['sims'], name)
            rows_, counts, clone, x = TM.clone_inputs(m)
            direct = SC.claim2_simulated(m, rows_, counts, clone, os.path.join(equal_set['runs'], name), {'p_true': x})
            assert SC.jsonable(rec['claim2']) == SC.jsonable(direct)
    try:
        src = subprocess.run(['git', '-C', ROOT, 'show', '83c9dce0:benchmark/beside/timing.py'], capture_output=True,
                             text=True, check=True).stdout
    except (OSError, subprocess.CalledProcessError):
        pytest.skip('the scorer at 83c9dce0 is not in this checkout\'s history')
    import importlib.util
    path = tmp_path / 'timing_83c9dce0.py'
    path.write_text(src)
    spec = importlib.util.spec_from_file_location('timing_83c9dce0', path)
    before = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(before)
    out = str(tmp_path / 'scores')
    before.score(equal_set['rows'], equal_set['sims'], equal_set['runs'], out)
    for cell in equal_set['cells']:
        with open(os.path.join(out, f'{cell}.json')) as fh:
            was = json.load(fh)
        with open(os.path.join(equal_set['out'], f'{cell}.json')) as fh:
            assert was == json.load(fh)['unequalised']


def test_the_summary_leads_with_the_equal_clones_readout(equal_set):
    with open(os.path.join(equal_set['out'], 'summary.md')) as fh:
        md = fh.read()
    heads = [line for line in md.splitlines() if line.startswith('## ')]
    assert heads == ['## The equal-clones readout: the main readout across depths',
                     '## The unequalised reading, beside it']
    first = md.split('## The equal-clones readout: the main readout across depths\n\n', 1)[1]
    assert first.startswith('**Depth here changes the number of scored clones much more than the later cells per '
                            'clone.** From depth 0.5 to depth 2')
    assert '2.00 times' in first.split('\n', 1)[0]           # 90 scored clones over 45, in both families
    assert md.index('| calibrated | 0.39 | 0.5 | 45 [45, 45] |') < md.index('## The unequalised reading, beside it')
