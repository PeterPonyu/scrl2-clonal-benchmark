"""The simulations' summaries for stage E's decision (benchmark/confirm/simulations.py), on the development seeds and
triplets only (stage C's: results/benchmark/sims, results/benchmark/stagec/dev_triplets and claim1_dev); no run of
stage D and no confirmation data is read.
- claim 1: each development seed's L (score.claim1_simulated) is stage C's (claim1_dev.py's sims.json), seed by seed,
  with the same median's entrants;
- claim 3: the families and the check from the development triplets' scores are stage C's decide_dryrun.claim3_inputs
  (LineageSim at beta = 0, which stage C's pattern called hidden, by its own name), and claim3_inputs gives decide's
  shape over the seeds given, entrant by entrant and seed by seed (Wright-Fisher's hidden level: 18 seeds);
- on synthetic scores: the levels by suffix (the higher level and beta = 0 never pooled, another suffix refused), a
  seed scored twice refused, a seed outside the protocol's refused, a seed without a score not evaluated and counted,
  an undefined R_B NaN, evaluated by the coverage in all three members (not the smallest member's);
- stage D's claim-1 members are sims.sh's claim1_bases; nothing is written as complete while a part is missing."""
import json
import os
import sys
import tempfile

import numpy as np

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'benchmark', 'confirm'))
sys.path.insert(0, os.path.join(ROOT, 'benchmark', 'stagec'))
import simulations as SIM  # noqa: E402

STC = os.path.join(ROOT, 'results', 'benchmark', 'stagec')


def test_claim1_on_the_development_seeds_is_stage_cs():
    with open(os.path.join(STC, 'claim1_dev', 'sims.json')) as fh:
        theirs = json.load(fh)
    members = ([('wf', os.path.join(ROOT, 'results', 'benchmark', 'sims', 'wf', f'wf_M100_K3_r{s}_base_s039'))
                for s in range(6)] +
               [('lineagesim', os.path.join(ROOT, 'results', 'benchmark', 'sims', 'lineagesim', f'ls_r{s}_base_b040'))
                for s in (0, 3, 4, 5)])
    c1, per = SIM.claim1(members, os.path.join(STC, 'dev_triplets', 'runs'), os.path.join(STC, 'claim1_dev', 'sims_inputs'),
                         os.path.join(STC, 'claim1_dev', 'sims_runs'))
    assert c1['seeds'] == dict(wf=6, lineagesim=4)
    for f, seeds in per.items():
        for name, r in seeds.items():
            t = theirs['per_seed'][f][name]
            assert (r['L'] is None) == (t['L'] is None) and (r['L'] is None or abs(r['L'] - t['L']) < 1e-12), name
            assert r['decision']['entrants'] == t['median_entrants'], name
    assert c1['simulations']['wf'] == [per['wf'][n]['L'] for n in per['wf']]


def test_claim3_is_stage_cs_reading():
    import decide_dryrun as DD
    folders = [os.path.join(STC, 'dev_triplets', 'scores'), os.path.join(STC, 'dev_triplets', 'extension', 'scores')]
    ours, theirs = SIM.claim3(folders), DD.claim3_inputs()
    named = {('lineagesim', 'beta 0'): ('lineagesim', 'hidden')}           # stage C's pattern: _b000 read as hidden
    assert {named.get(k, k) for k in ours} == set(theirs) and ('lineagesim', 'hidden') not in ours
    for k in ours:
        t = theirs[named.get(k, k)]
        assert set(ours[k]) == set(t), k
        for e in t:
            for q in ('seed', 'evaluated'):
                assert ours[k][e][q] == t[e][q], (k, e, q)
            for q in ('R_B', 'R_P'):
                assert np.allclose(ours[k][e][q], t[e][q], equal_nan=True, rtol=0, atol=0), (k, e, q)
    seeds = dict(wf=sorted(ours[('wf', 'calibrated')]['cellrank']['seed']),
                 lineagesim=sorted(ours[('lineagesim', 'calibrated')]['cellrank']['seed']),
                 hidden=sorted(ours[('wf', 'hidden')]['cellrank']['seed']))
    inp = SIM.claim3_inputs(ours, seeds)
    assert set(inp) == {'families', 'hidden', 'seeds'} and set(inp['families']) == set(SIM.DEC.FAMILIES)
    assert inp['seeds'] == dict(wf=6, lineagesim=4, hidden=18)
    for got, k, want in [(inp['families'][f], (f, 'calibrated'), seeds[f]) for f in SIM.DEC.FAMILIES] + \
                        [(inp['hidden'], ('wf', 'hidden'), seeds['hidden'])]:
        for e in SIM.DEC.CLAIM23:
            t = theirs[k][e]
            by = {x: (b, p, v) for x, b, p, v in zip(t['seed'], t['R_B'], t['R_P'], t['evaluated'])}
            for i, x in enumerate(want):
                b, p, v = by[x]
                assert got[e]['evaluated'][i] == v and np.allclose([got[e]['R_B'][i], got[e]['R_P'][i]], [b, p],
                                                                   equal_nan=True, rtol=0, atol=0), (k, e, x)
    assert SIM.claim3_missing(ours, seeds) == dict(wf=[], lineagesim=[], hidden=[])


def score_file(folder, base, seed, entrants):
    os.makedirs(folder, exist_ok=True)
    with open(os.path.join(folder, f'{base}.json'), 'w') as fh:
        json.dump(dict(base=base, seed=seed, entrants=entrants), fh)


def ent(tool, R_B=0.1, R_P=0.4, cov=0.9, members=(0.9, 0.9, 0.9)):
    return dict(tool=tool, R_B=R_B, R_P=R_P, coverage_all=cov, coverage_members=list(members))


def test_claim3_on_synthetic_scores():
    import pytest
    with tempfile.TemporaryDirectory() as tmp:
        cal, hid = os.path.join(tmp, 'calibrated'), os.path.join(tmp, 'hidden')
        for s in (1001, 1002):
            score_file(cal, f'wf_M100_K3_r{s}_base_s039', s, [ent('cellrank'), ent('palantir', R_B=None),
                                                              ent('pba', cov=0.4, members=(0.6, 0.7, 0.8))])
            score_file(cal, f'ls_r{s}_base_b040', s, [ent('cellrank', R_B=0.2)])
            score_file(hid, f'wf_M100_K3_r{s}_base_s000', s, [ent('cellrank', R_B=0.3)])
        score_file(cal, 'wf_M100_K3_r1001_base_s100', 1001, [ent('cellrank', R_B=9.0)])     # the higher level
        score_file(cal, 'ls_r1001_base_b000', 1001, [ent('cellrank', R_B=8.0)])            # beta = 0
        score_file(cal, 'ls_r1001_base_b050', 1001, [ent('cellrank', R_B=7.0)])
        fam = SIM.claim3([cal, hid])
        assert sorted(fam) == [('lineagesim', 'beta 0'), ('lineagesim', 'calibrated'), ('lineagesim', 'higher'),
                               ('wf', 'calibrated'), ('wf', 'hidden'), ('wf', 'higher')]
        w = fam[('wf', 'calibrated')]
        assert w['cellrank']['R_B'] == [0.1, 0.1] and np.isnan(w['palantir']['R_B']).all()     # undefined: NaN
        assert w['palantir']['evaluated'] == [False, False]
        assert w['pba']['evaluated'] == [False, False]           # every member at 0.6 or more, in all three 0.4
        seeds = dict(wf=[1001, 1002, 1003], lineagesim=[1001, 1002], hidden=[1001, 1002])
        inp = SIM.claim3_inputs(fam, seeds)
        assert inp['seeds'] == dict(wf=3, lineagesim=2, hidden=2)      # the protocol's, not the files'
        c = inp['families']['wf']['cellrank']
        assert c['R_B'][:2] == [0.1, 0.1] and np.isnan(c['R_B'][2]) and c['evaluated'] == [True, True, False]
        assert inp['families']['lineagesim']['cellrank']['R_B'] == [0.2, 0.2]
        assert inp['hidden']['cellrank']['R_B'] == [0.3, 0.3]
        assert inp['families']['wf']['stemnet']['evaluated'] == [False] * 3      # an entrant never scored
        assert SIM.claim3_missing(fam, seeds) == dict(wf=[1003], lineagesim=[], hidden=[])
        with pytest.raises(ValueError, match='outside'):
            SIM.claim3_inputs(fam, dict(seeds, wf=[1001]))
        score_file(hid, 'wf_M100_K3_r1002_base_s000_copy', 1002, [])
        with pytest.raises(ValueError, match='not a level'):
            SIM.claim3([cal, hid])
        os.remove(os.path.join(hid, 'wf_M100_K3_r1002_base_s000_copy.json'))
        score_file(os.path.join(tmp, 'again'), 'wf_M100_K3_r1002_base_s000', 1002, [ent('cellrank')])
        with pytest.raises(ValueError, match='twice'):
            SIM.claim3([cal, hid, os.path.join(tmp, 'again')])
        with pytest.raises(ValueError, match='no generator'):
            SIM.level_of('lineage_r1_base_b040')


def test_stage_d_members_and_the_partial_file(monkeypatch):
    m = SIM.claim1_members('/x/sims')
    assert len(m) == 40 and m[0] == ('wf', '/x/sims/wf/wf_M100_K3_r1001_base_s039')
    assert m[-1] == ('lineagesim', '/x/sims/lineagesim/ls_r1030_base_b040')
    with tempfile.TemporaryDirectory() as tmp:
        monkeypatch.setattr(SIM, 'OUT', os.path.join(tmp, 'simulations.json'))
        monkeypatch.setattr(SIM, 'PARTIAL', os.path.join(tmp, 'simulations_partial.json'))
        monkeypatch.setattr(SIM, 'STAGED', tmp)
        monkeypatch.setattr(SIM, 'claim1', lambda *a: (dict(simulations={'wf': [], 'lineagesim': []},
                                                            seeds=dict(wf=0, lineagesim=0)), {}))
        SIM.main()
        assert not os.path.exists(SIM.OUT) and os.path.exists(SIM.PARTIAL)
        missing = json.load(open(SIM.PARTIAL))['missing']
        assert any('claim 2' in x for x in missing) and any('claim 3' in x for x in missing)


def test_claim3_beside():
    """The levels and the family beside claim 3, read as decide reads a family (claim3_entrant) and, at a hidden
    level, its check; nothing of them enters claim3_inputs."""
    rng = np.random.default_rng(2)
    with tempfile.TemporaryDirectory() as tmp:
        cal = os.path.join(tmp, 'calibrated')
        for s in range(1001, 1011):
            for base, rb in ((f'diff_K2_r{s}_base_v059', 0.5), (f'diff_K2_r{s}_base_v000', 0.3),
                             (f'wf_M100_K3_r{s}_base_s100', 0.1), (f'ls_r{s}_base_b000', 0.05)):
                score_file(cal, base, s, [ent(e, R_B=rb + 0.01 * rng.normal(), R_P=0.6 + 0.01 * rng.normal())
                                          for e in SIM.DEC.CLAIM23])
        fam = SIM.claim3([cal])
        seeds = {('diffusion', 'calibrated'): range(1001, 1011), ('diffusion', 'hidden'): range(1001, 1011),
                 ('wf', 'higher'): range(1001, 1011), ('lineagesim', 'beta 0'): range(1001, 1013)}
        b = SIM.claim3_beside(fam, seeds)
        assert set(b) == {'diffusion at the calibrated level', 'diffusion at the hidden level', 'wf at the higher level',
                          'lineagesim at the beta 0 level'}
        d = b['diffusion at the calibrated level']['entrants']['cellrank']
        r = fam[('diffusion', 'calibrated')]['cellrank']
        want = SIM.DEC.claim3_entrant(r['R_B'], r['R_P'], r['evaluated'], 10)
        assert d == want and d['evaluable'] and np.isclose(d['mean_abs_R_B'], np.mean(np.abs(r['R_B'])))
        h = b['diffusion at the hidden level']
        assert h['check'] == SIM.DEC.claim3_check(SIM._over_seeds(fam[('diffusion', 'hidden')], range(1001, 1011), 'x'), 10)
        assert 'check' not in b['wf at the higher level']
        ls = b['lineagesim at the beta 0 level']
        assert ls['seeds'] == 12 and ls['without_a_score'] == [1011, 1012]   # counted over the protocol's seeds
        inp = SIM.claim3_inputs(fam, dict(wf=range(1001, 1011), lineagesim=range(1001, 1011), hidden=range(1001, 1011)))
        assert not any(inp['families'][f]['cellrank']['evaluated'][i] for f in SIM.DEC.FAMILIES for i in range(10))
        assert SIM.CLAIM3_BESIDE[('diffusion', 'calibrated')] == range(1001, 1046)
        assert SIM.CLAIM3_BESIDE[('diffusion', 'hidden')] == range(1001, 1011)



def test_the_time_tier_reads_its_own_seeds_from_every_triplet():
    """Correction C17 (2026-11-30): score_triplet writes a record of every tool on every triplet, so the calibrated
    level's triplets of seeds 1011-1045 carry moscot's and Waddington-OT's records too, with no run on all three
    members. The time tier's table reads its seeds (1001-1010) and leaves those out; before C17 it refused them (the
    scoring's first run, 2026-11-30 19:46). One evaluated outside its seeds is refused."""
    import pytest
    with tempfile.TemporaryDirectory() as tmp:
        cal = os.path.join(tmp, 'calibrated')
        for s in range(1001, 1046):
            for base in (f'wf_M100_K3_r{s}_base_s039', f'ls_r{s}_base_b040'):
                tt = ([ent('moscot', R_B=0.3, R_P=0.5), ent('wot', R_B=0.05)] if s <= 1010 else
                      [ent('moscot', R_B=None, R_P=None, cov=None), ent('wot', R_B=None, R_P=None, cov=None)])
                score_file(cal, base, s, [ent(t) for t in SIM.DEC.CLAIM23] + tt)
        fam_t = SIM.claim3([cal], tools=SIM.TIME_TIER)
        assert fam_t[('wf', 'calibrated')]['moscot']['seed'] == list(range(1001, 1046))      # as score_triplet writes
        tt = SIM.claim3_time_tier(fam_t)
        want = SIM.DEC.claim3_entrant(R_B=[0.3] * 10, R_P=[0.5] * 10, evaluated=[True] * 10, seeds=10)
        for f in SIM.DEC.FAMILIES:
            m = tt[f]['entrants']['moscot']
            assert {k: m[k] for k in want} == want and m['R_B_per_seed'] == [0.3] * 10 and tt[f]['seeds'] == list(
                range(1001, 1011))
        stray = SIM.claim3([cal], tools=SIM.TIME_TIER)
        r = stray[('lineagesim', 'calibrated')]['wot']
        i = r['seed'].index(1020)
        r['R_B'][i], r['R_P'][i], r['evaluated'][i] = 0.1, 0.4, True                        # a run on all three there
        with pytest.raises(ValueError, match=r'the time tier: wot is evaluated on seeds \[1020\], outside 1001-1010'):
            SIM.claim3_time_tier(stray)


def test_the_time_tier_beside_claim_3():
    """R16 (the coordinating session, 2026-11-29): moscot and Waddington-OT on the triplets at the calibrated level,
    seeds 1001-1010, R_P and R_B per family through decide.claim3_entrant, in a table beside claim 3; they cannot
    enter E (decide's input holds the seven entrants alone, and decide refuses another)."""
    import pytest
    with tempfile.TemporaryDirectory() as tmp:
        for s in range(1001, 1011):
            for f, base in (('wf', f'wf_M100_K3_r{s}_base_s039'), ('lineagesim', f'ls_r{s}_base_b040')):
                score_file(os.path.join(tmp, 'calibrated'), base, s,
                           [ent(t) for t in SIM.DEC.CLAIM23] + [ent('moscot', R_B=0.3, R_P=0.5), ent('wot', R_B=0.05)])
        fam = SIM.claim3([os.path.join(tmp, 'calibrated')])
        assert all(set(v) == set(SIM.DEC.CLAIM23) for v in fam.values())          # the seven alone
        tt = SIM.claim3_time_tier(SIM.claim3([os.path.join(tmp, 'calibrated')], tools=SIM.TIME_TIER))
        assert set(tt) == set(SIM.DEC.FAMILIES) and set(tt['wf']['entrants']) == {'moscot', 'wot'}
        m = tt['wf']['entrants']['moscot']
        want = SIM.DEC.claim3_entrant(R_B=[0.3] * 10, R_P=[0.5] * 10, evaluated=[True] * 10, seeds=10)
        assert {k: m[k] for k in want} == want and m['R_B_per_seed'] == [0.3] * 10
        inp = SIM.claim3_inputs(fam, dict(wf=range(1001, 1011), lineagesim=range(1001, 1011), hidden=range(1001, 1011)))
        assert 'moscot' not in inp['families']['wf'] and 'wot' not in inp['families']['lineagesim']
        bad = {f: dict(inp['families'][f], moscot=dict(R_B=[0.3] * 10, R_P=[0.5] * 10, evaluated=[True] * 10))
               for f in SIM.DEC.FAMILIES}
        chk = SIM.DEC.claim3_check(inp['hidden'], 10)
        with pytest.raises(ValueError):
            SIM.DEC.claim3_verdict(bad, chk, dict(wf=10, lineagesim=10))
