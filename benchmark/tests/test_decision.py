"""Stage E's decision (benchmark/confirm/decision.py) on synthetic per-dataset results and simulation summaries: no
dataset, run or result of the benchmark is read.
- the verdicts are decide.decide's on the same inputs, nothing added that decides;
- the datasets: claim 1 over tiers 1 and 2, claim 2 over tier 1 (a tier-2 result with a claim 2 block never in it),
  Watermelon in neither verdict and in the run beside (main() records both, the verdict without it; read_scores reads
  it), a dataset without a result for either claim named as absent, T3 reported as left out, a result file of no
  dataset named and not read;
- section 7's sources written out here;
- beside each test: the random-effects summary over the eligible datasets with a variance, as stats.random_effects
  gives it by hand, a dataset without a variance named and left out of it, an ineligible dataset never in it; the
  claim with each source left out in turn, the test over every other eligible dataset (with a variance or not) and the
  summary over those with one;
- claim 2's native arm reaches decide (the pipeline label), its condition as written (not coerced), a missing key
  refused;
- no decision without the simulations' summaries."""
import os
import sys
import tempfile

import numpy as np
import pytest

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'benchmark', 'confirm'))
sys.path.insert(0, os.path.join(ROOT, 'benchmark'))
import decision as DN  # noqa: E402
DN.INCLUSION_DIR = None   # synthetic results: the scorer's recomputation stands in for the ledgered record (H8)
import decide as DEC  # noqa: E402
import stats as BS  # noqa: E402

RNG = np.random.default_rng(0)


def dataset_result(ds, ratio, var1, cref, var2, with_claim2=True):
    r = dict(claim1=dict(inputs=dict(ratios={e: list(ratio * np.exp(0.1 * RNG.normal(size=10))) for e in DEC.CLAIM1},
                                     runs={e: dict(pca=True, umap=True, spread_pca=0.2, spread_umap=0.3)
                                           for e in DEC.CLAIM1}),
                         variance=dict(variance=var1)))
    if with_claim2:
        r['claim2'] = dict(c_ref={e: cref + 0.05 * RNG.normal() for e in DEC.CLAIM23},
                           spread={e: cref + 0.1 + 0.05 * RNG.normal() for e in DEC.CLAIM23}, condition=True,
                           native=DEC.NOT_RUN, larger=DEC.NOT_RUN, variance=dict(var_D=var2, var_E=2 * var2))
    return r


def simulations():
    seeds = dict(wf=10, lineagesim=10)
    fam = {f: {e: dict(R_B=list(0.5 + 0.1 * RNG.normal(size=10)), R_P=list(0.3 + 0.1 * RNG.normal(size=10)),
                       evaluated=[True] * 10) for e in DEC.CLAIM23} for f in DEC.FAMILIES}
    hidden = {e: dict(R_B=list(0.3 + 0.02 * RNG.normal(size=10)), R_P=list(0.3 + 0.02 * RNG.normal(size=10)),
                      evaluated=[True] * 10) for e in DEC.CLAIM23}
    return dict(claim1=dict(simulations={f: list(0.4 + 0.1 * RNG.normal(size=10)) for f in DEC.FAMILIES}, seeds=seeds),
                claim2=dict(simulations={f: dict(D=list(0.4 + 0.1 * RNG.normal(size=10)),
                                                 E=list(0.3 + 0.1 * RNG.normal(size=10))) for f in DEC.CLAIM2_FAMILIES},
                            seeds={f: 10 for f in DEC.CLAIM2_FAMILIES}),
                claim3=dict(families=fam, hidden=hidden, seeds=dict(wf=10, lineagesim=10, hidden=10)))


def scores():
    out = {}
    for i, ds in enumerate(DN.TIER1):
        out[ds] = dataset_result(ds, 1.5 + 0.1 * i, 0.01 * (1 + i), 0.5 + 0.02 * i, 0.001 * (1 + i))
        out[ds]['inclusion'] = dict(condition_met=True, skill=0.3, ci95=[0.2, 0.4])
    for i, ds in enumerate(DN.TIER2):
        out[ds] = dataset_result(ds, 1.3 + 0.1 * i, 0.02, None, None, with_claim2=False)
    out['C7'] = dataset_result('C7', 3.0, 0.05, 0.9, 0.004)
    out['C7']['inclusion'] = dict(condition_met=True, skill=0.3, ci95=[0.2, 0.4])
    return out


def test_verdicts_are_decides_and_the_datasets():
    sc, sims = scores(), simulations()
    del sc['C4']                                         # a dataset without a result: absent
    res = DN.decision(sc, sims)
    c1, _ = DN.claim1_datasets(sc, DN.TIER1 + DN.TIER2)
    c2, _ = DN.claim2_datasets(sc, DN.TIER1)
    want = DEC.decide(claim1=dict(datasets=c1, **sims['claim1']), claim2=dict(datasets=c2, **sims['claim2']),
                      claim3=sims['claim3'])
    assert res['verdicts'] == want['verdicts'] and res['labels'] == want['labels'] and res['reasons'] == want['reasons']
    assert res['datasets']['claim1'] == sorted(set(DN.TIER1 + DN.TIER2) - {'C4'})
    assert res['datasets']['claim2'] == sorted(set(DN.TIER1) - {'C4'}) and res['datasets']['absent'] == ['C4']
    assert 'C7' not in res['claim1']['datasets'] and 'C7' not in res['claim2']['datasets']
    wb = DN.decision(sc, sims, with_beside=True)
    assert 'C7' in wb['claim1']['datasets'] and 'C7' in wb['claim2']['datasets']
    assert all(c1[d]['source'] == DN.SOURCES[d] for d in c1) and c1['T1']['native'] == DEC.NOT_RUN


def test_summary_beside_by_hand():
    sc, sims = scores(), simulations()
    sc['C5']['claim1']['variance']['variance'] = None    # no variance: named, left out of the summary
    sc['C5']['claim1']['variance']['why'] = 'bootstrap draws with an undefined per-draw median'
    res = DN.decision(sc, sims)
    e1 = res['claim1']['eligible']
    b = res['beside']['claim1']
    assert b['without_a_variance'] == ['C5'] and 'C5' in e1
    # R2: named with the scorer's reason, left out of the weighted summary only; the summary's k beside the test's
    assert b['without_a_variance_why'] == {'C5': 'bootstrap draws with an undefined per-draw median'}
    assert b['k_test'] == len(e1) and b['k_summary'] == len(e1) - 1
    have = [d for d in e1 if d != 'C5']
    want = BS.random_effects([res['claim1']['datasets'][d]['L'] for d in have],
                             [sc[d]['claim1']['variance']['variance'] for d in have])
    assert np.isclose(b['random_effects']['mu'], want['mu']) and np.isclose(b['random_effects']['se'], want['se'])
    loo = b['leave_one_source_out']
    assert set(loo) == {DN.SOURCES[d] for d in e1}       # Xie (C5, without a variance) is left out in turn too
    w = loo['Weinreb']                                   # C1 and C2 left out together
    keep = [d for d in e1 if DN.SOURCES[d] != 'Weinreb']  # the test over every other eligible dataset, C5 among them
    assert 'C5' in keep and w['datasets'] == keep and w['t_test']['df'] == len(keep) - 1
    assert np.isclose(w['t_test']['mu'], np.mean([res['claim1']['datasets'][d]['L'] for d in keep]))
    kv = [d for d in keep if d != 'C5']
    want = BS.random_effects([res['claim1']['datasets'][d]['L'] for d in kv],
                             [sc[d]['claim1']['variance']['variance'] for d in kv])
    assert np.isclose(w['random_effects']['mu'], want['mu']) and w['without_a_variance'] == ['C5']
    assert w['k_test'] == len(keep) and w['k_summary'] == len(kv)
    x = loo['Xie']
    assert x['datasets'] == [d for d in e1 if d != 'C5'] and np.isclose(
        x['random_effects']['mu'], BS.random_effects([res['claim1']['datasets'][d]['L'] for d in have],
                                                     [sc[d]['claim1']['variance']['variance'] for d in have])['mu'])
    e2 = res['claim2']['eligible']
    bd = res['beside']['claim2_D']
    want = BS.random_effects([res['claim2']['datasets'][d]['D'] for d in e2],
                             [sc[d]['claim2']['variance']['var_D'] for d in e2])
    assert np.isclose(bd['random_effects']['mu'], want['mu'])
    be = res['beside']['claim2_E']
    want = BS.random_effects([res['claim2']['datasets'][d]['E'] for d in e2],
                             [sc[d]['claim2']['variance']['var_E'] for d in e2])
    assert np.isclose(be['random_effects']['mu'], want['mu'])


def test_sources_are_section_7s():
    assert DN.SOURCES == {'C1': 'Weinreb', 'C2': 'Weinreb', 'C3': 'Jindal', 'C4': 'Jindal', 'C5': 'Xie',
                          'C8': 'Gao and Barile', 'C7': 'Oren', 'T1': 'setty', 'T2': 'pancreas', 'T4': 'lung',
                          'T5': 'hemato'}
    assert DN.TIER1 == ('C1', 'C2', 'C3', 'C4', 'C5', 'C8') and DN.TIER2 == ('T1', 'T2', 'T4', 'T5')
    assert DN.BESIDE == ('C7',)


def test_the_datasets_of_each_claim():
    sc, sims = scores(), simulations()
    sc['T1']['claim2'] = dict(sc['C1']['claim2'])         # a tier-2 result with a claim 2 block: never in claim 2
    del sc['C3']['claim2']                                # a tier-1 dataset with claim 1 and no claim 2: absent
    res = DN.decision(sc, sims)
    assert res['datasets']['claim2'] == sorted(set(DN.TIER1) - {'C3'}) and 'T1' not in res['claim2']['datasets']
    assert res['datasets']['absent'] == ['C3']
    # an ineligible dataset (two of claim 1's four entrants without runs) has an L and is never in the summary beside
    for e in DEC.CLAIM1[:2]:
        sc['C2']['claim1']['inputs']['runs'][e] = dict(pca=False, umap=False, spread_pca=None, spread_umap=None)
    res = DN.decision(sc, sims)
    assert res['claim1']['datasets']['C2']['L'] is not None and 'C2' not in res['claim1']['eligible']
    assert 'C2' not in res['beside']['claim1']['datasets']
    assert all('C2' not in (v or {}).get('datasets', []) for v in res['beside']['claim1']['leave_one_source_out'].values())


def test_claim2s_native_arm_and_its_inputs():
    sc, sims = scores(), simulations()
    for ds in DN.TIER1:                                   # the native arm compresses less: its D of the other sign
        sc[ds]['claim2']['native'] = dict(c_ref={e: 1.5 for e in DEC.CLAIM23}, spread={e: 1.5 for e in DEC.CLAIM23})
    res = DN.decision(sc, sims)
    assert 'not robust to the pipeline' in res['labels'][1]
    sc, sims = scores(), simulations()
    assert 'not robust to the pipeline' not in DN.decision(sc, sims)['labels'][1]
    sc['C1']['claim2']['condition'] = 'False'             # as written, not coerced: decide refuses it
    with pytest.raises(ValueError, match='True or False'):
        DN.decision(sc, sims)
    sc, sims = scores(), simulations()
    del sc['C2']['claim2']['larger']
    with pytest.raises(KeyError, match='larger'):
        DN.decision(sc, sims)


def test_main_records_both_runs(monkeypatch):
    import json
    sc, sims = scores(), simulations()
    with tempfile.TemporaryDirectory() as tmp:
        folder = os.path.join(tmp, 'scores')
        os.makedirs(folder)
        import score as SC
        for ds, r in sc.items():
            with open(os.path.join(folder, f'{ds}.json'), 'w') as fh:
                json.dump(SC.jsonable(r), fh)
        for extra in ('T3.json', 'truth_C1.json'):
            with open(os.path.join(folder, extra), 'w') as fh:
                fh.write('{}')
        with open(os.path.join(tmp, 'simulations.json'), 'w') as fh:
            json.dump(SC.jsonable(sims), fh)
        monkeypatch.setattr(DN, 'SCORES', folder)
        monkeypatch.setattr(DN, 'SIMULATIONS', os.path.join(tmp, 'simulations.json'))
        monkeypatch.setattr(DN, 'OUT', os.path.join(tmp, 'decision.json'))
        assert 'C7' in DN.read_scores()
        with pytest.raises(RuntimeError, match='guard 2'):    # main() reads the ledgered inclusion records (H8)
            DN.main()
        inclusion = os.path.join(tmp, 'inclusion')            # inclusion.py's records, as the scorer computed them
        os.makedirs(inclusion)
        for ds, r in sc.items():
            if r.get('inclusion'):
                with open(os.path.join(inclusion, f'{ds}.json'), 'w') as fh:
                    json.dump(SC.jsonable(r['inclusion']), fh)
        monkeypatch.setattr(DN, 'INCLUSION_DIR', inclusion)
        DN.main()
        out = json.load(open(DN.OUT))
        w, b = out['without_watermelon'], out['with_watermelon_beside']
        assert 'C7' not in w['claim1']['datasets'] and 'C7' not in w['claim2']['datasets']
        assert 'C7' in b['claim1']['datasets'] and 'C7' in b['claim2']['datasets']
        assert out['files_not_read'] == ['T3.json'] and 'T3' in w['datasets']['left_out']


def test_no_decision_without_the_simulations(monkeypatch):
    with tempfile.TemporaryDirectory() as tmp:
        monkeypatch.setattr(DN, 'SIMULATIONS', os.path.join(tmp, 'simulations.json'))
        monkeypatch.setattr(DN, 'INCLUSION_DIR', tmp)           # guard 2 passed: an inclusion folder is named
        with pytest.raises(SystemExit):
            DN.main()


if __name__ == '__main__':
    sys.exit(pytest.main([__file__, '-q', '-p', 'no:cacheprovider']))


def test_beside_claim_1_and_claim_3():
    """Beside claim 1, the 3-D UMAP's L per eligible dataset (as the scorer records decide's reading of its draws);
    beside claim 3, the simulations' levels and family that condition nothing, as written; neither decides."""
    import inspect
    import score as SC
    src = inspect.getsource(SC.confirmation)
    assert "decision=DEC.claim1_dataset(r3, ru3))" in src and "inputs=dict(ratios=r3, runs=ru3)" in src
    import copy
    sc, sims = scores(), simulations()
    sc0, sims0 = copy.deepcopy(sc), copy.deepcopy(sims)
    for i, ds in enumerate(DN.TIER1 + DN.TIER2):
        sc[ds]['claim1_umap3_beside'] = dict(decision=dict(L=0.1 * i if ds != 'C3' else None))
    sims['claim3_beside'] = {'diffusion at the calibrated level': dict(seeds=45)}
    res = DN.decision(sc, sims)
    b = res['beside']['claim1_umap3']
    e1 = res['claim1']['eligible']
    assert set(b['L']) == set(e1) and b['L']['C3'] is None and b['datasets_with_an_L'] == len(e1) - 1
    assert np.isclose(b['mean'], np.mean([v for v in b['L'].values() if v is not None]))
    assert res['beside']['claim3_simulations'] == sims['claim3_beside']
    want = DN.decision(sc0, sims0)                       # the same inputs without them: nothing decides by them
    assert res['verdicts'] == want['verdicts'] and res['labels'] == want['labels'] and res['reasons'] == want['reasons']
    assert res['claim1'] == want['claim1'] and res['claim2'] == want['claim2'] and res['claim3'] == want['claim3']


def test_crests_line():
    """Section 2.4: CREST's estimate for every claim on its own line: D and E with their percentile intervals as the
    scorer records them, L and R_B with their variances, its eligibility; printed even where it is outside every
    verdict."""
    sc, sims = scores(), simulations()
    sc['C5']['claim2']['variance'].update(ci95_D=[0.3, 0.6], ci95_E=[0.2, 0.5])
    sc['C5']['claim3'] = {e: dict(R_B=0.4, per_condition={'deplete:E1': [0.4]}) for e in DEC.CLAIM23}
    sc['C5']['claim3_variance'] = {e: dict(variance=0.01) for e in DEC.CLAIM23}
    sc['C5']['claim3_variance']['palantir'].update(ci95_clones_draws_held_fixed=[0.3, 0.5], s_d=0.1, draws_defined=3,
                                                   SE_c=0.08)
    sc['C5']['claim1']['variance'].update(ci95_clones_draws_held_fixed=[0.1, 0.4], s_d=0.2, draws_defined=3)
    res = DN.decision(sc, sims)
    c = res['crest']
    assert c['dataset'] == 'C5' and c['outside_every_verdict'] is None
    assert c['claim1']['L'] == res['claim1']['datasets']['C5']['L'] and np.isclose(c['claim1']['variance'], 0.05)
    # R9: the percentile interval over the clones with the draws held fixed, labelled so; s_d, n and the summary's
    # standard error beside; no normal interval
    assert np.isclose(c['claim1']['se'], np.sqrt(0.05)) and c['claim1']['ci95'] == [0.1, 0.4]
    assert c['claim1']['ci95_is'] == DN.HELD_FIXED and c['claim1']['s_d'] == 0.2 and c['claim1']['n'] == 3
    assert c['claim2']['D'] == res['claim2']['datasets']['C5']['D'] and c['claim2']['ci95_D'] == [0.3, 0.6]
    p = c['claim3_R_B']['palantir']
    assert c['claim2']['ci95_E'] == [0.2, 0.5] and p['R_B'] == 0.4 and p['variance'] == 0.01 and np.isclose(p['se'], 0.1)
    assert p['ci95'] == [0.3, 0.5] and p['ci95_is'] == DN.HELD_FIXED and p['n'] == 3 and p['SE_c'] == 0.08
    assert c['claim3_R_B']['scrl']['ci95'] is None and c['claim3_R_B']['scrl']['ci95_is'].startswith('no interval')
    assert not any('1.96' in str(x) for x in (c['claim1'], p))
    sc['C5']['inclusion'] = dict(condition_met=False, skill=0.0, ci95=[-0.1, 0.1])
    res = DN.decision(sc, sims)
    assert 'C5' not in res['claim1']['datasets'] and res['crest']['outside_every_verdict'] is not None
    assert res['crest']['claim1']['L'] == c['claim1']['L'] and res['crest']['claim2']['D'] == c['claim2']['D']
    assert res['crest']['claim3_R_B']['palantir']['R_B'] == 0.4      # its estimates printed all the same
    del sc['C5']
    assert DN.decision(sc, sims)['crest'] == dict(note='CREST (C5) has no result')


def test_claim2_readings_beside():
    """Every entrant's reading in every dataset of claim 2, and the pooled slope b, from the scorer's rows at the
    primary minimum; an entrant without a run or a block says why; nothing decides by them."""
    import copy
    sc, sims = scores(), simulations()
    sc0, sims0 = copy.deepcopy(sc), copy.deepcopy(sims)
    for ds in DN.TIER1:
        sc[ds]['min2'] = dict(entrants={e: dict(run=e, row=dict(coverage_early_third=0.8, c2_early_third=dict(
            reading='later', b=1.2, b_ci95=[1.0, 1.4]))) for e in DEC.CLAIM23})
    sc['C1']['min2']['entrants']['scrl'] = dict(run=None)
    sc['C1']['min2']['entrants']['pba'] = dict(run='pba', row=dict(c2_early_third=None))
    res = DN.decision(sc, sims)
    r = res['beside']['claim2_readings']
    assert set(r) == set(DN.TIER1) and r['C2']['palantir'] == dict(run='palantir', reading='later', b=1.2,
                                                                   b_ci95=[1.0, 1.4], coverage_early_third=0.8)
    assert r['C1']['scrl']['why'] == 'no run with an estimate' and 'fewer than 10' in r['C1']['pba']['why']
    assert 'T1' not in r                                  # tier 2: no claim 2
    want = DN.decision(sc0, sims0)                        # the same inputs without the rows: nothing decides by them
    assert res['verdicts'] == want['verdicts'] and res['labels'] == want['labels'] and res['claim2'] == want['claim2']


def test_the_minimum_of_5_beside():
    """The sensitivity analysis at a minimum of 5 later cells, beside: each tier-1 dataset's L, D, E and R_B there as the
    scorer records them, the scorer computing claims 1 and 3 on the scored cells at that minimum; nothing decides."""
    import copy
    import inspect
    import score as SC
    src = inspect.getsource(SC.confirmation)
    i = src.index("t5 = truth(ds, SENSITIVITY, inputs)")
    assert i < src.index("r5, ru5, d5 = claim1(D5)") < src.index("c35 = claim3(D5, conds)")
    assert "t5['rows'], t5['clone_of_row'], man['ends']" in src and "out[f'beside_min{SENSITIVITY}']" in src
    assert "scored_clones=int(len(np.unique(t5['clone_of_row'])))" in src             # section 2.3, point 3
    sc, sims = scores(), simulations()
    sc0, sims0 = copy.deepcopy(sc), copy.deepcopy(sims)
    sc['C2']['beside_min5'] = dict(scored_cells=381, scored_clones=120, claim1=dict(decision=dict(L=0.3)),
                                   claim3={'palantir': dict(R_B=0.7), 'scrl': dict(R_B=None)})
    sc['C2']['claim2_min5'] = dict(decision=dict(D=0.4, E=0.2))
    sc['C3']['beside_min5'] = dict(note='no scored cell at this minimum')
    res = DN.decision(sc, sims)
    m = res['beside']['minimum_5']
    assert m['C2'] == dict(scored_cells=381, scored_clones=120, L=0.3, D=0.4, E=0.2,
                           R_B={'palantir': 0.7, 'scrl': None}, note=None)
    assert m['C3']['note'] == 'no scored cell at this minimum' and 'C1' not in m and 'T1' not in m
    want = DN.decision(sc0, sims0)
    assert res['verdicts'] == want['verdicts'] and res['claim1'] == want['claim1'] and res['claim3'] == want['claim3']



def test_claim3_mean_abs_index_over_R_Bs_conditions():
    """R14: the mean |index| beside R_B follows R_B's conditions and draws (score.claim3's mean_abs_index: each
    condition's mean |index| over its draws, then the mean over the conditions), not pooled over (condition, draw)."""
    per = {'deplete:A': [0.1, 0.1, 0.1], 'branch:A': [-0.7, None, None]}
    sc = {ds: dict(claim3={e: dict(R_B=-0.3, per_condition=per, mean_abs_index=0.4,
                                   beside_conditions_with_an_index=dict(mean=-0.3, conditions=2))
                           for e in DEC.CLAIM23}) for ds in ('C1', 'C3')}
    r = DN.claim3_real(sc, ['C1', 'C3'])['entrants']['palantir']
    assert r['mean_abs_index_by_dataset'] == {'C1': 0.4, 'C3': 0.4} and np.isclose(r['mean_abs_index'], 0.4)
    assert r['beside_conditions_with_an_index']['C1']['conditions'] == 2


def test_the_diffusion_line():
    """R11: one line in the report: claim 1 has no diffusion run in the frozen counts; the diffusion stands beside
    claim 3."""
    res = DN.decision(scores(), simulations())
    assert res['beside']['diffusion'] == DN.DIFFUSION_LINE and 'no diffusion run' in DN.DIFFUSION_LINE
    assert 'beside claim 3' in DN.DIFFUSION_LINE


def test_claim2s_flat_entrants_printed_beside():
    """The scorer's flat entrants beside each dataset's D and E (both arms, 49,116 cells), deciding nothing."""
    import copy
    sc, sims = scores(), simulations()
    sc0, sims0 = copy.deepcopy(sc), copy.deepcopy(sims)
    sc['C1']['claim2']['flat_beside'] = dict(flat={'scrl': dict(spread_all=0.0, spread_ratio_early_third=0.0)},
                                            D_without_the_flat=0.3, E_without_the_flat=0.2, entrants_D=6, entrants_E=6)
    res = DN.decision(sc, sims)
    assert res['beside']['claim2_flat']['C1']['matched']['flat'] == {'scrl': dict(spread_all=0.0,
                                                                                  spread_ratio_early_third=0.0)}
    r0 = DN.decision(sc0, sims0)
    assert r0['verdicts'] == res['verdicts'] and r0['claim2'] == res['claim2']      # it decides nothing


def test_the_simulations_claim2_beside_printed():
    """The second reading: the decision prints the simulations' claim 2 beside (the known answer, the c_ref difference,
    the flat entrants per family, the higher level), deciding nothing."""
    sc, sims = scores(), simulations()
    sims['claim2_beside'] = dict(known_answer={'wf': dict(reading='not shown by the bracket')})
    res = DN.decision(sc, sims)
    assert res['beside']['claim2_simulations']['calibrated'] == sims['claim2_beside']
    assert 'not in the simulations' in res['beside']['claim2_simulations']['higher_level']
