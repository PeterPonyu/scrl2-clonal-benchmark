"""Planted faults in the decision code (plan, section 34; notes/benchmark/GATE3_THIRD_READING_2026-11-25.md, section C):
each entry below changes one line of a copy of benchmark/decide.py (or benchmark/stats.py) in a temporary folder, and
benchmark/tests/test_decide.py must fail on every one. The list holds the fifteen faults of the third reading that the
earlier checks let pass, each threshold at its exact value, the other rules of sections 7 and 9 that the code holds,
claim 1's rules of plan section 35 (its four entrants, the floor of 0.01, the failures on the UMAP, the two labels),
the wrong inputs of the fourth reading, and the reviewer's 67 faults of that reading. Nothing in the repository is changed.
Run: env/matrix/bin/python -I benchmark/tests/planted_faults.py      (exit 1 if a fault survives)
"""
import os, shutil, subprocess, sys, tempfile
ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))
PY = os.path.join(ROOT, 'env/matrix/bin/python')
M = [  # (name, file, old, new)
 ('two thirds strict (the shared count)', 'decide.py', 'return n >= 2 and 3 * n >= 2 * total', 'return n >= 2 and 3 * n > 2 * total'),
 ('two thirds strict in claim 3 only', 'decide.py', "out = dict(seeds=int(len(ev)), evaluated=n, evaluable=at_least_two_thirds(n, len(ev)))", "out = dict(seeds=int(len(ev)), evaluated=n, evaluable=bool(n >= 2 and 3 * n > 2 * len(ev)))"),
 ('two thirds strict in the simulations only', 'decide.py', "if not at_least_two_thirds(int(ok.sum()), len(y)):", "if not (int(ok.sum()) >= 2 and 3 * int(ok.sum()) > 2 * len(y)):"),
 ('two thirds strict in the check only', 'decide.py', "if at_least_two_thirds(int(ev.sum()), len(ev)):", "if int(ev.sum()) >= 2 and 3 * int(ev.sum()) > 2 * len(ev):"),
 ('p_in without the factor of |E|', 'decide.py', "con = {e: max(min(1.0, per[f][e]['p_in'] * m) for f in FAMILIES) for e in E}", "con = {e: max(min(1.0, per[f][e]['p_in']) for f in FAMILIES) for e in E}"),
 ('E over either family', 'decide.py', "E = [e for e in CLAIM23 if all(per[f].get(e, {}).get('evaluable') for f in FAMILIES)", "E = [e for e in CLAIM23 if any(per[f].get(e, {}).get('evaluable') for f in FAMILIES)"),
 ('contradicted: the smaller over families', 'decide.py', "con = {e: max(min(1.0, per[f][e]['p_in'] * m) for f in FAMILIES) for e in E}", "con = {e: min(min(1.0, per[f][e]['p_in'] * m) for f in FAMILIES) for e in E}"),
 ('p_out without the factor 2', 'decide.py', "p_out=float(min(1.0, 2 * min(p_B, p_P)))", "p_out=float(min(1.0, min(p_B, p_P)))"),
 ("the check's t one-sided", 'decide.py', "tk = sps.t.ppf(0.95, n - 1), sps.t.ppf(1 - LEVEL / k / 2, n - 1)", "tk = sps.t.ppf(0.95, n - 1), sps.t.ppf(1 - LEVEL / k, n - 1)"),
 ("the check's t independent of k", 'decide.py', "tk = sps.t.ppf(0.95, n - 1), sps.t.ppf(1 - LEVEL / k / 2, n - 1)", "tk = sps.t.ppf(0.95, n - 1), sps.t.ppf(1 - LEVEL / 2, n - 1)"),
 ('bounded off a 95% interval', 'decide.py', "t90, tk = sps.t.ppf(0.95, n - 1)", "t90, tk = sps.t.ppf(0.975, n - 1)"),
 ("half of claim 1's draws strict", 'decide.py', 'return total > 0 and 2 * n >= total', 'return total > 0 and 2 * n > total'),
 ('p_in the smaller of its tests', 'decide.py', "p_in = max(_p_one(a, B_MAX, False), _p_one(p, P_MIN, True)) if steady else 1.0", "p_in = min(_p_one(a, B_MAX, False), _p_one(p, P_MIN, True)) if steady else 1.0"),
 ('signed R_B', 'decide.py', "a, p = np.abs(R_B[ev]), R_P[ev]", "a, p = R_B[ev], R_P[ev]"),
 ('the unit label at 0.025', 'decide.py', "elif p_src >= LEVEL:", "elif p_src >= LEVEL / 2:"),
 ('E needs six', 'decide.py', 'MIN_E = 5', 'MIN_E = 6'),
 ("the marking's shift at 0.2", 'decide.py', "return R_P + np.clip(P_MIN - R_P, -MARGIN, MARGIN)", "return R_P + np.clip(P_MIN - R_P, -2 * MARGIN, 2 * MARGIN)"),
 ('the marking in the direction of the mean', 'decide.py', "return R_P + np.clip(P_MIN - R_P, -MARGIN, MARGIN)", "return R_P + MARGIN * np.sign(P_MIN - R_P.mean())"),
 ('E without the hidden level', 'decide.py', "and e in check['covered'] and e not in aside]", "and e not in aside]"),
 ('claim 2: the smaller of D and E', 'decide.py', "p = max(a['p_one_sided'], b['p_one_sided'])", "p = min(a['p_one_sided'], b['p_one_sided'])"),
 ("claim 2: the simulations' condition ignored", 'decide.py', "p_supported=float(p) if sims['met'] else None,", "p_supported=float(p),"),
 ('claim 2: the condition on D alone', 'decide.py', "sims = dict(met=bool(met_D and met_E), D=fam_D, E=fam_E)", "sims = dict(met=bool(met_D), D=fam_D, E=fam_E)"),
 ('claim 2: the unit label from D alone', 'decide.py', "sources_test=dict(p=None if None in ps else float(max(ps)),", "sources_test=dict(p=None if None in ps else float(ps[0]),"),
 ('NaN on an evaluated seed read silently', 'decide.py', "    if not (np.isfinite(R_B[ev]).all() and np.isfinite(R_P[ev]).all()):\n        raise", "    if False:\n        raise"),
 ('NaN effect read silently', 'decide.py', "    if not np.isfinite(y).all():\n        raise", "    if False:\n        raise"),
 ('zero variance at 0 gives p = 0', 'decide.py', "return (0.0 if direction * y[0] > 0 else 1.0), t", "return (0.0 if direction * y[0] >= 0 else 1.0), t"),
 ('zero variance in claim 3: not exact', 'decide.py', "return 0.0 if (x[0] > null if greater else x[0] < null) else 1.0", "return 0.0 if (x[0] >= null if greater else x[0] <= null) else 1.0"),
 ('claim 2 variance drops undefined draws', 'decide.py', "lo, hi = SC.percentile_interval(1 - per, 0.95, 'unbounded')", "lo, hi = SC.percentile_interval((1 - per)[np.isfinite(per)], 0.95, 'unbounded')"),
 ("the rerun's flag ignored", 'decide.py', "rerun=bool(rerun), final=not (fault_found and not rerun))", "rerun=bool(rerun), final=not fault_found)"),
 ('claim 2 eligibility on either quantity', 'decide.py', "both = [e for e in ec if e in es]", "both = list(dict.fromkeys(ec + es))"),
 ("a family's p the smallest p_out", 'decide.py', "fam_p = {f: max(per[f][e]['p_out'] for e in E) for f in FAMILIES}", "fam_p = {f: min(per[f][e]['p_out'] for e in E) for f in FAMILIES}"),
 ("the claim's p the smaller family", 'decide.py', "p_supported=float(max(fam_p.values()))", "p_supported=float(min(fam_p.values()))"),
 ("contradicted: the largest over E", 'decide.py', "p_contradicted=float(min(con.values()))", "p_contradicted=float(max(con.values()))"),
 ('the check passes with a departure', 'decide.py', "passes=bool(bounded) and not departs)", "passes=bool(bounded))"),
 ('a departing entrant not set aside', 'decide.py', "aside = [] if fault_found else list(check['departs'])", "aside = []"),
 ('unknown entrants accepted', 'decide.py', "    if bad:\n        raise ValueError(f'{what}: {bad}", "    if False:\n        raise ValueError(f'{what}: {bad}"),
 ('verdicts for two claims', 'stats.py', "    if m != 3:\n        raise", "    if False:\n        raise"),
 ('claim 1 with two entrants', 'decide.py', "out['eligible'] = bool(len(ents) >= 3 and", "out['eligible'] = bool(len(ents) >= 2 and"),
 ('claim 2 needs four entrants', 'decide.py', "'fewer than five of the seven entrants with a value for both quantities' if len(both) < 5 else", "'fewer than five of the seven entrants with a value for both quantities' if len(both) < 4 else"),
 ('every seed steady not required', 'decide.py', "steady = bool((a <= B_MAX).all())", "steady = True"),
 ('the pipeline label ignored', 'decide.py', "                label=any(v['other_sign'] for v in out.values()))\n\n\ndef _snapshot_size", "                label=False)\n\n\ndef _snapshot_size"),
 ('snapshot size: two entrants compared', 'decide.py', "            if len(ents) < 3:\n                skipped.append(n)", "            if len(ents) < 2:\n                skipped.append(n)"),
 ('snapshot size: entrants with a value at 49,116 cells only', 'decide.py', "ents = [e for e in CLAIM23 if _defined(larger[key].get(e)) and _defined(limit[key].get(e))]", "ents = [e for e in CLAIM23 if _defined(larger[key].get(e))]"),
 ("fewer than four datasets decide", 'decide.py', "MIN_DATASETS = 4", "MIN_DATASETS = 3"),
 ('claim 1: FateCompass an entrant again', 'decide.py', "CLAIM1 = ('cellrank', 'palantir', 'pba', 'statot')", "CLAIM1 = ('cellrank', 'palantir', 'pba', 'fatecompass', 'statot')"),
 ('claim 1: the floor strict at 0.01', 'decide.py', "if not _defined(run.get(key)) or run[key] < FLAT]", "if not _defined(run.get(key)) or run[key] <= FLAT]"),
 ('claim 1: the floor at 0.005', 'decide.py', "FLAT = 0.01 ", "FLAT = 0.005"),
 ('claim 1: the floor on the principal components only', 'decide.py', "(('spread_pca', 'principal components'),\n                                                                            ('spread_umap', 'UMAP'))", "(('spread_pca', 'principal components'),)"),
 ('claim 1: an entrant failing on the UMAP keeps a value', 'decide.py', "    if not run.get('umap'):\n        return 'runs on the principal components and fails on the UMAP'", "    if False:\n        return 'runs on the principal components and fails on the UMAP'"),
 ('claim 1: a failure on the UMAP not tabled beside L', 'decide.py', "fails_on_umap=[e for e, why in no_value.items() if why.startswith('runs on the principal components')]", "fails_on_umap=[]"),
 ('claim 1: an entrant with a ratio in fewer than half of its draws keeps a value', 'decide.py', "    if not at_least_half(draws_with_ratio, draws):\n        return", "    if False:\n        return"),
 ('claim 1: a seed with two entrants has an L', 'decide.py', "return (res['L'] if res['eligible'] else None), res", "return res['L'], res"),
 ('claim 1: one label for both forms', 'decide.py', "labels.append(f'not evaluable in the simulations ({FAMILY_NAMES[f]})')", "labels.append(f'not reproduced in the simulations ({FAMILY_NAMES[f]})')"),
 # the fourth reading (notes/benchmark/GATE3_FOURTH_READING_2026-11-26.md): wrong inputs stop the computation, and a claim
 # that cannot be decided has no verdict
 ('the reference condition not checked', 'decide.py', "    if not isinstance(condition, (bool, np.bool_)):\n        raise", "    if False:\n        raise"),
 ('the lists not checked against the seeds', 'decide.py', "    if np.ndim(values) != 1 or len(values) != n:\n        raise", "    if np.ndim(values) != 1:\n        raise"),
 ('the evaluated seeds taken as numbers', 'decide.py', "len(values) != n or not all(isinstance(v, (bool, np.bool_)) for v in values):", "len(values) != n:"),
 ('the check without all seven', 'decide.py', "    if missing:\n        raise ValueError(f'the check:", "    if False:\n        raise ValueError(f'the check:"),
 ('a family without all seven', 'decide.py', "        if missing:\n            raise ValueError(f'claim 3 ({FAMILY_NAMES[f]}):", "        if False:\n            raise ValueError(f'claim 3 ({FAMILY_NAMES[f]}):"),
 ('a fault with none departing accepted', 'decide.py', "    if fault_found and not check['departs']:\n        raise", "    if False:\n        raise"),
 ('unknown keys accepted', 'decide.py', "    if missing or unknown:\n        raise", "    if missing:\n        raise"),
 ('claim 1 ratios missing accepted', 'decide.py', "            if runs[e]['pca'] and runs[e]['umap'] and e not in ratios:\n                raise", "            if False:\n                raise"),
 ('claim 1 runs missing accepted', 'decide.py', "            if e not in runs:\n                raise", "            if False:\n                raise"),
 ('no verdict read as not decided', 'decide.py', "            v[i] = 'no verdict'\n", "            pass\n"),
 ('the pipeline means without intervals', 'decide.py', "    return float(np.mean(v)), (BS.t_test(v)['ci95'] if len(v) >= 2 else None)", "    return float(np.mean(v)), None"),
 ('the native arm not run left unsaid', 'decide.py', "                note=None if not not_run else", "                note=None if True else"),
 # the reviewer's 67 of the fourth reading (notes/benchmark/checks/coordinator_decide_mutants_2026-11-26.py), four
 # rewritten for the code since

 ('2/3 without the floor of two seeds','decide.py','return n >= 2 and 3 * n >= 2 * total','return 3 * n >= 2 * total'),
 ('even log median -> upper middle','decide.py','return float(v[n // 2]) if n % 2 else float((v[n // 2 - 1] + v[n // 2]) / 2)','return float(v[n // 2])'),
 ('log of plain median','decide.py','return median_log(vals) if log else median_plain(vals)','return float(np.log(median_plain(vals))) if log else median_plain(vals)'),
 ('ratio 0 accepted on log scale','decide.py','(log and v <= 0)','(log and v < 0)'),
 ('claim1 3 entrants strict','decide.py',"out['eligible'] = bool(len(ents) >= 3 and","out['eligible'] = bool(len(ents) > 3 and"),
 ('claim1 L = median of draws','decide.py','L=float(per[ok].mean()) if ok.any() else None','L=float(np.median(per[ok])) if ok.any() else None'),
 ('claim1 the runs not read (every entrant a value)','decide.py',"            why = claim1_value(runs[e], with_ratio(e), n)","            why = None"),
 ('claim2 eligibility on c_ref alone','decide.py',"if len(both) < 5 else","if len(ec) < 5 else"),
 ('claim2 D median over both-entrants','decide.py',"D = 1 - median_over(c_ref, ec) if ec else","D = 1 - median_over(c_ref, both) if both else"),
 ('claim2 reference condition ignored','decide.py',"why = ('the reference condition does not hold' if not condition else","why = ('the reference condition does not hold' if False else"),
 ('claim2 variance /3.29','decide.py','((hi - lo) / 3.92) ** 2','((hi - lo) / 3.29) ** 2'),
 ('zero-variance branch removed','decide.py','    if np.ptp(y) == 0:\n        return (0.0','    if False:\n        return (0.0'),
 ('four datasets strict','decide.py','if len(effects) < MIN_DATASETS:','if len(effects) <= MIN_DATASETS:'),
 ('source test on datasets not means','decide.py',"p=float(one_sided(means, direction)[0])","p=float(one_sided(effects, direction)[0])"),
 ('unit label p > 0.05','decide.py','elif p_src >= LEVEL:','elif p_src > LEVEL:'),
 ('unit label: None gives no label','decide.py',"                unit = ['not robust to the unit (fewer than two sources)']","                unit = []"),
 ('unit label claim 1 only','decide.py',"if i < 2 and v[i] == 'supported':","if i < 1 and v[i] == 'supported':"),
 ('supported a <= alpha','stats.py','sup, con = bool(a < alpha)','sup, con = bool(a <= alpha)'),
 ('contradicted at 0.05','stats.py','q is not None and q < alpha / m','q is not None and q < alpha'),
 ('Holm -> Bonferroni','stats.py','min(1.0, (m - i) * p[j])','min(1.0, m * p[j])'),
 ('Holm without running max','stats.py','running = max(running, min(1.0, (m - i) * p[j]))','running = min(1.0, (m - i) * p[j])'),
 ('t_test df = k','stats.py','    df = k - 1\n    mu = y.mean(-1)','    df = k\n    mu = y.mean(-1)'),
 ('t_test sd ddof 0','stats.py',"se = y.std(-1, ddof=1) / np.sqrt(k)","se = y.std(-1, ddof=0) / np.sqrt(k)"),
 ('sims p <= 0.05','decide.py',"out[f] = dict(met=bool(p < LEVEL)","out[f] = dict(met=bool(p <= LEVEL)"),
 ('sims at 0.05/3','decide.py',"out[f] = dict(met=bool(p < LEVEL)","out[f] = dict(met=bool(p < LEVEL / 3)"),
 ('sims condition WF only','decide.py',"return all(v['met'] for v in out.values()), out","return out['wf']['met'], out"),
 ('claim2 sims E read from D','decide.py',"{f: simulations[f]['E'] for f in FAMILIES}","{f: simulations[f]['D'] for f in FAMILIES}"),
 ('sims 2/3 dropped','decide.py',"if not at_least_two_thirds(int(ok.sum()), len(y)):","if not int(ok.sum()) >= 2:"),
 ('claim1 sim label direction','decide.py',"_, fam = simulations_condition(family_L, +1, seeds)","_, fam = simulations_condition(family_L, -1, seeds)"),
 ('steady strict <','decide.py','steady = bool((a <= B_MAX).all())','steady = bool((a < B_MAX).all())'),
 ('B_MAX 0.21','decide.py','B_MAX, P_MIN, MARGIN = 0.2, 0.5, 0.1','B_MAX, P_MIN, MARGIN = 0.21, 0.5, 0.1'),
 ('B_MAX 0.19','decide.py','B_MAX, P_MIN, MARGIN = 0.2, 0.5, 0.1','B_MAX, P_MIN, MARGIN = 0.19, 0.5, 0.1'),
 ('P_MIN 0.49','decide.py','B_MAX, P_MIN, MARGIN = 0.2, 0.5, 0.1','B_MAX, P_MIN, MARGIN = 0.2, 0.49, 0.1'),
 ('P_MIN 0.51','decide.py','B_MAX, P_MIN, MARGIN = 0.2, 0.5, 0.1','B_MAX, P_MIN, MARGIN = 0.2, 0.51, 0.1'),
 ('MARGIN 0.11','decide.py','B_MAX, P_MIN, MARGIN = 0.2, 0.5, 0.1','B_MAX, P_MIN, MARGIN = 0.2, 0.5, 0.11'),
 ('MARGIN 0.09','decide.py','B_MAX, P_MIN, MARGIN = 0.2, 0.5, 0.1','B_MAX, P_MIN, MARGIN = 0.2, 0.5, 0.09'),
 ('p_out without min(1,.)','decide.py','p_out=float(min(1.0, 2 * min(p_B, p_P)))','p_out=float(2 * min(p_B, p_P))'),
 ('p_out factor 3','decide.py','p_out=float(min(1.0, 2 * min(p_B, p_P)))','p_out=float(min(1.0, 3 * min(p_B, p_P)))'),
 ('p_out max instead of min','decide.py','p_out=float(min(1.0, 2 * min(p_B, p_P)))','p_out=float(min(1.0, 2 * max(p_B, p_P)))'),
 ('_p_one two-sided','decide.py','return float(sps.t.sf(t, n - 1) if greater else sps.t.cdf(t, n - 1))','return float(2 * sps.t.sf(abs(t), n - 1))'),
 ('_p_one df n','decide.py','return float(sps.t.sf(t, n - 1) if greater else sps.t.cdf(t, n - 1))','return float(sps.t.sf(t, n) if greater else sps.t.cdf(t, n))'),
 ('_p_one ddof 0','decide.py','t = (x.mean() - null) / (x.std(ddof=1) / np.sqrt(n))','t = (x.mean() - null) / (x.std(ddof=0) / np.sqrt(n))'),
 ('reading at 0.05','decide.py','def reading(rec, m, level=LEVEL / 3):','def reading(rec, m, level=LEVEL):'),
 ('reading without m','decide.py',"return 'inside' if min(1.0, rec['p_in'] * m) < level else 'neither'","return 'inside' if min(1.0, rec['p_in']) < level else 'neither'"),
 ('bounded inclusive','decide.py',"state = 'bounded' if (lo > -MARGIN and hi < MARGIN)","state = 'bounded' if (lo >= -MARGIN and hi <= MARGIN)"),
 ('bounded one side only','decide.py',"state = 'bounded' if (lo > -MARGIN and hi < MARGIN)","state = 'bounded' if (hi < MARGIN)"),
 ('departs without abs','decide.py',"'departs' if abs(mu) - tk * se > MARGIN","'departs' if mu - tk * se > MARGIN"),
 ('departs inclusive','decide.py',"'departs' if abs(mu) - tk * se > MARGIN","'departs' if abs(mu) - tk * se >= MARGIN"),
 ('departs t df n','decide.py',"sps.t.ppf(1 - LEVEL / k / 2, n - 1)","sps.t.ppf(1 - LEVEL / k / 2, n)"),
 ('t90 df n','decide.py',"t90, tk = sps.t.ppf(0.95, n - 1)","t90, tk = sps.t.ppf(0.95, n)"),
 ('check k counts all given','decide.py','    k = len(d_by)\n','    k = len(hidden)\n'),
 ('check passes needs two bounded','decide.py',"passes=bool(bounded) and not departs)","passes=len(bounded) >= 2 and not departs)"),
 ('verdict requires check passes','decide.py',"    if not check['bounded']:\n","    if not check['passes']:\n"),
 ('|E| >= 5 strict','decide.py','    if len(E) < MIN_E:','    if len(E) <= MIN_E:'),
 ('Bonferroni by 7 not |E|','decide.py',"con = {e: max(min(1.0, per[f][e]['p_in'] * m) for f in FAMILIES) for e in E}","con = {e: max(min(1.0, per[f][e]['p_in'] * len(CLAIM23)) for f in FAMILIES) for e in E}"),
 ('fault in rerun ignored','decide.py','    if fault_found:\n        return','    if fault_found and not rerun:\n        return'),
 ('departure on rerun not set aside','decide.py',"aside = [] if fault_found else list(check['departs'])","aside = [] if (fault_found or rerun) else list(check['departs'])"),
 ('evaluable needs only 2 seeds','decide.py',"evaluable=at_least_two_thirds(n, len(ev)))","evaluable=n >= 2)"),
 ('pipeline other sign incl 0','decide.py','return a is not None and b is not None and a * b < 0','return a is not None and b is not None and a * b <= 0'),
 ('snapshot ents from limit','decide.py',"ents = [e for e in CLAIM23 if _defined(larger[key].get(e)) and _defined(limit[key].get(e))]","ents = [e for e in CLAIM23 if _defined(limit[key].get(e))]"),
 ('claim2 unit label min','decide.py',"sources_test=dict(p=None if None in ps else float(max(ps)),","sources_test=dict(p=None if None in ps else float(min(ps)),"),
 ('contradicted same direction','decide.py','p_con, _ = one_sided(effects, -direction)','p_con, _ = one_sided(effects, direction)'),
 ('native entrants not fixed','decide.py',"entrants=c1[n]['entrants'])['L'] for n in e1","entrants=None)['L'] for n in e1"),
 ('claim2 native entrants not fixed','decide.py',"nat2[n] = claim2_dataset(g['c_ref'], g['spread'], True, entrants_D=c2[n]['entrants_D'],\n                                     entrants_E=c2[n]['entrants_E'])","nat2[n] = claim2_dataset(g['c_ref'], g['spread'], True)"),
 ('marking shift without clip','decide.py','return R_P + np.clip(P_MIN - R_P, -MARGIN, MARGIN)','return R_P + MARGIN * np.sign(P_MIN - R_P)'),
 ('steady: R_B mean not every seed','decide.py','steady = bool((a <= B_MAX).all())','steady = bool(a.mean() <= B_MAX)'),
 ('claim2 E variance uses D entrants','decide.py','return dict(var_D=var(boot_c_ref, entrants_D), var_E=var(boot_spread, entrants_E))','return dict(var_D=var(boot_c_ref, entrants_D), var_E=var(boot_spread, entrants_D))'),
]
survivors = []
for name, fname, old, new in M:
    tmp = tempfile.mkdtemp()
    b = os.path.join(tmp, 'benchmark'); os.makedirs(os.path.join(b, 'tests'))
    for f in ('decide.py', 'stats.py', 'scores.py'):
        shutil.copy(os.path.join(ROOT, 'benchmark', f), b)
    for f in ('test_decide.py', 'conftest.py'):
        shutil.copy(os.path.join(ROOT, 'benchmark', 'tests', f), os.path.join(b, 'tests'))
    path = os.path.join(b, fname)
    s = open(path).read()
    if s.count(old) != 1:
        print(f'NOT APPLIED ({s.count(old)} matches): {name}'); survivors.append(name + ' (not applied)'); continue
    open(path, 'w').write(s.replace(old, new))
    r = subprocess.run([PY, '-I', os.path.join(b, 'tests', 'test_decide.py')], capture_output=True, text=True, cwd=tmp)
    failed = [l[5:].strip() for l in r.stdout.splitlines() if l.startswith('FAIL ')]
    caught = r.returncode != 0
    print(('caught   ' if caught else 'SURVIVED ') + name + (f'  [{len(failed)} checks fail' + (f'; error: {r.stderr.strip().splitlines()[-1][:120]}' if not failed and r.stderr.strip() else '') + ']' if caught else ''))
    if not caught:
        survivors.append(name)
    shutil.rmtree(tmp)
print(f'{len(M)} faults, {len(survivors)} survived: {survivors}')
sys.exit(1 if survivors else 0)
