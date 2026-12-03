"""The settings grid's selection in the runners (notes/benchmark/SETTINGS_GRID.md, section 2; PROTOCOL.md, section 13:
"each runner's selection of a setting of the grid (BENCH_SETTING), which sets only the argument and value that
notes/benchmark/SETTINGS_GRID.md names, with a test that each setting's run differs from the default's only there").

- Each runner's settings, from its plan (BENCH_SETTING_PLAN: the arguments of every call it makes that a setting may
  change, written by the code that makes the calls, before any input but the manifest is read), against the file's
  tables transcribed below independently of the runners: the ids in order, 53 in all with the defaults and 42 beyond
  them; each setting's calls equal to the defaults' but for the one argument and value of its row; the defaults' own
  explicit values (the example's values where a function has no default, the seeds, rule 1's remedy) as the file gives
  them; the setting and its changes recorded.
- The switches combine (BENCH_REMEDY, BENCH_PALANTIR_FALLBACK, BENCH_SEED), and a setting changes only its argument
  under them.
- Refused: an id that is no setting of the runner; setting 1 named (the primary arm's run, made unset); a setting with a
  BENCH_*_NATIVE switch (and STEMNET's native inputs); BENCH_SETTING on a runner without a grid.
- The output folder <tool>_<id> (<tool>_<id>_seed<k>), and summary.json's setting, changes and calls.
- Each argument a setting changes is an argument of the installed tool's own function (its signature, its command
  line, or the R function's formals), so that no setting passes a name the tool would ignore or reject.
Usage  env/matrix/bin/python -I -W ignore benchmark/tests/test_settings_grid.py
"""
import json
import os
import subprocess
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
TREE = os.path.abspath(os.path.join(HERE, '..', '..'))            # the tree under test (the runners and shared.py)
MAIN = '/home/zeyufu/Desktop/labs/active/scrl2-paper'               # the environments and the inputs
INPUTS = os.path.join(MAIN, 'results', 'benchmark', 'confirm', 'inputs', 'C3_12000')
PY = {k: os.path.join(MAIN, 'env', k, 'bin', 'python') for k in ('bench-main', 'bench-statot', 'bench-moscot',
                                                                  'bench-pba', 'bench-wot', 'bench-fatecompass',
                                                                  'bench-prescient')}
RS = {'include': os.path.join(MAIN, 'env', 'bench-r-conda', 'include', 'bin', 'Rscript'),
      'stemnet': os.path.join(MAIN, 'env', 'bench-r-conda', 'stemnet', 'bin', 'Rscript')}
RUNNERS = {           # tool: (interpreter, runner in the tree)
    'cellrank': (PY['bench-main'], 'benchmark/stageb/include/cellrank/run.py'),
    'palantir': (PY['bench-main'], 'benchmark/stageb/include/palantir/run.py'),
    'scrl': (PY['bench-main'], 'benchmark/stageb/include/scrl/run.py'),
    'statot': (PY['bench-statot'], 'benchmark/stageb/include/statot/run.py'),
    'moscot': (PY['bench-moscot'], 'benchmark/stageb/include/moscot/run.py'),
    'pba': (PY['bench-pba'], 'benchmark/stageb/entrants/pba/run.py'),
    'fatecompass': (PY['bench-fatecompass'], 'benchmark/stageb/entrants/fatecompass/run.py'),
    'wot': (PY['bench-wot'], 'benchmark/stageb/entrants/wot/run.py'),
    'prescient': (PY['bench-prescient'], 'benchmark/stageb/entrants/prescient/run.py'),
    'slingshot': (RS['include'], 'benchmark/stageb/include/slingshot/run.R'),
    'stemnet': (RS['stemnet'], 'benchmark/stageb/entrants/stemnet/run.R'),
}

# SETTINGS_GRID.md, section 3, transcribed: per tool, setting 1's id, the defaults' explicit values (call, argument) ->
# value, and each other setting's one change. The file's own words for the calls: CellRank's 'kernel' is CR-5's
# combination (0.8 pk + 0.2 ck: the connectivity kernel's weight); StationaryOT's 'cost' and 'eps' are its cost matrix
# (squared or not) and eps's factor of mean(C); PBA's 'sources' is R's source rate.
GRID = {
    'cellrank': ('CR-1', {('kernel', 'connectivity_weight'): 0.0}, {
        'CR-2': (('compute_transition_matrix', 'threshold_scheme'), 'soft'),
        'CR-3': (('compute_transition_matrix', 'frac_to_keep'), 0.15),
        'CR-4': (('compute_transition_matrix', 'frac_to_keep'), 0.65),
        'CR-5': (('kernel', 'connectivity_weight'), 0.2)}),
    'palantir': ('PAL-1', {('run_palantir', 'seed'): 20}, {
        'PAL-2': (('run_diffusion_maps', 'n_components'), 5),
        'PAL-3': (('run_palantir', 'num_waypoints'), 500),
        'PAL-4': (('run_palantir', 'use_early_cell_as_start'), True),
        'PAL-5': (('run_palantir', 'scale_components'), False)}),
    'scrl': ('SCRL-1', {('align_pseudotime', 'seed'): 0}, {
        'SCRL-2': (('fate_probabilities', 'forward'), 1),
        'SCRL-3': (('fate_probabilities', 'forward'), 0),
        'SCRL-4': (('grids_from_embedding', 'method'), 'occupancy'),
        'SCRL-5': (('align_pseudotime', 'boundary'), False)}),
    'statot': ('STOT-1', {('cost', 'squared'): True, ('eps', 'factor'): 0.025, ('statot', 'method'): 'ent',
                          ('statot', 'dt'): 0.25, ('statot', 'maxiter'): 5000, ('statot', 'tol'): 1e-9}, {
        'STOT-2': (('statot', 'method'), 'quad'),
        'STOT-3': (('cost', 'squared'), False),
        'STOT-A1': (('eps', 'factor'), 0.0125),
        'STOT-A2': (('eps', 'factor'), 0.05)}),
    'moscot': ('MOS-1', {('prepare', 'time_key'): 'day'}, {
        'MOS-2': (('solve', 'epsilon'), 1e-2),
        'MOS-3': (('solve', 'tau_a'), 0.95),
        'MOS-4': (('solve', 'tau_a'), 0.9),
        'MOS-5': (('solve', 'tau_b'), 0.95),
        'MOS-6': (('solve', 'tau_b'), 0.99),
        'MOS-7': (('solve', 'scale_cost'), 'max_cost'),
        'MOS-8': (('solve', 'scale_cost'), 'median')}),
    'pba': ('PBA-1', {('sources', 'source_rate'): 0.2, ('compute_fate_probabilities', 'D'): 1.0}, {
        'PBA-A1': (('sources', 'source_rate'), 0.1),
        'PBA-A2': (('sources', 'source_rate'), 0.4)}),
    'fatecompass': ('FC-1', {('diff_potential_driven_stochastic_simulations', 'numiter'): 1000,
                             ('diff_potential_driven_stochastic_simulations', 'numsimcells'): 1000}, {
        'FC-2': (('diff_potential_driven_stochastic_simulations', 'numiter'), 2000)}),
    'wot': ('WOT-1', {}, {
        'WOT-2': (('OTModel', 'lambda1'), 3),
        'WOT-3': (('OTModel', 'growth_iters'), 2),
        'WOT-4': (('OTModel', 'growth_iters'), 3),
        'WOT-5': (('OTModel', 'local_pca'), 0)}),
    'prescient': ('PRE-1', {}, {
        'PRE-2': (('train_model', '--layers'), 2),
        'PRE-3': (('train_model', '--k_dim'), 200)}),
    'slingshot': ('SL-1', {}, {
        'SL-2': (('slingshot', 'dist.method'), 'simple'),
        'SL-3': (('slingshot', 'dist.method'), 'scaled.diag'),
        'SL-4': (('slingshot', 'omega'), True),
        'SL-5': (('slingshot', 'reweight'), False),
        'SL-6': (('slingshot', 'reassign'), False),
        'SL-7': (('slingshot', 'shrink'), False),
        'SL-8': (('slingshot', 'extend'), 'n'),
        'SL-9': (('slingshot', 'extend'), 'pc1')}),
    'stemnet': ('STEM-1', {}, {
        'STEM-2': (('runSTEMNET', 'alpha'), 0),
        'STEM-3': (('runSTEMNET', 'alpha'), 1)}),
}
SIZES = dict(cellrank=5, palantir=5, scrl=5, statot=5, moscot=8, pba=3, fatecompass=2, wot=5, prescient=3,
             slingshot=9, stemnet=3)                                 # the file's section 4


def env_for(tmp, **extra):
    e = {k: v for k, v in os.environ.items() if not k.startswith('BENCH_')}
    e.update(BENCH_INPUTS_DIR=INPUTS, BENCH_INPUTS=INPUTS, BENCH_PARTITION=os.path.join(INPUTS, 'partition.csv'),
             BENCH_OUT=os.path.join(tmp, 'out'), BENCH_OUT_DIR=os.path.join(tmp, 'out_r'),
             BENCH_SETTING_PLAN=os.path.join(tmp, 'plan.json'), OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1',
             MKL_NUM_THREADS='1', NUMBA_NUM_THREADS='1')
    e.update({k: str(v) for k, v in extra.items()})
    return e


def run(tool, tmp, **extra):
    """The runner in plan mode: (exit status, its plan or None, its output)."""
    exe, rel = RUNNERS[tool]
    cmd = [exe, '-I', os.path.join(TREE, rel)] if not exe.endswith('Rscript') else [exe, '--vanilla',
                                                                                    os.path.join(TREE, rel)]
    path = os.path.join(tmp, 'plan.json')
    if os.path.exists(path):
        os.remove(path)
    r = subprocess.run(cmd, capture_output=True, text=True, env=env_for(tmp, **extra), timeout=600)
    plan = json.load(open(path)) if os.path.exists(path) else None
    return r.returncode, plan, r.stdout + r.stderr


def flat(calls):
    return {(c, a): v for c, kw in calls.items() for a, v in kw.items()}


def same(a, b):
    if isinstance(a, bool) or isinstance(b, bool):
        return a is b or a == b and type(a) is type(b)
    if isinstance(a, (int, float)) and isinstance(b, (int, float)):
        return abs(float(a) - float(b)) <= 1e-12 * max(1.0, abs(float(b)))
    return a == b


def test_each_setting_differs_from_the_defaults_only_there():
    total = beyond = 0
    with tempfile.TemporaryDirectory() as tmp:
        for tool, (first, fixed, rows) in GRID.items():
            rc, d0, out = run(tool, tmp)
            assert rc == 0 and d0 is not None, (tool, out[-2000:])
            assert d0['setting'] == first and d0['changes'] in ({}, []), (tool, d0)
            base = flat(d0['calls'])
            for k, v in fixed.items():                                # the defaults' explicit values
                assert k in base and same(base[k], v), (tool, k, base.get(k), v)
            assert len(rows) + 1 == SIZES[tool], tool
            total += len(rows) + 1
            for sid, ((c, a), v) in rows.items():
                rc, d, out = run(tool, tmp, BENCH_SETTING=sid)
                assert rc == 0 and d is not None, (tool, sid, out[-2000:])
                assert d['setting'] == sid and flat(d['changes']) and list(flat(d['changes'])) == [(c, a)], (tool, d)
                assert same(flat(d['changes'])[(c, a)], v), (tool, sid, d['changes'], v)
                got = flat(d['calls'])
                diff = {k for k in set(got) | set(base) if k not in got or k not in base or not same(got[k], base[k])}
                assert diff == {(c, a)}, (tool, sid, diff)                    # only its argument differs
                assert same(got[(c, a)], v), (tool, sid, got[(c, a)], v)      # and it holds the file's value
                beyond += 1
            print(f'  {tool}: {len(rows) + 1} settings', flush=True)
    assert total == 53 and beyond == 42, (total, beyond)


def test_switches_combine():
    with tempfile.TemporaryDirectory() as tmp:
        cases = (('cellrank', dict(BENCH_REMEDY='direct'), 'CR-2'), ('cellrank', dict(BENCH_REMEDY='direct'), 'CR-5'),
                 ('palantir', dict(BENCH_PALANTIR_FALLBACK='1'), 'PAL-3'), ('palantir', dict(BENCH_SEED='3'), 'PAL-2'),
                 ('scrl', dict(BENCH_SEED='2'), 'SCRL-5'), ('fatecompass', dict(BENCH_SEED='1'), 'FC-2'),
                 ('stemnet', dict(BENCH_SEED='4'), 'STEM-2'))
        for tool, sw, sid in cases:
            rc, d0, out0 = run(tool, tmp, **sw)
            rc1, d1, out1 = run(tool, tmp, BENCH_SETTING=sid, **sw)
            assert rc == rc1 == 0 and d0 and d1, (tool, sw, sid, out0[-800:], out1[-800:])
            a, b = flat(d0['calls']), flat(d1['calls'])
            diff = {k for k in set(a) | set(b) if k not in a or k not in b or not same(a[k], b[k])}
            assert diff == {GRID[tool][2][sid][0]}, (tool, sw, sid, diff)
        rc, d, _ = run('cellrank', tmp, BENCH_REMEDY='direct', BENCH_SETTING='CR-2')
        assert d['calls']['compute_fate_probabilities'] == dict(solver='direct', use_petsc=False, show_progress_bar=False)
        assert d['calls']['compute_transition_matrix'] == dict(show_progress_bar=False, threshold_scheme='soft')
        rc, d, _ = run('palantir', tmp, BENCH_PALANTIR_FALLBACK='1', BENCH_SETTING='PAL-3')
        assert d['calls']['find_terminal_states'] == {'fallback_seed': 0}
        assert d['calls']['run_palantir'] == {'seed': 20, 'num_waypoints': 500}
        rc, d, _ = run('palantir', tmp, BENCH_SEED='3', BENCH_SETTING='PAL-2')
        assert d['calls']['run_palantir'] == {'seed': 3} and d['calls']['run_diffusion_maps'] == {'n_components': 5}


def test_refused():
    with tempfile.TemporaryDirectory() as tmp:
        for tool, extra, words in (
                ('cellrank', dict(BENCH_SETTING='CR-9'), 'not a setting of this runner'),
                ('cellrank', dict(BENCH_SETTING='CR-1'), 'is setting 1, the defaults'),
                ('statot', dict(BENCH_SETTING='STOT-2', BENCH_STATOT_NATIVE='1'), 'matched-input arm'),
                ('pba', dict(BENCH_SETTING='PBA-A1', BENCH_PBA_NATIVE='1'), 'matched-input arm'),
                ('fatecompass', dict(BENCH_SETTING='FC-2', BENCH_FATECOMPASS_NATIVE='1'), 'matched-input arm'),
                ('palantir', dict(BENCH_SETTING='PAL-2', BENCH_CELLRANK_NATIVE='1'), 'matched-input arm'),
                ('slingshot', dict(BENCH_SETTING='SL-10'), 'not a setting of this runner'),
                ('slingshot', dict(BENCH_SETTING='SL-1'), 'is setting 1, the defaults'),
                ('stemnet', dict(BENCH_SETTING='STEM-2', BENCH_X_NPZ='/x.npz'), 'matched-input arm'),
                ('stemnet', dict(BENCH_SETTING='STEM-3', BENCH_STEMNET_NATIVE='1'), 'matched-input arm')):
            rc, d, out = run(tool, tmp, **extra)
            assert rc != 0 and d is None and words in out, (tool, extra, rc, out[-600:])
        # a runner without a grid: BENCH_SETTING refused where it names its output folder
        code = ('import sys; sys.path.insert(0, %r); import shared as S; S.out_dir("lineageot")'
                % os.path.join(TREE, 'benchmark', 'stageb', 'include'))
        r = subprocess.run([PY['bench-main'], '-I', '-c', code], capture_output=True, text=True,
                           env=env_for(tmp, BENCH_SETTING='CR-2'))
        assert r.returncode != 0 and 'has no settings grid' in r.stderr, r.stderr[-400:]


def test_names_and_summary():
    code = '''
import json, os, sys
sys.path.insert(0, %r)
import numpy as np
import shared as S
S.setting({'CR-1': {}, 'CR-2': {'compute_transition_matrix': {'threshold_scheme': 'soft'}}})
kw = S.call('compute_transition_matrix', {'show_progress_bar': False})
d = S.out_dir('cellrank')
S.save_shares('cellrank', np.tile([0.5] * len(S.FATES), (3, 1)), note='test', versions={}, settings={})
print(json.dumps(dict(dir=os.path.basename(d), kw=kw, summary=json.load(open(os.path.join(d, 'summary.json'))))))
''' % os.path.join(TREE, 'benchmark', 'stageb', 'include')
    with tempfile.TemporaryDirectory() as tmp:
        for extra, name in ((dict(BENCH_SETTING='CR-2'), 'cellrank_CR-2'),
                            (dict(BENCH_SETTING='CR-2', BENCH_SEED='3'), 'cellrank_CR-2_seed3'),
                            (dict(), 'cellrank')):
            e = env_for(tmp, **extra)
            e.pop('BENCH_SETTING_PLAN')
            r = subprocess.run([PY['bench-main'], '-I', '-c', code], capture_output=True, text=True, env=e)
            assert r.returncode == 0, r.stderr[-800:]
            got = json.loads(r.stdout.strip().splitlines()[-1])
            assert got['dir'] == name, got
            sid = extra.get('BENCH_SETTING', 'CR-1')
            assert got['summary']['setting'] == sid, got
            assert got['summary']['calls'] == {'compute_transition_matrix': got['kw']}
            assert got['kw'] == ({'show_progress_bar': False, 'threshold_scheme': 'soft'} if sid == 'CR-2'
                                 else {'show_progress_bar': False})


SIGNATURES = {        # (interpreter, code printing the names a tool's functions accept, one per line)
    'bench-main': '''
import inspect, cellrank as cr, palantir, scRL
def names(f): return list(inspect.signature(f).parameters)
for c, f in (('compute_transition_matrix', cr.kernels.PseudotimeKernel.compute_transition_matrix),
             ('run_diffusion_maps', palantir.utils.run_diffusion_maps), ('run_palantir', palantir.core.run_palantir),
             ('grids_from_embedding', scRL.grids_from_embedding), ('align_pseudotime', scRL.align_pseudotime),
             ('fate_probabilities', scRL.fate_probabilities)):
    for a in names(f): print(c, a)
''',
    'bench-statot': '''
import inspect, statot.inference as I
for a in inspect.signature(I.statot).parameters: print('statot', a)
''',
    'bench-moscot': '''
import inspect
from moscot.problems.time import TemporalProblem
for a in inspect.signature(TemporalProblem.solve).parameters: print('solve', a)
''',
    'bench-wot': '''
import inspect, wot
src = inspect.getsource(wot.ot.OTModel.__init__)
for a in ('lambda1', 'growth_iters', 'local_pca'):
    if "'%s'" % a in src or '"%s"' % a in src or (a + '=') in src: print('OTModel', a)
''',
    'bench-fatecompass': '''
import inspect, sys
sys.path.insert(0, %r)
from fatecompass import diff_potential_driven_stochastic_simulations as f
for a in inspect.signature(f).parameters: print('diff_potential_driven_stochastic_simulations', a)
''' % os.path.join(MAIN, 'env', 'bench-src', 'fatecompass'),
    'bench-prescient': '''
import inspect
from prescient.commands import train_model
src = inspect.getsource(train_model)
for a in ('--layers', '--k_dim'):
    if "'%s'" % a in src or '"%s"' % a in src: print('train_model', a)
''',
}
R_FORMALS = {'include': ('slingshot', 'env/bench-r/library/include', 'slingshot', 'slingshot'),
             'stemnet': ('runSTEMNET', 'env/bench-r/library/stemnet', 'STEMNET', 'runSTEMNET')}


def test_the_arguments_exist():
    accepted = set()
    for env, code in SIGNATURES.items():
        r = subprocess.run([PY[env], '-I', '-c', code], capture_output=True, text=True, timeout=600)
        assert r.returncode == 0, (env, r.stderr[-1500:])
        accepted |= {tuple(line.split(' ', 1)) for line in r.stdout.splitlines() if ' ' in line}
    for env, (call, lib, pkg, fn) in R_FORMALS.items():
        # an S4 method takes its further arguments through its inner function .local, whose formals are read too
        code = (f'.libPaths(c({json.dumps(os.path.join(MAIN, lib))}, .Library)); suppressPackageStartupMessages('
                f'library({pkg})); f <- get("{fn}"); a <- names(formals(f)); '
                'loc <- function(m) { b <- body(m); if (is.call(b) && length(b) >= 2 && is.call(b[[2]]) && '
                'identical(b[[2]][[1]], as.name("<-")) && identical(b[[2]][[2]], as.name(".local"))) '
                'names(formals(eval(b[[2]][[3]]))) else character() }; '
                f'if (methods::isGeneric("{fn}")) for (m in methods::findMethods("{fn}")) a <- c(a, names(formals(m)), '
                'loc(m)); cat(unique(a), sep = "\\n")')
        r = subprocess.run([RS[env], '--vanilla', '-e', code], capture_output=True, text=True, timeout=600)
        assert r.returncode == 0, (env, r.stderr[-1500:])
        accepted |= {(call, a) for a in r.stdout.split()}
    own = {('kernel', 'connectivity_weight'), ('cost', 'squared'), ('eps', 'factor'), ('sources', 'source_rate')}
    for tool, (_, _, rows) in GRID.items():
        for sid, (key, v) in rows.items():
            if key in own:                                   # the runner's own construction, named in the file
                continue
            assert key in accepted, (tool, sid, key)


def test_the_planner_lists_the_runners_tables():
    """benchmark/staged/real_plan.py's GRID_IDS (the runs it lists) are each runner's table beyond setting 1, in order;
    the cap of a setting's run is its tool's (benchmark/stageb/cap_for.py), and rule 1's decision
    (benchmark/staged/remedy_real.py) reads a setting's remedied run against the same setting's default."""
    import ast
    import re
    import sys as _sys
    _sys.path.insert(0, os.path.join(TREE, 'benchmark', 'staged'))
    _sys.path.insert(0, os.path.join(TREE, 'benchmark', 'stageb'))
    import cap_for
    import real_plan
    import remedy_real
    for tool, (exe, rel) in RUNNERS.items():
        src = open(os.path.join(TREE, rel)).read()
        if rel.endswith('.py'):
            node = next(n for n in ast.walk(ast.parse(src)) if isinstance(n, ast.Assign)
                        and getattr(n.targets[0], 'id', None) == 'SETTINGS')
            ids = list(ast.literal_eval(node.value))
        else:
            block = src[src.index('SETTINGS <- list('):]
            block = block[:block.index('\nSET <-')]
            ids = re.findall(r'"([A-Z]+-A?[0-9]+)" = list', block)
        assert ids[0] == GRID[tool][0] and tuple(ids[1:]) == real_plan.GRID_IDS[tool], (tool, ids)
        for sid in ids[1:]:
            assert cap_for.base_tool(f'{tool}_{sid}') == tool and real_plan.split_name(f'{tool}_{sid}') == (
                tool, f'_{sid}')
            assert remedy_real.SETTING.match(f'{tool}_{sid}').group(2) == sid
    assert sum(len(v) for v in real_plan.GRID_IDS.values()) == 42
    assert cap_for.base_tool('cellrank_remedy_direct_CR-5') == 'cellrank'
    assert cap_for.base_tool('palantir_fallback_PAL-2') == 'palantir'


if __name__ == '__main__':
    for t in (test_the_planner_lists_the_runners_tables, test_the_arguments_exist, test_refused, test_names_and_summary, test_switches_combine,
              test_each_setting_differs_from_the_defaults_only_there):
        t()
        print('ok ', t.__name__, flush=True)
