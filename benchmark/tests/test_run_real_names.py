"""Stage D's real-data run driver (benchmark/staged/run_real.sh) on the names it is given, with BENCH_DRY_RUN=1 (the
command printed, nothing run): the method's own seed (<tool>_seed<k>: BENCH_SEED=k; its remedied run under the same
seed decided against the same seed's default, benchmark/staged/remedy_real.py, by the default's verdict and message:
correction C8, none after the time limit or another error); the native pipelines of benchmark/stagec/native.sh under
their names, their remedied runs decided in the same way; PBA's and STEMNET's native
pipelines refused unless the dataset's expression was exported from these very inputs (inputs.txt); an unknown name
refused; a run already made not made again; a run made again keeps its earlier attempt's record; a run over its time
limit while sharing the machine made again alone in the window only (correction C11). The inputs folder and the export are written in scratch folders under the
repository's results and removed.
Usage  env/matrix/bin/python -I benchmark/tests/test_run_real_names.py
"""
import json
import os
import shutil
import subprocess
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
DS = 'zz_test_run_real_names'
NEGATIVE = "ValueError: `3` value(s) are negative. Try ... or use a direct solver as `solver='direct'`"
NO_TERMINAL = 'ValueError: No cells provided for run_palantir terminal_states'


def call(inp, runs, name, window=False):
    env = dict(os.environ, BENCH_DRY_RUN='1', **({'BENCH_WINDOW': '1'} if window else {}))
    r = subprocess.run(['bash', 'benchmark/staged/run_real.sh', DS, inp, runs, name], env=env, cwd=ROOT,
                       capture_output=True, text=True, timeout=120)
    return r.returncode, r.stdout.strip().splitlines(), r.stderr


def record(runs, name, verdict, log=None, alone=None):
    os.makedirs(os.path.join(runs, name), exist_ok=True)
    json.dump(dict(tool=name, verdict=verdict, **({} if alone is None else {'alone': alone})),
              open(os.path.join(runs, name, 'run_status.json'), 'w'))
    if log is not None:                                  # the tool's own message: the run's final exception
        open(os.path.join(runs, name, 'run.log'), 'w').write(
            'Traceback (most recent call last):\n  File "run.py", line 69, in <module>\n    main()\n' + log + '\n')


def test_names():
    base = tempfile.mkdtemp(dir=os.path.join(ROOT, 'results', 'benchmark', 'staged'), prefix='.test_run_real_')
    ni = os.path.join(ROOT, 'results', 'benchmark', 'stagec', 'native_inputs', DS)
    try:
        inp, runs = os.path.join(base, 'in'), os.path.join(base, 'runs')
        os.makedirs(inp)
        json.dump(dict(cells=4, ends=['E'], dataset=DS), open(os.path.join(inp, 'manifest.json'), 'w'))
        open(os.path.join(inp, 'partition.csv'), 'w').write('cell,leiden,group\n0,0,start\n')
        open(os.path.join(inp, 'obs.csv'), 'w').write('cell,scored\n0,True\n1,False\n2,False\n3,False\n')
        # the settings grid: <tool>_<id> with BENCH_SETTING, its remedied run decided against the same setting
        rc, out, _ = call(inp, runs, 'cellrank_CR-2')
        assert out == ['env', 'BENCH_SETTING=CR-2', 'env/bench-main/bin/python', '-I',
                       'benchmark/stageb/include/cellrank/run.py'], out
        rc, out, _ = call(inp, runs, 'stemnet_STEM-3')
        assert out[:2] == ['env', 'BENCH_SETTING=STEM-3'] and out[-1] == 'benchmark/stageb/entrants/stemnet/run.R', out
        rc, out, _ = call(inp, runs, 'statot_STOT-A1')
        assert out == ['env', 'BENCH_SETTING=STOT-A1', 'env/bench-statot/bin/python', '-I',
                       'benchmark/stageb/include/statot/run.py'], out
        rc, out, _ = call(inp, runs, 'palantir_fallback_PAL-2')          # its default not made: no remedy
        assert 'the default run of palantir_PAL-2 has no record' in out[-1], out
        record(runs, 'palantir_PAL-2', 'failed (exit 1)', NO_TERMINAL)
        rc, out, _ = call(inp, runs, 'palantir_fallback_PAL-2')
        assert out == ['env', 'BENCH_SETTING=PAL-2', 'env', 'BENCH_PALANTIR_FALLBACK=1', 'env/bench-main/bin/python',
                       '-I', 'benchmark/stageb/include/palantir/run.py'], out
        rc, out, _ = call(inp, runs, 'palantir_seed3')
        assert rc == 0 and out == ['env', 'BENCH_SEED=3', 'env/bench-main/bin/python', '-I',
                                   'benchmark/stageb/include/palantir/run.py'], out
        rc, out, _ = call(inp, runs, 'palantir_fallback_seed2')            # its default not made: no remedy
        assert 'the default run of palantir_seed2 has no record' in out[-1], out
        record(runs, 'palantir_seed2', 'failed (exit 1)', NO_TERMINAL)
        rc, out, _ = call(inp, runs, 'palantir_fallback_seed2')
        assert out == ['env', 'BENCH_SEED=2', 'env', 'BENCH_PALANTIR_FALLBACK=1', 'env/bench-main/bin/python', '-I',
                       'benchmark/stageb/include/palantir/run.py'], out
        rc, out, _ = call(inp, runs, 'cellrank_native')
        assert out == ['env/bench-main/bin/python', '-I', 'benchmark/stagec/native/cellrank/run.py'], out
        record(runs, 'cellrank_native', 'failed (exit 1)', NEGATIVE)
        rc, out, _ = call(inp, runs, 'cellrank_native_remedy_direct')
        assert out == ['env', 'BENCH_REMEDY=direct', 'env/bench-main/bin/python', '-I',
                       'benchmark/stagec/native/cellrank/run.py'], out
        # correction C8: no remedy after the time limit, or after a failure that is not the tool's own check
        record(runs, 'cellrank_seed1', 'exceeded 30 minutes')
        rc, out, _ = call(inp, runs, 'cellrank_remedy_direct_seed1')
        assert rc == 0 and 'not made: the default run of cellrank_seed1: exceeded 30 minutes (rule 2' in out[-1], out
        record(runs, 'palantir_seed4', 'failed (exit 1)', 'numpy.linalg.LinAlgError: Matrix is singular.')
        rc, out, _ = call(inp, runs, 'palantir_fallback_seed4')
        assert rc == 0 and 'not at the check that names the remedy' in out[-1], out
        rc, out, _ = call(inp, runs, 'palantir_native_fallback')            # its default has no record
        assert 'the default run of palantir_native has no record' in out[-1], out
        for t in ('pba_native', 'stemnet_native'):                         # no export: refused
            rc, out, _ = call(inp, runs, t)
            assert rc == 0 and 'not started: the native inputs of' in out[-1], out
        os.makedirs(ni)
        open(os.path.join(ni, 'inputs.txt'), 'w').write('results/benchmark/confirm/inputs/elsewhere\n')
        rc, out, _ = call(inp, runs, 'pba_native')                         # exported from other inputs: refused
        assert 'not started: the native inputs of' in out[-1], out
        open(os.path.join(ni, 'inputs.txt'), 'w').write(os.path.relpath(inp, ROOT) + '\n')
        rc, out, _ = call(inp, runs, 'pba_native')
        assert out == ['env', 'BENCH_PBA_NATIVE=1', 'env/bench-pba/bin/python', '-I',
                       'benchmark/stageb/entrants/pba/run.py'], out
        rc, out, _ = call(inp, runs, 'stemnet_native')
        assert f'BENCH_X_NPZ={ni}/X_expressed_log1p.npz' in out and f'BENCH_GENES={ni}/genes_expressed.txt' in out, out
        for t, flag in (('statot_native', 'BENCH_STATOT_NATIVE=1'), ('fatecompass_native', 'BENCH_FATECOMPASS_NATIVE=1')):
            rc, out, _ = call(inp, runs, t)
            assert flag in out, (t, out)
        rc, out, _ = call(inp, runs, 'scrl_native')
        assert out[-1] == 'benchmark/stagec/native/scrl/run.py', out
        rc, out, err = call(inp, runs, 'nonesuch_native')
        assert rc == 2 and 'unknown tool' in err
        record(runs, 'scrl', 'finished')
        rc, out, _ = call(inp, runs, 'scrl')
        assert 'already made (finished)' in out[-1], out
        # a run made again keeps its earlier attempt's record beside it
        record(runs, 'stemnet', 'stopped at the scheduling cap of 4G: not a result; repeated under the next cap')
        rc, out, _ = call(inp, runs, 'stemnet')
        kept = [f for f in os.listdir(os.path.join(runs, 'stemnet')) if f.startswith('run_status.attempt_')]
        assert len(kept) == 1 and 'stopped at the scheduling cap' in open(os.path.join(runs, 'stemnet', kept[0])).read()
        assert out[-1] == 'benchmark/stageb/entrants/stemnet/run.R', out
        # correction C11: a run over its time limit while sharing the machine ('alone' 0) stays as made outside the
        # window and is made again in it (BENCH_WINDOW=1), alone, its record kept beside; one made alone is final
        record(runs, 'wot', 'exceeded 30 minutes', alone=0)
        rc, out, _ = call(inp, runs, 'wot')
        assert 'already made (exceeded 30 minutes)' in out[-1], out
        rc, out, _ = call(inp, runs, 'wot', window=True)
        assert out[-1] == 'benchmark/stageb/entrants/wot/run.py', out
        kept = [f for f in os.listdir(os.path.join(runs, 'wot')) if f.startswith('run_status.attempt_')]
        assert len(kept) == 1 and 'exceeded 30 minutes' in open(os.path.join(runs, 'wot', kept[0])).read()
        record(runs, 'moscot', 'exceeded 30 minutes', alone=1)
        rc, out, _ = call(inp, runs, 'moscot', window=True)
        assert 'already made (exceeded 30 minutes)' in out[-1], out
        record(runs, 'fatecompass', 'exceeded 30 minutes')                  # a record without 'alone': as made
        rc, out, _ = call(inp, runs, 'fatecompass', window=True)
        assert 'already made (exceeded 30 minutes)' in out[-1], out
    finally:
        shutil.rmtree(base, ignore_errors=True)
        shutil.rmtree(ni, ignore_errors=True)


if __name__ == '__main__':
    test_names()
    print('ok  test_names')
