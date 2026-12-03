"""Correction C5 (notes/benchmark/DEVIATIONS.md): the R runners' reader of a dataset's ends
(benchmark/stageb/include/read_inputs.R, read_ends; STEMNET's and Slingshot's runners source it) gives each end's name as
the manifest writes it. The reader before removed every space and split on every comma, so that an end named with a
space or a comma matched no cell (STEMNET's run on hemato, T5, stopped with every population NA).
- A synthetic manifest whose ends hold spaces, two spaces, commas, '+', '/', parentheses, a quote and a backslash:
  read exactly, in order, by the Rscript of each R environment (STEMNET's and the include tools'); a name with another
  JSON escape stops the reader.
- The real manifests whose ends hold a space or a comma (cord blood C8, scGESTALT B6, hemato T5): read exactly.
- The reader before the correction (read_inputs.R at the parent of correction C5's commit a51872da, or at the commit
  given with --before <commit>): it reads those manifests wrong. Under pytest too (the commit then has its default).
Usage  env/matrix/bin/python -I benchmark/tests/test_r_read_ends.py [--before <commit>]
"""
import json
import os
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
READER = os.path.join(ROOT, 'benchmark', 'stageb', 'include', 'read_inputs.R')
RSCRIPTS = [os.path.join(ROOT, 'env', 'bench-r-conda', 'stemnet', 'bin', 'Rscript'),
            os.path.join(ROOT, 'env', 'bench-r-conda', 'include', 'bin', 'Rscript')]
REAL = [os.path.join(ROOT, 'results', 'benchmark', 'confirm', 'inputs', f'{d}_12000') for d in ('C8', 'B6', 'T5')]


def read_ends(rscript, folder, reader=READER):
    """read_ends() as an R runner calls it: the names, one per line as R prints them; None where R stops."""
    code = f'ROOT <- {json.dumps(ROOT)}; source({json.dumps(reader)}); e <- read_ends(); cat(e, sep = "\\n")'
    env = dict(os.environ, BENCH_INPUTS=folder, BENCH_PARTITION=os.path.join(folder, 'partition.csv'))
    r = subprocess.run([rscript, '--vanilla', '-e', code], capture_output=True, text=True, env=env, timeout=120)
    return r.stdout.rstrip('\n').split('\n') if r.returncode == 0 else None   # no end's name holds a newline


def test_synthetic():
    ends = ['Mast cell', 'Granule  cells', 'Granule cells, Glut+', 'Ventral Forebrain, Gaba+++, Glut+', 'GMP/Neut B',
            'Pallium (Glut+)', 'say "x"', 'back\\slash', 'F1']
    with tempfile.TemporaryDirectory() as tmp:
        with open(os.path.join(tmp, 'manifest.json'), 'w') as fh:
            json.dump(dict(dataset='toy', end_cells={e: 40 for e in ends}, ends=ends, not_fates=['x y']), fh, indent=1)
        for rs in RSCRIPTS:
            assert read_ends(rs, tmp) == ends, (rs, read_ends(rs, tmp))
        bad = os.path.join(tmp, 'bad')
        os.makedirs(bad)
        with open(os.path.join(bad, 'manifest.json'), 'w') as fh:
            fh.write('{"ends": ["caf\\u00e9", "B"]}')
        assert read_ends(RSCRIPTS[0], bad) is None                     # an escape it does not undo: stops


def test_real():
    for folder in REAL:
        want = json.load(open(os.path.join(folder, 'manifest.json')))['ends']
        for rs in RSCRIPTS:
            assert read_ends(rs, folder) == want, (folder, rs)


BEFORE_C5 = 'a51872da^'                                        # correction C5's commit's parent


def test_before(commit=BEFORE_C5):
    with tempfile.TemporaryDirectory() as tmp:
        old = os.path.join(tmp, 'read_inputs.R')
        with open(old, 'w') as fh:
            fh.write(subprocess.run(['git', '-C', ROOT, 'show', f'{commit}:benchmark/stageb/include/read_inputs.R'],
                                    capture_output=True, text=True, check=True).stdout)
        wrong = [os.path.basename(f) for f in REAL
                 if read_ends(RSCRIPTS[0], f, old) != json.load(open(os.path.join(f, 'manifest.json')))['ends']]
        assert wrong == [os.path.basename(f) for f in REAL], wrong
        print('  before:', {os.path.basename(f): read_ends(RSCRIPTS[0], f, old)[:3] for f in REAL})


if __name__ == '__main__':
    test_synthetic()
    print('ok  test_synthetic')
    test_real()
    print('ok  test_real')
    test_before(sys.argv[sys.argv.index('--before') + 1] if '--before' in sys.argv else BEFORE_C5)
    print('ok  test_before (the reader before the correction reads the three manifests wrong)')
