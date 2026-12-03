"""The development clones given to the references that use clone labels (benchmark/stageb/include/dev_clones.py and
prepare_dev_clones.py; LineageOT in the confirmation, section 3.3; CoSpar's stage-B runner reads the same table):
- a confirmation dataset's table is section 2.6's half by the scorer's own function (benchmark/confirm/score.py,
  development_half) over the clones not set aside, by their keys (cohort|label), none read as an integer; the reader
  labels the cells of those clones only (one label per clone), and refuses a table of another dataset, a clone the
  table never saw, a set-aside cell in a development clone, and a missing table;
- on each confirmation dataset's snapshot at L, the table's half of the scored clones is the scorer's, and the cells
  left without a label among the scored ones are exactly those the scorer scores LineageOT on;
- on the discovery data (CellTag, the culture: integer clones) the readers give what the runners' readers gave before
  (the code before, copied below): LineageOT's labels and CoSpar's matrix;
- the runners themselves, each in its own environment (env/bench-lineageot, env/bench-cospar), read a confirmation
  input's clones by their keys. Before, on such an input, LineageOT's runner stopped at import (KeyError: no table for
  the dataset) and, given CellTag's table, both stopped on int('A|1'). The scratch input and table are written under
  the repository's results and removed.
Usage  env/matrix/bin/python -I -W ignore benchmark/tests/test_dev_clones.py
"""
import csv
import hashlib
import json
import os
import shutil
import subprocess
import sys
import tempfile

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
MAIN = '/home/zeyufu/Desktop/labs/active/scrl2-paper'           # the data (a worktree has none)
sys.path.insert(0, os.path.join(ROOT, 'benchmark', 'stageb', 'include'))
sys.path.insert(0, os.path.join(ROOT, 'benchmark', 'confirm'))
import dev_clones as DC  # noqa: E402
import prepare_dev_clones as PD  # noqa: E402
import score as SC  # noqa: E402

CONFIRM = ('C1', 'C2', 'C3', 'C4', 'C5', 'C8', 'C7')


def toy(folder, short='toy', extra=()):
    """A confirmation input: clones 'A|1'..'A|20' and 'B|1'..'B|20' of 3 cells each, B|19 and B|20 set aside, 10 cells
    without a clone; `extra`: (key, set aside) cells added."""
    os.makedirs(folder, exist_ok=True)
    rows = []
    for c in [f'A|{k}' for k in range(1, 21)] + [f'B|{k}' for k in range(1, 21)]:
        rows += [(c, c in ('B|19', 'B|20'))] * 3
    rows += [('', False)] * 10 + list(extra)
    obs = pd.DataFrame(dict(cell=np.arange(len(rows)), full_cell=np.arange(len(rows)) * 2, day=2.0,
                            clone=[k for k, _ in rows], is_start=True, end='', is_root=False,
                            scored=[bool(k) and not a for k, a in rows], set_aside=[a for _, a in rows]))
    obs.to_csv(os.path.join(folder, 'obs.csv'), index=False)
    with open(os.path.join(folder, 'manifest.json'), 'w') as fh:
        json.dump(dict(dataset=short, short=short, ends=['E1', 'E2'], cells=len(rows)), fh)
    return obs


def write_table(root, ds, tab):
    path = DC.table_path(root, ds)
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, 'w') as fh:
        json.dump(tab, fh)
    return path


def raises(f, part):
    try:
        f()
    except DC.DevClonesError as e:
        assert part in str(e), str(e)
    else:
        raise AssertionError(f'expected a refusal: {part}')


def test_confirmation_table():
    with tempfile.TemporaryDirectory() as tmp:
        inp = os.path.join(tmp, 'in')
        obs = toy(inp)
        tab = PD.confirm_table('CX', inp)
        keys = sorted({k for k, a in zip(obs['clone'], obs['set_aside']) if k and not a})
        assert tab['development'] == sorted(SC.development_half('toy', keys))
        assert sorted(tab['development'] + tab['other']) == keys and not {'B|19', 'B|20'} & set(keys)
        for k in keys:                                         # section 2.6's hash by hand
            cohort, label = k.split('|')
            h = hashlib.sha256(f'toy|{cohort}|{label}|development'.encode()).hexdigest()[:8]
            assert (k in tab['development']) == (int(h[-1], 16) % 2 == 0), k
        assert 0 < len(tab['development']) < len(keys) and tab['set_aside_clones'] == 2
        root = os.path.join(tmp, 'root')
        raises(lambda: DC.labels(root, 'CX', inp, len(obs)), 'no development-clones table')
        write_table(root, 'CX', tab)
        lab = DC.labels(root, 'CX', inp, len(obs))
        dev = sorted(tab['development'])
        for k, a, x in zip(obs['clone'], obs['set_aside'], lab):
            assert x == (dev.index(k) if k in dev else -1), (k, a, x)
        cells, cols, m = DC.columns(root, 'CX', inp, len(obs))
        assert m == len(dev) and np.array_equal(lab[cells], cols) and set(cells) == set(np.flatnonzero(lab >= 0))
        # refusals: a table of another dataset; a clone the table never saw; a set-aside cell in a development clone
        write_table(root, 'CY', dict(tab, dataset='CX'))
        raises(lambda: DC.labels(root, 'CY', inp, len(obs)), "the table of 'CX', not of 'CY'")
        toy(inp, extra=[('C|99', False)])
        raises(lambda: DC.labels(root, 'CX', inp, len(obs) + 1), 'the clone C|99 is not in the development-clones')
        toy(inp, extra=[('C|99', True)])                       # a set-aside clone the table never saw: no label
        assert (DC.labels(root, 'CX', inp, len(obs) + 1)[-1]) == -1
        toy(inp, extra=[(dev[0], True)])
        raises(lambda: DC.labels(root, 'CX', inp, len(obs) + 1), 'is set aside but its clone')
        try:
            toy(inp, extra=[(dev[0], True)])
            PD.confirm_table('CX', inp)
        except SystemExit as e:
            assert 'both set aside and not' in str(e)
        else:
            raise AssertionError('a clone with cells set aside and not must stop the table')


def test_confirmation_snapshots():
    """On each confirmation dataset's snapshot at L: the table's half of the scored clones is the scorer's, and the
    scored cells left without a label are the ones the scorer scores LineageOT on (the held-out clones)."""
    with tempfile.TemporaryDirectory() as tmp:
        for ds in CONFIRM:
            inp = os.path.join(MAIN, 'results', 'benchmark', 'confirm', 'inputs', f'{ds}_12000')
            obs = pd.read_csv(os.path.join(inp, 'obs.csv'), keep_default_na=False)
            man = json.load(open(os.path.join(inp, 'manifest.json')))
            tab = PD.confirm_table(ds, inp)
            scored = obs['scored'].astype(str).isin(['True', 'true']).to_numpy()
            aside = obs['set_aside'].astype(str).isin(['True', 'true']).to_numpy()
            key = obs['clone'].astype(str).to_numpy()
            assert not (scored & aside).any() and not set(key[aside]) & set(tab['development'] + tab['other'])
            dev_scored = SC.development_half(man['short'], key[scored])     # the scorer's half, on its rows' clones
            assert set(tab['development']) & set(key[scored]) == dev_scored, ds
            write_table(tmp, ds, tab)
            lab = DC.labels(tmp, ds, inp, len(obs))
            assert np.array_equal(lab >= 0, np.isin(key, tab['development'])), ds
            held = scored & ~np.isin(key, sorted(dev_scored))          # score.confirmation: LineageOT's held-out rows
            assert np.array_equal(held, scored & (lab < 0)), ds
            assert 0 < held.sum() < scored.sum(), (ds, held.sum(), scored.sum())


def old_lineageot_labels(table, inputs, n):
    """benchmark/stageb/include/lineageot/run.py's reader before (dev_clone_labels)."""
    with open(table) as fh:
        dev = set(json.load(fh)['development'])
    lab = np.full(n, -1)
    with open(os.path.join(inputs, 'obs.csv'), newline='') as fh:
        for r in csv.DictReader(fh):
            c = int(r['clone'])
            if c in dev:
                lab[int(r['cell'])] = c
    return lab


def old_cospar_columns(table, inputs):
    """benchmark/stageb/include/cospar/run.py's reader before (dev_clone_matrix's rows and columns)."""
    with open(table) as fh:
        dev = json.load(fh)['development']
    col = {c: j for j, c in enumerate(dev)}
    rows, cols = [], []
    with open(os.path.join(inputs, 'obs.csv'), newline='') as fh:
        for r in csv.DictReader(fh):
            c = int(r['clone'])
            if c in col:
                rows.append(int(r['cell']))
                cols.append(col[c])
    return rows, cols, len(dev)


def test_discovery_unchanged():
    folders = {'celltag': ('results/benchmark/gate1b/inputs/celltag', 'results/benchmark/stageb/perturbed/celltag/'
                           'limit_12000_0@pca'),
               'larry': ('results/benchmark/stageb/inputs/larry', 'results/benchmark/stageb/perturbed/larry/'
                         'limit_12000_0@pca')}
    for ds, paths in folders.items():
        table = os.path.join(MAIN, DC.DISCOVERY[ds])
        for rel in paths:
            inp = os.path.join(MAIN, rel)
            n = sum(1 for _ in open(os.path.join(inp, 'obs.csv'))) - 1
            want = old_lineageot_labels(table, inp, n)
            assert (want >= 0).any() and np.array_equal(DC.labels(MAIN, ds, inp, n), want), (ds, rel)
            if ds == 'celltag':
                rows, cols, m = old_cospar_columns(table, inp)
                cells, c2, m2 = DC.columns(MAIN, ds, inp, n)
                assert m == m2 and list(cells) == rows and list(c2) == cols, rel


def test_runners():
    """Each runner's own reader, in its own environment, on a confirmation input (written under the repository's
    results with its table, and removed)."""
    ds = 'zz_test_dev_clones'
    base = tempfile.mkdtemp(dir=os.path.join(ROOT, 'results', 'benchmark', 'confirm'), prefix='.test_dev_clones_')
    table = DC.table_path(ROOT, ds)
    made = not os.path.exists(os.path.dirname(table))
    try:
        inp = os.path.join(base, 'in')
        obs = toy(inp)
        tab = PD.confirm_table(ds, inp)
        write_table(ROOT, ds, tab)
        want = DC.labels(ROOT, ds, inp, len(obs))
        env = dict(os.environ, BENCH_DATASET=ds, BENCH_INPUTS_DIR=inp, BENCH_OUT=os.path.join(base, 'out'))
        code = {'lineageot': 'print(json.dumps(R.dev_clone_labels(n).tolist()))',
                'cospar': 'C = R.dev_clone_matrix(n).tocoo(); print(json.dumps([C.shape, C.row.tolist(), '
                          'C.col.tolist()]))'}
        for tool, line in code.items():
            py = os.path.join(ROOT, 'env', f'bench-{tool}', 'bin', 'python')
            src = (f'import json, sys; sys.path.insert(0, "benchmark/stageb/include/{tool}"); import run as R; '
                   f'n = {len(obs)}; {line}')
            r = subprocess.run([py, '-I', '-W', 'ignore', '-c', src], env=env, cwd=ROOT, capture_output=True,
                               text=True, timeout=600)
            assert r.returncode == 0, (tool, r.stderr[-2000:])
            got = json.loads(r.stdout.strip().splitlines()[-1])
            if tool == 'lineageot':
                assert got == want.tolist(), tool
            else:
                shape, rows, cols = got
                assert shape == [len(obs), len(tab['development'])], shape
                assert sorted(zip(rows, cols)) == sorted((int(i), int(want[i])) for i in np.flatnonzero(want >= 0))
    finally:
        shutil.rmtree(base, ignore_errors=True)
        if os.path.exists(table):
            os.remove(table)
        if made and os.path.isdir(os.path.dirname(table)) and not os.listdir(os.path.dirname(table)):
            os.rmdir(os.path.dirname(table))


if __name__ == '__main__':
    for t in (test_confirmation_table, test_confirmation_snapshots, test_discovery_unchanged, test_runners):
        t()
        print('ok ', t.__name__, flush=True)
