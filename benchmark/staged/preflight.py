"""The pre-flight of the inputs that runs of the matrix read (the coordinating session's requirement of 2026-11-27, after
correction C5; from now on a required step before a new dataset's or a new kind of input's first run, as
benchmark/confirm/check_loaders.py is, and, by its rule of the same day after correction C7, on every perturbed input as
it is built, since a draw can make a case that the snapshot does not have). Every reader that a runner uses is called on each input in a mode that reads it
and runs no tool, and what it returns is compared with the input's manifest.json and obs.csv (read here with pandas
and json): the ends' names exactly, the cells per end, the start cells, the root, the days, the number of cells and of
genes (and of the coordinates, the partition with its cells per end group, and the expression matrix).
Readers:
  py:main, py:statot   benchmark/stageb/include/shared.py (FATES, obs, x_log1p, genes, pca, partition, dpt; on a snapshot
                       with the native arm's matrix, full_expression), reloaded for each input in the newest Python the
                       runners use (bench-main) and the oldest (bench-statot, Python 3.8)
  R:stemnet, R:include benchmark/stageb/include/read_inputs.R under each R environment's Rscript
                       (benchmark/staged/preflight_reader.R: STEMNET's readers, with the expression matrix, and
                       Slingshot's, with the partition and the coordinates)
  native               the native arm's exports of a snapshot (results/benchmark/stagec/native_inputs/<id>/): inputs.txt
                       naming that snapshot; X_expressed_stored.npz parsed as PBA's runner parses it (numpy alone, its
                       CSR arrays) against the snapshot's own matrix; X_expressed_log1p.npz and genes_expressed.txt as
                       STEMNET's native pipeline reads them (R:stemnet)
  driver               the run driver's own reader of a snapshot's scored cells, which rule 1's decision reads
                       (benchmark/staged/remedy_real.py, scored_rows; correction C6, the coordinating session's condition
                       of 2026-11-27), against the scored cells the input gives: its column 'scored' (with the
                       manifest's count, where it has one), or, for a discovery snapshot without the column (the
                       culture's, CellTag's), the discovery truth's scored cells at the primary minimum placed by
                       full_cell as benchmark/stagec/score_limit.py places them; the count per dataset is printed
  LineageOT, CoSpar    the references' reader of the development clones they are given (benchmark/stageb/include/
                       dev_clones.py, as each runner calls it, in its own environment: env/bench-lineageot, labels;
                       env/bench-cospar, columns), on every snapshot of the timed set with clones (tier 1, C7, tier
                       1b; the coordinating session's condition of 2026-11-27, before their first run on confirmation
                       data): the clones given are exactly section 2.6's development half by the scorer's own function
                       (benchmark/confirm/score.py, development_half, over the clones not set aside), one label per
                       clone and every cell of a given clone labelled, none of them set aside, none of them a scored
                       clone of the half the reference is scored on (the held-out scored clones); the counts per
                       dataset are printed
Sets: timed (benchmark/staged/window_timed.py's fourteen datasets), scale (the four folders at 49,116 cells), perturbed
(the tier-1 and C7 perturbed folders, Palantir's pseudotime folders included), tier2 (tier 2's snapshots and their
perturbed folders), media (the cytokine experiment's media snapshots built so far, C2_<medium>_12000). Also listed: each dataset's ends whose names hold a space, a comma, a slash, a plus, a parenthesis
or a quote, and the folders whose tags carry a URL-quoted end name.
Any difference is listed, and the exit status is then 1: it is a fault to correct before the run that would read that
input. Writes results/benchmark/staged/preflight.{json,md} for every set, preflight_<sets>.{json,md} for some of them.
Usage  env/matrix/bin/python -I benchmark/staged/preflight.py [timed] [scale] [perturbed] [tier2] [media]
"""
import collections
import importlib
import json
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
SPECIAL = ' ,/+()"\''
PY = {'py:main': 'env/bench-main/bin/python', 'py:statot': 'env/bench-statot/bin/python'}
RS = {'R:stemnet': ('env/bench-r-conda/stemnet/bin/Rscript', 'stemnet'),
      'R:include': ('env/bench-r-conda/include/bin/Rscript', 'include')}
NATIVE = os.path.join(ROOT, 'results', 'benchmark', 'stagec', 'native_inputs')
REFERENCES = {'LineageOT': 'env/bench-lineageot/bin/python', 'CoSpar': 'env/bench-cospar/bin/python'}


# ---------------------------------------------------------------------------------------------- the Python reader
def worker(list_path):
    """In a runner's Python: shared.py reloaded for each folder; one JSON line per folder."""
    sys.path.insert(0, os.path.join(ROOT, 'benchmark', 'stageb', 'include'))
    import numpy as np
    S = None
    for f in open(list_path).read().split('\n'):
        if not f:
            continue
        os.environ.update(BENCH_DATASET='preflight', BENCH_INPUTS_DIR=f, BENCH_INPUTS=f,
                          BENCH_PARTITION=os.path.join(f, 'partition.csv'))
        r = dict(folder=f)
        try:
            if S is None:
                import shared as S
            else:
                S = importlib.reload(S)
            o = S.obs()
            r.update(ends=list(S.FATES), end_cells=[int((o['end'] == e).sum()) for e in S.FATES], cells=len(o['cell']),
                     start=int(o['is_start'].sum()), root=[int(i) for i in np.flatnonzero(o['is_root'])],
                     days={repr(float(d)): int(n) for d, n in zip(*np.unique(o['day'], return_counts=True))},
                     genes=len(S.genes()), pca_rows=int(S.pca().shape[0]), partition=len(S.partition()),
                     partition_end_cells=[int((S.partition() == e).sum()) for e in S.FATES], dpt=int(len(S.dpt())))
            try:
                r['x_dims'] = list(S.x_log1p().shape)
            except ImportError:
                pass
            if os.path.exists(os.path.join(f, 'X_expressed_stored.npz')):
                X, g = S.full_expression()
                r['full_expression'] = [list(X.shape), len(g)]
        except Exception as e:                       # recorded, compared as a difference
            r['error'] = f'{type(e).__name__}: {e}'[:300]
        print(json.dumps(r), flush=True)


# ----------------------------------------------------------------------------------- the references' clones reader
def references_worker(list_path, reader):
    """In a reference's Python: dev_clones.py as its runner calls it (LineageOT: labels; CoSpar: columns); one JSON line
    per input, its labelled cells and their labels."""
    sys.path.insert(0, os.path.join(ROOT, 'benchmark', 'stageb', 'include'))
    import numpy as np
    import dev_clones as DC
    for line in open(list_path).read().split('\n'):
        if not line:
            continue
        ds, f, n = line.split('\t')
        r = dict(folder=f)
        try:
            if reader == 'LineageOT':
                lab = DC.labels(ROOT, ds, f, int(n))
                cells = np.flatnonzero(lab >= 0)
                r.update(cells=[int(c) for c in cells], labels=[int(x) for x in lab[cells]])
            else:
                cells, cols, m = DC.columns(ROOT, ds, f, int(n))
                r.update(cells=[int(c) for c in cells], labels=[int(x) for x in cols], columns=int(m))
        except (SystemExit, Exception) as e:          # noqa: BLE001 - every stop of the reader is listed
            r['error'] = f'{type(e).__name__}: {e}'[:300]
        print(json.dumps(r), flush=True)


def has_clones(ds, f):
    """A snapshot of the timed set whose cells carry clone keys: tier 1, C7, tier 1b (not the discovery data, whose
    halves are stage C's, nor tier 2, which has no clones)."""
    if ds in ('celltag', 'larry'):
        return False
    man = json.load(open(os.path.join(f, 'manifest.json')))
    return str(man.get('tier')) != '2'


def references_check(f, got):
    """(the difference, the counts) of a reference's reader on snapshot f against section 2.6's half (see the notes)."""
    import numpy as np
    import pandas as pd
    sys.path.insert(0, os.path.join(ROOT, 'benchmark', 'confirm'))
    import score as SC
    if 'error' in got:
        return {'error': got['error']}, None
    man = json.load(open(os.path.join(f, 'manifest.json')))
    obs = pd.read_csv(os.path.join(f, 'obs.csv'), keep_default_na=False)
    key = obs['clone'].astype(str).to_numpy()
    aside = obs['set_aside'].astype(str).isin(['True', 'true']).to_numpy()
    scored = obs['scored'].astype(str).isin(['True', 'true']).to_numpy()
    dev = SC.development_half(man['short'], sorted(set(key[~aside]) - {''}))
    held = set(key[scored]) - SC.development_half(man['short'], key[scored])
    cells, lab = np.asarray(got['cells'], int), np.asarray(got['labels'], int)
    given = set(key[cells])
    d = {}
    if given != dev:
        d['clones given'] = dict(reader=len(given), expected=len(dev), differ=len(given ^ dev))
    if '' in given:
        d['a cell without a clone given a label'] = int((key[cells] == '').sum())
    if given & set(key[aside]):
        d['set-aside clones given'] = len(given & set(key[aside]))
    if given & held:
        d['held-out scored clones given'] = len(given & held)
    if len(set(zip(key[cells].tolist(), lab.tolist()))) != len(given) or len(set(lab.tolist())) != len(given):
        d['labels'] = 'not one label per clone'
    if int(np.isin(key, sorted(given)).sum()) != len(cells):
        d['cells'] = dict(labelled=len(cells), of_the_clones_given=int(np.isin(key, sorted(given)).sum()))
    if 'columns' in got and got['columns'] != len(dev):
        d['columns'] = dict(reader=got['columns'], expected=len(dev))
    counts = dict(clones_given=len(given), cells_given=int(len(cells)), set_aside_clones=len(set(key[aside]) - {''}),
                  scored_clones=len(set(key[scored])), held_out_scored_clones=len(held),
                  held_out_scored_cells=int((scored & np.isin(key, sorted(held))).sum()))
    return d, counts


def run_references(reader, items, tmp):
    path = os.path.join(tmp, f'ref_{reader}.txt')
    with open(path, 'w') as fh:
        for ds, f in items:
            fh.write(f"{ds}\t{f}\t{json.load(open(os.path.join(f, 'manifest.json')))['cells']}\n")
    r = subprocess.run([os.path.join(ROOT, REFERENCES[reader]), '-I', '-W', 'ignore', os.path.abspath(__file__),
                        '--references', path, reader], capture_output=True, text=True, cwd=ROOT)
    got = {}
    for line in r.stdout.splitlines():
        try:
            x = json.loads(line)
            got[x['folder']] = x
        except ValueError:
            pass
    return got, r.stderr[-2000:]


# ---------------------------------------------------------------------------------------------- the expected values
def expected(f):
    import numpy as np
    import pandas as pd
    man = json.load(open(os.path.join(f, 'manifest.json')))
    obs = pd.read_csv(os.path.join(f, 'obs.csv'), keep_default_na=False)
    end = obs['end'].astype(str).to_numpy()
    ends = list(man['ends'])
    root = np.flatnonzero(obs['is_root'].astype(str).isin(['True', 'true']).to_numpy())
    days = obs['day'].astype(float).to_numpy()
    genes = sum(1 for _ in open(os.path.join(f, 'genes_hvg.txt')))
    out = dict(ends=ends, end_cells=[int((end == e).sum()) for e in ends], cells=int(len(obs)),
               start=int(obs['is_start'].astype(str).isin(['True', 'true']).sum()), root=[int(i) for i in root],
               days={repr(float(d)): int(n) for d, n in zip(*np.unique(days, return_counts=True))}, genes=genes)
    assert out['cells'] == int(man['cells']), (f, out['cells'], man['cells'])
    if 'root' in man:
        assert out['root'] == [int(man['root'])], (f, out['root'], man['root'])
    return out


def driver_scored(f):
    """(the difference, the number of scored cells) of rule 1's reader of the scored cells on input f against what the
    input gives (see the module's notes)."""
    import numpy as np
    import pandas as pd
    sys.path.insert(0, HERE)
    import remedy_real
    man = json.load(open(os.path.join(f, 'manifest.json')))
    obs = pd.read_csv(os.path.join(f, 'obs.csv'), keep_default_na=False)
    try:
        got = np.asarray(remedy_real.scored_rows(f))
    except (SystemExit, Exception) as e:                         # noqa: BLE001 - every stop of the reader is listed
        return {'error': f'{type(e).__name__}: {e}'}, None
    if 'scored' in obs.columns:
        want = np.flatnonzero(obs['scored'].astype(str).isin(['True', 'true']).to_numpy())
        if 'scored_cells' in man and int(man['scored_cells']) != len(want):
            return {'manifest': dict(scored_cells=man['scored_cells'], column=int(len(want)))}, int(len(want))
    else:
        sys.path.insert(0, os.path.join(ROOT, 'benchmark'))
        import truth as T
        rows = np.asarray(T.load(man['dataset'], T.PRIMARY_MIN_LATER)['rows'])
        fc = obs['full_cell' if 'full_cell' in obs.columns else 'cell'].to_numpy()
        pos = np.full(int(max(fc.max(), rows.max())) + 1, -1)
        pos[fc] = np.arange(len(fc))
        if (pos[rows] < 0).any():
            return {'placement': f'{int((pos[rows] < 0).sum())} scored cells not in the snapshot'}, None
        want = np.sort(pos[rows])
    if not np.array_equal(np.sort(got), want) or len(got) != len(np.unique(got)):
        return {'scored cells': dict(reader=int(len(got)), expected=int(len(want)),
                                     differ=int(len(set(got.tolist()) ^ set(want.tolist()))))}, int(len(want))
    return {}, int(len(want))


def compare(want, got, keys):
    diff = {}
    if 'error' in got:
        return {'error': got['error']}
    for k in keys:
        if k not in got:
            diff[k] = 'not read'
        elif got[k] != want[k]:
            diff[k] = dict(reader=got[k], expected=want[k])
    return diff


# ---------------------------------------------------------------------------------------------- the sets
def sets(names):
    sys.path.insert(0, HERE)
    out = []                                        # (set, dataset, folder, native exports folder or '')
    if 'timed' in names:
        import window_timed as W
        for ds, inp, _, _, native in W.datasets():
            ni = os.path.join(NATIVE, ds) if native else ''
            out.append(('timed', ds, os.path.join(ROOT, inp), ni))
    if 'scale' in names:
        out.append(('scale', 'larry', os.path.join(ROOT, 'results/benchmark/stageb/perturbed/larry/full@pca'), ''))
        for ds in ('C2', 'C3', 'C5'):
            out.append(('scale', ds, os.path.join(ROOT, f'results/benchmark/confirm/inputs/{ds}_49116'), ''))
    pert = os.path.join(ROOT, 'results', 'benchmark', 'confirm', 'perturbed')
    if 'perturbed' in names:
        for ds in ('C2', 'C3', 'C5', 'C1', 'C8', 'C4', 'C7'):
            d = os.path.join(pert, f'{ds}_12000')
            for tag in sorted(os.listdir(d)):
                if os.path.exists(os.path.join(d, tag, 'manifest.json')):
                    out.append(('perturbed', ds, os.path.join(d, tag), ''))
    if 'media' in names:
        for med in ('full cocktail', 'Epo', 'G-csf', 'M-csf', 'SCF'):
            d = os.path.join(ROOT, 'results', 'benchmark', 'confirm', 'inputs', f"C2_{med.replace(' ', '_')}_12000")
            if os.path.exists(os.path.join(d, 'manifest.json')):
                out.append(('media', f'C2 {med}', d, ''))
    if 'tier2' in names:
        for ds in ('T1', 'T2', 'T4', 'T5'):
            out.append(('tier2', ds, os.path.join(ROOT, f'results/benchmark/confirm/inputs/{ds}_12000'), ''))
            d = os.path.join(pert, f'{ds}_12000')
            for tag in sorted(os.listdir(d)):
                if os.path.exists(os.path.join(d, tag, 'manifest.json')):
                    out.append(('tier2', ds, os.path.join(d, tag), ''))
    return out


def run_python(env, folders, tmp):
    path = os.path.join(tmp, f'py_{env.split("/")[1]}.txt')
    open(path, 'w').write('\n'.join(folders) + '\n')
    r = subprocess.run([os.path.join(ROOT, env), '-I', '-W', 'ignore', os.path.abspath(__file__), '--worker', path],
                       capture_output=True, text=True, cwd=ROOT)
    got = {}
    for line in r.stdout.splitlines():
        try:
            d = json.loads(line)
            got[d['folder']] = d
        except ValueError:
            pass
    return got, r.stderr[-2000:]


def run_r(rscript, mode, items, tmp):
    path = os.path.join(tmp, f'r_{mode}.txt')
    open(path, 'w').write('\n'.join(f'{f}\t{ni}' if ni else f for f, ni in items) + '\n')
    r = subprocess.run([os.path.join(ROOT, rscript), '--vanilla', os.path.join(HERE, 'preflight_reader.R'), path, mode],
                       capture_output=True, text=True, cwd=ROOT)
    got = collections.defaultdict(dict)
    for line in r.stdout.splitlines():
        parts = line.split('\t')
        if len(parts) != 3:
            continue
        f, k, v = parts
        items_ = v.split('\x1f') if v else []
        if k == 'ends':
            got[f][k] = items_
        elif k in ('end_cells', 'partition_end_cells'):
            got[f][k] = [int(x) for x in items_]
        elif k in ('cells', 'start', 'genes', 'partition', 'native_genes'):
            got[f][k] = int(v)
        elif k == 'root':
            got[f][k] = [int(x) for x in items_]
        elif k == 'days':
            got[f][k] = {repr(float(x.rsplit(':', 1)[0])): int(x.rsplit(':', 1)[1]) for x in items_}
        elif k in ('x_dims', 'pca_dims', 'native_dims'):
            got[f][k] = [int(float(x)) for x in items_]
        elif k == 'error':
            got[f][k] = v
    return got, r.stderr[-2000:]


def native_check(ds, folder, ni):
    """The exports against the snapshot: inputs.txt, and X_expressed_stored.npz parsed as PBA's runner parses it."""
    import numpy as np
    diff = {}
    frm = open(os.path.join(ni, 'inputs.txt')).read().strip()
    if frm != os.path.relpath(folder, ROOT):
        diff['inputs.txt'] = dict(reader=frm, expected=os.path.relpath(folder, ROOT))
    z = np.load(os.path.join(ni, 'X_expressed_stored.npz'), allow_pickle=False)     # PBA's own parse (numpy alone)
    n_rows, n_cols = (int(v) for v in z['shape'])
    s = np.load(os.path.join(folder, 'X_expressed_stored.npz'), allow_pickle=False)
    same = (z['format'].item() in (b'csr', 'csr') and [n_rows, n_cols] == [int(v) for v in s['shape']]
            and np.array_equal(z['indptr'], s['indptr']) and np.array_equal(z['indices'], s['indices'])
            and np.array_equal(z['data'], s['data']))
    if not same:
        diff['X_expressed_stored.npz'] = 'differs from the snapshot\'s matrix'
    g1 = open(os.path.join(ni, 'genes_expressed.txt')).read().split('\n')
    g0 = open(os.path.join(folder, 'genes_expressed.txt')).read().split('\n')
    if g1 != g0:
        diff['genes_expressed.txt'] = 'differs from the snapshot\'s'
    return diff, [n_rows, n_cols], len([g for g in g0 if g])


def main(argv):
    if argv and argv[0] == '--worker':
        return worker(argv[1])
    if argv and argv[0] == '--references':
        return references_worker(argv[1], argv[2])
    import tempfile
    every = ['timed', 'scale', 'perturbed', 'tier2', 'media']
    names = [a for a in argv if a in every] or every
    stem = 'preflight' if names == every else 'preflight_' + '_'.join(names)
    items = sets(names)
    folders = [f for _, _, f, _ in items]
    want = {f: expected(f) for f in folders}
    keys = ('ends', 'end_cells', 'cells', 'start', 'root', 'days', 'genes')
    results = {f: {} for f in folders}
    errors = {}
    with tempfile.TemporaryDirectory() as tmp:
        for name, env in PY.items():
            got, err = run_python(env, folders, tmp)
            errors[name] = err if not got else ''
            for f in folders:
                g = got.get(f, {'error': 'no answer from the reader'})
                d = compare(want[f], g, keys)
                if 'error' not in g:
                    for k, n in (('pca_rows', want[f]['cells']), ('partition', want[f]['cells']), ('dpt', want[f]['cells']),
                                 ('partition_end_cells', want[f]['end_cells'])):
                        if g.get(k) != n:
                            d[k] = dict(reader=g.get(k), expected=n)
                    if 'x_dims' in g and g['x_dims'] != [want[f]['cells'], want[f]['genes']]:
                        d['x_dims'] = dict(reader=g['x_dims'], expected=[want[f]['cells'], want[f]['genes']])
                    if os.path.exists(os.path.join(f, 'X_expressed_stored.npz')):
                        man = json.load(open(os.path.join(f, 'manifest.json')))
                        exp = [[want[f]['cells'], int(man['genes_expressed'])], int(man['genes_expressed'])]
                        if g.get('full_expression') != exp:
                            d['full_expression'] = dict(reader=g.get('full_expression'), expected=exp)
                results[f][name] = d
        for name, (rscript, mode) in RS.items():
            got, err = run_r(rscript, mode, [(f, ni if mode == 'stemnet' else '') for _, _, f, ni in items], tmp)
            errors[name] = err if not got else ''
            for _, ds, f, ni in items:
                g = got.get(f, {'error': 'no answer from the reader'})
                d = compare(want[f], g, keys)
                if 'error' not in g:
                    if mode == 'stemnet' and g.get('x_dims') != [want[f]['genes'], want[f]['cells']]:
                        d['x_dims'] = dict(reader=g.get('x_dims'), expected=[want[f]['genes'], want[f]['cells']])
                    if mode == 'include':
                        if g.get('partition') != want[f]['cells']:
                            d['partition'] = dict(reader=g.get('partition'), expected=want[f]['cells'])
                        if g.get('partition_end_cells') != want[f]['end_cells']:
                            d['partition_end_cells'] = dict(reader=g.get('partition_end_cells'),
                                                            expected=want[f]['end_cells'])
                        if not g.get('pca_dims') or g['pca_dims'][0] != want[f]['cells']:
                            d['pca_dims'] = dict(reader=g.get('pca_dims'), expected=f"{want[f]['cells']} rows")
                    if mode == 'stemnet' and ni:
                        man = json.load(open(os.path.join(f, 'manifest.json')))
                        ge = int(man['genes_expressed'])
                        if g.get('native_dims') != [ge, want[f]['cells']] or g.get('native_genes') != ge:
                            d['native (STEMNET)'] = dict(reader=[g.get('native_dims'), g.get('native_genes')],
                                                         expected=[[ge, want[f]['cells']], ge])
                results[f][name] = d
    for _, ds, f, ni in items:
        if ni:
            d, dims, ng = native_check(ds, f, ni)
            man = json.load(open(os.path.join(f, 'manifest.json')))
            if dims != [want[f]['cells'], int(man['genes_expressed'])]:
                d['PBA parse'] = dict(reader=dims, expected=[want[f]['cells'], int(man['genes_expressed'])])
            results[f]['native'] = d
    driver_counts = collections.OrderedDict()
    for s_, ds, f, _ in items:                         # rule 1's reader of the scored cells (correction C6)
        d, n = driver_scored(f)
        results[f]['driver'] = d
        if s_ in ('timed', 'scale', 'tier2', 'media') and n is not None:
            driver_counts[f'{s_}: {ds}'] = n
    refs = [(ds, f) for s_, ds, f, _ in items if s_ == 'timed' and has_clones(ds, f)]
    ref_counts = collections.OrderedDict()
    if refs:
        with tempfile.TemporaryDirectory() as tmp:
            for reader in REFERENCES:                  # the references' reader of their clones (dev_clones.py)
                got, err = run_references(reader, refs, tmp)
                errors[reader] = err if not got else ''
                for ds, f in refs:
                    d, n = references_check(f, got.get(f, {'error': 'no answer from the reader'}))
                    results[f][reader] = d
                    if n is not None and reader == 'LineageOT':
                        ref_counts[ds] = n
    special = {}
    for _, ds, f, _ in items:
        man = json.load(open(os.path.join(f, 'manifest.json')))
        s = [e for e in man['ends'] if any(c in e for c in SPECIAL)]
        if s:
            special.setdefault(ds, s)
    quoted = sorted({os.path.relpath(f, ROOT) for f in folders if '%' in os.path.basename(f)})
    bad = {os.path.relpath(f, ROOT): {r: d for r, d in v.items() if d} for f, v in results.items()
           if any(d for d in v.values())}
    readers = list(PY) + list(RS) + ['native', 'driver'] + list(REFERENCES)
    table = collections.OrderedDict()
    for s_, ds, f, ni in items:
        row = table.setdefault((s_, ds), dict(inputs=0, **{r: 0 for r in readers}))
        row['inputs'] += 1
        for r in readers:
            if r in results[f] and not results[f][r]:
                row[r] += 1
    out = dict(sets=names, inputs=len(folders), differences=bad, special_ends=special, driver_scored=driver_counts,
               references=ref_counts,
               quoted_tags=len(quoted), quoted_examples=quoted[:12], reader_errors={k: v for k, v in errors.items() if v},
               table=[dict(set=s_, dataset=ds, **row) for (s_, ds), row in table.items()])
    with open(os.path.join(ROOT, 'results', 'benchmark', 'staged', f'{stem}.json'), 'w') as fh:
        json.dump(out, fh, indent=1)
    md = ['# The pre-flight of the inputs: every reader against the manifest and obs.csv', '',
          f'`benchmark/staged/preflight.py` over {len(folders)} inputs ({", ".join(names)}); no tool run. Each cell gives '
          'the inputs on which that reader returned exactly the manifest\'s and obs.csv\'s ends (names and cells), start '
          'cells, root, days, cells and genes (and its matrices\' sizes), of the inputs in that row. "-": the reader does '
          'not read that input (the native exports are only for the snapshots with native pipelines).', '',
          '| Set | Dataset | Inputs | ' + ' | '.join(readers) + ' |', '|---|---|---|' + '---|' * len(readers)]
    for (s_, ds), row in table.items():
        natives = any(ni for s2, d2, _, ni in items if (s2, d2) == (s_, ds))
        clones = s_ == 'timed' and any(d2 == ds for d2, _ in refs)
        cells = [str(row[r]) if ((r != 'native' or natives) and (r not in REFERENCES or clones)) else '-'
                 for r in readers]
        md.append(f'| {s_} | {ds} | {row["inputs"]} | ' + ' | '.join(cells) + ' |')
    md += ['', f'Differences: {len(bad)} inputs' + (': see preflight.json' if bad else ' (none)'), '',
           'Ends whose names hold a space, a comma, a slash, a plus, a parenthesis or a quote (each reader returned them '
           'unchanged wherever no difference is listed):', '']
    md += [f'- {ds}: {json.dumps(v)}' for ds, v in special.items()]
    md += ['', f'Folders whose tags carry a URL-quoted end name: {len(quoted)} (for example '
           + ', '.join(f'`{q}`' for q in quoted[:4]) + ').']
    md += ['', "The run driver's reader of the scored cells (rule 1's decision, remedy_real.scored_rows; correction C6), "
               'equal on every input to the cells the input gives; its count on each snapshot:', '',
           '; '.join(f'{k} {v:,}' for k, v in driver_counts.items())]
    if ref_counts:
        md += ['', "The references' reader of the development clones they are given (dev_clones.py, LineageOT's and "
                   "CoSpar's runners in their own environments): section 2.6's half by the scorer's development_half, "
                   'none set aside, none a held-out scored clone, on every snapshot with clones:', '']
        md += [f"- {ds}: {n['clones_given']:,} clones given ({n['cells_given']:,} cells), {n['set_aside_clones']} set "
               f"aside; of the {n['scored_clones']} scored clones {n['held_out_scored_clones']} held out "
               f"({n['held_out_scored_cells']:,} scored cells)" for ds, n in ref_counts.items()]
    with open(os.path.join(ROOT, 'results', 'benchmark', 'staged', f'{stem}.md'), 'w') as fh:
        fh.write('\n'.join(md) + '\n')
    print('\n'.join(md))
    for k, v in out['reader_errors'].items():
        print(f'{k}: {v}', file=sys.stderr)
    return 1 if bad or out['reader_errors'] else 0


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]) or 0)
