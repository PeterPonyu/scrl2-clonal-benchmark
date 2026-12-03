"""The tables' renderer (benchmark/confirm/tables.py), by the coordinating session's ruling of 2026-11-30 in place of
section 13's order (DEVIATIONS A2), on the development data that benchmark/confirm/tables_dev.py writes and commits
(results/benchmark/confirm/tables_dev: the tests' toy datasets in the confirmation's form, test_decision's synthetic
decision, and stage C's decision_dryrun.json):

(a) no table selects by value: the rows are the same whatever the values; the rows follow the fixed order, and the
    rounding is the fixed one (its rule written again here, independently of the renderer's code);
(c) every number printed is a value of the files, or the fixed rounding of one: each printed cell against its file's
    value at the place it names, and, apart from those places, every number of every cell against the files' values;
(d) each entrant and dataset in the files appears in every table it belongs to;
and every value of the files is printed; the committed development outputs are the renderer's on those inputs; the
renderer's run on the confirmation data waits for that record. Planted faults show each check failing.
"""
import gzip
import json
import os
import re
import shutil
import sys

import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
for p in (os.path.join(ROOT, 'benchmark'), os.path.join(ROOT, 'benchmark', 'stageb'),
          os.path.join(ROOT, 'benchmark', 'confirm')):
    if p not in sys.path:
        sys.path.insert(0, p)
import tables as TB  # noqa: E402
import tables_dev as TDV  # noqa: E402

DEV = os.path.join(ROOT, 'results', 'benchmark', 'confirm', 'tables_dev')
PROTOCOL_ORDER = ('C1', 'C2', 'C3', 'C4', 'C5', 'C8', 'C7', 'B1', 'B2', 'B6', 'B9', 'B11', 'T1', 'T2', 'T4', 'T5')
ENTRANTS = ('cellrank', 'palantir', 'pba', 'fatecompass', 'statot', 'stemnet', 'slingshot', 'scrl', 'moscot', 'wot',
            'prescient')
NATIVE = ('cellrank', 'palantir', 'pba', 'fatecompass', 'statot', 'stemnet', 'scrl')
CLAIM23 = ('cellrank', 'palantir', 'pba', 'fatecompass', 'statot', 'stemnet', 'scrl')
REFS = ('reference trained on clones', 'reference trained on clones (held-out clones)', 'lineageot')
SECTION_24 = ('C1', 'C2', 'C3', 'C4', 'C5', 'C8', 'C7', 'B1', 'B2', 'B6', 'B9', 'B11', 'CARLIN', 'T1', 'T2', 'T3', 'T4',
              'T5', 'SISBAR', 'Hurley', 'PolyloxExpress', 'TrackerSeq', 'KP-Tracer', 'worm embryo atlas')
KIND = dict({e: 'expression only' for e in ('palantir', 'pba', 'fatecompass', 'statot', 'stemnet', 'slingshot',
                                              'scrl')}, cellrank='a pseudotime', moscot='sampling times',
            wot='sampling times', prescient='sampling times', **{r: 'clone labels' for r in REFS})
KINDS = ('expression only', 'a pseudotime', 'sampling times', 'clone labels')
NOT_ENTERED = ('VIA 0.2.4', 'FateID 0.2.2', 'URD 1.1.1', 'MultistageOT', 'MARGARET', 'scDiffEq 1.1.5',
               'CoSpar 0.6.0 as a reference', 'LIFT', 'MuTrans and STT', 'GPfates',
               'TIGON, MIOFlow, TrajectoryNet and scNODE', 'DestinyNet and Deep Lineage')
TSV14 = 'notes/benchmark/TOOLS_NOT_ENTERED.tsv'


# ---------------------------------------------------------------------------------- the fixed rule, written again
P_KEY = re.compile(r'^(p|p_.+|.+_p)$')


def ref_one(v, p):
    if v is None:
        return '—'
    if v is True:
        return 'yes'
    if v is False:
        return 'no'
    if isinstance(v, int):
        return str(v)
    if isinstance(v, float):
        return ('%.1e' % v) if (p and v != 0 and abs(v) < 0.001) else ('%.3g' % v)
    return re.sub(r'[\t\r\n]+', ' ', v)


def ref_fmt(v, path):
    p = any(isinstance(k, str) and P_KEY.match(k) for k in path)
    if isinstance(v, (list, dict)) and not v:
        return '(none)'
    if isinstance(v, list):
        last = path[-1] if path else ''
        sep = ' to ' if (len(v) == 2 and isinstance(last, str) and re.search(r'(^|_)ci(95)?$', last)) else '; '
        return sep.join(ref_one(x, p) for x in v)
    return ref_one(v, p)


def walk(obj, path=()):
    """The files' leaves, written again: a scalar, a list of scalars, an empty dict or list."""
    if isinstance(obj, dict):
        if not obj:
            yield path, obj
        for k, v in obj.items():
            yield from walk(v, path + (k,))
    elif isinstance(obj, list) and any(isinstance(x, (dict, list)) for x in obj):
        for i, x in enumerate(obj):
            yield from walk(x, path + (i,))
    else:
        yield path, obj


def value_at(obj, path):
    for k in path:
        obj = obj[k]
    return obj


def keys_of(obj, out=None):
    out = set() if out is None else out
    if isinstance(obj, dict):
        for k, v in obj.items():
            out.add(str(k))
            keys_of(v, out)
    elif isinstance(obj, list):
        for v in obj:
            keys_of(v, out)
    return out


# --------------------------------------------------------------------------------------------- the outputs
def read_tsv(path):
    with open(path) as fh:
        lines = fh.read().split('\n')
    head = lines[0].split('\t')
    return head, [ln.split('\t') for ln in lines[1:] if ln != '']


class Out:
    """A rendered folder: its manifest, its tables, its provenance, and the files it was rendered from."""

    def __init__(self, folder):
        self.folder = folder
        with open(os.path.join(folder, 'manifest.json')) as fh:
            self.manifest = json.load(fh)
        self.tables = {t['key']: (t, *read_tsv(os.path.join(folder, t['file']))) for t in self.manifest['tables']}
        self.fixed = {t['key']: set(t.get('fixed_columns') or ()) for t in self.manifest['tables']}
        self.sources = {}
        for s in self.manifest['sources']:
            with open(os.path.join(ROOT, s['path'])) as fh:
                self.sources[s['label']] = json.load(fh)
        with gzip.open(os.path.join(folder, 'provenance.tsv.gz'), 'rt') as fh:
            rows = fh.read().split('\n')[1:]
        self.prov = [(t, int(i), c, f, tuple(json.loads(p))) for t, i, c, f, p in
                     (r.split('\t') for r in rows if r)]

    def ids(self, key):
        meta, head, body = self.tables[key]
        n = len(meta['ids'])
        return [tuple(r[:n]) for r in body]


def render(folder, decision, scores_dir, names, cost_spec=None):
    TB.render(decision, scores_dir, None, folder, datasets=names, cost_spec=cost_spec)
    return Out(folder)


@pytest.fixture(scope='module')
def dev():
    """The renderer on the committed development inputs, each into a folder of its own: (toys, dry run)."""
    if not os.path.isdir(os.path.join(DEV, 'scores')):
        pytest.fail(f'{DEV}: the development inputs are not there (benchmark/confirm/tables_dev.py)')
    import tempfile
    tmp = tempfile.mkdtemp()
    try:
        toys = render(os.path.join(tmp, 'toys'), os.path.join(DEV, 'decision_toy.json'), os.path.join(DEV, 'scores'),
                      TDV.names(), TDV.dev_cost())
        dry = render(os.path.join(tmp, 'dry'), TDV.DRYRUN, None, None)
        yield toys, dry
    finally:
        shutil.rmtree(tmp)


# ------------------------------------------------------------------------------------------------- the checks
def squash(text):
    return ' '.join(text.split())


def text_source_cell(src, where):
    """A committed text source's cell, read here: ('tsv', row, column) of a TSV (its '#' lines and header left out),
    or ('md', line, cell) of a Markdown table's row."""
    with open(os.path.join(ROOT, src)) as fh:
        lines = fh.read().split('\n')
    if where[0] == 'tsv':
        rows = [ln.split('\t') for ln in lines if ln and not ln.startswith('#')]
        return rows[where[1]][rows[0].index(where[2])]
    return [c.strip() for c in lines[where[1] - 1].strip().strip('|').split('|')][where[2]]


def check_cells(out):
    """(c), by place: each printed cell is its file's value at the place it names, by the fixed rule; a quoted cell
    (a fact the protocol states) a passage of the repository file it names, or a path of the repository; and every
    value cell printed has a place."""
    bad = []
    placed = set()
    quoted = {}
    for key, i, col, src, path in out.prov:
        meta, head, body = out.tables[key]
        cell = body[i - 1][head.index(col)]
        if path == ('quote',):
            if src not in quoted:
                with open(os.path.join(ROOT, src)) as fh:
                    quoted[src] = squash(fh.read())
            if col not in out.fixed[key] or squash(cell) not in quoted[src]:
                bad.append((key, i, col, cell, f'not a passage of {src}'))
        elif path == ('path',):
            if col not in out.fixed[key] or cell != src or not os.path.exists(os.path.join(ROOT, src)):
                bad.append((key, i, col, cell, 'not a path of the repository'))
        elif path and path[0] in ('tsv', 'md'):
            want = text_source_cell(src, path)
            if col not in out.fixed[key] or cell != want:
                bad.append((key, i, col, cell, want))
        else:
            want = ref_fmt(value_at(out.sources[src], path), path)
            if cell != want or col in out.fixed[key]:
                bad.append((key, i, col, cell, want))
        placed.add((key, i, col))
    for key, (meta, head, body) in out.tables.items():
        n = len(meta['ids'])
        for i, row in enumerate(body, 1):
            for col, cell in zip(head[n:], row[n:]):
                if cell != '' and (key, i, col) not in placed:
                    bad.append((key, i, col, cell, 'no place'))
    return bad


NUM = re.compile(r'^-?(\d+(\.\d*)?|\.\d+)(e[+-]\d+)?$')


def check_numbers(out):
    """(c), apart from the places: every number in every value cell is a value of the files by the fixed rounding
    (or as written); a text cell is a text of the files."""
    allowed, texts = set(), set()
    for src, content in out.sources.items():
        for path, v in walk(content):
            items = v if isinstance(v, list) else [v]
            for x in items:
                if isinstance(x, bool) or x is None:
                    continue
                if isinstance(x, int):
                    allowed.add(str(x))
                elif isinstance(x, float):
                    allowed |= {'%.3g' % x, '%.1e' % x}
            if isinstance(v, str) or (isinstance(v, list) and any(isinstance(x, str) for x in v)):
                texts.add(ref_fmt(v, path))
                texts |= {ref_one(x, False) for x in items if isinstance(x, str)}     # a list printed item by item
    bad = []
    for key, (meta, head, body) in out.tables.items():
        n = len(meta['ids'])
        for row in body:
            for col, cell in zip(head[n:], row[n:]):
                if cell == '' or cell in texts or col in out.fixed[key]:
                    continue
                for tok in re.split(r' to |; ', cell):
                    if tok in ('—', 'yes', 'no', '(none)'):
                        continue
                    if not (NUM.match(tok) and tok in allowed):
                        bad.append((key, cell, tok))
    return bad


def check_ids(out):
    """A row's ids are the files' keys, a place in a list (#n) or the renderer's fixed labels: no number of a result."""
    keys = set()
    for content in out.sources.values():
        keys_of(content, keys)
        keys |= {v for _, v in walk(content) if isinstance(v, str)}
    with open(os.path.join(ROOT, TSV14)) as fh:                  # T14's ids: its committed source's tools
        keys |= {ln.split('\t')[0] for ln in fh.read().split('\n') if ln and not ln.startswith('#')}
    words = sorted(keys | TB.FIXED_LABELS | {'(point 3)'}, key=len, reverse=True)
    bad = []
    for key, (meta, head, body) in out.tables.items():
        for row in body:
            for cell in row[:len(meta['ids'])]:
                rest = cell
                for w in words:
                    if w and w in rest:
                        rest = rest.replace(w, ' ')
                rest = re.sub(r'#\d+', ' ', rest)
                if re.search(r'\d', rest):
                    bad.append((key, cell, rest))
    return bad


def check_complete(out):
    """Every value of the files is printed: at its own place, or a list item by item, or an entrant's row through the
    run's row (score.entrant_choice)."""
    placed = {(src, path) for _, _, _, src, path in out.prov}
    missing = []
    for src, content in out.sources.items():
        for path, v in walk(content):
            if (src, path) in placed:
                continue
            if isinstance(v, list) and v and all((src, path + (i,)) in placed for i in range(len(v))):
                continue
            if len(path) >= 4 and path[0] in ('min2', 'min5') and path[1] in ('entrants', 'native') and path[3] == 'row':
                run = value_at(content, path[:3])['run']
                if (src, (path[0], 'rows', run) + path[4:]) in placed:
                    continue
            missing.append((src, path))
    return missing


def check_coverage(out):
    """(d): each entrant and dataset of the files in every table it belongs to, from the files alone."""
    want = []
    for src, r in out.sources.items():
        if not src.startswith('scores/'):
            continue
        ds = src[len('scores/'):-len('.json')]
        want.append(('T1', (ds,)))
        for m in ('min2', 'min5'):
            blk = r.get(m)
            if not isinstance(blk, dict) or 'rows' not in blk:
                continue
            want.append(('T2a', (ds, m)))
            for e in blk.get('entrants') or {}:
                want += [('T2', (ds, m, e)), ('T4b', (ds, m, 'entrants', e))]
            for e in blk.get('native') or {}:
                want += [('T3', (ds, m, e)), ('T4b', (ds, m, 'native', e))]
            for run in blk['rows']:
                want.append(('T4', (ds, m, run)))
                if run in REFS:
                    want.append(('T2', (ds, m, run)))
            want.append(('T2', (ds, m, 'abundance floor')))
        for src_, blk in (r.get('stability') or {}).items():
            for e in (blk.get('entrants') or {}) if isinstance(blk, dict) else ():
                want.append(('T5', (ds, src_, e)))
        c1 = r.get('claim1')
        if isinstance(c1, dict) and not c1.get('not_in_the_matrix'):
            for e in c1.get('entrants') or {}:
                want.append(('T6', (ds, 'claim1.entrants', e)))
        c2 = r.get('claim2')
        if isinstance(c2, dict):
            for e in c2.get('c_ref') or {}:
                want.append(('T7', (ds, 'claim2', e)))
        for e in r.get('claim3') or {}:
            want.append(('T8', (ds, 'claim3', e)))
        g = r.get('grid')
        if isinstance(g, dict):
            for tool in g.get('rows') or {}:
                for i in range(len(g['rows'][tool])):
                    want.append(('T10', (ds, f'rows #{i + 1}', tool)))
    for src, d in out.sources.items():
        if not src.startswith('decision'):
            continue
        forms = [(lab, d[k]) for k, lab in TB.FORMS if k in d] or [(TB.DRY_RUN, d)]
        for lab, f in forms:
            for ds in (f.get('claim1') or {}).get('datasets') or {}:
                want.append(('T9b', (lab, 'datasets', ds)))
            for ds in (f.get('claim2') or {}).get('datasets') or {}:
                want.append(('T9c', (lab, 'datasets', ds)))
            for e in ((f.get('claim3') or {}).get('check') or {}).get('states') or {}:
                want.append(('T9d', (lab, 'check.states', e)))
            for e in ((f.get('claim3_real') or {}).get('entrants')) or {}:             # A11: in T9f
                want.append(('T9f', (lab, 'claim3_real.entrants', e)))
            for ds in ((f.get('beside') or {}).get('outside_every_verdict')) or {}:   # A11: in T9e
                want.append(('T9e', (lab, 'beside.outside_every_verdict', ds)))
            for c in ('claim1', 'claim2', 'claim3'):
                want.append(('T9', (lab, 'verdict', c)))
    for ds in SECTION_24:                                       # section 2.4's list, whatever the files
        want.append(('T1', (ds,)))
    for src, r in out.sources.items():
        if not src.startswith('scores/'):
            continue
        ds = src[len('scores/'):-len('.json')]
        for m in ('min2', 'min5'):
            blk = r.get(m)
            if not isinstance(blk, dict) or 'entrants' not in blk:
                continue
            for e, rec in blk['entrants'].items():
                if e in KIND:
                    want.append(('T2g', (KIND[e], ds, m, e)))
                for fate in ((rec.get('row') or {}).get('calibration_by_fate') or {}) if isinstance(rec, dict) else ():
                    want.append(('T2b', (ds, m, e, fate)))
            for ref in REFS:
                if ref in blk['rows']:
                    want.append(('T2g', ('clone labels', ds, m, ref)))
    for tool in NOT_ENTERED:                                    # T14, from its committed text source
        want.append(('T14', (tool,)))
    for tool in ENTRANTS + ('lineageot',):                      # T13b, from the entrant table
        want.append(('T13b', (tool,)))
    for s_ in out.manifest['sources']:                          # every run record and manifest read, in T13 or T13c
        if s_['label'].endswith('run_status.json') or s_['label'].endswith('manifest.json'):
            key = 'T13' if s_['label'].endswith('run_status.json') else 'T13c'
            if not any(src == s_['label'] and k == key for k, _, _, src, _ in out.prov):
                want.append((key, (s_['label'],)))
    have = {k: set(out.ids(k)) for k in out.tables}
    return [(k, idv) for k, idv in want if idv not in have.get(k, set())]


def protocol_order(names):
    return [d for d in PROTOCOL_ORDER if d in names] + sorted(d for d in names if d not in PROTOCOL_ORDER)


def check_order(out):
    """The rows in the fixed order: the datasets in the protocol's order; in T2 and T3, the entrants in ENTRANTS' (or
    NATIVE's) order, then the references, then the floor."""
    bad = []
    for key, (meta, head, body) in out.tables.items():
        if not meta['ids'] or meta['ids'][0] != 'dataset' or key == 'T11':
            continue
        seen = list(dict.fromkeys(r[0] for r in body if r[0]))   # a dataset's rows (a row of no dataset apart)
        want = ([d for d in SECTION_24 if d in seen] + sorted(d for d in seen if d not in SECTION_24)) \
            if key == 'T1' else protocol_order(seen)
        if seen != want:
            bad.append((key, seen))
    meta, head, body = out.tables['T2g']
    kinds = list(dict.fromkeys(r[0] for r in body))
    if kinds != [k for k in KINDS if k in kinds]:
        bad.append(('T2g', kinds))
    for key, ents in (('T2', ENTRANTS + REFS + ('abundance floor',)), ('T3', NATIVE)):
        meta, head, body = out.tables[key]
        groups = {}
        for r in body:
            groups.setdefault((r[0], r[1]), []).append(r[2])
        for g, es in groups.items():
            if es != [e for e in ents if e in es] + [e for e in es if e not in ents]:
                bad.append((key, g, es))
    return bad


# --------------------------------------------------------------------------------------------------- the tests
def test_the_rounding_is_the_fixed_one():
    """Three significant digits; a p-value below 0.001 in two-digit scientific form; an integer as it is; the forms of
    None, a truth value, an empty part, a list and an interval."""
    f = TB.fmt
    assert f(0.000123456, ('skill',)) == '0.000123' and f(12345.678, ('x',)) == '1.23e+04'
    assert f(0.000123456, ('p_supported',)) == '1.2e-04' and f(0.0012345, ('p',)) == '0.00123'
    assert f(1.23e-5, ('family_p', 'wf')) == '1.2e-05' and f(4e-7, ('p_contradicted_by_entrant', 'scrl')) == '4.0e-07'
    assert f(0.0001, ('pba',)) == '0.0001' and f(0.0001, ('per_draw',)) == '0.0001'        # not p-values
    assert f(3, ()) == '3' and f(True, ()) == 'yes' and f(None, ()) == '—' and f({}, ()) == f([], ()) == '(none)'
    assert f([0.12345, 0.56789], ('ci95',)) == '0.123 to 0.568' and f([0.1, 0.2], ('skill_ci95',)) == '0.1 to 0.2'
    assert f([1.0, None, 2.5], ('per_draw',)) == '1; —; 2.5' and f('a\tb\nc', ()) == 'a b c'


def test_every_printed_cell_is_its_files_value(dev):
    for out in dev:
        assert check_cells(out) == []


def test_every_number_printed_is_a_value_of_the_files(dev):
    for out in dev:
        assert check_numbers(out) == []
        assert check_ids(out) == []


def test_every_value_of_the_files_is_printed(dev):
    for out in dev:
        assert check_complete(out) == []
        assert out.tables['T12'][2] == []                    # on the development data, no value left to the last


def test_each_entrant_and_dataset_in_every_table_it_belongs_to(dev):
    toys, dry = dev
    assert check_coverage(toys) == [] and check_coverage(dry) == []
    assert len(set(r[0] for r in toys.ids('T1'))) == len(SECTION_24) + len(TDV.names())     # section 2.4, the toys
    assert {r[0] for r in toys.ids('T10')} == {TDV.BLOCKS_NAME}          # the grid's block, from its test's toy
    assert {(r[0], r[1]) for r in toys.ids('T13')} == {('celltag', TB.PART_L), ('larry', TB.PART_L),
                                                        ('larry', TB.PART_LARGER)}      # stage B's, at both sizes
    assert [r[0] for r in toys.ids('T14')] == list(NOT_ENTERED)
    assert [r[0] for r in toys.ids('T13b')] == list(ENTRANTS) + ['lineageot']


def test_the_rows_follow_the_fixed_order(dev):
    for out in dev:
        assert check_order(out) == []


def perturbed(obj):
    """The same structure, other values: every number moved, every truth value flipped."""
    if isinstance(obj, dict):
        return {k: perturbed(v) for k, v in obj.items()}
    if isinstance(obj, list):
        return [perturbed(v) for v in obj]
    if isinstance(obj, bool):
        return not obj
    if isinstance(obj, int):
        return obj * 7 + 3
    if isinstance(obj, float):
        return -2.5 * obj + 0.7
    return obj


def test_no_table_selects_by_value(dev, tmp_path):
    """(a): the files' values moved (every number, every truth value), the structure kept: every table has the same
    rows, in the same order, and the same columns."""
    toys, dry = dev
    for out, name in ((toys, 'toys'), (dry, 'dry')):
        folder = tmp_path / name
        (folder / 'scores').mkdir(parents=True)
        dec, sc = None, None
        for s in out.manifest['sources']:
            with open(os.path.join(ROOT, s['path'])) as fh:
                moved = perturbed(json.load(fh))
            dest = folder / s['label']
            dest.parent.mkdir(parents=True, exist_ok=True)
            dest.write_text(json.dumps(moved))
            if s['label'].startswith('decision'):
                dec = str(dest)
            elif s['label'].startswith('scores/'):
                sc = str(folder / 'scores')
        spec = None
        if name == 'toys':                                  # the cost's records, moved, where the renderer reads them
            spec = [dict(it, folder=str(folder / os.path.relpath(it['folder'], ROOT)),
                         manifest=str(folder / os.path.relpath(it['manifest'], ROOT))) for it in TDV.dev_cost()]
        again = render(str(folder / 'out'), dec, sc, TDV.names() if sc else None, spec)
        for key in out.tables:
            assert again.ids(key) == out.ids(key), key
            assert again.tables[key][1] == out.tables[key][1], key


def test_the_committed_development_outputs_are_the_renderers(dev):
    """The outputs committed under tables_dev are what the renderer writes on the committed inputs, byte for byte."""
    for out, sub in zip(dev, ('on_the_toys', 'on_decision_dryrun')):
        committed = os.path.join(DEV, sub)
        assert sorted(os.listdir(committed)) == sorted(os.listdir(out.folder)), sub
        for f in os.listdir(out.folder):
            with open(os.path.join(committed, f), 'rb') as a, open(os.path.join(out.folder, f), 'rb') as b:
                assert a.read() == b.read(), (sub, f)


def test_the_markdown_holds_the_tsvs(dev):
    """tables.md prints each table marked for it with the TSV's cells, and names the others' files with their rows
    and columns: T6, T8, T9c, T10 and any table of more than 500 rows are never printed there (A10)."""
    for out in dev:
        with open(os.path.join(out.folder, 'tables.md')) as fh:
            md = fh.read()
        for key, (meta, head, body) in out.tables.items():
            assert f'## {key}. ' in md
            if key in ('T6', 'T8', 'T9c', 'T9e', 'T9f', 'T10') or len(body) > 500:     # A10, A11: TSV only
                assert not meta['in_markdown'], key
            if meta['in_markdown'] and body:
                for row in body[:5] + body[-5:]:
                    assert '| ' + ' | '.join(c.replace('|', '\\|') for c in row) + ' |' in md, key
            elif body:
                assert f"In {meta['file']} ({len(body)} rows, {len(head)} columns)." in md, key


def test_the_run_on_the_confirmation_data_waits_for_the_development_record(monkeypatch, tmp_path):
    """main() renders nothing while the development outputs are not committed and named in the ledger (A2 (b))."""
    monkeypatch.setattr(TB, 'DEV', str(tmp_path / 'tables_dev'))
    called = []
    monkeypatch.setattr(TB, 'render', lambda *a, **k: called.append(a))
    with pytest.raises(SystemExit, match='not rendered'):
        TB.main()
    assert called == []


# -------------------------------------------------------------------------------- planted faults: each check fails
@pytest.fixture
def one_toy(tmp_path):
    """The renderer's inputs cut to the richest toy and the synthetic decision, for the planted faults."""
    return (os.path.join(DEV, 'decision_toy.json'), os.path.join(DEV, 'scores'), ['T0-end-to-end', TDV.BLOCKS_NAME],
            TDV.dev_cost())


def test_planted_a_rounding_fault_is_seen(monkeypatch, tmp_path, one_toy):
    orig = TB.fmt_scalar
    monkeypatch.setattr(TB, 'fmt_scalar', lambda x, p=False: f'{x:.4g}' if isinstance(x, float) and not p
                        else orig(x, p))
    out = render(str(tmp_path / 'o'), *one_toy)
    assert check_cells(out) and check_numbers(out)


def test_planted_a_p_value_rounding_fault_is_seen(monkeypatch, tmp_path, one_toy):
    monkeypatch.setattr(TB, 'is_p', lambda path: False)
    out = render(str(tmp_path / 'o'), *one_toy)
    assert check_cells(out)


def test_planted_a_row_left_out_is_seen(monkeypatch, tmp_path, one_toy):
    orig = TB.ordered
    monkeypatch.setattr(TB, 'ordered', lambda keys, first=(): orig(keys, first)[:-1])
    out = render(str(tmp_path / 'o'), *one_toy)
    assert check_coverage(out)              # its values fall to the last table: printed, but not in their table


def test_planted_a_selection_by_value_is_seen(monkeypatch, tmp_path, one_toy):
    """A table keeping only the entrants with a skill above 0 loses rows: T2's rows of a negative skill dropped."""
    orig = TB.build

    def build(*a, **k):
        R = orig(*a, **k)
        for t in R.tables:
            if t.key == 'T2':
                t.rows = [r for r in t.rows if not r[1].get('row.skill', ('',))[0].startswith('-')]
        return R
    monkeypatch.setattr(TB, 'build', build)
    out = render(str(tmp_path / 'o'), *one_toy)
    assert check_coverage(out)


def test_planted_a_misquote_is_seen(monkeypatch, tmp_path, one_toy):
    """A fact of the protocol written otherwise than the protocol states it (a tier, a tool's version) is seen."""
    rows = list(TB.SECTION_2_4)
    rows[0] = (rows[0][0], rows[0][1], 'Tier 2', rows[0][3])
    monkeypatch.setattr(TB, 'SECTION_2_4', tuple(rows))
    orig_tsv, orig_md = TB.read_tsv_source, TB.md_cells
    monkeypatch.setattr(TB, 'read_tsv_source', lambda path: [dict(r, reason='over 60 minutes')
                                                             if r['tool'] == 'URD 1.1.1' else r
                                                             for r in orig_tsv(path)])
    monkeypatch.setattr(TB, 'md_cells', lambda line: [c.replace('2.4.0', '2.4.1') for c in orig_md(line)])
    out = render(str(tmp_path / 'o'), *one_toy)
    bad = check_cells(out)
    assert any(b[0] == 'T14' and b[3] == 'over 60 minutes' for b in bad)
    assert any(b[0] == 'T13b' and '2.4.1' in b[3] for b in bad)
    assert not any(b[0] == 'T1' and b[3] == 'Tier 2' for b in bad)      # 'Tier 2' is a passage of it: see the next
    assert check_tiers(out)


def check_tiers(out):
    """Section 2.4's tier of each listed dataset, written again here (the quote check alone cannot see a tier moved to
    another dataset, each tier being a passage of the protocol)."""
    tiers = dict({d: 'Tier 1' for d in ('C1', 'C2', 'C3', 'C4', 'C5', 'C8')}, C7='Beside tier 1, outside every verdict',
                 **{d: 'Tier 1b' for d in ('B1', 'B2', 'B6', 'B9', 'B11', 'CARLIN')},
                 **{d: 'Tier 2' for d in ('T1', 'T2', 'T3', 'T4', 'T5')},
                 **{d: 'Assessed and not included' for d in ('SISBAR', 'Hurley', 'PolyloxExpress', 'TrackerSeq',
                                                              'KP-Tracer', 'worm embryo atlas')})
    meta, head, body = out.tables['T1']
    j = head.index('tier (section 2.4)')
    return [(r[0], r[j]) for r in body if r[0] in tiers and r[j] != tiers[r[0]]]


def test_t14s_source_names_its_lines():
    """TOOLS_NOT_ENTERED.tsv: each reason a passage of the protocol's lines it names, each stage a passage of the lines
    it names, every tool of section 3.2's list once, in its order."""
    with open(os.path.join(ROOT, TSV14)) as fh:
        lines = [ln for ln in fh.read().split('\n') if ln and not ln.startswith('#')]
    head, rows = lines[0].split('\t'), [dict(zip(lines[0].split('\t'), ln.split('\t'))) for ln in lines[1:]]
    assert head == ['tool', 'stage at which it stopped', 'reason', 'source']
    assert [r['tool'] for r in rows] == list(NOT_ENTERED)

    def text(ref):
        path, rng = ref.rsplit(':', 1)
        a, b = (rng.split('-') + [rng])[:2]
        with open(os.path.join(ROOT, path)) as fh:
            return ' '.join(' '.join(fh.read().split('\n')[int(a) - 1:int(b)]).split())
    for r in rows:
        refs = [x.strip() for x in r['source'].split(';')]
        proto = ' '.join(text(x) for x in refs if x.startswith('notes/benchmark/PROTOCOL.md'))
        every = ' '.join(text(x) for x in refs)
        assert squash(r['reason']) in proto and squash(r['stage at which it stopped']) in every, r['tool']


def test_section_2_4s_tiers(dev):
    for out in dev:
        assert check_tiers(out) == []


def test_planted_a_disorder_is_seen(monkeypatch, tmp_path, one_toy):
    monkeypatch.setattr(TB, 'ordered', lambda keys, first=(): list(reversed(list(keys))))
    out = render(str(tmp_path / 'o'), *one_toy)
    assert check_order(out)


def test_planted_a_wrong_place_is_seen(monkeypatch, tmp_path, one_toy):
    """A cell printed from one place and named by another (the provenance off by one entrant) is seen."""
    orig = TB.Table.add

    def add(self, idv, src, base, obj=None, exclude=(), prefix=()):
        r = orig(self, idv, src, base, obj, exclude, prefix)
        if self.key == 'T2' and idv[-1] == 'palantir' and self.rows:
            ids, cells = self.rows[-1]
            for c, (text, s, path) in list(cells.items()):
                if 'skill' in c:
                    cells[c] = (text, s, tuple('pba' if k == 'palantir' else k for k in path))
        return r
    monkeypatch.setattr(TB.Table, 'add', add)
    out = render(str(tmp_path / 'o'), *one_toy)
    assert check_cells(out)


def test_planted_a_value_left_unprinted_is_seen(monkeypatch, tmp_path, one_toy):
    """A value printed nowhere (the last table's remainder dropped) is seen."""
    orig = TB.build

    def build(*a, **k):
        R = orig(*a, **k)
        R.tables = [t for t in R.tables if t.key != 'T5b']
        return R
    monkeypatch.setattr(TB, 'build', build)
    out = render(str(tmp_path / 'o'), *one_toy)
    assert check_complete(out)


# ------------------------------------------------------------------- the same checks on a rendered confirmation folder
@pytest.mark.skipif(not os.environ.get('TABLES_CHECK'), reason='TABLES_CHECK names no rendered folder')
def test_a_rendered_folder():
    """(c) and (d), completeness and order on the folder TABLES_CHECK names (the confirmation's, once rendered):
    TABLES_CHECK=results/benchmark/confirm/tables pytest benchmark/tests/test_tables.py -k rendered_folder"""
    out = Out(os.path.join(ROOT, os.environ['TABLES_CHECK']))
    assert check_cells(out) == []
    assert check_numbers(out) == [] and check_ids(out) == []
    assert check_complete(out) == []
    assert check_coverage(out) == []
    assert check_order(out) == []


# ------------------------------------------------------------------------- the cost's runs on the confirmation data
def test_the_confirmations_cost_spec(tmp_path, monkeypatch):
    """confirmation_cost: at L each dataset's runs H1's list names at the defaults and the scored rows with a record of
    their own (a reference row without one, never); at 49,116 cells the runs H1's list names on the datasets the matrix
    runs there, and the culture's folder, its earlier attempts left out (not_a_run); each with its snapshot's
    manifest. A toy layout; nothing of the confirmation data is read."""
    import score as SC

    def write(path, obj):
        os.makedirs(os.path.dirname(path), exist_ok=True)
        with open(path, 'w') as fh:
            json.dump(obj, fh)
    inputs, staged = tmp_path / 'inputs', tmp_path / 'staged'
    monkeypatch.setitem(SC.PATHS, 'inputs', str(inputs))
    monkeypatch.setitem(SC.PATHS, 'timed', str(staged / 'timed'))
    monkeypatch.setattr(SC, 'STAGED', str(staged))
    monkeypatch.setattr(SC, 'MATRIX_SCALE', ('T0',))
    for ds in ('T0', 'T8'):
        write(str(inputs / f'{ds}_{SC.L}' / 'manifest.json'), dict(tier='1', cells=1200))
    write(str(inputs / f'T0_{SC.LARGER}' / 'manifest.json'), dict(tier='1', cells=4911))
    timed = staged / 'timed'
    for ds in ('T0', 'T8'):
        for run in ('cellrank', 'cellrank_remedy_direct', 'lineageot'):
            write(str(timed / ds / run / 'run_status.json'), dict(verdict='finished'))
    culture = tmp_path / 'scale_larry'
    for run in ('moscot', 'slingshot', 'slingshot_run1_superseded', 'moscot_run1_superseded'):
        write(str(culture / run / 'run_status.json'), dict(verdict='finished'))
    monkeypatch.setitem(TB.CULTURE_SCALE, 'folder', str(culture))
    monkeypatch.setitem(TB.CULTURE_SCALE, 'manifest', str(inputs / f'T0_{SC.LARGER}' / 'manifest.json'))
    lists = {}
    for ds in ('T0', 'T8'):
        lists[ds] = {os.path.normpath(str(timed / ds)): frozenset({'cellrank'}),
                     os.path.normpath(str(staged / 'scale' / ds)): frozenset({'cellrank', 'pba'})}
    monkeypatch.setattr(SC, 'matrix_runs', lambda ds, man: lists[ds])
    rows = {'cellrank': {}, 'cellrank_remedy_direct': {}, 'lineageot': {}, 'reference trained on clones': {}}
    spec = TB.confirmation_cost({'T0': {'min2': {'rows': rows}}, 'T8': {}})
    got = [(it['dataset'], it['part'], sorted(it['names']), os.path.basename(os.path.dirname(it['manifest'])))
           for it in spec]
    assert got == [('T0', TB.PART_L, ['cellrank', 'cellrank_remedy_direct', 'lineageot'], f'T0_{SC.L}'),
                   ('T8', TB.PART_L, ['cellrank'], f'T8_{SC.L}'),
                   ('T0', TB.PART_LARGER, ['cellrank', 'pba'], f'T0_{SC.LARGER}'),
                   ('larry', TB.PART_LARGER, ['moscot', 'slingshot'], f'T0_{SC.LARGER}')]


def test_the_decisions_own_rows_print(dev):
    """A11: T9 holds the decision's own rows (each claim's verdict, reason and labels; the datasets of each claim;
    CREST's line) and no estimate of a dataset outside every verdict, which T9e holds; T9d holds no per-entrant
    real-data estimate of claim 3, which T9f holds."""
    toys, dry = dev
    for out in dev:
        assert all(r[1] != 'beside.outside_every_verdict' for r in out.ids('T9'))
        assert all(not r[1].startswith('claim3_real.entrants') for r in out.ids('T9d'))
        assert {r[2] for r in out.ids('T9') if r[1] == 'verdict'} == {'claim1', 'claim2', 'claim3'}
    assert any(r[1] == 'datasets' for r in toys.ids('T9')) and any(r[1].startswith('crest') for r in toys.ids('T9'))
    assert toys.ids('T9f') and dry.ids('T9f') == []                       # the dry run holds no claim3_real
