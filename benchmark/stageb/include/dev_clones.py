"""The development clones that a reference using clone labels is given (notes/benchmark/PROTOCOL.md, sections 2.6 and
3.3: LineageOT, given the clones of a development half only and scored on the other clones' cells; CoSpar's stage-B
runner reads the same table, though CoSpar did not enter, section 2.7). The clone column is read here only, for these
references; the include tools never read it.

The half is a table written beforehand by benchmark/stageb/include/prepare_dev_clones.py:
  - CellTag: its seed-0 half (results/benchmark/stageb/include/inputs/celltag_dev_clones.json);
  - the culture: the registered development half extended to the added clones (results/benchmark/stagec/splits/
    larry_clones_min2.json; benchmark/stagec/extend_split.py);
  - a confirmation dataset: section 2.6's half, by the confirmation scorer's own function (benchmark/confirm/score.py,
    development_half: of the clones not set aside, those whose hash of '<short>|<cohort>|<label>|development' ends its
    first eight hexadecimal digits in an even digit), results/benchmark/confirm/dev_clones/<id>.json, each clone by
    its key (cohort|label) as the snapshot's column 'clone' holds it, with the other clones not set aside beside.
The discovery data's clones are integers (-1 for none) and a cell's label is its clone's own number, as before; a
confirmation dataset's clones are keys ('' for none), never read as integers, and a cell's label is its clone's position
in the table's sorted development half. A cell of any other clone, or of none, gets -1 (its label removed, the cell
kept). A confirmation input with a clone the table does not hold, a set-aside cell in a development clone, or a table
of another dataset stops the run.
"""
import csv
import json
import os

import numpy as np

DISCOVERY = {'celltag': os.path.join('results', 'benchmark', 'stageb', 'include', 'inputs', 'celltag_dev_clones.json'),
             'larry': os.path.join('results', 'benchmark', 'stagec', 'splits', 'larry_clones_min2.json')}
CONFIRM = os.path.join('results', 'benchmark', 'confirm', 'dev_clones')


class DevClonesError(SystemExit):
    pass


def table_path(root, dataset):
    return os.path.join(root, DISCOVERY[dataset] if dataset in DISCOVERY else os.path.join(CONFIRM, f'{dataset}.json'))


def read_table(root, dataset):
    path = table_path(root, dataset)
    if not os.path.exists(path):
        raise DevClonesError(f'{dataset}: no development-clones table at {path} (benchmark/stageb/include/'
                             'prepare_dev_clones.py writes it)')
    with open(path) as fh:
        tab = json.load(fh)
    if dataset not in DISCOVERY and tab.get('dataset') != dataset:
        raise DevClonesError(f'{path}: the table of {tab.get("dataset")!r}, not of {dataset!r}')
    return tab


def columns(root, dataset, inputs, n):
    """(cells, their development clone's column, the number of development clones in the table): the column is the
    clone's position in the table's list (the discovery data: in the order the table gives; a confirmation dataset: in
    the sorted keys)."""
    tab = read_table(root, dataset)
    with open(os.path.join(inputs, 'obs.csv'), newline='') as fh:
        rows = list(csv.DictReader(fh))
    cells, cols = [], []
    if dataset in DISCOVERY:                    # integer clones, -1 for none
        col = {c: j for j, c in enumerate(tab['development'])}
        for r in rows:
            c = int(r['clone'])
            if c in col:
                cells.append(int(r['cell']))
                cols.append(col[c])
        return np.array(cells, int), np.array(cols, int), len(tab['development'])
    dev = sorted(tab['development'])
    col = {k: j for j, k in enumerate(dev)}
    known = set(dev) | set(tab['other'])
    for r in rows:
        k = r['clone']
        aside = str(r.get('set_aside', 'False')) in ('True', 'true')
        if k in col:
            if aside:
                raise DevClonesError(f'{inputs}: cell {r["cell"]} is set aside but its clone {k} is in the '
                                     'development half')
            cells.append(int(r['cell']))
            cols.append(col[k])
        elif k and not aside and k not in known:
            raise DevClonesError(f'{inputs}: the clone {k} is not in the development-clones table of {dataset} '
                                 f'({table_path(root, dataset)}): write the table from these inputs')
    if len(cells) and max(cells) >= n:
        raise DevClonesError(f'{inputs}: a cell numbered {max(cells)}, beyond the {n} cells')
    return np.array(cells, int), np.array(cols, int), len(dev)


def labels(root, dataset, inputs, n):
    """Each cell's development clone (-1 if none): the discovery data's clone number, a confirmation dataset's position
    in its sorted development half."""
    cells, cols, _ = columns(root, dataset, inputs, n)
    lab = np.full(n, -1)
    if dataset in DISCOVERY:
        dev = read_table(root, dataset)['development']
        lab[cells] = np.asarray(dev, int)[cols] if len(cols) else []
    else:
        lab[cells] = cols
    return lab
