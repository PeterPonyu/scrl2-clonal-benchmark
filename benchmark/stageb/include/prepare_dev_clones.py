"""The development halves that the references using clone labels are given (benchmark/stageb/include/dev_clones.py
reads them).

Stage B, include-tool check: the development half of CellTag's clones. The references (CoSpar, LineageOT) read clone
labels by design and use the development clones only (B0_SOFTWARE.md). CellTag has no development split of its own (the
registered settings were chosen on LARRY and used unchanged on CellTag), so the half is drawn by LARRY's rule
(notes/PREREGISTRATION.md, section 1.6): the clones are split at random, seed 0. CellTag's clones are integers (-1 for
none). The include tools never read this file or the clone column.

Stage D: a confirmation dataset's development half (notes/benchmark/PROTOCOL.md, section 2.6; LineageOT, section 3.3),
from its snapshot at L (results/benchmark/confirm/inputs/<id>_12000/): of the clones not set aside (obs.csv's column
set_aside), those that the confirmation scorer's own function keeps (benchmark/confirm/score.py, development_half: the
hash of '<short>|<cohort>|<label>|development' ends its first eight hexadecimal digits in an even digit), each by its
key (cohort|label) as the column 'clone' holds it ('' for no clone), never read as an integer; the other clones not set
aside are listed beside, so that a reader can tell a clone of the other half from one the table never saw.

Output: results/benchmark/stageb/include/inputs/celltag_dev_clones.json; results/benchmark/confirm/dev_clones/<id>.json
Usage  env/matrix/bin/python -I benchmark/stageb/include/prepare_dev_clones.py              CellTag's half (stage B)
       env/matrix/bin/python -I benchmark/stageb/include/prepare_dev_clones.py C1 C2 ...    the confirmation datasets'
"""
import csv
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..', '..'))
INP = os.path.join(ROOT, 'results', 'benchmark', 'gate1b', 'inputs', 'celltag', 'obs.csv')
OUT = os.path.join(ROOT, 'results', 'benchmark', 'stageb', 'include', 'inputs', 'celltag_dev_clones.json')
L = 12000


def main():
    with open(INP, newline='') as fh:
        rd = csv.DictReader(fh)
        clone = np.array([int(r['clone']) for r in rd])          # CellTag's clones: integers, -1 for none
    ids = np.unique(clone[clone >= 0])
    perm = np.random.default_rng(0).permutation(ids)
    dev = np.sort(perm[:len(ids) // 2])
    res = dict(rule='clones with a label split at random, seed 0 (numpy default_rng permutation); the first half is '
                    'the development half', clones=int(len(ids)), development_clones=int(len(dev)),
               cells_with_clone=int((clone >= 0).sum()), cells_in_development_clones=int(np.isin(clone, dev).sum()),
               development=[int(c) for c in dev])
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, 'w') as fh:
        json.dump(res, fh)
    print({k: v for k, v in res.items() if k != 'development'})


def confirm_table(dataset, inputs):
    """Section 2.6's development half of a confirmation dataset's inputs, by the scorer's development_half."""
    sys.path.insert(0, os.path.join(ROOT, 'benchmark', 'confirm'))
    import score as SC
    with open(os.path.join(inputs, 'manifest.json')) as fh:
        man = json.load(fh)
    with open(os.path.join(inputs, 'obs.csv'), newline='') as fh:
        rows = list(csv.DictReader(fh))

    def aside(r):
        return str(r.get('set_aside', 'False')) in ('True', 'true')
    keys = sorted({r['clone'] for r in rows if r['clone'] and not aside(r)})
    held = sorted({r['clone'] for r in rows if r['clone'] and aside(r)})
    both = set(keys) & set(held)
    if both:
        raise SystemExit(f'{inputs}: {len(both)} clones have cells both set aside and not (e.g. {sorted(both)[:3]})')
    dev = sorted(SC.development_half(man['short'], keys))
    inside = set(dev)
    return dict(dataset=dataset, short=man['short'], inputs=os.path.relpath(inputs, ROOT),
                rule="section 2.6: of the clones not set aside, those whose SHA-256 of '<short>|<cohort>|<label>|"
                     "development' ends its first eight hexadecimal digits in an even digit (benchmark/confirm/"
                     "score.py, development_half); each clone by its key (cohort|label)",
                cells=len(rows), clones_not_set_aside=len(keys), set_aside_clones=len(held),
                development_clones=len(dev), cells_in_development_clones=sum(r['clone'] in inside for r in rows),
                development=dev, other=sorted(set(keys) - inside))


def confirm(dataset, inputs=None, out=None):
    inputs = inputs or os.path.join(ROOT, 'results', 'benchmark', 'confirm', 'inputs', f'{dataset}_{L}')
    out = out or os.path.join(ROOT, 'results', 'benchmark', 'confirm', 'dev_clones', f'{dataset}.json')
    res = confirm_table(dataset, inputs)
    os.makedirs(os.path.dirname(out), exist_ok=True)
    with open(out, 'w') as fh:
        json.dump(res, fh, indent=1)
    print(dataset, {k: v for k, v in res.items() if k not in ('development', 'other', 'rule')})
    return res


if __name__ == '__main__':
    if sys.argv[1:]:
        for ds in sys.argv[1:]:
            confirm(ds)
    else:
        main()
