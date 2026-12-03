"""The culture's registered split of clones, extended to the clones that the primary minimum of later end-state cells
(2, plan section 21) adds to the scored set, by the same rule and seed, before any use.

The registered split (results/matrix/splits/larry_clones.json, read and never changed) divides the 535 clone labels
with a scored cell at 5 or more later end-state cells: sorted unique labels, numpy default_rng(0).permutation, the
first half (floor of n/2) for development, the rest held out (analysis/matrix/common.py, clone_split). Here the
registered assignment of those 535 labels is kept as it is, and the labels that a scored cell adds at 2 or more later
end-state cells are divided by the same rule applied to them alone. Labels are the culture's clone labels as stored
(the registered unit); a label that the cohort rule splits into two clones keeps one assignment for both.
Writes results/benchmark/stagec/splits/larry_clones_min2.json.
Usage  env/matrix/bin/python -I benchmark/stagec/extend_split.py
"""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'benchmark'))
import truth as T  # noqa: E402

REGISTERED = os.path.join(ROOT, 'results', 'matrix', 'splits', 'larry_clones.json')
OUT = os.path.join(ROOT, 'results', 'benchmark', 'stagec', 'splits', 'larry_clones_min2.json')


def main():
    with open(REGISTERED) as fh:
        reg = json.load(fh)
    dev0, held0 = set(reg['development']), set(reg['heldout'])
    t = T.load('larry', min_later=2)
    raw = T.read_obs('larry')['clone'][t['rows']]
    labels = np.unique(raw)
    # The registered split was drawn without the cohort rule; a few of its labels keep no scored cell once clones are
    # taken within a cohort. They keep their assignment and are counted here; they are not used.
    unused = sorted((dev0 | held0) - set(labels.tolist()))
    added = np.array(sorted(set(labels.tolist()) - dev0 - held0))
    p = np.random.default_rng(0).permutation(added)
    dev_a, held_a = np.sort(p[:len(p) // 2]), np.sort(p[len(p) // 2:])
    out = dict(rule='the registered split (results/matrix/splits/larry_clones.json) kept for its 535 labels; the labels '
                    'added at 2 or more later end-state cells divided by the same rule applied to them alone: sorted '
                    'unique labels, numpy default_rng(0).permutation, the first half (floor of n/2) for development',
               development=sorted(dev0 | set(dev_a.tolist())), heldout=sorted(held0 | set(held_a.tolist())),
               registered=dict(development=len(dev0), heldout=len(held0)),
               added=dict(labels=int(len(added)), development=int(len(dev_a)), heldout=int(len(held_a))),
               scored=dict(cells=int(len(t['rows'])), clones_within_a_cohort=int(t['scored_clones']),
                           labels=int(len(labels))),
               registered_labels_without_a_scored_cell_within_a_cohort=unused)
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, 'w') as fh:
        json.dump(out, fh, indent=1)
    print(json.dumps({k: v for k, v in out.items() if k not in ('development', 'heldout')}, indent=1))


if __name__ == '__main__':
    main()
