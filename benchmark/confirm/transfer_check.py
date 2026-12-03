"""Section 6.4's check on real depletions: the state-only transfer reference, trained on the clones of the snapshot and
applied to another input's cells in the snapshot's principal components, has a response of 0 by construction on a
depletion, "because the scored cells and their expression are unchanged; this is checked and reported". This checks
the premise, from the inputs alone (no run is read), for each depleted input (the end cluster's and the whole
branch's, section 6.3):
- every scored cell is kept in it (its full_cell);
- each scored cell's stored counts (X_hvg_stored.npz) over the genes both inputs store are the snapshot's, cell for
  cell (each input chooses its own variable genes, section 3.6, so the genes compared are the shared ones, by name),
  and every scored cell has at least one non-zero value among the compared genes, so that its scale is pinned cell by
  cell; and both inputs come from the same source file (the manifests' source).
The premise is the text's own: "the scored cells and their expression are unchanged" (finding F5 as the coordinating
session amended it, 2026-11-29). The transfer reference places a depleted input's cells in the snapshot's components,
so it reads those cells' rows of the source over the snapshot's genes; which genes the depleted input chose to store
is no part of the premise: the snapshot's genes it does not store are printed as a fact, the reference reading those
from the source's row of the same cell, which a depletion does not change. What is checked is the premise, from the
inputs; the transfer reference's response is not recomputed ('checked' in each record). 'premise': 'holds' (every
scored cell kept, the same source, every value stored in both inputs for the scored cells equal, every scored cell with
a non-zero compared value; 'response_0_by_construction' then true), 'not shown' (the first three hold and some scored
cell has no non-zero compared value, their number printed, or no gene is shared), 'fails' (a scored cell not kept,
another source, or a value that differs); 'why_not' says which. Where the expression is brought to one total (deviation 2's fifth case, the in vivo experiment: each input's
cells at the median total over its own cells, perturb.py's expression_target_total, the snapshot's at its own,
manifest storage.target_total), a depleted input's scored cells are the snapshot's scaled by the ratio of the two
totals: they are compared up to each input's total (within float32's rounding, relative 1e-6), the scale recorded, and
the premise holds for a reference that reads every input's cells at the snapshot's total.
Usage  env/matrix/bin/python -I -W ignore benchmark/confirm/transfer_check.py <snapshot> <perturbed root> <rows.npy>
"""
import json
import os
import sys

import numpy as np
import scipy.sparse as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)


def genes(folder):
    with open(os.path.join(folder, 'genes_hvg.txt')) as fh:
        return [g.rstrip('\n') for g in fh]


def full_cell(folder):
    import pandas as pd
    obs = pd.read_csv(os.path.join(folder, 'obs.csv'), keep_default_na=False)
    if 'full_cell' in obs:
        return obs['full_cell'].to_numpy().astype(int)
    f = os.path.join(folder, 'full_cell.npy')
    return np.load(f).astype(int) if os.path.exists(f) else np.arange(len(obs))


def source(folder):
    with open(os.path.join(folder, 'manifest.json')) as fh:
        m = json.load(fh)
    return m.get('source') or m.get('dataset')


REL = 1e-6                     # float32's rounding of values compared up to each input's total
NOT_STORED = ('the snapshot\'s genes the input does not store: the reference reads those from the source\'s row of the '
              'same cell, which a depletion does not change')
CHECKED = ('the premise of section 6.4, "the scored cells and their expression are unchanged" (every scored cell kept, '
           'the same source, every value stored in both inputs for the scored cells equal, each scored cell with a '
           'non-zero compared value), from the inputs; the transfer reference\'s response is not recomputed')


def target_total(folder):
    """The total every cell of an input was brought to, or None: a perturbed input's own (expression_target_total),
    else the snapshot's (its manifest's storage.target_total)."""
    with open(os.path.join(folder, 'manifest.json')) as fh:
        m = json.load(fh)
    if m.get('expression_target_total') is not None:
        return float(m['expression_target_total'])
    t = (m.get('storage') or {}).get('target_total')
    return None if t is None else float(t)


def check_input(snapshot, folder, rows):
    """One depleted input against the snapshot, at the scored rows (the full file's numbering)."""
    rows = np.asarray(rows, int)
    fs, fp = full_cell(snapshot), full_cell(folder)
    ps, pp = {c: i for i, c in enumerate(fs)}, {c: i for i, c in enumerate(fp)}
    missing = [int(r) for r in rows if r not in pp]
    rec = dict(input=os.path.basename(os.path.normpath(folder)), scored_cells=int(len(rows)),
               scored_cells_not_kept=len(missing), same_source=source(snapshot) == source(folder))
    gs, gp = genes(snapshot), genes(folder)
    shared = [g for g in gs if g in set(gp)]
    absent = len(gs) - len(shared)                     # the snapshot's genes not stored on the input: a fact
    rec['genes'] = dict(snapshot=len(gs), input=len(gp), compared=len(shared), shared=len(shared),
                        snapshot_genes_not_on_the_input=absent, note=NOT_STORED)
    rec['checked'] = CHECKED
    if not missing and shared:
        Xs = sp.load_npz(os.path.join(snapshot, 'X_hvg_stored.npz')).tocsr()
        Xp = sp.load_npz(os.path.join(folder, 'X_hvg_stored.npz')).tocsr()
        js, jp = [gs.index(g) for g in shared], [gp.index(g) for g in shared]
        a = Xs[[ps[int(r)] for r in rows]][:, js].astype(np.float64)
        b = Xp[[pp[int(r)] for r in rows]][:, jp].astype(np.float64)
        unpinned = int((a.getnnz(axis=1) == 0).sum())   # scored cells without a non-zero compared value
        ts, tp = target_total(snapshot), target_total(folder)
        rec['totals'] = dict(snapshot=ts, input=tp)
        if ts is not None and tp is not None:          # each input at its own total: compared up to it
            rec['scale'] = tp / ts
            d = abs(a / ts - b / tp)
            m = abs(a / ts)
            rel = d.multiply(m.power(-1)) if m.nnz else d
            raw = abs(a - b)
            rec['max_abs_difference'] = float(raw.max()) if raw.nnz else 0.0          # as stored
            rec['max_relative_difference_up_to_the_totals'] = float(abs(rel).max()) if rel.nnz else 0.0
            same = (d.nnz == 0 or (abs(a.sign() - b.sign()).nnz == 0 and
                                   rec['max_relative_difference_up_to_the_totals'] <= REL))
            rec['compared'] = 'up to each input\'s total'
        else:
            d = abs(a - b)
            rec['max_abs_difference'] = float(d.max()) if d.nnz else 0.0
            same = rec['max_abs_difference'] == 0.0
            rec['compared'] = 'as stored'
    else:
        rec['max_abs_difference'] = None
        same = None if not shared else False
        unpinned = None
    rec['scored_cells_without_a_non_zero_compared_value'] = unpinned
    fails = bool(missing) or not rec['same_source'] or (bool(shared) and not same)
    holds = bool(not fails and shared and not unpinned)
    rec['response_0_by_construction'] = holds
    rec['premise'] = 'holds' if holds else 'fails' if fails else 'not shown'
    if not holds:
        rec['why_not'] = ('scored cells not kept' if missing else 'another source' if not rec['same_source'] else
                          'the scored cells\' counts differ' if shared and not same else
                          'premise not shown: no gene shared' if not shared else
                          f'premise not shown: {unpinned} scored cells without a non-zero value among the '
                          f'{len(shared)} genes compared')
    return rec


def check(snapshot, perturbed_root, rows, tags=None):
    """Every depletion input (deplete_* and branch_*) under perturbed_root, or the tags given."""
    tags = tags or sorted(t for t in os.listdir(perturbed_root) if t.startswith(('deplete_', 'branch_'))
                          and os.path.exists(os.path.join(perturbed_root, t, 'obs.csv')))
    recs = [check_input(snapshot, os.path.join(perturbed_root, t), rows) for t in tags]
    return dict(inputs=recs, all_hold=bool(recs) and all(r['response_0_by_construction'] for r in recs),
                not_shown=[r['input'] for r in recs if r['premise'] == 'not shown'],
                fail=[r['input'] for r in recs if r['premise'] == 'fails'], checked=CHECKED)


if __name__ == '__main__':
    snap, root, rows = sys.argv[1], sys.argv[2], np.load(sys.argv[3])
    print(json.dumps(check(snap, root, rows), indent=1))
