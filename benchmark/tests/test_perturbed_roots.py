"""The root beside each response and stability value (the coordinating session's point 3a, 2026-11-28): section 3.6
finds the root again on every perturbed input, so it can be another cell than the base's; the confirmation scorer's
perturbed records (benchmark/confirm/score.py, Dataset.perturbed) carry root_is_base: whether the input's root is the
root of the input its run is set against (the snapshot on the principal components, the run on all cells in an
embedding), None where either marks no root. Planted inputs.
Usage  env/matrix/bin/python -I -W ignore benchmark/tests/test_perturbed_roots.py
"""
import os
import sys
import tempfile

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(ROOT, 'benchmark', 'confirm'))
import test_confirm_score as TC  # noqa: E402
import score as SC  # noqa: E402


def write_input(folder, n, root, ends_count, keep=None):
    os.makedirs(folder, exist_ok=True)
    end = sum(([e] * c for e, c in ends_count.items()), [])
    full = np.arange(n + len(end)) if keep is None else np.asarray(keep)
    is_root = full == root
    e = np.array([''] * n + end, dtype=object)[full]
    pd.DataFrame(dict(cell=np.arange(len(full)), full_cell=full, end=e, is_root=is_root)).to_csv(
        os.path.join(folder, 'obs.csv'), index=False)


def test_root_beside_the_perturbed_records():
    ends, n = ['E1', 'E2', 'E3'], 30
    ec = {'E1': 10, 'E2': 6, 'E3': 4}
    with tempfile.TemporaryDirectory() as tmp:
        snap, pert, runs = (os.path.join(tmp, x) for x in ('snap', 'pert', 'runs'))
        write_input(snap, n, 3, ec)
        write_input(os.path.join(pert, 'keep_0.9_0@pca'), n, 3, ec, keep=[x for x in range(n + 20) if x != 7])
        write_input(os.path.join(pert, 'keep_0.9_1@pca'), n, 5, ec, keep=[x for x in range(n + 20) if x != 3])
        P = np.tile([0.5, 0.3, 0.2], (n + 20, 1))
        TC.write_run(os.path.join(runs, 'snapshot_defaults'), 'tool', 'finished', P, fates=ends)
        for tag, drop in (('keep_0.9_0@pca', 7), ('keep_0.9_1@pca', 3)):
            TC.write_run(os.path.join(runs, tag), 'tool', 'finished', np.delete(P, drop, 0), fates=ends)
        D = SC.Dataset(snap, os.path.join(runs, 'snapshot_defaults'), pert, runs, np.arange(n), np.arange(n), ends)
        assert D.perturbed('keep_0.9_0@pca', 'tool')['root_is_base'] is True       # the base's root kept and found
        assert D.perturbed('keep_0.9_1@pca', 'tool')['root_is_base'] is False      # the base's root dropped: moved
        assert SC.root_cell(snap) == 3 and SC.root_cell(os.path.join(pert, 'keep_0.9_1@pca')) == 5
        os.remove(os.path.join(pert, 'keep_0.9_0@pca', 'obs.csv'))                  # no root marked: unknown
        write_input(os.path.join(pert, 'keep_0.9_0@pca'), n, -1, ec, keep=[x for x in range(n + 20) if x != 7])
        assert D.perturbed('keep_0.9_0@pca', 'tool')['root_is_base'] is None




def test_near_singular_note():
    """One rule for the note (the coordinating session, 2026-11-28): a run whose log holds Palantir's message on falling
    back to the dense inverse and whose shares as stored hold a row summing above 1.05 or a value above 1.05 carries the
    note, with its own counts; the dense inverse without such a value, or such a value without the message, none. The
    perturbed records of an as-returned tool carry it beside the run compared."""
    ends, n = ['E1', 'E2', 'E3'], 30
    msg = 'UserWarning: ' + SC.DENSE_FALLBACK + '\n'
    with tempfile.TemporaryDirectory() as tmp:
        P = np.tile([0.5, 0.3, 0.2], (n, 1))
        hot = P.copy()
        hot[4] = [0.9, 0.5, 0.2]                                          # a row summing to 1.6, no value above
        partial = np.full((n, 3), np.nan)
        partial[:, 0] = 0.4
        partial[2, 0] = 2.9                                               # no complete row, a value of 2.9
        for name, X, log in (('a', hot, msg), ('b', P, msg), ('c', hot, 'nothing\n'), ('d', partial, msg)):
            TC.write_run(tmp, name, 'finished', X, fates=ends, log=log)
        note = SC.near_singular_note(tmp, 'a', ends, n)
        assert note and '1 rows summing above 1.05 (the largest 1.6)' in note and '0 values above' in note, note
        assert SC.near_singular_note(tmp, 'b', ends, n) is None              # the dense inverse, no value above 1.05
        assert SC.near_singular_note(tmp, 'c', ends, n) is None              # no message
        note = SC.near_singular_note(tmp, 'd', ends, n)
        assert note and '0 rows summing' in note and '1 values above 1.05 (the largest 2.9)' in note, note
    # beside a perturbed record of an as-returned tool
    ec = {'E1': 10, 'E2': 6, 'E3': 4}
    with tempfile.TemporaryDirectory() as tmp:
        snap, pert, runs = (os.path.join(tmp, x) for x in ('snap', 'pert', 'runs'))
        write_input(snap, n, 3, ec)
        write_input(os.path.join(pert, 'keep_0.9_0@pca'), n, 3, ec, keep=[x for x in range(n + 20) if x != 7])
        Q = np.tile([0.5, 0.3, 0.2], (n + 20, 1))
        TC.write_run(os.path.join(runs, 'defaults'), 'palantir', 'finished', Q, fates=ends)
        R = np.delete(Q, 7, 0)
        R[0] = [1.3, 0.2, 0.2]
        TC.write_run(os.path.join(runs, 'keep_0.9_0@pca'), 'palantir', 'finished', R, fates=ends, log=msg)
        D = SC.Dataset(snap, os.path.join(runs, 'defaults'), pert, runs, np.arange(n), np.arange(n), ends)
        rec = D.perturbed('keep_0.9_0@pca', 'palantir')
        assert list(rec['near_singular_notes']) == ['perturbed'] and 'the largest 1.7' in rec['near_singular_notes'][
            'perturbed'], rec.get('near_singular_notes')
    src = open(os.path.join(ROOT, 'benchmark', 'confirm', 'score.py')).read()
    assert 'TABLE_NOTES' not in src and "res[nm]['table_note'] = note" in src


if __name__ == '__main__':
    for t in (test_root_beside_the_perturbed_records, test_near_singular_note):
        t()
        print('ok ', t.__name__, flush=True)
