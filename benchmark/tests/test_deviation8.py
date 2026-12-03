"""Deviation 8 (the coordinating session's ruling of 2026-11-28; notes/benchmark/DEVIATIONS.md): the response index's
abundance reference f p / (1 - (1 - f) p) is the reweighting of a probability, with a pole at p = 1 / (1 - f); a cell
whose share of the lineage read before the perturbation lies outside [-1e-6, 1 + 1e-6] has no reference, is left out of
that index as a cell not covered (section 5.4's rule for the response index, with its 50% share) and is counted beside.
Within the tolerance the share is used as it is. With planted rows:
- p = 2 at f = 0.5 leaves the cell out, and the index equals the index over the other cells;
- p = 1 + 1e-9 (and -1e-9) stays in, and the index is the frozen code's;
- with no cell outside the range the record is the frozen code's, bit for bit;
- a run with more than half its cells left out is reported (its index over the others) and enters no verdict: claim 3
  leaves the draw out as covering fewer than half of the scored cells it keeps, and a condition with fewer than half of
  its draws left has no value;
- the source: compare() is the one place in stage D's code where an index's reference is computed.
Usage  env/matrix/bin/python -I -W ignore benchmark/tests/test_deviation8.py
"""
import glob
import os
import re
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'benchmark', 'confirm'))
import score as SC  # noqa: E402

ENDS = ['E1', 'E2']
F = 0.5


def runs(a, b):
    n = len(a)
    return (dict(P=np.asarray(a, float), kept=np.ones(n, bool), run='x', verdict='finished'),
            dict(P=np.asarray(b, float), kept=np.ones(n, bool), run='x', verdict='finished'))


def base(n=8, seed=0):
    rng = np.random.default_rng(seed)
    p = rng.uniform(0.2, 0.8, n)
    a = np.column_stack([p, 1 - p])
    q = p * 0.7
    b = np.column_stack([q, 1 - q])
    return a, b


def frozen(A, B):
    """The frozen code's index: over every cell covered in both."""
    a, b = A['P'], B['P']
    ref = SC.S.abundance_reference(a[:, 0], F)
    return SC.S.response_index(a[:, 0], b[:, 0], ref)


def test_the_tolerance():
    p = np.array([-2e-6, -1e-6, 0.0, 0.5, 1.0, 1 + 1e-6, 1 + 2e-6, 2.0])
    assert SC.S.has_abundance_reference(p).tolist() == [False, True, True, True, True, True, False, False]
    assert SC.S.REFERENCE_TOLERANCE == 1e-6


def test_a_share_of_two_left_out():
    a, b = base()
    a2, b2 = a.copy(), b.copy()
    a2[0], b2[0] = [2.0, 0.0], [1.5, 0.0]                              # p = 2 at f = 0.5: the reference's pole
    A, B = runs(a2, b2)
    with np.errstate(divide='ignore', invalid='ignore'):
        rec = SC.compare(A, B, None, 'deplete', 'E1', F, ENDS)
    assert rec['cells_without_a_reference'] == 1 and rec['response_index_covered'] == 7 / 8
    A1, B1 = runs(a[1:], b[1:])                                        # the same index without that cell
    assert rec['response_index'] == SC.compare(A1, B1, None, 'deplete', 'E1', F, ENDS)['response_index']
    assert rec['covered_in_both'] == 1.0                               # the change and its coverage as before


def test_within_the_tolerance_kept():
    a, b = base()
    for p in (1 + 1e-9, -1e-9):
        a2 = a.copy()
        a2[0] = [p, 1 - p]
        A, B = runs(a2, b)
        rec = SC.compare(A, B, None, 'deplete', 'E1', F, ENDS)
        assert rec['cells_without_a_reference'] == 0 and rec['response_index_covered'] == 1.0
        assert rec['response_index'] == frozen(A, B)


def test_unchanged_without_a_cell_outside():
    a, b = base(12, 3)
    A, B = runs(a, b)
    rec = SC.compare(A, B, None, 'branch', 'E1', F, ENDS)
    assert rec['response_index'] == frozen(A, B) and rec['cells_without_a_reference'] == 0
    ref = SC.S.abundance_reference(a[:, 0], F)
    assert rec['mean_share_abundance_reference'] == float(ref.mean())


def test_more_than_half_left_out_enters_no_verdict():
    a, b = base()
    a2 = a.copy()
    a2[:5, 0] = 2.0                                                     # 5 of 8 cells without a reference
    A, B = runs(a2, b)
    with np.errstate(divide='ignore', invalid='ignore'):
        rec = SC.compare(A, B, None, 'deplete', 'E1', F, ENDS)
    assert rec['cells_without_a_reference'] == 5 and rec['response_index_covered'] == 3 / 8
    assert rec['response_index'] is not None and np.isfinite(rec['response_index'])     # reported
    # claim 3's rule (section 6.1): the draw covers fewer than half of the scored cells it keeps, so it is left out;
    # with one of three draws left the condition has no value
    ok = SC.compare(*runs(a, b), None, 'deplete', 'E1', F, ENDS)
    draws = [(rec['response_index'], rec['response_index_covered'], None),
             (rec['response_index'], rec['response_index_covered'], None),
             (ok['response_index'], ok['response_index_covered'], None)]
    value, kept, why = SC.draws_value(draws)
    assert value is None and kept[:2] == [None, None] and 'fewer than half' in why[0]
    draws[1] = draws[2]
    value, kept, why = SC.draws_value(draws)
    assert value == ok['response_index'] and list(why) == [0]


def test_the_one_place():
    files = (glob.glob(os.path.join(ROOT, 'benchmark', 'confirm', '*.py')) +
             glob.glob(os.path.join(ROOT, 'benchmark', 'staged', '*.py')) +
             [os.path.join(ROOT, 'benchmark', 'stagec', 'score_triplet.py')])
    calls = {os.path.basename(f): len(re.findall(r'(?<!has_)abundance_reference\(', open(f).read())) for f in files}
    assert {k: v for k, v in calls.items() if v} == {'score.py': 1}, calls
    src = open(os.path.join(ROOT, 'benchmark', 'confirm', 'score.py')).read()
    body = src[src.index('def compare('):src.index('def tools_in(')]
    assert 'S.has_abundance_reference(a[both, j])' in body and 'S.abundance_reference(a[use, j], f)' in body
    c3 = src[src.index('def claim3('):src.index('def depleted_ends(')]
    assert "rec.get('response_index_covered')" in c3 and "rec.get('covered_in_both')" not in c3


if __name__ == '__main__':
    for t in (test_the_tolerance, test_a_share_of_two_left_out, test_within_the_tolerance_kept,
              test_unchanged_without_a_cell_outside, test_more_than_half_left_out_enters_no_verdict, test_the_one_place):
        t()
        print('ok ', t.__name__, flush=True)
