"""The loader's check that no scored clone falls below the minimum when only the fates are counted (section 2.5: a later
cell in an end state that is not a fate counts neither towards a clone's composition nor towards the minimum;
benchmark/confirm/inputs.py, scored_below_over_fates, which build() turns into a SnapshotError), on toy metadata.

Usage  env/matrix/bin/python -I benchmark/tests/test_confirm_fates.py
       env/matrix/bin/python -I -m pytest -q benchmark/tests/test_confirm_fates.py
"""
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'benchmark', 'confirm'))
import inputs as I  # noqa: E402


def toy():
    """Clone a: later cells E1, E1. Clone b: E1, E2. Clone c: E2, E2, E2. Each has one early progenitor cell."""
    label = ['P', 'E1', 'E1', 'P', 'E1', 'E2', 'P', 'E2', 'E2', 'E2']
    day = [0, 1, 1, 0, 1, 1, 0, 1, 1, 1]
    clone = ['a', 'a', 'a', 'b', 'b', 'b', 'c', 'c', 'c', 'c']
    es = {'E1', 'E2'}
    return dict(short='toy', tier='1', cells=len(label), day=np.array(day, float), label=np.array(label),
                clone=np.array(clone, dtype=object), cohort=np.array([''] * len(label), dtype=object),
                early_days=[0], later_days=[1], start_states=['P'], end_states=['E1', 'E2'],
                end_of=lambda lab: np.array([x if x in es else '' for x in lab], dtype=object), order='toy')


def test_scored_below_over_fates():
    m = toy()
    scored = np.array([True, False, False, True, False, False, False, False, False, False])    # clones a and b
    # E2 is a fate: every scored clone keeps its 2 later cells
    over, short = I.scored_below_over_fates(m, scored, ['E1', 'E2'])
    assert over == {'|a', '|b', '|c'} and short == []
    # E2 is not a fate: clone b keeps 1 later cell in the fates, below the minimum; c is not scored
    over, short = I.scored_below_over_fates(m, scored, ['E1'])
    assert over == {'|a'} and short == ['|b'], (over, short)
    # no scored cell: nothing to stop on
    assert I.scored_below_over_fates(m, np.zeros(10, bool), ['E1'])[1] == []
    assert issubclass(I.SnapshotError, RuntimeError)


if __name__ == '__main__':
    test_scored_below_over_fates()
    print('ok  a scored clone below the minimum over the fates is found, and the loader stops on it')
