"""Section 6.3's comparison before the mixing ratio's runs (benchmark/confirm/mixing.py):
- on the culture, the code gives stage C's result exactly (results/benchmark/stagec/mixing_check.json, the figure
  section 6.3 cites: -0.013, 95% interval -0.028 to 0.002), and section 6.3's rule reads it as adding nothing (the upper
  end below 0.02);
- the rule both ways on synthetic data: where the starting population carries fate beyond cell state, the reference
  restricted to it (B) beats the reference trained on clones (A) and the interval's upper end reaches 0.02; where it
  carries none, the upper end stays below 0.02;
- the reading itself on intervals given by hand: the upper end against 0.02 (not 0.05, not the lower end);
- where every scored cell is of one starting population, the comparison is recorded as not informative, never as the
  population adding nothing (deviation 6, correction C12);
- the stratified reference is cross-fitted by the same folds of clones as truth.clone_reference, and never uses a
  cell of another population or of its own clone;
- the comparison on the in vivo experiment is refused before the coordinating session's word on the scorer.
Usage  env/matrix/bin/python -I -W ignore benchmark/tests/test_confirm_mixing.py
"""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'benchmark', 'confirm'))
import mixing as MX  # noqa: E402


def test_culture():
    out = MX.culture()
    want = json.load(open(os.path.join(ROOT, 'results', 'benchmark', 'stagec', 'mixing_check.json')))
    for k in ('scored_cells', 'clones', 'skill_state', 'skill_state_and_population', 'difference'):
        assert out[k] == want[k], (k, out[k], want[k])
    assert out['cells_by_population'] == want['cells_by_population']
    # within float rounding: the percentile interval takes the level as (1 - 0.95) / 2 = 0.025000000000000022, stage C
    # wrote 0.025 (a difference at the 18th digit)
    assert max(abs(a - b) for a, b in zip(out['difference_ci95'], want['difference_ci95'])) <= 1e-12, \
        (out['difference_ci95'], want['difference_ci95'])
    assert round(out['difference'], 3) == -0.013 and [round(x, 3) for x in out['difference_ci95']] == [-0.028, 0.002]
    assert out['population_adds_nothing'] is True                 # the upper end, 0.002, below 0.02


def toy(carries, seed=1, n_clones=1500):
    """Clones in two populations; a clone's composition depends on its state (X's first coordinate) and, where
    `carries`, also on its population, which its state does not show."""
    rng = np.random.default_rng(seed)
    rows, counts, clone, group, X = [], [], [], [], []
    for k in range(n_clones):
        pop = 'P' if k % 2 else 'Q'
        x = rng.normal(size=4)
        p1 = 1 / (1 + np.exp(-1.5 * x[0])) * 0.6 + (0.35 if carries and pop == 'P' else 0.0)
        p1 = min(p1, 0.97)
        c = rng.multinomial(int(rng.integers(15, 40)), [p1, 1 - p1]).astype(float)
        for _ in range(int(rng.integers(1, 3))):
            rows.append(len(rows))
            counts.append(c)
            clone.append(k)
            group.append(pop)
            X.append(x + rng.normal(scale=0.05, size=4))
    counts = np.array(counts)
    t = dict(rows=np.array(rows), counts=counts, clone_of_row=np.array(clone), strata_counts={'d|s': counts},
             n=counts.sum(1))
    return t, np.array(X), np.array(group), counts.sum(0) / counts.sum()


def test_rule_both_ways():
    t, X, g, floor = toy(carries=True)
    out = MX.comparison(t, X, g, floor)
    assert out['difference'] > 0.02 and out['difference_ci95'][1] >= 0.02 and not out['population_adds_nothing'], out
    t, X, g, floor = toy(carries=False)
    out = MX.comparison(t, X, g, floor)
    assert out['difference_ci95'][1] < 0.02 and out['population_adds_nothing'], out


def test_one_population():
    """Deviation 6, correction C12: where every scored cell is of one starting population, reference B is reference A
    by construction, the interval is [0, 0], and the record does not read it as the population adding nothing."""
    t, X, g, floor = toy(carries=True)
    one = np.where(np.asarray(g) != '', 'Lin-Kit+Sca1hi', '')          # every scored row of one population
    out = MX.comparison(t, X, one, floor)
    assert out['difference'] == 0.0 and out['difference_ci95'] == [0.0, 0.0], out
    assert out['informative'] is False and out['population_adds_nothing'] == MX.NOT_INFORMATIVE, out
    assert out['population_adds_nothing'] is not True
    out = MX.comparison(t, X, g, floor)                                   # two populations: the rule reads it
    assert out['informative'] is True and isinstance(out['population_adds_nothing'], bool), out


def test_reading():
    """Section 6.3's reading of the interval: the population adds nothing only where the interval's upper end is below
    0.02 (not 0.05, and not its lower end: the coordinating session's planted faults), an undefined interval never;
    intervals given by hand in place of the bootstrap's."""
    t, X, g, floor = toy(carries=False, n_clones=200)
    real = MX.S.percentile_interval
    try:
        for ci, want in (((-0.01, 0.03), False), ((0.01, 0.03), False), ((0.021, 0.04), False), ((-0.01, 0.019), True),
                         ((0.005, 0.0199), True), ((float('nan'), float('nan')), False)):
            MX.S.percentile_interval = lambda d, level, void, ci=ci: ci
            out = MX.comparison(t, X, g, floor, reps=50)
            assert out['population_adds_nothing'] is want, (ci, out['population_adds_nothing'])
            assert np.allclose(out['difference_ci95'], ci, equal_nan=True) and '0.02' in out['rule'], out
    finally:
        MX.S.percentile_interval = real


def test_stratified_reference():
    rng = np.random.default_rng(3)
    n = 120
    clone = np.repeat(np.arange(40), 3)
    group = np.where(clone % 2, 'P', 'Q')
    X = rng.normal(size=(n, 3))
    y = np.column_stack([np.where(group == 'P', 1.0, 0.0), np.where(group == 'P', 0.0, 1.0)])
    B = MX.stratified_reference(X, y, clone, group)
    assert np.array_equal(B, y)                    # neighbours only of the same population: its composition exactly
    # cross-fitting: with a clone's composition its own (each clone a value), no prediction equals its own clone's
    yc = np.column_stack([clone / 40.0, 1 - clone / 40.0])
    A = MX.T.clone_reference(X, yc, clone)
    B = MX.stratified_reference(X, yc, clone, np.full(n, 'P'))
    assert np.allclose(A, B)                       # one population: B is A (the same folds, the same neighbours)


def test_c1_refused():
    try:
        MX.invivo()
    except MX.SC.ScorerError as e:
        assert 'waits for the coordinating session' in str(e)
    else:
        raise AssertionError("the comparison on C1 ran before the coordinating session's word")


if __name__ == '__main__':
    for t in (test_culture, test_rule_both_ways, test_one_population, test_reading, test_stratified_reference,
              test_c1_refused):
        t()
        print('ok ', t.__name__, flush=True)
