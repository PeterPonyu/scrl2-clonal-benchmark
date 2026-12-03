"""Known answers for benchmark/confirm/snapshot.py, the rules that build a confirmation snapshot: clones split by cohort,
the minimum of later end-state cells over the fates only, the set-aside hash and its 50-clone condition, the 30-cell fate
rule, and the limit's draw, which must be prepare.py's draw exactly (checked on the culture's 15,000-cell snapshot,
where its inputs exist).

Usage  env/matrix/bin/python -I -m pytest -q benchmark/tests/test_snapshot.py
"""
import csv
import hashlib
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'benchmark', 'confirm'))
sys.path.insert(0, os.path.join(ROOT, 'benchmark', 'stageb', 'data'))
import snapshot as SN  # noqa: E402


def toy(groups=None):
    """Two cohorts; clone 'x' in both (a collision), clone 'y' in cohort a only."""
    label = np.array(['P', 'E1', 'E1', 'P', 'E2', 'E2', 'E2', 'P', 'E1'])
    day = np.array([0, 1, 1, 0, 1, 1, 1, 0, 1], float)
    clone = np.array(['x', 'x', 'x', 'y', 'y', 'y', 'x', 'x', ''], dtype=object)
    cohort = np.array(['a', 'a', 'b', 'a', 'a', 'a', 'b', 'b', 'b'], dtype=object)
    es = {'E1', 'E2'}
    return dict(short='toy', tier='1', cells=len(label), day=day, label=label, clone=clone, cohort=cohort,
                early_days=[0], later_days=[1], start_states=['P'], end_states=['E1', 'E2'],
                end_of=lambda lab: np.array([x if x in es else '' for x in lab], dtype=object), order='toy')


def test_clones_split_by_cohort():
    m = toy()
    # a|x: one early cell, one later cell (E1); b|x: one early, two later (E1, E2); a|y: one early, two later (E2)
    assert SN.analysed_clones(m, 2) == {'b|x', 'a|y'}
    assert SN.analysed_clones(m, 1) == {'a|x', 'b|x', 'a|y'}
    # over the fate E1 only: b|x keeps one later cell, a|y none
    assert SN.analysed_clones(m, 1, fates=['E1']) == {'a|x', 'b|x'}


def test_set_aside_hash_and_condition():
    m = dict(short='invivo')
    clones = {f'A|{i}' for i in range(400)}
    held = SN.set_aside(m, clones)
    expect = {k for k in clones if int(hashlib.sha256(f"invivo|{k.split('|')[0]}|{k.split('|')[1]}".encode())
                                       .hexdigest()[:8], 16) % 4 == 0}
    assert held == expect and 70 < len(held) < 130            # about a quarter
    few = set(list(clones)[:60])
    held_few = SN.set_aside(m, few)
    assert held_few == set() or len(few) - len(held_few) >= 50  # never below 50 analysed clones after it


def test_fate_rule():
    m = toy()
    keep = np.ones(m['cells'], bool)
    f, counts = SN.fates(m, keep)
    assert counts == {'E1': 3, 'E2': 3} and f == []            # 3 < 30 cells
    assert SN.MIN_FATE_CELLS == 30


def test_limit_draw_is_prepares():
    inp = os.path.join(ROOT, 'results', 'benchmark', 'stageb', 'perturbed', 'larry', 'limit_15000_0@pca', 'obs.csv')
    if not os.path.exists(inp):
        return                                                  # the culture's limited inputs are rebuilt by prepare.py
    import prepare as PR
    import pandas as pd
    full = pd.read_csv(os.path.join(ROOT, 'results', 'benchmark', 'stageb', 'inputs', 'larry', 'obs.csv'),
                       keep_default_na=False)
    scored = np.zeros(len(full), bool)
    scored[PR.scored_cells('larry')] = True
    keep = SN.limit_keep(scored, 15000)
    with open(inp, newline='') as fh:
        kept = sorted(int(r['full_cell']) for r in csv.DictReader(fh))
    assert kept == sorted(np.flatnonzero(keep).tolist())


def test_scored_cap_per_clone():
    m = toy()
    m['clone'] = np.array(['x'] * 5 + ['y'] * 4, dtype=object)
    m['cohort'] = np.array(['a'] * 9, dtype=object)
    scored = np.ones(9, bool)
    out, cap = SN.cap_scored_per_clone(m, scored, L=8)          # at most 4 scored cells: 2 per clone
    assert cap == 2 and out.sum() == 4 and out[:5].sum() == 2 and out[5:].sum() == 2
    same, none = SN.cap_scored_per_clone(m, scored, L=20)      # 9 <= 10: nothing capped
    assert none is None and same.sum() == 9


def test_set_aside_once_per_dataset():
    """The set-aside is decided at the primary minimum and holds at 5 later cells too, even where fewer than 50 clones
    would then remain (the sensitivity analysis never scores a clone held for the later test)."""
    label, day, clone, cohort = [], [], [], []
    for i in range(80):                                   # 80 clones: one early cell; 2 later cells, or 6 for 30 of them
        late = 6 if i < 30 else 2
        label += ['P'] + ['E1'] * late
        day += [0] + [1] * late
        clone += [f'c{i}'] * (1 + late)
        cohort += [''] * (1 + late)
    es = {'E1'}
    m = dict(short='toy', tier='1', cells=len(label), day=np.array(day, float), label=np.array(label),
             clone=np.array(clone, dtype=object), cohort=np.array(cohort, dtype=object), early_days=[0],
             later_days=[1], start_states=['P'], end_states=['E1'],
             end_of=lambda lab: np.array([x if x in es else '' for x in lab], dtype=object), order='toy')
    held = SN.dataset_set_aside(m)
    at2, at5 = SN.analysed_clones(m, 2), SN.analysed_clones(m, 5)
    assert len(at2) == 80 and len(at5) == 30 and len(at2 - held) >= 50 and held
    assert SN.set_aside(m, at5) == set()                  # decided at 5 alone, it would be dropped (30 < 50)
    assert (at5 & held) and len(at5 - held) < len(at5)    # decided once, it holds at 5: the same clones out
    scored5, _, held5 = SN.scored_mask(m, 5)
    assert held5 == held and not np.isin(SN.clone_key(m)[scored5], list(held)).any()


def medium_toy(medium, extra_short=False):
    """One medium of the cytokine experiment in small: day-2 cells (P) of clones 2640, 777 and 5, later cells in fates
    E1, E2 and the end state X (not a fate). 2640 has one later cell in E1 and one in X: two over every end state, one
    over the fates. With extra_short, 777 is so too; else 777 and 5 keep two later cells in fates."""
    label, day, clone = [], [], []
    def add(c, labs):
        for x in labs:
            label.append(x)
            day.append(2.0 if x == 'P' else 4.0)
            clone.append(c)
    add('2640', ['P', 'E1', 'X'])
    add('777', ['P', 'E1', 'X'] if extra_short else ['P', 'E1', 'E2'])
    add('5', ['P', 'E2', 'E2'])
    es = {'E1', 'E2', 'X'}
    return dict(short='cytokine', tier='1', cells=len(label), day=np.array(day), label=np.array(label),
                clone=np.array(clone, dtype=object), cohort=np.full(len(label), '', dtype=object), early_days=[2],
                later_days=[4, 6], start_states=['P'], end_states=['E1', 'E2', 'X'],
                end_of=lambda lab: np.array([x if x in es else '' for x in lab], dtype=object), order='toy',
                medium=medium)


def test_unscore_below_over_fates():
    """Section 2.5 with the ruling of 2026-11-27: in the Epo and SCF media exactly the named clones that fall below the
    minimum once only the fates count are left unscored (their cells kept); any other clone, a named clone that does not
    fall below, or such a clone in any other snapshot, stops the loader."""
    assert SN.UNSCORED_OVER_FATES == {('cytokine', 'Epo'): ('|2640',), ('cytokine', 'SCF'): ('|1269', '|997')}
    fates = ['E1', 'E2']
    m = medium_toy('Epo')
    scored, _, _ = SN.scored_mask(m, 2, held=set())
    assert set(SN.clone_key(m)[scored]) == {'|2640', '|777', '|5'}
    assert SN.below_over_fates(m, scored, fates) == ['|2640']
    out, unscored = SN.unscore_below_over_fates(m, scored, fates)
    assert unscored == ['|2640'] and set(SN.clone_key(m)[out]) == {'|777', '|5'}
    assert np.array_equal(out, scored & (SN.clone_key(m) != '|2640'))
    for bad in (medium_toy('G-csf'), medium_toy('Epo', extra_short=True), dict(medium_toy('Epo'), short='other')):
        sc, _, _ = SN.scored_mask(bad, 2, held=set())
        try:
            SN.unscore_below_over_fates(bad, sc, fates)
        except SN.BelowOverFates:
            continue
        raise AssertionError(f"the allowance let through {SN.below_over_fates(bad, sc, fates)} in {bad['medium']}")
    try:                                                 # the named clone does not fall below: stops too
        SN.unscore_below_over_fates(m, scored, ['E1', 'E2', 'X'])
    except SN.BelowOverFates:
        pass
    else:
        raise AssertionError('a named clone that does not fall below passed')
    s2 = SN.scored_mask(medium_toy('SCF'), 2, held=set())[0]
    try:                                                 # SCF names other clones: 2640 falling below stops it
        SN.unscore_below_over_fates(medium_toy('SCF'), s2, fates)
    except SN.BelowOverFates:
        pass
    else:
        raise AssertionError("SCF's allowance let 2640 through")


if __name__ == '__main__':
    for t in (test_clones_split_by_cohort, test_set_aside_hash_and_condition, test_fate_rule, test_limit_draw_is_prepares,
              test_scored_cap_per_clone, test_set_aside_once_per_dataset, test_unscore_below_over_fates):
        t()
        print('ok ', t.__name__)
