"""Piece 17 (benchmark/confirm/sampling.py): section 5.2's sampling check on B1 and the divergence of sister cells on
C3, under ruling R13 as fixed (2026-11-29). Toy readings built with meta.py's own _plain; no dataset, no run."""
import json
import os
import re
import sys

import numpy as np
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'benchmark', 'confirm'))
sys.path.insert(0, os.path.join(ROOT, 'benchmark', 'checks'))
import score as SC  # noqa: E402
import meta as META  # noqa: E402
import snapshot as SNAP  # noqa: E402
import sampling as SP  # noqa: E402

KIT = {'1773': ['1773_Kit1', '1773_Kit2'], '84': ['Kit_84_1', 'Kit_84_2'],
       '1992': ['1992_Kit1', '1992_Kit2', '1992_Kit3', '1992_Kit4', '1992_Kit5']}         # B1's five, as on disk (A4)
HSC = {'1773': '1773_HSC1', '84': 'HSC_84_1', '1992': '1992_HSC1'}


def b1_toy(n_clones=150, seed=0, skew=False, cross=False):
    """B1's layout: per mouse an HSC library and Kit libraries; each clone one HSC (its early cell) and end-state cells
    over its mouse's Kit libraries in turn (random within the clone, or by library where skew). cross: each clone's
    end-state cells half in its mouse's Kit1 and half in its HSC library (two groups, one library each)."""
    rng = np.random.default_rng(seed)
    label, clone, cohort, lib = [], [], [], []
    for k in range(n_clones):
        mouse = ('1773', '84', '1992')[k % 3]
        lab = f'bc{k}'
        label.append('HSC'), clone.append(lab), cohort.append(mouse), lib.append(HSC[mouse])
        p = rng.dirichlet([1.0, 1.0])
        for i in range(int(rng.integers(6, 14))):
            if cross:
                where = KIT[mouse][0] if i % 2 == 0 else HSC[mouse]
            else:
                where = KIT[mouse][i % len(KIT[mouse])]
            e = ('Mk' if where.endswith('1') else 'Ery') if skew else str(rng.choice(['Mk', 'Ery'], p=p))
            label.append(e), clone.append(lab), cohort.append(mouse), lib.append(where)
    return META._plain('rodtoy', '1b', np.zeros(len(label)), np.array(label), np.array(clone, dtype=object),
                       np.array(cohort, dtype=object), None, None, ['HSC'], ['Mk', 'Ery'], 'test',
                       stratum=np.array(lib), stratum_column='library')


def c3_toy(n_clones=120, seed=1):
    """C3's layout: day 2.5 progenitors (d2_5), day 5 end-state cells in the cultures d5r1 and d5r2, and day 5 cells in
    a third sample that is no culture of the check (d5x)."""
    rng = np.random.default_rng(seed)
    day, label, clone, samp = [], [], [], []
    for k in range(n_clones):
        lab = f'c{k}'
        day.append(2.5), label.append('MPP'), clone.append(lab), samp.append('d2_5')
        p = rng.dirichlet([1.0, 1.0])
        for i in range(int(rng.integers(6, 12))):
            where = ('d5r1', 'd5r2', 'd5x')[i % 3]
            day.append(5.0), label.append(str(rng.choice(['Mono', 'Neutro'], p=p))), clone.append(lab), samp.append(where)
    return META._plain('ctmtoy', '1', np.array(day), np.array(label), np.array(clone, dtype=object),
                       np.full(len(label), '', dtype=object), [2.5], [5.0], ['MPP'], ['Mono', 'Neutro'], 'test',
                       stratum=np.array(samp), stratum_column='sample')


def test_the_groups_are_read_from_the_library_names():
    assert SP.group_of('1773_Kit2') == ('1773', 'Kit', 2) and SP.group_of('HSC_84_1') == ('84', 'HSC', 1)
    assert SP.group_of('1992_HSC3') == ('1992', 'HSC', 3) and SP.group_of('Kit_85_2') == ('85', 'Kit', 2)
    for bad in ('1773_kit1', 'Kit1_1773', '1773_LSK1', 'HSC_84'):
        with pytest.raises(ValueError, match='neither form'):
            SP.group_of(bad)


def test_b1_random_libraries_give_a_ratio_near_one_and_skewed_ones_above():
    r = SP.b1(b1_toy(), np.random.default_rng(0))
    a = r['all']
    assert a['instances'] > 50 and a['R_ci95'][0] < 1.0 < a['R_ci95'][1] and abs(a['R'] - 1) < 0.35   # random splits
    s = SP.b1(b1_toy(skew=True), np.random.default_rng(0))['all']
    assert s['R'] > 3 and s['p_permutation'] < 0.01


def test_b1_never_pairs_libraries_across_groups():
    """A clone whose cells sit in one library of each of two groups (its mouse's Kit and HSC) forms no instance."""
    r = SP.b1(b1_toy(cross=True), np.random.default_rng(0))
    assert r['all'] == dict(instances=0)
    assert all(g['check'] == dict(instances=0) for g in r['groups'].values())


def test_b1_counts_each_groups_libraries_as_the_metadata_has_them():
    r = SP.b1(b1_toy(), np.random.default_rng(0))
    g = r['groups']
    assert list(g) == ['84 HSC', '84 Kit', '1773 HSC', '1773 Kit', '1992 HSC', '1992 Kit']
    assert g['1992 Kit']['libraries'] == 5 and g['1992 Kit']['names'] == [f'1992_Kit{k}' for k in range(1, 6)]
    assert all('note' not in v for v in g.values())                 # A4: no note on any group
    assert g['84 Kit']['check']['instances'] > 0 and g['84 HSC']['check'] == dict(instances=0)


def test_the_clones_set_aside_enter_no_instance():
    m = b1_toy()
    held = SNAP.dataset_set_aside(m)
    assert held                                              # 150 analysed clones: a quarter or so set aside
    r = SP.b1(m, np.random.default_rng(0))
    key = SNAP.clone_key(m)
    end = m['end_of'](m['label']) != ''
    assert r['end_state_cells'] == int((end & (key != '') & ~np.isin(key, sorted(held))).sum())
    assert r['clones_set_aside'] == len(held)
    keep, k2, _, _ = SP.end_state_cells(m)
    assert not set(k2[keep]) & held


def test_c3_compares_its_two_day5_cultures_alone():
    m = c3_toy()
    r = SP.c3(m, np.random.default_rng(0))
    keep, key, _, _ = SP.end_state_cells(m)
    samp = np.asarray(m['stratum']).astype(str)
    assert r['end_state_cells'] == int((keep & np.isin(samp, ['d5r1', 'd5r2'])).sum())
    assert r['cultures'] == ['d5r1', 'd5r2'] and r['all']['instances'] > 20
    assert r['all']['R_ci95'][0] < 1.0 < r['all']['R_ci95'][1]          # random cultures: no divergence


def test_the_printed_lines(tmp_path, monkeypatch, capsys):
    """main(): B1 named outside every verdict from its inclusion record, C3's divergence, one line for each dataset
    without a check and each undecided one (C1 moot); no run is read; the record written."""
    monkeypatch.setattr(SC, 'EXPECTED_REFUSALS', {})
    monkeypatch.setattr(SC, 'ATTEMPT', re.compile(SC.DRIVERS_ATTEMPT))
    toys = {SC.NAME_OF['B1']: b1_toy(), SC.NAME_OF['C3']: c3_toy()}
    monkeypatch.setattr(SC, 'reading', lambda name, medium=None: toys[name])

    def no_run(*a, **k):
        raise AssertionError('piece 17 reads no run')
    for f in ('shares_at', 'run_of', 'shares_named'):
        monkeypatch.setattr(SC, f, no_run)
    inc = tmp_path / 'inclusion'
    inc.mkdir()
    (inc / 'B1.json').write_text(json.dumps(dict(condition_met=False)))
    (inc / 'C3.json').write_text(json.dumps(dict(condition_met=True)))
    monkeypatch.setattr(SP, 'INCLUSION', str(inc))
    monkeypatch.setattr(SP, 'OUT', str(tmp_path / 'sampling_check.json'))
    assert SP.main() == 0
    out = capsys.readouterr().out.splitlines()
    assert out[0].startswith("B1 (tier 1b), section 5.2's sampling check (R13): outside every verdict (section 2.3, "
                             "point 4 not met); printed beside, deciding nothing. R ")
    assert any(ln.startswith('  1992 Kit: 5 libraries (1992_Kit1, 1992_Kit2, 1992_Kit3, 1992_Kit4, 1992_Kit5); R ')
               for ln in out)
    assert not any('GEO lists' in ln or 'five KIT' in ln for ln in out)     # A4: the note is dropped
    assert any(ln.startswith('C3 (tier 1), the divergence of sister cells between its day-5 cultures d5r1 and d5r2')
               for ln in out)
    for ds in ('B9', 'C7', 'C4', 'C5', 'B6', 'B11', 'C8', 'B2'):
        assert sum(ln.startswith(f'{ds}: no sampling check: ') for ln in out) == 1, ds
    assert any(ln.startswith('C1: not decided') and 'moot' in ln for ln in out)
    assert any(ln.startswith('C2: not decided') and 'moot' not in ln for ln in out)
    rec = json.load(open(tmp_path / 'sampling_check.json'))
    assert rec['B1']['inclusion_met'] is False and rec['C3']['inclusion_met'] is True
    assert set(rec['not_qualifying']) == {'B9', 'C7', 'C4', 'C5', 'B6', 'B11', 'C8', 'B2'}
    assert set(rec['undecided']) == {'C1', 'C2'}


def test_the_statistics_are_the_culture_checks():
    """The functions are sampling_check.py's, unchanged (instances, stat, summarise), and its draws (2,000)."""
    import sampling_check as CHK
    assert SP.CHK is CHK and CHK.REPS == 2000
    src = open(os.path.join(ROOT, 'benchmark', 'confirm', 'sampling.py')).read()
    assert 'CHK.instances(' in src and 'CHK.stat(' in src and 'CHK.summarise(' in src
