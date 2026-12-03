"""The confirmation scorer (benchmark/confirm/score.py; the coordinating session's request of 2026-11-27, point 4).
Its agreement with stages B and C on the discovery data is benchmark/confirm/score_check.py; these are its own tests,
none of which reads a run of the confirmation data:
- the truth on a synthetic file built by the loader's rules (two cohorts sharing a clone label, a set-aside, an end
  state below 30 cells in the snapshot, strata within the later days): the scored cells, each clone's composition over
  the fates from every later cell of the file (not the snapshot's), the minimum counted over the fates, the strata, the
  later cells left out for an end state that is not a fate; a snapshot that differs from the rules in its scored cells,
  a clone key, a fate or its fates stops the scorer; a scored clone that falls below 2 later cells over the fates stops
  it;
- the fate rule at L on the cytokine experiment (C2's file and snapshot, no run): 11 scored clones have 23 later cells
  in Eos or pDC2 (21 and 2), none of them counted, and each of those clones' composition is its later cells over every
  end state less those; at 5 the scored clones are the analysed clones at 5 over the fates less the set-aside; the
  in vivo experiment's reweighted truth weighs Neu and Mono 10 and Ery 2 (C1, no run);
- the perturbed folders' names: every spec of benchmark/confirm/perturb.py, with ends named with a slash, a space, a
  comma, a plus, parentheses or an underscore, read back to its kind, end (URL-unquoted), fraction, seed, space and
  UMAP seed; the discovery data's names (prepare.py's) too;
- the runs: rule 1 (the remedied run where the default failed, by name in the native arm and under a seed), a record
  of a run not made ('not run', 'not started') never read, a run with no estimate for any scored cell given no score,
  shares older than their run refused, any folder under real_superseded refused, and the scoring of the confirmation
  runs refused without clearance;
- known answers of the scores: the abundance floor's skill is 0, a cell without an estimate scores as the floor, each
  clone counts once; the change, spread and scale-free change of compare(); a response index of 1 for a share that
  follows abundance exactly and 0 for one that does not move.
Usage  env/matrix/bin/python -I -W ignore benchmark/tests/test_confirm_score.py
"""
import json
import os
import sys
import tempfile
import time

import numpy as np
import pytest
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'benchmark', 'confirm'))
import meta as META  # noqa: E402
import perturb as PB  # noqa: E402
import score as SC  # noqa: E402
import snapshot as SNAP  # noqa: E402

RNG = np.random.default_rng(11)


# ------------------------------------------------------------------------------------------- a synthetic file
def toy_reading(n_clones=150, seed=11):
    """A tier-1 file: cohorts A and B (clone label 'c0' in both), day 2 (progenitor P, and a few cells in an end state),
    days 4 and 6 (ends E1, E2, E3 and the rare X), two libraries per later day, some cells without a clone."""
    rng = np.random.default_rng(seed)
    day, label, clone, cohort, lib = [], [], [], [], []
    for k in range(n_clones):
        co = 'A' if k % 2 == 0 else 'B'
        lab = 'c0' if k < 2 else f'c{k}'                      # 'c0' in both cohorts: two clones
        pi = rng.dirichlet([1.0, 1.0, 0.6])
        for _ in range(rng.integers(1, 4)):                   # early progenitor cells
            day.append(2.0), label.append('P'), clone.append(lab), cohort.append(co), lib.append('d2')
        k_fate = int(rng.integers(0, 9))
        # later cells; the rare X only in clones with at least 2 cells in a fate (a scored clone below the minimum over
        # the fates would stop the loader: test_minimum_over_fates)
        for e in list(rng.choice(['E1', 'E2', 'E3'], p=pi, size=k_fate)) + (["X"] * int(rng.random() < 0.12)
                                                                         if k_fate >= 2 else []):
            d = float(rng.choice([4.0, 6.0]))
            day.append(d), label.append(str(e)), clone.append(lab), cohort.append(co)
            lib.append(f'd{int(d)}_{rng.integers(1, 3)}')
    for _ in range(600):                                      # cells without a clone
        d = float(rng.choice([2.0, 4.0, 6.0]))
        day.append(d), label.append('P' if d == 2 else str(rng.choice(['E1', 'E2', 'E3', 'Y']))), clone.append('')
        cohort.append(str(rng.choice(['A', 'B']))), lib.append(f'd{int(d)}_1')
    for _ in range(6):                                        # day-2 cells in an end state: never scored
        day.append(2.0), label.append('E1'), clone.append('c5'), cohort.append('B'), lib.append('d2')
    r = META._plain('toy', '1', np.array(day), np.array(label), np.array(clone, dtype=object),
                    np.array(cohort, dtype=object), [2], [4, 6], ['P'], ['E1', 'E2', 'E3', 'X'], 'test order',
                    stratum=np.array(lib), stratum_column='lib')
    return r


def toy_snapshot(m, L, folder, tamper=None):
    """The loader's snapshot of a reading (benchmark/confirm/inputs.build's obs.csv and manifest, without expression)."""
    held = SNAP.dataset_set_aside(m)
    scored, clones, _ = SNAP.scored_mask(m, 2, held=held)
    scored_c, cap = SNAP.cap_scored_per_clone(m, scored, L)
    keep = SNAP.limit_keep(scored_c, L, seed=0)
    fates, counts_all = SNAP.fates(m, keep)
    rows = np.flatnonzero(keep)
    key = SNAP.clone_key(m)
    end_all = m['end_of'](m['label'])
    end = np.where(np.isin(end_all, fates), end_all, '').astype(object)
    obs = pd.DataFrame(dict(cell=np.arange(len(rows)), full_cell=rows, state=m['label'][rows], day=m['day'][rows],
                            clone=key[rows], cohort=m['cohort'][rows], is_start=np.isin(m['label'][rows], ['P']),
                            end=end[rows], is_root=np.arange(len(rows)) == 0, scored=scored_c[rows],
                            set_aside=np.isin(key[rows], list(held))))
    man = dict(dataset='toy', short='toy', tier='1', cells=int(len(rows)), limit=int(L), ends=list(fates),
               not_fates=[e for e in m['end_states'] if e not in fates], cap_per_clone=cap,
               end_cells={e: int((end[rows] == e).sum()) for e in fates})
    if tamper:
        tamper(obs, man)
    os.makedirs(folder, exist_ok=True)
    obs.to_csv(os.path.join(folder, 'obs.csv'), index=False)
    with open(os.path.join(folder, 'manifest.json'), 'w') as fh:
        json.dump(man, fh)
    return held, fates


class Toy:
    """The toy reading registered as dataset 'T0' for the duration of a test."""

    def __init__(self, m):
        self.m = m

    def __enter__(self):
        META.READERS['toy'] = lambda: self.m
        SC.NAME_OF['T0'] = 'toy'
        SC._READING.pop(('toy', None), None)
        return self

    def __exit__(self, *a):
        META.READERS.pop('toy', None)
        SC.NAME_OF.pop('T0', None)
        SC._READING.pop(('toy', None), None)


def brute_truth(m, folder, fates, minimum):
    """The truth by hand: each scored cell's clone's later cells in the whole file, over the fates."""
    obs = SC.read_obs(folder)
    key = SNAP.clone_key(m).astype(str)
    later = np.isin(m['day'], m['later_days'])
    rows, counts, strata = [], [], {}
    for i in obs['full_cell'][obs['scored']].to_numpy():
        mates = (key == key[i]) & later
        c = np.array([((m['label'] == e) & mates).sum() for e in fates], float)
        if c.sum() >= minimum:
            rows.append(i)
            counts.append(c)
    for i in rows:
        mates = (key == key[i]) & later
        for d in (4.0, 6.0):
            for s in np.unique(m['stratum']):
                sel = mates & (m['day'] == d) & (m['stratum'] == s)
                if sel.any() and np.isin(m['label'][sel], fates).any():
                    strata.setdefault(f'{d}|{s}', {})
    return np.array(rows), np.array(counts)


def test_truth_synthetic():
    m = toy_reading()
    with tempfile.TemporaryDirectory() as tmp, Toy(m):
        folder = os.path.join(tmp, 'snap')
        held, fates = toy_snapshot(m, 1500, folder)
        assert 'X' not in fates and fates == ['E1', 'E2', 'E3'], fates      # X below 30 cells in the snapshot
        assert held, 'the toy has a set-aside'
        for minimum in (2, 5):
            t = SC.truth('T0', minimum, inputs=folder)
            rows, counts = brute_truth(m, folder, fates, minimum)
            assert np.array_equal(t['rows'], rows) and np.array_equal(t['counts'], counts), minimum
            assert np.array_equal(t['n'], counts.sum(1)), 'n: the later cells over the fates only' 
            assert np.array_equal(sum(t['strata_counts'].values()), t['counts'])
            keys = SNAP.clone_key(m).astype(str)
            assert not set(keys[t['rows']]) & held, 'no set-aside clone is scored'
            assert {'A|c0', 'B|c0'} <= set(keys) and len({keys[i] for i in t['rows']}) == t['scored_clones']
            # the strata: later time point and library
            assert all(s.split('|')[0] in ('4.0', '6.0') for s in t['strata_counts'])
            assert all(s.split('|')[1].startswith(('d4_', 'd6_')) for s in t['strata_counts'])
            # the later cells in X: counted neither in the composition nor towards the minimum
            ck = keys[t['rows']]
            x_cells = sum(((keys == k) & (m['label'] == 'X') & np.isin(m['day'], [4, 6])).sum() for k in set(ck))
            assert t['not_fates']['cells'] == x_cells and t['not_fates']['by_end'] == {'X': x_cells}
            assert x_cells > 0
            # every later cell of the file is counted, not only the snapshot's
            obs = SC.read_obs(folder)
            in_snap = np.zeros(m['cells'], bool)
            in_snap[obs['full_cell'].to_numpy()] = True
            assert not in_snap.all()
        # a snapshot that differs from the rules stops the scorer
        def flip_scored(obs, man):
            i = int(np.flatnonzero(obs['scored'].to_numpy())[0])
            obs.loc[i, 'scored'] = False

        def other_clone(obs, man):
            i = int(np.flatnonzero(obs['clone'].to_numpy() != '')[0])
            obs.loc[i, 'clone'] = 'A|zz'

        def drop_fate(obs, man):
            i = int(np.flatnonzero(obs['end'].to_numpy() == 'E2')[0])
            obs.loc[i, 'end'] = ''

        def add_fate(obs, man):
            man['ends'] = man['ends'] + ['X']

        def wrong_set_aside(obs, man):
            i = int(np.flatnonzero(obs['set_aside'].to_numpy())[0])
            obs.loc[i, 'set_aside'] = False
        for k, tamper in enumerate((flip_scored, other_clone, drop_fate, add_fate, wrong_set_aside)):
            bad = os.path.join(tmp, f'bad{k}')
            toy_snapshot(m, 1500, bad, tamper)
            try:
                SC.truth('T0', 2, inputs=bad)
            except SC.TruthError:
                continue
            raise AssertionError(f'the scorer read a snapshot that differs from the rules: {tamper.__name__}')


def test_minimum_over_fates():
    """A scored clone (2 later cells over every end state) with one later cell in an end state that is not a fate falls
    below the minimum over the fates: the scorer stops, as the loader does."""
    m = toy_reading()
    lab = m['label'].copy()
    key = SNAP.clone_key(m).astype(str)
    later = np.isin(m['day'], [4, 6])
    held = SNAP.dataset_set_aside(m)          # decided with every end state counting: X leaves it as it is
    # a scored clone (not set aside) with exactly 2 later end-state cells: one of them made X
    for k in sorted(set(key[(key != '') & later]) - held):
        mates = np.flatnonzero((key == k) & later & np.isin(lab, ['E1', 'E2', 'E3', 'X']))
        early = ((key == k) & (m['day'] == 2) & (lab == 'P')).any()
        if len(mates) == 2 and early and (lab[mates] != 'X').all():
            lab[mates[0]] = 'X'
            break
    else:
        raise AssertionError('the toy has no such clone')
    m2 = dict(m, label=lab)
    with tempfile.TemporaryDirectory() as tmp, Toy(m2):
        folder = os.path.join(tmp, 'snap')
        held2, fates = toy_snapshot(m2, 1500, folder)
        assert held2 == held and 'X' not in fates
        try:
            SC.truth('T0', 2, inputs=folder)
        except SC.TruthError as e:
            assert 'fall below the minimum of 2 later cells when only the fates are counted' in str(e), str(e)
            return
        raise AssertionError('a scored clone below the minimum over the fates was scored')


def test_medium_allowance():
    """The cytokine experiment's Epo medium in small (snapshot.unscore_below_over_fates, as the loader builds it): the
    named clone |2640 below the minimum over the fates is left unscored, its day-2 cell kept, and the scorer agrees;
    another clone falling below stops the scorer as it stops the loader."""
    sys.path.insert(0, os.path.join(ROOT, 'benchmark', 'tests'))
    import test_snapshot as TSN
    for extra, ok in ((False, True), (True, False)):
        m = TSN.medium_toy('Epo', extra_short=extra)
        m['stratum'], m['stratum_column'] = np.full(m['cells'], 'lib', dtype=object), 'lib'
        with tempfile.TemporaryDirectory() as tmp, Toy(m):
            folder = os.path.join(tmp, 'snap')
            held = set()
            scored, _, _ = SNAP.scored_mask(m, 2, held=held)
            fates = ['E1', 'E2']
            try:
                scored_u, unscored = SNAP.unscore_below_over_fates(m, scored, fates)
            except SNAP.BelowOverFates:
                scored_u, unscored = scored, None           # what a loader without the allowance would write
            key = SNAP.clone_key(m)
            end = np.where(np.isin(m['end_of'](m['label']), fates), m['end_of'](m['label']), '')
            obs = pd.DataFrame(dict(cell=np.arange(m['cells']), full_cell=np.arange(m['cells']), clone=key, end=end,
                                    scored=scored_u, set_aside=False, is_start=m['label'] == 'P', is_root=False,
                                    day=m['day'], state=m['label']))
            man = dict(dataset='cytokine', tier='1', cells=m['cells'], limit=12000, ends=fates, not_fates=['X'],
                       cap_per_clone=None, end_cells={e: int((end == e).sum()) for e in fates},
                       **({} if not unscored else dict(unscored_below_minimum_over_fates=dict(clones=unscored))))
            os.makedirs(folder)
            obs.to_csv(os.path.join(folder, 'obs.csv'), index=False)
            json.dump(man, open(os.path.join(folder, 'manifest.json'), 'w'))
            SC._READING.pop(('toy', None), None)
            # the toy's fates by the 30-cell rule would be none: the rule's own count is tested elsewhere
            fates0 = SNAP.fates
            SNAP.fates = lambda mm, keep: (fates, {})
            try:
                t = SC.truth('T0', 2, inputs=folder)
                assert ok and sorted(t['clone_key_of_row']) == ['|5', '|777'], t['clone_key_of_row']
                assert all(t['checks'].values())
            except SC.TruthError as e:
                assert not ok and 'fall below the minimum' in str(e), str(e)
            finally:
                SNAP.fates = fates0


def test_cytokine_fate_rule():
    """C2 at L (its full file and its snapshot; no run): Eos and pDC2 are not fates; 11 scored clones have 23 later
    cells in them (21 and 2), left out of the compositions."""
    t = SC.truth('C2', 2)
    assert t['ends'] == ['Ba', 'Er', 'Ma', 'Mk', 'Mo', 'Neu', 'cDC', 'pDC1'] and all(t['checks'].values())
    assert t['not_fates'] == dict(ends=['Eos', 'pDC2'], clones=11, cells=23, by_end={'Eos': 21, 'pDC2': 2}), \
        t['not_fates']
    assert t['scored_cells'] == 933 and t['scored_clones'] == 622
    m = SC.reading('cytokine')
    key = SNAP.clone_key(m).astype(str)
    later = np.isin(m['day'], [4, 6])
    ends_all = m['end_states']
    hit = 0
    for i, k in zip(t['rows'], t['clone_key_of_row']):
        mates = (key == k) & later
        every = np.array([((m['label'] == e) & mates).sum() for e in ends_all])
        other = every[ends_all.index('Eos')] + every[ends_all.index('pDC2')]
        j = list(t['rows']).index(i)
        assert t['counts'][j].sum() == every.sum() - other
        assert np.array_equal(t['counts'][j], [every[ends_all.index(e)] for e in t['ends']])
        hit += other > 0
    assert len({k for i, k in zip(t['rows'], t['clone_key_of_row'])
                if ((key == k) & later & np.isin(m['label'], ['Eos', 'pDC2'])).any()}) == 11
    t5 = SC.truth('C2', 5)
    held = SNAP.dataset_set_aside(m)
    assert t5['scored_clones'] == len(SNAP.analysed_clones(m, 5, t['ends']) - held) == 274
    assert (t5['n'] >= 5).all() and set(t5['rows']) <= set(t['rows'])


def test_invivo_design_weights():
    t = SC.truth('C1', 2)
    w = t['design_weights']
    assert w['Neu'] == w['Mono'] == 10.0 and w['Ery'] == 2.0 and all(v == 1.0 for e, v in w.items()
                                                                       if e not in ('Neu', 'Mono', 'Ery'))
    assert np.array_equal(t['weighted_counts'], t['counts'] * np.array([w[e] for e in t['ends']])[None, :])
    assert t['strata'] == ('time point', 'Library') and all(t['checks'].values())


def test_tags():
    ends = ['Ery/Meg', 'Granule cells, Glut+', 'Pallium (Glut+)', 'Ccr7_DC', 'Mast cell', 'B']
    man = dict(ends=ends, end_cells={e: 100 + i for i, e in enumerate(ends)}, start_cells=50, tier='1')
    specs = PB.specs(man)
    assert len(specs) > 40
    seen = set()
    for spec in specs:
        tg = PB.tag(spec)
        p = SC.parse_tag(tg)
        parts, space, useed = PB.parse(spec)
        assert p['kind'] == parts[0] and p['space'] == space and p['umap_seed'] == useed, (spec, tg, p)
        if parts[0] in ('deplete', 'branch'):
            assert p['end'] == parts[1] and p['fraction'] == float(parts[2]) and p['seed'] == int(parts[3])
            seen.add(p['end'])
        if parts[0] == 'keep':
            assert p['fraction'] == float(parts[1]) and p['seed'] == int(parts[2])
        if parts[0] == 'root':
            assert p['seed'] == int(parts[1])
    assert seen, 'the specs deplete ends'
    assert SC.parse_tag('deplete_Ery%2FMeg_0.5_0@pca')['end'] == 'Ery/Meg'
    assert SC.parse_tag('branch_Granule%20cells%2C%20Glut%2B_0.5_2@pca')['end'] == 'Granule cells, Glut+'
    assert SC.parse_tag('full@umap2_3') == dict(kind='full', end=None, fraction=None, seed=None, space='umap2',
                                                umap_seed=3)
    # the discovery data's names (prepare.py)
    assert SC.parse_tag('keep_0.9_0')['space'] == 'pca' and SC.parse_tag('deplete_Monocyte_0.5_0')['end'] == 'Monocyte'
    assert SC.parse_tag('limit_12000_0+keep_0.9_2@umap2') == dict(kind='keep', end=None, fraction=0.9, seed=2,
                                                                  space='umap2', umap_seed=0)
    assert SC.parse_tag('limit_12000_0@umap2')['kind'] == 'full'
    assert SC.parse_tag('pseudotime_palantir@pca')['kind'] == 'pseudotime_palantir'
    for bad in ('mix_0.5_0@pca', 'keep_0.9@pca', 'full@tsne'):
        try:
            SC.parse_tag(bad)
        except ValueError:
            continue
        raise AssertionError(bad)


NEGATIVE = ("ValueError: `3` value(s) are negative. Try decreasing the tolerance as `tol=...`, specifying a "
            "preconditioner as `preconditioner=...` or use a direct solver as `solver='direct'`")
NO_TERMINAL = 'ValueError: No cells provided for run_palantir terminal_states'


def tb(exc, before='', after=''):
    """A run's log as Python prints a death by the exception `exc` ('Type: message'), with lines before and after."""
    return (before + 'INFO     Computing fate probabilities\n'
            'Traceback (most recent call last):\n'
            '  File "benchmark/stageb/include/tool/run.py", line 69, in <module>\n    main()\n'
            '  File "site-packages/tool/core.py", line 486, in compute\n    raise ValueError(\n' + exc + '\n' + after)


def write_run(runs, name, verdict, P=None, fates=None, started=None, written=None, log=None, no_start=False, alone=1,
              cap=32):
    d = os.path.join(runs, name)
    os.makedirs(d, exist_ok=True)
    st = started or time.strftime('%Y-%m-%d %H:%M:%S', time.localtime(time.time() - 60))
    # the wrapper's fields (benchmark/stageb/run_capped.sh): by default a run made alone under the 32 GiB cap, so that
    # a record over its time limit or killed at its cap is a result (H5: without them it is unreadable)
    rec = dict(tool=name, verdict=verdict, elapsed='0:01', alone=alone, scheduling_cap_gib=cap)
    if not no_start:
        rec['started'] = st
    with open(os.path.join(d, 'run_status.json'), 'w') as fh:
        json.dump(rec, fh)
    if log is not None:
        with open(os.path.join(d, 'run.log'), 'w') as fh:
            fh.write(log + '\n')
    if P is not None:
        np.savez(os.path.join(d, 'shares.npz'), shares=P, fates=np.array(fates))
        if written is not None:
            os.utime(os.path.join(d, 'shares.npz'), (written, written))


def test_runs():
    ends = ['E1', 'E2']
    n = 20
    with tempfile.TemporaryDirectory() as tmp:
        inputs = os.path.join(tmp, 'inputs')
        os.makedirs(inputs)
        pd.DataFrame(dict(cell=np.arange(n), full_cell=np.arange(100, 100 + n), end=[''] * n)).to_csv(
            os.path.join(inputs, 'obs.csv'), index=False)
        runs = os.path.join(tmp, 'runs')
        P = np.tile([0.3, 0.7], (n, 1))
        write_run(runs, 'cellrank', 'failed (exit 1)', log='Traceback (most recent call last):\n' + NEGATIVE)
        write_run(runs, 'cellrank_remedy_direct', 'finished', P, ends)
        write_run(runs, 'palantir', 'not run: rule 2 (deviation 4: its run at the defaults on the snapshot at L did '
                                    'not finish with an estimate for a scored cell, after rule 1)')
        write_run(runs, 'pba', 'not started: a run under the 32 GiB cap')
        Q = P.copy()
        Q[:10] = np.nan
        write_run(runs, 'statot', 'finished', Q, ends)
        write_run(runs, 'stemnet', 'finished', P, ends, written=time.time() - 3600)
        write_run(runs, 'palantir_native_fallback_seed2', 'finished', P, ends)
        write_run(runs, 'palantir_native_seed2', 'failed (exit 1)', log=tb(NO_TERMINAL))
        rows = np.arange(100, 110)                     # the truth's rows: the input's first ten cells
        r = SC.shares_at(inputs, runs, 'cellrank', rows, ends)
        assert r['run'] == 'cellrank_remedy_direct' and np.allclose(r['P'], [[0.3, 0.7]] * 10)
        assert r['verdicts'] == {'cellrank': 'failed (exit 1)', 'cellrank_remedy_direct': 'finished'}
        r = SC.shares_at(inputs, runs, 'palantir', rows, ends)
        assert r['P'] is None and r['verdicts']['palantir'].startswith('not run: rule 2')
        assert r['verdicts']['palantir_fallback'] == 'no run'
        try:                                           # a record not started is not a result (finding F1)
            SC.shares_at(inputs, runs, 'pba', rows, ends)
        except SC.NotAResultYet as e:
            assert os.path.join(runs, 'pba') in str(e) and 'not started' in str(e)
        else:
            raise AssertionError('a record not started was read as rule 2')
        r = SC.shares_at(inputs, runs, 'statot', rows, ends)       # no estimate for any of the rows
        assert r['P'] is None and 'no estimate for any scored cell' in r['verdict']
        r = SC.shares_at(inputs, runs, 'statot', np.arange(105, 115), ends)
        assert r['P'] is not None and np.isnan(r['P'][:5]).all() and np.isfinite(r['P'][5:]).all()
        try:
            SC.shares_at(inputs, runs, 'stemnet', rows, ends)
        except ValueError as e:
            assert 'older than the run' in str(e)
        else:
            raise AssertionError('shares older than their run were read')
        r = SC.shares_at(inputs, runs, 'palantir_native_seed2', rows, ends)
        assert r['run'] == 'palantir_native_fallback_seed2'
        assert SC.tools_in(runs) == sorted({'cellrank', 'palantir', 'pba', 'statot', 'stemnet',
                                            'palantir_native_seed2'})
        for name, rem in (('cellrank', 'cellrank_remedy_direct'), ('palantir_seed3', 'palantir_fallback_seed3'),
                          ('cellrank_native', 'cellrank_native_remedy_direct'),
                          ('palantir_native', 'palantir_native_fallback'), ('pba', None), ('scrl_seed1', None)):
            assert SC.remedy_of(name) == rem and (rem is None or SC.default_of(rem) == name), name
        # a folder under real_superseded is never read
        sup0 = SC.PATHS['superseded']
        try:
            SC.PATHS['superseded'] = tmp
            try:
                SC.shares_at(inputs, runs, 'cellrank', rows, ends)
            except SC.ScorerError:
                pass
            else:
                raise AssertionError('a run under real_superseded was read')
        finally:
            SC.PATHS['superseded'] = sup0
        real = os.path.join(SC.PATHS['superseded'], 'C2', 'keep_0.9_0@pca')
        try:
            SC.run_of(real, 'cellrank', ends, n)
        except SC.ScorerError:
            pass
        else:
            raise AssertionError('real_superseded was read')
    try:
        SC.confirmation('C2')
    except SC.ScorerError as e:
        assert 'not read before' in str(e)
    else:
        raise AssertionError('the confirmation runs were scored without clearance')


def toy_truth(n_clones=150, seed=4, vary=True):
    """Clones whose compositions vary around [0.5, 0.3, 0.2] (vary) or are drawn from it (the floor is then the
    truth, its corrected score is about 0, and skill can be undefined)."""
    rng = np.random.default_rng(seed)
    rows, counts, clone, strata_a, strata_b = [], [], [], [], []
    for k in range(n_clones):
        pi = rng.dirichlet([1.0, 0.6, 0.4]) if vary else [0.5, 0.3, 0.2]
        c = rng.multinomial(rng.integers(2, 12), pi).astype(float)
        a = np.floor(c / 2)
        for _ in range(rng.integers(1, 4)):
            rows.append(len(rows))
            counts.append(c)
            clone.append(k)
            strata_a.append(a)
            strata_b.append(c - a)
    counts = np.array(counts)
    return dict(rows=np.array(rows), counts=counts, n=counts.sum(1), clone_of_row=np.array(clone),
                strata_counts={'4|x': np.array(strata_a), '6|x': np.array(strata_b)}, ends=['E1', 'E2', 'E3'],
                strata=('time point', 'x'))


def toy_inputs(folder, n_rows, ends_count):
    os.makedirs(folder, exist_ok=True)
    end = sum(([e] * c for e, c in ends_count.items()), [])
    n = n_rows + len(end)
    pd.DataFrame(dict(cell=np.arange(n), full_cell=np.arange(n), end=[''] * n_rows + end)).to_csv(
        os.path.join(folder, 'obs.csv'), index=False)
    np.save(os.path.join(folder, 'dpt.npy'), np.linspace(0, 1, n))
    np.save(os.path.join(folder, 'pca50.npy'), RNG.normal(size=(n, 5)).astype(np.float32))


def test_scores_known_answers():
    t = toy_truth()
    with tempfile.TemporaryDirectory() as tmp:
        toy_inputs(tmp, len(t['rows']), {'E1': 50, 'E2': 30, 'E3': 20})
        snap = SC.Snapshot(tmp)
        floor = snap.floor(t['ends'])
        assert np.allclose(floor, [0.5, 0.3, 0.2])
        mhat = np.tile(floor, (len(t['rows']), 1))
        acc = SC.Accuracy(t, snap, mhat)
        r = acc.score(np.tile(floor, (len(t['rows']), 1)))
        assert abs(r['skill']) < 1e-12 and r['coverage'] == 1.0 and max(map(abs, r['skill_ci95'])) < 1e-12
        assert acc.score(np.full((len(t['rows']), 3), np.nan)) is None       # rule 2: no score
        y = t['counts'] / t['n'][:, None]
        P = y.copy()
        P[::2] = np.nan                                                    # half the cells without an estimate
        r = acc.score(P)
        Pf = np.where(np.isnan(P), floor[None, :], P)
        sm = ((Pf - y) ** 2).sum(1) - SC.S.correction_strata_plugin(t['strata_counts'])
        sf = ((floor[None, :] - y) ** 2).sum(1) - SC.S.correction_strata_plugin(t['strata_counts'])
        cl = t['clone_of_row']
        per_m = np.array([sm[cl == c].mean() for c in np.unique(cl)])     # each clone once
        per_f = np.array([sf[cl == c].mean() for c in np.unique(cl)])
        assert abs(r['skill'] - (1 - per_m.mean() / per_f.mean())) < 1e-12
        assert abs(r['coverage'] - np.isfinite(P).all(1).mean()) < 1e-12
        # section 5.3: where the floor's mean corrected score is not above 0, skill is undefined (not 0)
        t0 = toy_truth(vary=False)
        acc0 = SC.Accuracy(t0, snap, np.tile(floor, (len(t0['rows']), 1)))
        assert acc0.sf.mean() <= 0
        r0 = acc0.score(np.tile(floor, (len(t0['rows']), 1)))
        assert np.isnan(r0['skill']) and all(np.isnan(r0['skill_ci95']))
    # compare(): coverage, change, spread, scale-free change; the response index
    a = np.array([[0.2, 0.8], [0.4, 0.6], [0.6, 0.4], [0.8, 0.2]])
    b = a + np.array([[0.1, -0.1]] * 4)
    A = dict(P=a, kept=np.ones(4, bool), run='x', verdict='finished')
    B = dict(P=b, kept=np.array([True, True, True, False]), run='x', verdict='finished')
    rec = SC.compare(A, dict(B, P=np.where(B['kept'][:, None], b, np.nan)))
    assert rec['covered_in_both'] == 1.0 and abs(rec['mean_tv_change'] - 0.1) < 1e-12
    assert abs(rec['spread_all'] - 0.2) < 1e-12 and abs(rec['scale_free_change'] - 0.5) < 1e-12
    flat = dict(P=np.tile([0.5, 0.5], (4, 1)), kept=np.ones(4, bool), run='f', verdict='finished')
    assert SC.compare(flat, flat)['scale_free_change'] is None                # no spread: not defined
    f = 0.5
    ref = SC.S.abundance_reference(a[:, 0], f)
    follows = np.column_stack([ref, 1 - ref])
    rec = SC.compare(A, dict(A, P=follows), np.arange(4), 'deplete', 'E1', f, ['E1', 'E2'])
    assert abs(rec['response_index'] - 1.0) < 1e-12
    rec = SC.compare(A, A, np.arange(4), 'deplete', 'E1', f, ['E1', 'E2'])
    assert abs(rec['response_index']) < 1e-12


def fill_the_matrix(ds, snapf):
    """H1: every run the matrix names on the dataset (score.matrix_runs) that the fixture does not build, recorded as
    failed (a result without shares), on an input the fixture does not build copied from the snapshot (its cells, each
    end whole; a branch's draw coinciding as its draw 0 does): the scorer reads each as a run that did not finish,
    never as one not made."""
    import re
    import shutil
    man = SC.read_manifest(snapf)
    pert = os.path.join(SC.PATHS['perturbed'], f'{ds}_{SC.L}')
    real = os.path.normpath(os.path.join(SC.PATHS['runs'], ds))
    for folder, names in SC.matrix_runs(ds, man).items():
        tag = os.path.basename(folder)
        inp = os.path.join(pert, tag)
        if os.path.dirname(folder) == real and tag != 'snapshot' and not os.path.exists(os.path.join(inp, 'obs.csv')):
            os.makedirs(inp)
            shutil.copy(os.path.join(snapf, 'obs.csv'), inp)
            extra = {}
            d0 = os.path.join(pert, re.sub(r'_\d+@pca$', '_0@pca', tag), 'manifest.json')
            if tag.startswith('branch_') and os.path.exists(d0) and json.load(open(d0)).get('coincides_with'):
                p = SC.parse_tag(tag)
                extra['coincides_with'] = f"deplete:{p['end']}:0.5:{p['seed']}"
            with open(os.path.join(inp, 'manifest.json'), 'w') as fh:
                json.dump(dict(end_cells=man['end_cells'], **extra), fh)
        for nm in names:
            if not os.path.isdir(os.path.join(folder, nm)):
                write_run(folder, nm, 'failed (exit 1)')


def test_confirmation_refuses_a_perturbed_run_not_yet_a_result():
    """confirmation() on the synthetic file laid out as the matrix lays out a confirmation dataset (the runs at the
    defaults in timed/, the perturbed inputs and runs, a record of a run not made, a branch that coincides with the end
    cluster's draw, a method's own seed), every folder in a temporary tree: the entrant chosen by rule 1, a perturbed
    record recomputed by hand, the record not made tabled with its verdict, the coinciding branch counted once."""
    m = toy_reading()
    rng = np.random.default_rng(5)
    with tempfile.TemporaryDirectory() as tmp, Toy(m):
        paths0 = dict(SC.PATHS)
        try:
            for k in ('inputs', 'perturbed', 'timed', 'runs', 'superseded', 'out'):
                SC.PATHS[k] = os.path.join(tmp, k)
            snapf = os.path.join(SC.PATHS['inputs'], f'T0_{SC.L}')
            held, fates = toy_snapshot(m, 1500, snapf)
            obs = SC.read_obs(snapf)
            n = len(obs)
            np.save(os.path.join(snapf, 'pca50.npy'), rng.normal(size=(n, 6)).astype(np.float32))
            np.save(os.path.join(snapf, 'dpt.npy'), rng.random(n))
            timed = os.path.join(SC.PATHS['timed'], 'T0')
            P = {}
            write_run(timed, 'cellrank', 'failed (exit 1)', log=tb(NEGATIVE))
            for tool in ('cellrank_remedy_direct', 'palantir', 'pba', 'fatecompass', 'statot', 'stemnet', 'scrl',
                         'slingshot', 'moscot', 'wot', 'prescient', 'lineageot'):
                P[tool] = rng.dirichlet(np.ones(len(fates)), size=n)
                write_run(timed, tool, 'finished', P[tool], fates)
            write_run(timed, 'cellrank_native', 'not run: no native export (test)')
            # finding F1: a tool's hidden state folder and an earlier attempt kept beside a run are no runs
            os.makedirs(os.path.join(timed, '.omc', 'state'))
            write_run(timed, 'pba_run1_superseded', 'not started: machine busy (test)')
            os.makedirs(os.path.join(SC.PATHS['runs'], 'T0', '.omc', 'state'))

            def pert(tag, keep, extra=None):
                d = os.path.join(SC.PATHS['perturbed'], f'T0_{SC.L}', tag)
                os.makedirs(d)
                o = obs.iloc[np.flatnonzero(keep)].reset_index(drop=True)
                o['cell'] = np.arange(len(o))
                o.to_csv(os.path.join(d, 'obs.csv'), index=False)
                with open(os.path.join(d, 'manifest.json'), 'w') as fh:
                    json.dump(dict(end_cells={e: int((o['end'] == e).sum()) for e in fates}, **(extra or {})), fh)
                return np.flatnonzero(keep)

            def runs(tag, idx, tools, Pbase=None, skip=()):
                for tool in tools:
                    if tool in skip:
                        continue
                    Q = (Pbase[tool][idx] if Pbase is not None else rng.dirichlet(np.ones(len(fates)), size=len(idx)))
                    write_run(os.path.join(SC.PATHS['runs'], 'T0', tag), tool, 'finished', Q, fates)

            all_tools = ('palantir', 'pba', 'fatecompass', 'statot', 'stemnet', 'scrl', 'cellrank_remedy_direct')
            k9 = pert('keep_0.9_0@pca', rng.random(n) < 0.9)
            runs('keep_0.9_0@pca', k9, all_tools, skip=('stemnet',))
            write_run(os.path.join(SC.PATHS['runs'], 'T0', 'keep_0.9_0@pca'), 'stemnet', 'not run: ' + SC.split_seed(
                'stemnet')[0] + ' rule 2 (test)')
            full_u = pert('full@umap2', np.ones(n, bool))
            runs('full@umap2', full_u, ('palantir', 'pba', 'statot', 'cellrank_remedy_direct'))
            k9u = pert('keep_0.9_0@umap2', np.isin(np.arange(n), k9))
            runs('keep_0.9_0@umap2', k9u, ('palantir', 'pba', 'statot', 'cellrank_remedy_direct'))
            e1 = np.flatnonzero(obs['end'].to_numpy() == fates[0])
            keepd = np.ones(n, bool)
            keepd[rng.choice(e1, len(e1) // 3, replace=False)] = False       # two thirds kept: f is not one half
            kd = pert(f'deplete_{fates[0]}_0.5_0@pca', keepd)
            runs(f'deplete_{fates[0]}_0.5_0@pca', kd, all_tools)
            kb = pert(f'branch_{fates[0]}_0.5_0@pca', keepd, dict(coincides_with=f'deplete:{fates[0]}:0.5:0'))
            for tool in SC.CLAIM23:
                write_run(os.path.join(SC.PATHS['runs'], 'T0', f'branch_{fates[0]}_0.5_0@pca'), tool,
                          'not run: the two forms coincide (section 6.3)')
            P['palantir_seed1'] = rng.dirichlet(np.ones(len(fates)), size=n)
            write_run(os.path.join(SC.PATHS['runs'], 'T0', 'snapshot'), 'palantir_seed1', 'finished',
                      P['palantir_seed1'], fates)
            # a moved run under real_superseded: never read (its record in real/ above says not run)
            write_run(os.path.join(SC.PATHS['superseded'], 'T0', 'keep_0.9_0@pca'), 'stemnet', 'finished',
                      rng.dirichlet(np.ones(len(fates)), size=len(k9)), fates)

            import test_result_yet_refused as TRY
            k5 = pert('keep_0.5_0@pca', rng.random(n) < 0.5)        # read by the stability block alone
            runs('keep_0.5_0@pca', k5, all_tools)
            TRY.record(os.path.join(SC.PATHS['runs'], 'T0', 'keep_0.5_0@pca'), 'palantir',
                       TRY.NOT_YET['over time sharing, alone 0'])
            fill_the_matrix('T0', snapf)
            with pytest.raises(SC.NotAResultYet, match=r'keep_0.5_0@pca/palantir: exceeded'):
                SC.confirmation('T0', cleared=True)
        finally:
            SC.PATHS.clear()
            SC.PATHS.update(paths0)


def test_confirmation_end_to_end():
    """confirmation() on the synthetic file laid out as the matrix lays out a confirmation dataset (the runs at the
    defaults in timed/, the perturbed inputs and runs, a record of a run not made, a branch that coincides with the end
    cluster's draw, a method's own seed), every folder in a temporary tree: the entrant chosen by rule 1, a perturbed
    record recomputed by hand, the record not made tabled with its verdict, the coinciding branch counted once."""
    m = toy_reading()
    rng = np.random.default_rng(5)
    with tempfile.TemporaryDirectory() as tmp, Toy(m):
        paths0 = dict(SC.PATHS)
        try:
            for k in ('inputs', 'perturbed', 'timed', 'runs', 'superseded', 'out'):
                SC.PATHS[k] = os.path.join(tmp, k)
            snapf = os.path.join(SC.PATHS['inputs'], f'T0_{SC.L}')
            held, fates = toy_snapshot(m, 1500, snapf)
            obs = SC.read_obs(snapf)
            n = len(obs)
            np.save(os.path.join(snapf, 'pca50.npy'), rng.normal(size=(n, 6)).astype(np.float32))
            np.save(os.path.join(snapf, 'dpt.npy'), rng.random(n))
            timed = os.path.join(SC.PATHS['timed'], 'T0')
            P = {}
            write_run(timed, 'cellrank', 'failed (exit 1)', log=tb(NEGATIVE))
            for tool in ('cellrank_remedy_direct', 'palantir', 'pba', 'fatecompass', 'statot', 'stemnet', 'scrl',
                         'slingshot', 'moscot', 'wot', 'prescient', 'lineageot'):
                P[tool] = rng.dirichlet(np.ones(len(fates)), size=n)
                write_run(timed, tool, 'finished', P[tool], fates)
            write_run(timed, 'cellrank_native', 'not run: no native export (test)')
            # finding F1: a tool's hidden state folder and an earlier attempt kept beside a run are no runs
            os.makedirs(os.path.join(timed, '.omc', 'state'))
            write_run(timed, 'pba_run1_superseded', 'not started: machine busy (test)')
            os.makedirs(os.path.join(SC.PATHS['runs'], 'T0', '.omc', 'state'))

            def pert(tag, keep, extra=None):
                d = os.path.join(SC.PATHS['perturbed'], f'T0_{SC.L}', tag)
                os.makedirs(d)
                o = obs.iloc[np.flatnonzero(keep)].reset_index(drop=True)
                o['cell'] = np.arange(len(o))
                o.to_csv(os.path.join(d, 'obs.csv'), index=False)
                with open(os.path.join(d, 'manifest.json'), 'w') as fh:
                    json.dump(dict(end_cells={e: int((o['end'] == e).sum()) for e in fates}, **(extra or {})), fh)
                return np.flatnonzero(keep)

            def runs(tag, idx, tools, Pbase=None, skip=()):
                for tool in tools:
                    if tool in skip:
                        continue
                    Q = (Pbase[tool][idx] if Pbase is not None else rng.dirichlet(np.ones(len(fates)), size=len(idx)))
                    write_run(os.path.join(SC.PATHS['runs'], 'T0', tag), tool, 'finished', Q, fates)

            all_tools = ('palantir', 'pba', 'fatecompass', 'statot', 'stemnet', 'scrl', 'cellrank_remedy_direct')
            k9 = pert('keep_0.9_0@pca', rng.random(n) < 0.9)
            runs('keep_0.9_0@pca', k9, all_tools, skip=('stemnet',))
            write_run(os.path.join(SC.PATHS['runs'], 'T0', 'keep_0.9_0@pca'), 'stemnet', 'not run: ' + SC.split_seed(
                'stemnet')[0] + ' rule 2 (test)')
            full_u = pert('full@umap2', np.ones(n, bool))
            runs('full@umap2', full_u, ('palantir', 'pba', 'statot', 'cellrank_remedy_direct'))
            k9u = pert('keep_0.9_0@umap2', np.isin(np.arange(n), k9))
            runs('keep_0.9_0@umap2', k9u, ('palantir', 'pba', 'statot', 'cellrank_remedy_direct'))
            e1 = np.flatnonzero(obs['end'].to_numpy() == fates[0])
            keepd = np.ones(n, bool)
            keepd[rng.choice(e1, len(e1) // 3, replace=False)] = False       # two thirds kept: f is not one half
            kd = pert(f'deplete_{fates[0]}_0.5_0@pca', keepd)
            runs(f'deplete_{fates[0]}_0.5_0@pca', kd, all_tools)
            kb = pert(f'branch_{fates[0]}_0.5_0@pca', keepd, dict(coincides_with=f'deplete:{fates[0]}:0.5:0'))
            for tool in SC.CLAIM23:
                write_run(os.path.join(SC.PATHS['runs'], 'T0', f'branch_{fates[0]}_0.5_0@pca'), tool,
                          'not run: the two forms coincide (section 6.3)')
            P['palantir_seed1'] = rng.dirichlet(np.ones(len(fates)), size=n)
            write_run(os.path.join(SC.PATHS['runs'], 'T0', 'snapshot'), 'palantir_seed1', 'finished',
                      P['palantir_seed1'], fates)
            # a moved run under real_superseded: never read (its record in real/ above says not run)
            write_run(os.path.join(SC.PATHS['superseded'], 'T0', 'keep_0.9_0@pca'), 'stemnet', 'finished',
                      rng.dirichlet(np.ones(len(fates)), size=len(k9)), fates)
            with pytest.raises(SC.NotAResultYet, match='not made'):    # H1: the matrix's other runs not yet made
                SC.confirmation('T0', cleared=True)
            fill_the_matrix('T0', snapf)

            out = SC.confirmation('T0', cleared=True)
            t = SC.truth('T0', 2)
            rows = SC.Snapshot(snapf).pos(t['rows'])
            assert out['min2']['entrants']['cellrank']['run'] == 'cellrank_remedy_direct'
            assert out['min2']['entrants']['cellrank']['verdicts']['cellrank'] == 'failed (exit 1)'
            assert out['min2']['entrants']['cellrank']['remedy']['stands']
            assert out['min2']['native']['cellrank']['run'] is None
            assert 'reference trained on clones' in out['min2']['rows']
            assert out['min2']['rows']['lineageot']['cells'] < len(t['rows'])          # its held-out clones only
            recs = {(r['perturbation'], r['tool']): r for r in out['perturbed']}
            # a perturbed record by hand: palantir, 90% kept, on the principal components
            r = recs[('keep_0.9_0@pca', 'palantir')]
            a = P['palantir'][rows]
            pos9 = np.full(n, -1)
            pos9[k9] = np.arange(len(k9))
            Q = np.load(os.path.join(SC.PATHS['runs'], 'T0', 'keep_0.9_0@pca', 'palantir', 'shares.npz'))['shares']
            kept = pos9[rows] >= 0
            b = Q[pos9[rows][kept]]
            change = SC.S.tv(a[kept], b).mean()
            assert abs(r['mean_tv_change'] - change) < 1e-12 and abs(r['spread_all'] - SC.S.spread(a)) < 1e-12
            assert abs(r['scale_free_change'] - change / SC.S.spread(a)) < 1e-12
            assert r['scored_cells_kept'] == int(kept.sum()) and r['covered_in_both'] == 1.0
            s = recs[('keep_0.9_0@pca', 'stemnet')]
            assert 'note' in s and s['verdict_perturbed'].startswith('stemnet: not run')
            d = recs[(f'deplete_{fates[0]}_0.5_0@pca', 'palantir')]
            f = len(np.intersect1d(kd, e1)) / len(e1)
            assert abs(d['kept_fraction_of_end'] - f) < 1e-12 and d['end'] == fates[0] and abs(f - 0.5) > 0.05
            br = recs[(f'branch_{fates[0]}_0.5_0@pca', 'palantir')]
            assert br['coincides_with'] == f'deplete:{fates[0]}:0.5:0' and 'note' in br
            assert out['claim3']['palantir']['coincide'] == [('branch', fates[0])]
            pc = out['claim3']['palantir']['per_condition']    # the three largest ends, both forms; E1's branch once
            assert f'branch:{fates[0]}' not in pc and f'deplete:{fates[0]}' in pc and len(pc) == 5
            d0 = pc[f'deplete:{fates[0]}']
            assert d0[0] is not None and np.isfinite(d0[0]) and d0[1:] == [None, None], d0
            c3 = out['claim3']['palantir']
            assert c3['condition_values'][f'deplete:{fates[0]}'] is None   # 1 of 3 draws: fewer than half (6.1)
            assert c3['R_B'] is None and f'deplete:{fates[0]}' in c3['conditions_without_a_value']
            sd = recs[('method seed 1', 'palantir')]
            assert abs(sd['mean_tv_change'] - SC.S.tv(P['palantir'][rows], P['palantir_seed1'][rows]).mean()) < 1e-12
            c1 = out['claim1']['entrants']['palantir']
            assert c1['ratio_per_draw'][0] is not None and all(x is None for x in c1['ratio_per_draw'][1:])
            json.dumps(SC.jsonable(out))
        finally:
            SC.PATHS.clear()
            SC.PATHS.update(paths0)



def runs_tree(tmp, n=12, ends=('E1', 'E2')):
    inputs = os.path.join(tmp, 'inputs')
    os.makedirs(inputs, exist_ok=True)
    pd.DataFrame(dict(cell=np.arange(n), full_cell=np.arange(n), end=[''] * n)).to_csv(
        os.path.join(inputs, 'obs.csv'), index=False)
    return inputs, os.path.join(tmp, 'runs'), list(ends), np.arange(n)


def test_rule1_by_message():
    """Rule 1 (the coordinating session's reading of 2026-11-27): the remedied run stands only where the tool's own check
    stopped the default with the message that names the remedy (CellRank's negative or non-summing probabilities;
    Palantir's end without a terminal cell, or its default finishing without an estimate for an end, rule 3); after a
    default killed at a cap, over the time limit, not run, or failed with another error, it is made and not used."""
    P = np.tile([0.4, 0.6], (12, 1))
    end_out = np.column_stack([np.full(12, np.nan), np.ones(12)])                # E1 estimated in no cell
    warned = 'WARNING  ' + NEGATIVE[len('ValueError: '):] + '\n'               # the phrase, printed, not raised
    chained = tb(NEGATIVE) + '\nDuring handling of the above exception, another exception occurred:\n\n'
    cases = (('cellrank', 'failed (exit 1)', tb(NEGATIVE), None, True),
             ('cellrank', 'failed (exit 1)', tb('ValueError: `1093` value(s) do not sum to 1 (check_sum_tol=1e-03).'),
              None, True),
             ('cellrank', 'failed (exit 1)', tb('MemoryError: Unable to allocate 3.2 GiB'), None, False),
             # the phrase anywhere in the log is not the run's exception: a warning, then a death by something else
             ('cellrank', 'failed (exit 1)', tb('MemoryError: Unable to allocate 3.2 GiB', before=warned), None, False),
             ('cellrank', 'failed (exit 1)', tb('KeyError: 0', before=tb(NEGATIVE) + '\nretried\n'), None, False),
             ('cellrank', 'failed (exit 1)', chained + tb('KeyError: 0'), None, False),     # chained: the last raised
             ('cellrank', 'failed (exit 1)', tb('KeyError: 0') + '\nDuring handling of the above exception, another '
              'exception occurred:\n\n' + tb(NEGATIVE), None, True),
             ('cellrank', 'failed (exit 1)', warned + 'Killed\n', None, False),               # no traceback at all
             ('cellrank', 'failed (exit 1)', None, None, False),                              # no log
             ('cellrank', 'killed by the memory limit (journal: OOM at the cap; scope peak 4.0G)', tb(NEGATIVE), None,
              False),
             ('cellrank', 'exceeded 30 minutes', tb(NEGATIVE), None, False),
             ('cellrank', 'not run: rule 2 (deviation 4)', None, None, False),
             ('cellrank', 'finished', None, end_out, False),               # rule 3 is Palantir's alone
             ('palantir', 'failed (exit 1)', tb(NO_TERMINAL), None, True),
             ('palantir', 'failed (exit 1)', tb('ValueError: something else'), None, False),
             # Palantir's message whole: its check refuses other cells with the same words
             ('palantir', 'failed (exit 1)', tb('ValueError: No cells provided for run_palantir early_cell'), None,
              False),
             ('palantir', 'failed (exit 1)', tb(NO_TERMINAL + ' (and more)'), None, False),
             ('palantir', 'failed (exit 1)', tb('ValueError: x', before=NO_TERMINAL + '\n'), None, False),
             ('palantir', 'finished', None, end_out, True),
             ('palantir', 'finished', None, P, False))
    for tool, verdict, log, P0, stands in cases:
        with tempfile.TemporaryDirectory() as tmp:
            inputs, runs, ends, rows = runs_tree(tmp)
            write_run(runs, tool, verdict, P0, ends if P0 is not None else None, log=log)
            write_run(runs, SC.remedy_of(tool), 'finished', P, ends)
            r = SC.shares_at(inputs, runs, tool, rows, ends)
            if P0 is not None and not stands:
                assert r['run'] == tool or r['P'] is None, (tool, verdict, r)    # the default is the run, if usable
                assert r['remedy'] is None or not r['remedy']['stands'], (tool, verdict, r['remedy'])
                if r['P'] is None:                                                  # the remedy made and not used
                    assert 'made and not used' in r['verdicts'][SC.remedy_of(tool)], r['verdicts']
                continue
            assert r['remedy']['stands'] is stands, (tool, verdict, log, r['remedy'])
            assert (r['run'] == SC.remedy_of(tool)) is stands, (tool, verdict, r['run'])
            if not stands:
                assert r['P'] is None and 'made and not used' in r['verdicts'][SC.remedy_of(tool)], r['verdicts']


def test_final_exception():
    """The run's final exception, from the log's last traceback: CellRank's real log (progress bars, warnings, then the
    check's ValueError); the last of chained exceptions; nothing where the log holds no traceback."""
    real = ("INFO     Computing fate probabilities\nWARNING  Unable to import petsc4py. For installation, please refer "
            "to:\n         https://petsc4py.readthedocs.io/en/stable/install.html.\n         Defaulting to `'gmres'` "
            "solver.\n  0%|          | 0/8 [00:00<?, ?/s]100%|##########| 8/8 [00:00<00:00, 163.85/s]\n"
            "Traceback (most recent call last):\n  File \"run.py\", line 69, in <module>\n    main()\n  File "
            "\"_fate_probabilities.py\", line 212, in compute_fate_probabilities\n    fate_probs = "
            "self._compute_fate_probabilities(\n                 ^^^^^^^^^^^^^^^^^^^\n  File "
            "\"_fate_probabilities.py\", line 486, in _compute_fate_probabilities\n    raise ValueError(\n"
            "ValueError: `20` value(s) are negative. Try decreasing the tolerance as `tol=...`, specifying a "
            "preconditioner as `preconditioner=...` or use a direct solver as `solver='direct'` if the matrix is small.\n")
    assert SC.final_exception(real).startswith('ValueError: `20` value(s) are negative.')
    assert SC.final_exception(tb('KeyError: 0') + '\nDuring handling of the above exception, another exception '
                              'occurred:\n\n' + tb(NO_TERMINAL)) == NO_TERMINAL
    assert SC.final_exception(tb('numpy.linalg.LinAlgError: Matrix is singular.')) == \
        'numpy.linalg.LinAlgError: Matrix is singular.'
    assert SC.final_exception('WARNING  value(s) are negative\nKilled\n') == ''
    assert SC.final_exception('') == ''


def test_reader_safety():
    """A run folder that is a link into real_superseded is never read; a finished record without its start time is
    refused (its shares cannot be dated); a fate the tool did not estimate is a NaN column, tabled 'not estimated'
    (section 3.7), not an error."""
    with tempfile.TemporaryDirectory() as tmp:
        inputs, runs, ends, rows = runs_tree(tmp)
        sup0 = SC.PATHS['superseded']
        try:
            SC.PATHS['superseded'] = os.path.join(tmp, 'real_superseded')
            write_run(os.path.join(tmp, 'real_superseded', 'C2', 'x'), 'cellrank', 'finished', np.full((12, 2), 0.5),
                      ends)
            os.makedirs(runs)
            os.symlink(os.path.join(tmp, 'real_superseded', 'C2', 'x', 'cellrank'), os.path.join(runs, 'cellrank'))
            try:
                SC.run_of(runs, 'cellrank', ends, 12)
            except SC.ScorerError:
                pass
            else:
                raise AssertionError('a link into real_superseded was read')
        finally:
            SC.PATHS['superseded'] = sup0
        write_run(runs, 'scrl', 'finished', np.full((12, 2), 0.5), ends, no_start=True)
        try:
            SC.run_of(runs, 'scrl', ends, 12)
        except SC.ScorerError as e:
            assert 'without its start time' in str(e)
        else:
            raise AssertionError('a finished record without its start time was read')
        write_run(runs, 'pba', 'finished', np.full((12, 3), 1 / 3), ['E1', 'E2', 'X'])  # a fate the manifest has not
        try:
            SC.run_of(runs, 'pba', ends, 12)
        except ValueError as e:
            assert "fates ['E1', 'E2', 'X']" in str(e), str(e)                     # stops the scorer, loudly
        else:
            raise AssertionError('a shares file with a fate the manifest does not have was read')
        write_run(runs, 'stemnet', 'finished', np.full((12, 1), 1.0), ['E1'])       # E2 not estimated
        P, v = SC.run_of(runs, 'stemnet', ends, 12)
        assert np.isfinite(P[:, 0]).all() and np.isnan(P[:, 1]).all() and 'not estimated: E2' in v, v
        r = SC.shares_at(inputs, runs, 'stemnet', rows, ends)
        assert r['P'] is None and 'no estimate for any scored cell' in r['verdict'], r['verdict']


def test_section_6_1_draws():
    """Section 6.1's rules in claim 3's conditions: a draw covering fewer than half of the scored cells it keeps, or
    undefined, or with no finished run, is left out; a kind with fewer than half of its draws left has no value; exactly
    half keeps one; coverage of exactly half enters."""
    v, kept, why = SC.draws_value([(0.5, 1.0, None), (0.7, 0.5, None), (5.0, 0.05, None)])
    assert v == 0.6 and kept == [0.5, 0.7, None] and 'fewer than half' in why[2], (v, kept, why)
    v, kept, why = SC.draws_value([(0.5, 1.0, None), (None, None, 'no run'), (0.2, 0.4999, None)])
    assert v is None and kept == [0.5, None, None], (v, kept)                     # 1 of 3 left
    v, kept, _ = SC.draws_value([(0.4, 0.9, None), (0.6, 0.6, None), (np.nan, 1.0, None), (None, None, 'no run')])
    assert v == 0.5 and kept == [0.4, 0.6, None, None], (v, kept)                 # 2 of 4: exactly half keeps one
    v, kept, _ = SC.draws_value([(0.4, 0.9, None), (0.6, 0.6, None), (0.8, 0.3, None)])
    assert abs(v - 0.5) < 1e-12, v                                                # 2 of 3
    # DEVIATIONS, reading 5 (section 6.3): an undefined draw is left out of the mean and does not count against the half
    # rule, which counts the draws that fail (section 6.1); at least one defined draw is needed
    v, kept, why = SC.draws_value([(np.nan, 1.0, None), (None, 0.9, None), (0.3, 0.8, None), (None, None, 'no run')])
    assert v == 0.3 and kept == [None, None, 0.3, None] and why[0] == why[1] == 'undefined (section 6.3)', (v, why)
    v, kept, why = SC.draws_value([(np.nan, 1.0, None), (np.nan, 1.0, None)])         # every draw left, none defined
    assert v is None and kept == [None, None]
    v, _, _ = SC.draws_value([(0.2, 1.0, None), (None, None, 'no run'), (None, None, 'no run')])   # 1 of 3 left
    assert v is None
    v, _, _ = SC.draws_value([(0.2, 1.0, None), (np.nan, 0.9, None), (None, 0.1, None)])  # 2 of 3 left, 1 defined
    assert v == 0.2
    # finding F2 (the coordinating session's reader, 2026-11-29): an undefined covered draw and a failed one leave one of
    # three defined and two of three left; three finished covered draws with two undefined keep the defined one
    v, kept, why = SC.draws_value([(None, 0.9, None), (None, None, 'did not finish'), (0.5, 0.9, None)])
    assert v == 0.5 and kept == [None, None, 0.5] and why == {0: 'undefined (section 6.3)', 1: 'did not finish'}
    v, kept, _ = SC.draws_value([(None, 0.9, None), (None, 0.9, None), (0.5, 0.9, None)])
    assert v == 0.5 and kept == [None, None, 0.5]


class FakeDS3:
    """claim3()'s dataset: perturbed records by (tag, tool), the tags' folders under runs_root."""

    def __init__(self, root, recs):
        self.runs_root, self.recs = root, recs
        for tag in {t for t, _ in recs}:
            os.makedirs(os.path.join(root, tag), exist_ok=True)

    def perturbed(self, tag, tool):
        return self.recs.get((tag, tool), dict(note='no run', verdict_all='no run'))


def test_claim3_values():
    """Claim 3's R_B and s_d by sections 6.1 and 6.3 (DEVIATIONS, reading 5), on records written by hand: an entrant
    with a condition without a value has no R_B, whatever the others' values; an undefined draw is left out of its
    condition's mean without counting against the half rule; s_d pairs the draws by index over the draws left and
    defined in every condition, so that a draw left out in one condition enters no per-draw mean."""
    tool = SC.CLAIM23[0]
    conds = [('deplete', 'A'), ('branch', 'A')]

    def rec(v, c=1.0):                       # compare()'s record of a depletion: the index's own share covered
        return dict(response_index=v, covered_in_both=c, response_index_covered=c)      # (deviation 8) beside
    with tempfile.TemporaryDirectory() as tmp:
        # deplete:A has three draws; branch:A one of three left by section 6.1 (two fail): no value, so no R_B
        recs = {('deplete_A_0.5_0@pca', tool): rec(0.2), ('deplete_A_0.5_1@pca', tool): rec(0.4),
                ('deplete_A_0.5_2@pca', tool): rec(0.9), ('branch_A_0.5_0@pca', tool): rec(0.5),
                ('branch_A_0.5_1@pca', tool): rec(0.1, c=0.3), ('branch_A_0.5_2@pca', tool): rec(0.2, c=0.2)}
        out = SC.claim3(FakeDS3(os.path.join(tmp, 'a'), recs), conds)[tool]
        assert out['condition_values']['deplete:A'] == 0.5 and out['condition_values']['branch:A'] is None, out
        assert out['R_B'] is None and out['conditions_without_a_value'] == ['branch:A'], out
        # DEVIATIONS, reading 5 (section 6.3): an undefined draw is left out of the mean without counting against the
        # half rule: branch:A with one draw failing and one undefined keeps two of three, one defined
        recs[('branch_A_0.5_2@pca', tool)] = rec(None)
        out = SC.claim3(FakeDS3(os.path.join(tmp, 'a2'), recs), conds)[tool]
        assert out['condition_values']['branch:A'] == 0.5 and out['draws_defined'] == {'deplete:A': 3, 'branch:A': 1}
        assert abs(out['R_B'] - 0.5) < 1e-12, out
        # R_B and s_d as coded (not changed before the coordinating session has read them): a draw index left out in
        # either condition, failed or undefined, enters no per-draw mean
        assert out['per_draw_mean'] == [0.35, None, None], out
        # both conditions with a value; draw 2 left out in branch:A only (2 of 3 left)
        recs[('branch_A_0.5_1@pca', tool)] = rec(0.3)
        out = SC.claim3(FakeDS3(os.path.join(tmp, 'b'), recs), conds)[tool]
        assert out['condition_values'] == {'deplete:A': 0.5, 'branch:A': 0.4}, out
        assert abs(out['R_B'] - 0.45) < 1e-12, out
        assert out['per_draw_mean'][:2] == [0.35, 0.35] and out['per_draw_mean'][2] is None, out
        assert out['s_d'] == 0.0, out                              # the two draws left in every condition, equal


def test_claim3_beside_the_conditions_with_an_index():
    """R14 (the coordinating session, 2026-11-29): R_B as coded (no R_B with a condition without an index); beside it,
    the mean over the conditions with an index, their number, and each condition without one and why; n the per-draw
    means that enter s_d; the mean |index| over R_B's own conditions and draws, not pooled over (condition, draw)."""
    tool = SC.CLAIM23[0]
    conds = [('deplete', 'A'), ('branch', 'A'), ('deplete', 'B')]

    def rec(v, c=1.0):
        return dict(response_index=v, covered_in_both=c, response_index_covered=c)
    recs = {('deplete_A_0.5_0@pca', tool): rec(0.1), ('deplete_A_0.5_1@pca', tool): rec(0.1),
            ('deplete_A_0.5_2@pca', tool): rec(0.1), ('branch_A_0.5_0@pca', tool): rec(-0.7),
            ('branch_A_0.5_1@pca', tool): rec(None), ('branch_A_0.5_2@pca', tool): rec(None),
            ('deplete_B_0.5_0@pca', tool): rec(0.5), ('deplete_B_0.5_1@pca', tool): rec(0.5, c=0.2),
            ('deplete_B_0.5_2@pca', tool): rec(0.5, c=0.3)}
    with tempfile.TemporaryDirectory() as tmp:
        out = SC.claim3(FakeDS3(os.path.join(tmp, 'a'), recs), conds)[tool]
        assert out['R_B'] is None and out['mean_abs_index'] is None
        b = out['beside_conditions_with_an_index']
        assert np.isclose(b['mean'], -0.3) and b['conditions'] == 2 and b['of'] == 3 and np.isclose(b['mean_abs_index'], 0.4)
        assert list(b['without']) == ['deplete:B'] and 'draw 1: covers 0.2' in b['without']['deplete:B']
        recs[('deplete_B_0.5_1@pca', tool)] = rec(0.5)
        out = SC.claim3(FakeDS3(os.path.join(tmp, 'b'), recs), conds)[tool]
        assert np.isclose(out['R_B'], (0.1 - 0.7 + 0.5) / 3)
        assert np.isclose(out['mean_abs_index'], (0.1 + 0.7 + 0.5) / 3)     # pooled over the pairs it would be 1/3
        assert out['per_draw_means_in_s_d'] == 1 and out['beside_conditions_with_an_index']['without'] == {}


def test_the_coincidence_read_once():
    """The coordinating session's question on ef0be37a (2026-11-29): whether a branch coincides with its end cluster's
    draw is read once for the condition, from the snapshot (its partition) and every draw's input manifest; where they
    disagree the scorer stops, and where they agree on coinciding no entrant's branch record is read."""
    tool = SC.CLAIM23[0]
    conds = [('deplete', 'A'), ('branch', 'A')]

    def rec(v):
        return dict(response_index=v, covered_in_both=1.0, response_index_covered=1.0)

    def manifest(root, s, coincides):
        d = os.path.join(root, f'branch_A_0.5_{s}@pca')
        os.makedirs(d, exist_ok=True)
        with open(os.path.join(d, 'manifest.json'), 'w') as fh:
            json.dump(dict(coincides_with='deplete:A:0.5:%d' % s if coincides else None), fh)
    recs = {(f'{f}_A_0.5_{s}@pca', tool): rec(0.1 * (s + 1)) for f in ('deplete', 'branch') for s in range(3)}
    with tempfile.TemporaryDirectory() as tmp:
        ds = FakeDS3(os.path.join(tmp, 'runs'), recs)
        ds.inputs_root = os.path.join(tmp, 'inputs')
        for s, c in enumerate((False, True, False)):           # draw 1's record says it coincides, the others not
            manifest(ds.inputs_root, s, c)
        with pytest.raises(SC.ScorerError, match='read differently'):
            SC.claim3(ds, conds)
        for s in range(3):
            manifest(ds.inputs_root, s, True)
        seen = []
        orig = ds.perturbed
        ds.perturbed = lambda tag, t: (seen.append(tag), orig(tag, t))[1]
        out = SC.claim3(ds, conds)[tool]
        assert out['coincide'] == [('branch', 'A')] and list(out['condition_values']) == ['deplete:A']
        assert not any(t.startswith('branch_') for t in seen)
        assert out['coincidence_read'] == {'branch:A': {'draw 0': True, 'draw 1': True, 'draw 2': True}}
        # the snapshot's partition: A the majority of cluster 0, so the forms do not coincide there: disagreement
        snap = os.path.join(tmp, 'snap')
        os.makedirs(snap)
        pd.DataFrame(dict(cell=range(6), end=['A', 'A', '', '', 'B', ''])).to_csv(os.path.join(snap, 'obs.csv'),
                                                                                 index=False)
        pd.DataFrame(dict(cell=range(6), leiden=[0, 0, 0, 1, 1, 1])).to_csv(os.path.join(snap, 'partition.csv'),
                                                                           index=False)
        ds.snapshot = snap
        with pytest.raises(SC.ScorerError, match='snapshot'):
            SC.claim3(ds, conds)
        for s in range(3):
            manifest(ds.inputs_root, s, False)
        out = SC.claim3(ds, conds)[tool]
        assert out['coincide'] == [] and set(out['condition_values']) == {'deplete:A', 'branch:A'}


class FakeDS:
    """claim1()'s dataset: shares_at-like records by tag."""

    def __init__(self, recs):
        self.recs, self.space_refs = recs, {'umap2': 'full@umap2'}

    def at(self, tag, tool):
        return self.recs.get(tag, dict(P=None, kept=np.zeros(10, bool), run=None, verdict='no run'))

    def in_matrix(self, tag, tool):
        """A dataset without the matrix's list: every draw is named (score.Dataset.in_matrix's rule; M2)."""
        return True


def test_claim1_coverage():
    """Claim 1's paired ratio needs the smaller coverage of the two spaces at least half (section 6.1)."""
    rng = np.random.default_rng(2)
    full = lambda: dict(P=rng.dirichlet([1, 1], size=10), kept=np.ones(10, bool), run='x', verdict='finished')  # noqa
    for nan_rows, defined in ((6, False), (5, True)):
        Fp, Fu = full(), full()
        a = dict(Fp, P=Fp['P'] + 0.01 * rng.normal(size=(10, 2)))
        b = dict(Fu, P=Fu['P'] + 0.02 * rng.normal(size=(10, 2)))
        b['P'][:nan_rows] = np.nan
        ds = FakeDS({None: Fp, 'full@umap2': Fu, 'keep_0.9_0@pca': a, 'keep_0.9_0@umap2': b})
        ratios, runs, detail = SC.claim1(ds, draws=(0,))
        r = detail[SC.CLAIM1[0]]
        assert r['coverage_per_draw'] == [(10 - nan_rows) / 10]
        assert (r['ratio_per_draw'][0] is not None) is defined, (nan_rows, r)


def test_development_half():
    """Section 2.6's development half: the clones whose SHA-256 of '<short>|<cohort>|<label>|development' has its first
    eight hexadecimal digits even, written here independently."""
    import hashlib
    keys = [f'{c}|{k}' for c in ('', 'A', 'B') for k in range(40)]
    want = {k for k in keys if int(hashlib.sha256(f'invivo|{k}|development'.encode()).hexdigest()[:8], 16) % 2 == 0}
    got = SC.development_half('invivo', keys)
    assert got == want and 0 < len(got) < len(keys), (len(got), len(want))


def capped_toy():
    """The synthetic file with every clone's early cells many: its scored cells exceed half of L, so the cap applies."""
    m = toy_reading(n_clones=150, seed=7)
    # five more early cells for every clone with a later cell: more scored cells than half of L
    day, label, clone, cohort, lib = (list(m['day']), list(m['label']), list(m['clone']), list(m['cohort']),
                                      list(m['stratum']))
    for c, co in sorted({(c, co) for c, co in zip(m['clone'], m['cohort']) if c}):
        for _ in range(5):
            day.append(2.0), label.append('P'), clone.append(c), cohort.append(co), lib.append('d2')
    return META._plain('toy', '1', np.array(day), np.array(label), np.array(clone, dtype=object),
                       np.array(cohort, dtype=object), [2], [4, 6], ['P'], ['E1', 'E2', 'E3', 'X'], 'test order',
                       stratum=np.array(lib), stratum_column='lib')


def test_cap():
    """Section 2.7's cap (where the scored cells exceed half of L, each clone keeps at most m of them, m the largest
    that brings them to at most L/2), checked against an independent count; the scorer stops on a manifest whose cap
    differs from the rules'."""
    m = capped_toy()
    with tempfile.TemporaryDirectory() as tmp, Toy(m):
        held = SNAP.dataset_set_aside(m)
        scored, _, _ = SNAP.scored_mask(m, 2, held=held)
        key = SNAP.clone_key(m).astype(str)
        sizes = {k: int(((key == k) & scored).sum()) for k in set(key[scored])}
        L = int(scored.sum()) + 40
        assert scored.sum() > L // 2
        cap = max(c for c in range(1, max(sizes.values()) + 1) if sum(min(s, c) for s in sizes.values()) <= L // 2)
        folder = os.path.join(tmp, 'snap')
        toy_snapshot(m, L, folder)
        obs = SC.read_obs(folder)
        per = obs[obs['scored']].groupby('clone').size().to_dict()
        assert per == {k: min(s, cap) for k, s in sizes.items()}, 'the cap, counted independently'
        assert SC.read_manifest(folder)['cap_per_clone'] == cap
        t = SC.truth('T0', 2, inputs=folder)
        assert len(t['rows']) == sum(min(s, cap) for s in sizes.values())
        bad = os.path.join(tmp, 'bad')
        toy_snapshot(m, L, bad, lambda obs, man: man.update(cap_per_clone=cap + 1))
        try:
            SC.truth('T0', 2, inputs=bad)
        except SC.TruthError as e:
            assert 'cap per clone' in str(e)
        else:
            raise AssertionError("the scorer read a manifest whose cap is not the rules'")


def test_strata_pairs():
    """The strata of the noise correction are (later time point, sample) pairs (section 14): a library name on two days
    is two strata, two libraries on one day two strata; every stratum's counts as an independent count gives them."""
    m = toy_reading(seed=13)
    rng = np.random.default_rng(13)
    lib = np.where(np.asarray(m['day']) > 2, np.where(rng.random(m['cells']) < 0.5, 'libA', 'libB'), 'd2')
    m = dict(m, stratum=lib.astype(object))
    with tempfile.TemporaryDirectory() as tmp, Toy(m):
        folder = os.path.join(tmp, 'snap')
        _, fates = toy_snapshot(m, 1500, folder)
        t = SC.truth('T0', 2, inputs=folder)
        key = SNAP.clone_key(m).astype(str)
        want = {}
        for d in (4.0, 6.0):
            for lb in ('libA', 'libB'):
                sel = (np.asarray(m['day']) == d) & (lib == lb)
                C = np.array([[((key == key[i]) & sel & (m['label'] == e)).sum() for e in fates] for i in t['rows']],
                             float)
                if C.sum():
                    want[f'{d}|{lb}'] = C
        assert sorted(t['strata_counts']) == sorted(want), sorted(t['strata_counts'])
        for k in want:
            assert np.array_equal(t['strata_counts'][k], want[k]), k


def test_reference_at_the_primary_minimum():
    """Section 3.3: the reference trained on clones is trained at the primary minimum, at 5 too: the scorer's row at 5
    is that reference's score, not one trained on the clones at 5."""
    m = toy_reading()
    rng = np.random.default_rng(5)
    with tempfile.TemporaryDirectory() as tmp, Toy(m):
        folder = os.path.join(tmp, 'snap')
        toy_snapshot(m, 1500, folder)
        n = len(SC.read_obs(folder))
        np.save(os.path.join(folder, 'pca50.npy'), rng.normal(size=(n, 6)).astype(np.float32))
        np.save(os.path.join(folder, 'dpt.npy'), rng.random(n))
        snap = SC.Snapshot(folder)
        tp, t5 = SC.truth('T0', 2, inputs=folder), SC.truth('T0', 5, inputs=folder)
        mp, m5 = SC.reference(tp, snap, t5['rows']), SC.reference(t5, snap, t5['rows'])
        assert not np.allclose(mp, m5), 'the two references differ, so the test can tell them apart'
        acc = SC.Accuracy(t5, snap, mp)
        got, other = acc.score(mp)['skill'], SC.Accuracy(t5, snap, m5).score(m5)['skill']
        assert got != other
        paths0 = dict(SC.PATHS)
        try:
            for k in ('inputs', 'timed', 'runs', 'perturbed', 'out'):
                SC.PATHS[k] = os.path.join(tmp, k)
            os.makedirs(os.path.join(SC.PATHS['inputs']))
            os.symlink(folder, os.path.join(SC.PATHS['inputs'], f'T0_{SC.L}'))
            fill_the_matrix('T0', os.path.join(SC.PATHS['inputs'], f'T0_{SC.L}'))      # H1: every run made
            out = SC.confirmation('T0', cleared=True)
        finally:
            SC.PATHS.clear()
            SC.PATHS.update(paths0)
        assert abs(out['min5']['rows']['reference trained on clones']['skill'] - got) < 1e-12


def test_tier2_defaults():
    """Fault 1 of the reading: tier 2's runs on all cells are where real_plan.py's tier2 writes them
    (results/benchmark/staged/real/<id>/snapshot/<tool>), and claim 1 and the depletions find them there."""
    rng = np.random.default_rng(8)
    n, ends = 40, ['E1', 'E2']
    with tempfile.TemporaryDirectory() as tmp:
        paths0 = dict(SC.PATHS)
        try:
            for k in ('inputs', 'perturbed', 'timed', 'runs', 'superseded', 'out'):
                SC.PATHS[k] = os.path.join(tmp, k)
            snapf = os.path.join(SC.PATHS['inputs'], f'T9_{SC.L}')
            os.makedirs(snapf)
            end = np.array(['E1'] * 10 + ['E2'] * 10 + [''] * 20)
            scored = np.r_[np.zeros(20, bool), np.ones(10, bool), np.zeros(10, bool)]
            pd.DataFrame(dict(cell=np.arange(n), full_cell=np.arange(n), end=end, scored=scored)).to_csv(
                os.path.join(snapf, 'obs.csv'), index=False)
            json.dump(dict(dataset='toy2', short='toy2', tier='2', cells=n, ends=ends, end_cells=dict(E1=10, E2=10)),
                      open(os.path.join(snapf, 'manifest.json'), 'w'))
            SC.NAME_OF['T9'] = 'toy2'
            snap_runs = os.path.join(SC.PATHS['runs'], 'T9', 'snapshot')          # real_plan.py's tier2
            for tool in SC.CLAIM1:
                write_run(snap_runs, tool, 'finished', rng.dirichlet([1, 1], size=n), ends)
            for tag, keep in (('full@umap2', np.ones(n, bool)), ('keep_0.9_0@pca', rng.random(n) < 0.9)):
                d = os.path.join(SC.PATHS['perturbed'], f'T9_{SC.L}', tag)
                os.makedirs(d)
                idx = np.flatnonzero(keep)
                pd.DataFrame(dict(cell=np.arange(len(idx)), full_cell=idx, end=end[idx])).to_csv(
                    os.path.join(d, 'obs.csv'), index=False)
                json.dump(dict(end_cells={e: int((end[idx] == e).sum()) for e in ends}), open(os.path.join(d,
                                                                                                    'manifest.json'), 'w'))
                for tool in SC.CLAIM1:
                    write_run(os.path.join(SC.PATHS['runs'], 'T9', tag), tool, 'finished',
                              rng.dirichlet([1, 1], size=len(idx)), ends)
            fill_the_matrix('T9', snapf)                    # H1: the matrix's other runs made (failed)
            out = SC.confirmation('T9', cleared=True)
        finally:
            SC.PATHS.clear()
            SC.PATHS.update(paths0)
            SC.NAME_OF.pop('T9', None)
        for tool in SC.CLAIM1:
            ac = out['claim1']['entrants'][tool]['all_cells']
            assert ac['pca'] == tool and ac['umap'] == tool, (tool, ac)
        assert any(r['perturbation'] == 'keep_0.9_0@pca' and r.get('mean_tv_change') is not None
                   for r in out['perturbed'])


def test_truth_against_a_recount():
    """score.truth() on the cytokine experiment against a count written here from the raw GEO files alone (no meta.py,
    snapshot.py or score.py helper): the clones by the clone matrix, the analysed clones at 2 over every end state, the
    set-aside by its hash, the scored cells, each clone's later cells over the fates at L, the strata by (time point,
    library)."""
    import gzip
    import hashlib
    import scipy.io
    d = os.path.join(META.DATA, 'weinreb2020_cytokine_geo')
    stem = os.path.join(d, 'GSM4185644_stateFate_cytokinePerturbation')
    meta = pd.read_csv(stem + '_metadata.txt.gz', sep='\t')
    with gzip.open(stem + '_clone_matrix.mtx.gz', 'rb') as fh:
        C = scipy.io.mmread(fh).tocoo()
    if C.shape[0] != len(meta):
        C = C.T.tocoo()
    clone = np.full(len(meta), '', dtype=object)
    clone[C.row] = C.col.astype(str)
    key = np.where(clone != '', np.char.add('|', clone.astype(str)), '').astype(str)
    day = meta['Time point'].to_numpy(float)
    lab = meta['Cell type annotation'].astype(str).to_numpy()
    libr = meta['Library'].astype(str).to_numpy()
    ends_all = ['Ba', 'Eos', 'Er', 'Ma', 'Mk', 'Mo', 'Neu', 'cDC', 'pDC1', 'pDC2']
    early = (day == 2) & (lab == 'Undifferentiated') & (key != '')
    later = np.isin(day, [4, 6]) & np.isin(lab, ends_all) & (key != '')
    n_later = pd.Series(1, index=key[later]).groupby(level=0).sum()
    analysed = {k for k in set(key[early]) if n_later.get(k, 0) >= 2}
    # section 2.6: '<short>|<cohort>|<label>', the cohort empty here, the key being '|<label>'
    held = {k for k in analysed if int(hashlib.sha256(f'cytokine|{k}'.encode()).hexdigest()[:8], 16) % 4 == 0}
    assert len(analysed - held) >= 50
    scored_cells = np.flatnonzero(early & np.isin(key, sorted(analysed - held)))
    t = SC.truth('C2', 2)
    assert np.array_equal(np.sort(t['rows']), scored_cells), 'the scored cells'
    fates = t['ends']
    order = np.argsort(t['rows'])
    cells_of = pd.Series(np.flatnonzero(later)).groupby(key[later]).apply(list).to_dict()
    for i, row in enumerate(t['rows'][order]):
        idx = np.asarray(cells_of.get(key[row], []), int)
        want = [int((lab[idx] == e).sum()) for e in fates]
        assert list(t['counts'][order][i].astype(int)) == want, (row, want)
        for s, Cs in t['strata_counts'].items():
            dd, lb = s.split('|', 1)
            sel = idx[(day[idx] == float(dd)) & (libr[idx] == lb)]
            assert list(Cs[order][i].astype(int)) == [int((lab[sel] == e).sum()) for e in fates], (row, s)



def test_known_answers_of_the_quantities():
    """Known answers of the quantities the scorer computes, each written here by hand: the plug-in correction of a row
    with a one-cell stratum; the calibration slope and the response index weighting each clone once; the size-weighted
    skill; the earliest third including its tertile's ties; claim 2's quantities over the earliest third only; the
    response index over the cells whose reference change exceeds 0.01; claim 1's ratio as the embedding's change over
    the principal components', each against its own run on all cells."""
    # the plug-in: strata a (one cell, E1) and b (three cells, 2 E1 and 1 E2); pooled y (3/4, 1/4) over n = 4
    v_pool = (3 / 4 * 1 / 4 + 1 / 4 * 3 / 4) * 4 / 3               # with the pooled estimate's factor n / (n - 1)
    want = (1 / 4) ** 2 * v_pool + (3 / 4) ** 2 * (2 / 3 * 1 / 3 * 2) / 2
    got = SC.S.correction_strata_plugin({'a': np.array([[1.0, 0.0]]), 'b': np.array([[2.0, 1.0]])})[0]
    assert abs(got - want) < 1e-12 and abs(want - 0.15625) < 1e-12, (got, want)
    # a truth whose clones differ in size: clone 0 holds four rows
    t = toy_truth(n_clones=150)
    cl = t['clone_of_row']
    with tempfile.TemporaryDirectory() as tmp:
        toy_inputs(tmp, len(t['rows']), {'E1': 50, 'E2': 30, 'E3': 20})
        dpt = np.round(np.linspace(0, 3, len(t['rows']) + 100)) / 3          # ties at the tertile
        np.save(os.path.join(tmp, 'dpt.npy'), dpt)
        snap = SC.Snapshot(tmp)
        rng = np.random.default_rng(9)
        P = rng.dirichlet([2, 2, 2], size=len(t['rows']))
        mhat = rng.dirichlet([3, 3, 3], size=len(t['rows']))
        acc = SC.Accuracy(t, snap, mhat)
        d = dpt[acc.r]
        assert np.array_equal(acc.early, d <= np.quantile(d, 1 / 3)) and (d == np.quantile(d, 1 / 3)).any()
        r = acc.score(P)
        y = t['counts'] / t['n'][:, None]
        w = SC.S.clone_weights(cl)
        assert abs(r['calibration_slope'] - SC.S.calibration_slope(P, y, w)) < 1e-12
        assert abs(SC.S.calibration_slope(P, y, w) - SC.S.calibration_slope(P, y)) > 1e-6
        assert r['c2_early_third']['cells'] == int(acc.early.sum()) < len(t['rows'])
        sm = ((P - y) ** 2).sum(1) - acc.plug
        _, mm = SC.S.by_clone(sm, cl)
        _, mf = SC.S.by_clone(acc.sf, cl)
        nc = SC.S.by_clone(t['n'].astype(float), cl)[1]
        assert abs(r['skill_size_weighted'] - (1 - (nc * mm).sum() / (nc * mf).sum())) < 1e-12
        assert abs((1 - (nc * mm).sum() / (nc * mf).sum()) - (1 - mm.sum() / mf.sum())) > 1e-6
    # the response index: one clone of three cells, one of one; a cell whose reference change is below 0.01
    a = np.array([[0.30, 0.70], [0.30, 0.70], [0.30, 0.70], [0.60, 0.40], [0.005, 0.995]])
    b = np.array([[0.20, 0.80], [0.20, 0.80], [0.20, 0.80], [0.55, 0.45], [0.30, 0.70]])
    clone = np.array([0, 0, 0, 1, 2])
    A = dict(P=a, kept=np.ones(5, bool), run='x', verdict='finished')
    B = dict(P=b, kept=np.ones(5, bool), run='x', verdict='finished')
    f = 0.5
    rec = SC.compare(A, B, clone, 'deplete', 'E1', f, ['E1', 'E2'])
    ref = SC.S.abundance_reference(a[:, 0], f)
    use = np.abs(ref - a[:, 0]) > 0.01
    assert not use[4] and use[:4].all()
    w = SC.S.clone_weights(clone[use])
    want = (w * np.sign(ref[use] - a[use, 0]) * (b[use, 0] - a[use, 0])).sum() / (w * np.abs(ref[use] - a[use, 0])).sum()
    assert abs(rec['response_index'] - want) < 1e-12
    unweighted = (np.sign(ref[use] - a[use, 0]) * (b[use, 0] - a[use, 0])).sum() / np.abs(ref[use] - a[use, 0]).sum()
    assert abs(want - unweighted) > 1e-6
    # claim 1: the 2-D UMAP's scale-free change over the principal components', each against its own run on all cells
    rng = np.random.default_rng(4)
    full = lambda: dict(P=rng.dirichlet([1, 1], size=10), kept=np.ones(10, bool), run='x', verdict='finished')  # noqa
    Fp, Fu = full(), full()
    da = dict(Fp, P=Fp['P'] + 0.01 * rng.normal(size=(10, 2)))
    db = dict(Fu, P=Fu['P'] + 0.03 * rng.normal(size=(10, 2)))
    ds = FakeDS({None: Fp, 'full@umap2': Fu, 'keep_0.9_0@pca': da, 'keep_0.9_0@umap2': db})
    _, _, detail = SC.claim1(ds, draws=(0,))
    want = SC.compare(Fu, db)['scale_free_change'] / SC.compare(Fp, da)['scale_free_change']
    got = detail[SC.CLAIM1[0]]['ratio_per_draw'][0]
    assert abs(got - want) < 1e-12 and abs(want - SC.compare(Fp, db)['scale_free_change'] /
                                           SC.compare(Fp, da)['scale_free_change']) > 1e-6, (got, want)



def test_depleted_ends():
    """The three ends depleted are the three with the most cells, ties by name, as the runs were made: on a manifest
    with ties, and on every built snapshot of tier 1, C7 and tier 2 against the depletion tags of
    benchmark/staged/real_plan.py (the folders the runs are in)."""
    man = dict(ends=['b', 'a', 'd', 'c'], end_cells=dict(a=50, b=50, c=50, d=80))
    assert SC.depleted_ends(man) == ['d', 'a', 'b']
    assert SC.depleted_ends(dict(ends=['x', 'y'], end_cells=dict(x=3, y=9))) == ['y', 'x']
    sys.path.insert(0, os.path.join(ROOT, 'benchmark', 'staged'))
    import real_plan as RP
    seen = 0
    for ds in ('C1', 'C2', 'C3', 'C4', 'C5', 'C7', 'C8', 'T1', 'T2', 'T4', 'T5'):
        f = os.path.join(SC.PATHS['inputs'], f'{ds}_{SC.L}', 'manifest.json')
        if not os.path.exists(f):
            continue
        m = json.load(open(f))
        tags = RP.depletion_tags(m)
        ends = sorted({SC.parse_tag(t)['end'] for t in tags})
        assert ends == sorted(SC.depleted_ends(m)), (ds, ends, SC.depleted_ends(m))
        seen += 1
    assert seen == 11, seen


if __name__ == '__main__':
    for t in (test_truth_synthetic, test_minimum_over_fates, test_medium_allowance, test_cytokine_fate_rule,
              test_rule1_by_message, test_final_exception, test_reader_safety, test_section_6_1_draws,
              test_claim3_values, test_claim1_coverage,
              test_development_half, test_cap, test_strata_pairs, test_reference_at_the_primary_minimum,
              test_tier2_defaults, test_truth_against_a_recount, test_known_answers_of_the_quantities,
              test_depleted_ends,
              test_invivo_design_weights,
              test_tags, test_runs, test_scores_known_answers, test_confirmation_end_to_end):
        t()
        print('ok ', t.__name__, flush=True)
