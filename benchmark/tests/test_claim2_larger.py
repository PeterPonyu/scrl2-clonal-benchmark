"""Claim 2 at 49,116 cells in the confirmation scorer (benchmark/confirm/score.py: claim2_values_at and confirmation()'s
'larger'; section 9.2), on a synthetic snapshot and runs in a temporary folder: no dataset and no run of the
benchmark is read.
- each entrant's values at the other size from the run rule 1 gives it there (a CellRank default stopped at its own
  check: its direct-solver remedy), over that snapshot's own earliest third, with the reference trained on its own
  clones, against section 5.7 written out here; an entrant covering less than half of the earliest third, and one with
  no run, have none; the result is decide's 'larger' input exactly (dict(c_ref, spread));
- decide's comparison of the two sizes reads it; confirmation() gives it at the primary minimum, or 'not run'."""
import inspect
import os
import sys
import tempfile
import types

import numpy as np

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'benchmark', 'confirm'))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import score as SC  # noqa: E402
import test_confirm_score as TC  # noqa: E402
from test_claim2_dataset import brute_quantities  # noqa: E402


def test_values_at_another_size():
    t = TC.toy_truth(n_clones=120, seed=6)
    ends = t['ends']
    n = len(t['rows'])
    with tempfile.TemporaryDirectory() as tmp:
        inputs, runs = os.path.join(tmp, f'X_{SC.LARGER}'), os.path.join(tmp, 'runs')
        TC.toy_inputs(inputs, n, {'E1': 50, 'E2': 30, 'E3': 20})
        TC.toy_inputs(os.path.join(tmp, f'X_{SC.L}'), n, {'E1': 50, 'E2': 30, 'E3': 20})   # beside it, the snapshot
        rng = np.random.default_rng(1)                                                    # at L, other components
        y = t['counts'] / t['n'][:, None]
        N = n + 100
        X = rng.normal(size=(N, 5))                        # principal components that carry the truth, so that the
        X[:n, :3] = 5 * y + 0.2 * rng.normal(size=(n, 3))  # reference trained on clones predicts it
        np.save(os.path.join(inputs, 'pca50.npy'), X.astype(np.float32))
        P = {}
        for tool, a in (('palantir', 0.6), ('pba', 0.3), ('stemnet', 0.8), ('cellrank_remedy_direct', 0.5)):
            Q = np.vstack([0.4 / 3 + a * y + 0.05 * rng.random((n, 3)), rng.dirichlet(np.ones(3), 100)])
            P[tool] = Q / Q.sum(1, keepdims=True)
            TC.write_run(runs, tool, 'finished', P[tool], ends)
        TC.write_run(runs, 'cellrank', 'failed (exit 1)', log=TC.tb(TC.NEGATIVE))     # rule 1: the remedy
        Q = P['stemnet'].copy()
        Q[rng.random(N) < 0.7] = np.nan                    # scrl covers about 30%: no value
        TC.write_run(runs, 'scrl', 'finished', Q, ends)
        larger, detail = SC.claim2_values_at(t, inputs, runs)
        assert set(larger) == {'c_ref', 'spread'}          # decide's 'larger' input exactly
        assert detail['runs']['cellrank'] == 'cellrank_remedy_direct' and detail['runs']['fatecompass'] is None
        assert larger['c_ref']['scrl'] is None and 'less than one half' in detail['why_no_value']['scrl']
        assert larger['c_ref']['fatecompass'] is None and larger['c_ref']['statot'] is None
        snap = SC.Snapshot(inputs)
        r = snap.pos(t['rows'])
        dpt = snap.array('dpt.npy')[r]
        early = np.flatnonzero(dpt <= np.quantile(dpt, 1 / 3))
        m = SC.reference(t, snap, t['rows'])
        cl = t['clone_of_row']
        for tool, run in (('palantir', 'palantir'), ('pba', 'pba'), ('stemnet', 'stemnet'),
                          ('cellrank', 'cellrank_remedy_direct')):
            Pt = P[run][r]
            n_of = {c: int((cl[early] == c).sum()) for c in np.unique(cl[early])}
            want = brute_quantities(Pt, y, m, [(i, 1 / n_of[cl[i]]) for i in early])
            assert np.allclose([larger['c_ref'][tool], larger['spread'][tool]], want, rtol=1e-10), tool
        assert detail['scored_cells'] == n and detail['condition']['holds'] in (True, False)
        # point 3: no line over the entrants with a value here alone; each entrant's spread of its run here instead
        assert 'flat_beside' not in detail
        for e in SC.CLAIM23:
            Pe = {'cellrank': P['cellrank_remedy_direct']}.get(e, P.get(e))
            want = None if Pe is None else SC.S.spread(Pe[r]) if e != 'scrl' else None
            if e == 'scrl':
                continue                                    # its own rows with an estimate (its spread is over them)
            assert (detail['spread_all'][e] is None) if want is None else np.isclose(detail['spread_all'][e], want), e
        # decide's comparison reads it beside the values at the limit
        limit = dict(c_ref=dict(larger['c_ref']), spread=dict(larger['spread']))
        cmp = SC.DEC._snapshot_size({'T0': (limit, larger)})
        assert cmp['effects']['D']['datasets'] == 1 and np.isclose(cmp['effects']['D']['limit'],
                                                                   cmp['effects']['D']['larger'])


def test_a_value_only_where_cov_my_is_above_0_there(monkeypatch):
    """R7 (the coordinating session, 2026-11-29): at 49,116 cells an entrant has a value only where Cov(m, y) over the
    earliest third there is above 0 at the point estimate; where it is not, the dataset is not compared; the interval
    condition there is printed beside and not required."""
    t = TC.toy_truth(n_clones=120, seed=6)
    n = len(t['rows'])
    with tempfile.TemporaryDirectory() as tmp:
        inputs, runs = os.path.join(tmp, f'X_{SC.LARGER}'), os.path.join(tmp, 'runs')
        TC.toy_inputs(inputs, n, {'E1': 50, 'E2': 30, 'E3': 20})
        rng = np.random.default_rng(1)
        y = t['counts'] / t['n'][:, None]
        X = rng.normal(size=(n + 100, 5))                  # components that carry the truth, as above
        X[:n, :3] = 5 * y + 0.2 * rng.normal(size=(n, 3))
        np.save(os.path.join(inputs, 'pca50.npy'), X.astype(np.float32))
        for tool in SC.CLAIM23:
            Q = np.vstack([0.4 / 3 + 0.5 * y + 0.05 * rng.random((n, 3)), rng.dirichlet(np.ones(3), 100)])
            TC.write_run(runs, tool, 'finished', Q / Q.sum(1, keepdims=True), t['ends'])
        real = SC.claim2_condition
        monkeypatch.setattr(SC, 'claim2_condition', lambda acc: dict(real(acc), cov_my=-0.01, holds=False))
        larger, detail = SC.claim2_values_at(t, inputs, runs)
        assert all(v is None for v in larger['c_ref'].values()) and all(v is None for v in larger['spread'].values())
        assert detail['compared'] is False and 'not above 0 at the point estimate' in detail['why_no_value']['pba']
        cmp = SC.DEC._snapshot_size({'T0': (dict(c_ref={e: 0.5 for e in SC.CLAIM23},
                                                 spread={e: 0.5 for e in SC.CLAIM23}), larger)})
        assert cmp['effects']['D']['datasets'] == 0                       # not compared
        monkeypatch.setattr(SC, 'claim2_condition', lambda acc: dict(real(acc), cov_my=0.02, holds=False))
        larger, detail = SC.claim2_values_at(t, inputs, runs)             # the interval not above 0: not required
        assert detail['compared'] and detail['condition_interval_beside']['holds'] is False
        assert sum(v is not None for v in larger['c_ref'].values()) >= 3


def test_the_shared_fates_beside():
    """R6 (the coordinating session, 2026-11-29): each size keeps its own fates; beside, the fates at each size and D and
    E at both sizes pooled over the shared fates only (section 5.7's quantities on those fates' columns)."""
    t = TC.toy_truth(n_clones=120, seed=6)
    n = len(t['rows'])
    with tempfile.TemporaryDirectory() as tmp:
        inputs, runs = os.path.join(tmp, f'X_{SC.LARGER}'), os.path.join(tmp, 'runs')
        TC.toy_inputs(inputs, n, {'E1': 50, 'E2': 30, 'E3': 20})
        rng = np.random.default_rng(1)
        y = t['counts'] / t['n'][:, None]
        X = rng.normal(size=(n + 100, 5))
        X[:n, :3] = 5 * y + 0.2 * rng.normal(size=(n, 3))
        np.save(os.path.join(inputs, 'pca50.npy'), X.astype(np.float32))
        P = {}
        for k, tool in enumerate(SC.CLAIM23):
            Q = np.vstack([0.4 / 3 + (0.3 + 0.05 * k) * y + 0.05 * rng.random((n, 3)), rng.dirichlet(np.ones(3), 100)])
            P[tool] = Q / Q.sum(1, keepdims=True)
            TC.write_run(runs, tool, 'finished', P[tool], t['ends'])
        snap = SC.Snapshot(inputs)
        acc = SC.Accuracy(t, snap, SC.reference(t, snap, t['rows']))
        accL = types.SimpleNamespace(ends=['E1', 'E2', 'Eos'], early=acc.early, clone=acc.clone,
                                     y=np.c_[acc.y[:, :2], acc.y[:, 2:]], mhat=np.c_[acc.mhat[:, :2], acc.mhat[:, 2:]])
        sharesL = {e: P[e][snap.pos(t['rows'])] for e in SC.CLAIM23}
        larger, detail = SC.claim2_values_at(t, inputs, runs, at_L=dict(acc=accL, shares=sharesL))
        b = detail['over_the_shared_fates']
        assert b['fates_at_L'] == ['E1', 'E2', 'Eos'] and b['fates_here'] == list(t['ends'])
        assert b['shared'] == ['E1', 'E2'] and 'own fates' in b['note']
        e = SC.CLAIM23[0]
        r = snap.pos(t['rows'])
        sub = np.flatnonzero(acc.early)
        q = SC.SD.c2_quantities(P[e][r][sub][:, :2], acc.y[sub][:, :2], acc.mhat[sub][:, :2],
                                SC.S.clone_weights(acc.clone[sub]))
        assert np.isclose(b['here']['c_ref'][e], q[1]) and np.isclose(b['here']['spread'][e], q[2])
        assert np.isclose(b['here']['D'], 1 - np.median([b['here']['c_ref'][x] for x in b['here']['entrants_D']]))
        assert b['at_L']['D'] is not None and larger == SC.claim2_values_at(t, inputs, runs)[0]   # the values alike


def test_wired_at_the_primary_minimum():
    src = inspect.getsource(SC.confirmation)
    assert "larger, detail = larger_values(ds, matrix, acc, {tl: choice[tl]['P'] for tl in CLAIM23})" in src
    assert "out[key]['larger'] = larger" in src and "out[key]['larger_detail'] = detail" in src
    lv = inspect.getsource(SC.larger_values)          # the list's guard (2026-11-30): the block in its own function
    assert "big = os.path.join(PATHS['inputs'], f'{ds}_{LARGER}')" in lv and "os.path.join(STAGED, 'scale', ds)" in lv
    assert ("return claim2_values_at(truth(ds, PRIMARY, big), big, scale, at_L=dict(acc=acc, shares=shares), "
            "named=named_s)") in lv                                                                 # its own truth
    assert "return DEC.NOT_RUN, None" in lv and SC.LARGER == 49116


if __name__ == '__main__':
    for f in (test_values_at_another_size, test_wired_at_the_primary_minimum):
        f()
        print('ok ', f.__name__)
