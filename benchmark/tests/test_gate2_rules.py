"""Known-answer tests of the rules proposed at gate 2 (plan sections 17 and 19). Synthetic numbers, except the test
that checks that the truth module reproduces the registered scored sets on the two discovery datasets.

Usage  env/matrix/bin/python -I benchmark/tests/test_gate2_rules.py      (prints each check; exits 1 on a failure)
       env/matrix/bin/python -I -m pytest -q benchmark/tests              (a test fails when any of its checks fails)
"""
import json
import os
import sys
import tempfile

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..'))
sys.path.insert(0, os.path.join(HERE, '..', 'stageb'))
import scores as S  # noqa: E402
import truth as T  # noqa: E402
import score_dryrun as SD  # noqa: E402

FAIL = []


def check(name, ok, detail=''):
    print(f"{'ok  ' if ok else 'FAIL'} {name} {detail}")
    if not ok:
        FAIL.append(name)


def stratified_clones(rng, n_clones=4000, K=3, strata=4, het=0.25, mean_size=2.5):
    """Clones whose later cells come from several strata (day x well), each stratum with its own composition around
    the clone's: pi_s ~ Dirichlet(pi / het^2 ...). Sizes are Poisson, so many strata hold 0 or 1 cell."""
    rows = []
    for _ in range(n_clones):
        pi = rng.dirichlet(np.ones(K))
        conc = 1.0 / het ** 2
        pis = rng.dirichlet(pi * conc + 1e-3, size=strata)
        ns = rng.poisson(mean_size, size=strata)
        if ns.sum() < 5:
            continue
        cnt = np.stack([rng.multinomial(ns[s], pis[s]) for s in range(strata)])
        mix = (ns[:, None] * pis).sum(0) / ns.sum()                      # the sampled mixture (the target)
        rows.append((cnt, mix, pis, ns))
    return rows


def expected_errors(pis, ns):
    """Exact expected error of the corrected score (corrected minus target), given each stratum's size n_s and
    composition pi_s, for the pooled correction and for the plug-in rule. With W the clone's mean within-stratum
    variance sum_s (n_s/n) pi_s (1 - pi_s) and B its between-stratum variance sum_s (n_s/n) (pi_s - mix)^2 (per fate):
    the observed composition has variance W/n; the pooled correction estimates W/n + B/(n - 1); the pooled estimate
    plugged into a one-cell stratum estimates W + n B/(n - 1), where that stratum's term needs pi_s (1 - pi_s)."""
    n = ns.sum()
    w = ns / n
    mix = (w[:, None] * pis).sum(0)
    W = (w[:, None] * pis * (1 - pis)).sum(0)
    B = (w[:, None] * (pis - mix) ** 2).sum(0)
    pooled = -float(B.sum() / (n - 1))
    plug = -float(sum((W + n * B / (n - 1) - pis[s] * (1 - pis[s])).sum() for s in range(len(ns)) if ns[s] == 1) / n ** 2)
    return pooled, plug


def test_single_cell_stratum_rule():
    """Paired errors per clone (corrected score minus the target, the squared distance to the sampled mixture), so the
    comparison is not swamped by the spread of the target itself. Expected, exactly (expected_errors): the stratified
    correction is unbiased on the rows it can correct; the pooled one over-corrects by B/(n - 1); the plug-in
    over-corrects slightly on the rows with a one-cell stratum (independent review, finding 8: an earlier version of
    this test called it unbiased, with too few clones to see the difference)."""
    rng = np.random.default_rng(0)
    rows = stratified_clones(rng, n_clones=200000, K=3, het=0.6)
    by_s = {s: np.array([r[0][s] for r in rows], float) for s in range(4)}
    counts = np.sum([by_s[s] for s in by_s], axis=0)
    mix = np.array([r[1] for r in rows])
    exp_pool, exp_plug = np.array([expected_errors(r[2], r[3]) for r in rows]).T
    p = np.tile(np.array([0.5, 0.3, 0.2]), (len(rows), 1))
    target = ((p - mix) ** 2).sum(1)
    n = counts.sum(1)
    y = counts / n[:, None]
    raw = ((p - y) ** 2).sum(1)
    e_pool = raw - S.correction_pooled(y, n) - target
    e_strat = raw - S.correction_strata(by_s) - target
    e_plug = raw - S.correction_strata_plugin(by_s) - target
    one = np.isnan(e_strat)
    se = lambda e: e.std() / np.sqrt(len(e))
    check('single-cell strata are common in the simulation', one.mean() > 0.2, f'{one.mean():.2f} of rows')
    check('the exact stratified correction is unbiased on the rows it can correct',
          abs(e_strat[~one].mean()) < 3 * se(e_strat[~one]), f'bias {e_strat[~one].mean():+.5f}')
    check('the pooled correction over-corrects by B/(n - 1), as expected',
          abs(e_pool.mean() - exp_pool.mean()) < 3 * se(e_pool),
          f'mean error {e_pool.mean():+.5f} (se {se(e_pool):.5f}); expected {exp_pool.mean():+.5f}')
    check('the plug-in rule: its error is the expected small over-correction',
          abs(e_plug.mean() - exp_plug.mean()) < 3 * se(e_plug),
          f'mean error {e_plug.mean():+.5f} (se {se(e_plug):.5f}); expected {exp_plug.mean():+.5f}')
    check('the plug-in rule on the rows with a one-cell stratum: the expected over-correction',
          abs(e_plug[one].mean() - exp_plug[one].mean()) < 3 * se(e_plug[one]),
          f'mean error {e_plug[one].mean():+.5f} (se {se(e_plug[one]):.5f}); expected {exp_plug[one].mean():+.5f}')
    check('the plug-in over-corrects far less than the pooled correction', abs(exp_plug.mean()) <
          0.25 * abs(exp_pool.mean()), f'{exp_plug.mean():+.5f} against {exp_pool.mean():+.5f}')


def test_plugin_overcorrection_estimate():
    """The plug-in rule's over-correction, estimated from the data's own strata (scores.plugin_overcorrection, which
    the scorer prints per dataset as a share of the floor's score), against its exact expectation in simulated clones,
    at two levels of between-stratum variance (plan, section 21)."""
    for het in (0.6, 0.3):
        rng = np.random.default_rng(5)
        rows = stratified_clones(rng, n_clones=60000, K=3, het=het)
        by_s = {s: np.array([r[0][s] for r in rows], float) for s in range(4)}
        exact = -np.mean([expected_errors(r[2], r[3])[1] for r in rows])
        est = S.plugin_overcorrection(by_s)[0].mean()
        check(f'plug-in over-correction estimated from the data (between-stratum spread {het})',
              abs(est - exact) < 0.15 * exact, f'{est:.5f} against the exact {exact:.5f}')


def test_fill_rule():
    rng = np.random.default_rng(2)
    n, K = 600, 2
    y = rng.dirichlet([1, 1], size=n)
    counts = np.round(y * 20)
    counts[counts.sum(1) < 2, 0] += 2
    floor = counts.sum(0) / counts.sum()
    p = np.clip(y + rng.normal(0, 0.1, size=y.shape), 0.01, None)
    p /= p.sum(1, keepdims=True)
    miss = rng.random(n) < 0.4
    P = p.copy()
    P[miss] = np.nan
    F, cov = T.fill_missing(P, floor)
    check('fill: covered rows unchanged, missing rows get the floor', np.allclose(F[cov], p[cov]) and
          np.allclose(F[~cov], floor) and np.array_equal(cov, ~miss))
    sm, _ = S.corrected_brier(F, counts)
    sf, _ = S.corrected_brier(np.tile(floor, (n, 1)), counts)
    skill_primary = S.skill(sm, sf)
    skill_cov = S.skill(sm[cov], sf[cov])
    expect = skill_cov * sf[cov].sum() / sf.sum()
    check('fill, the cell as the unit: primary skill = covered skill x the covered share of the floor score (exact)',
          abs(skill_primary - expect) < 1e-12, f'{skill_primary:.6f} vs {expect:.6f}')
    # The scorer's unit is the clone (score_dryrun.clone_skill): a filled cell scores as the floor exactly, so the
    # primary skill is the covered cells' gain over the floor, counted in each clone by its covered share, over the
    # floor's total: sum_c rho_c (F_c^cov - M_c^cov) / sum_c F_c (independent review, finding 7).
    clone = rng.integers(0, 90, n)
    prim = SD.clone_skill(sm, sf, clone)
    u = np.unique(clone)
    gain = sum(cov[clone == c].mean() * (sf[(clone == c) & cov].mean() - sm[(clone == c) & cov].mean())
               for c in u if cov[clone == c].any())
    want = gain / np.array([sf[clone == c].mean() for c in u]).sum()
    check('fill, the clone as the unit (the scorer): primary skill = covered gain x covered share per clone / floor',
          abs(prim - want) < 1e-12, f'{prim:.6f} vs {want:.6f}')
    check('fill, the clone as the unit: not the cell-level identity in general', abs(prim - expect) > 1e-6,
          f'{prim:.6f} vs {expect:.6f}')


def test_fill_moves_slope_cref_response():
    """A filled constant moves the calibration slope, c_ref and the response index; over covered cells they recover
    the truth. So they are computed over covered cells, with the share covered beside (gate-2 proposal)."""
    rng = np.random.default_rng(3)
    n = 20000
    y1 = rng.uniform(0.05, 0.95, n)
    Y = np.column_stack([y1, 1 - y1])
    b_true = 0.6                                                         # predictions compressed toward 0.5
    p1 = 0.5 + b_true * (y1 - 0.5)
    P = np.column_stack([p1, 1 - p1])
    floor = np.array([0.8, 0.2])
    miss = rng.random(n) < 0.3
    Pm = P.copy()
    Pm[miss] = np.nan
    F, cov = T.fill_missing(Pm, floor)
    slope_true = S.calibration_slope(P, Y)
    slope_cov = S.calibration_slope(F[cov], Y[cov])
    slope_fill = S.calibration_slope(F, Y)
    check('slope over covered cells recovers the full-coverage slope', abs(slope_cov - slope_true) < 0.02,
          f'{slope_cov:.3f} vs {slope_true:.3f}')
    check('slope with filled cells is moved', abs(slope_fill - slope_true) > 0.1, f'{slope_fill:.3f}')
    M = Y + rng.normal(0, 0.05, Y.shape)                                 # a sharp reference
    c_true = S.c_ref(P, Y, M)
    c_cov = S.c_ref(F[cov], Y[cov], M[cov])
    c_fill = S.c_ref(F, Y, M)
    check('c_ref over covered cells recovers its full-coverage value', abs(c_cov - c_true) < 0.02,
          f'{c_cov:.3f} vs {c_true:.3f}')
    check('c_ref with filled cells is moved', abs(c_fill - c_true) > 0.05, f'{c_fill:.3f} vs {c_true:.3f}')
    f = 0.5
    before = P[:, 0]
    ref = S.abundance_reference(before, f)
    resp = rng.uniform(0, 1, n)                                          # each cell follows abundance in part
    after = before + resp * (ref - before)
    r_true = S.response_index(before, after, ref)
    b2, a2 = before.copy(), after.copy()
    b2[miss], a2[miss] = floor[0], floor[0]                             # filled in both runs: no change
    r_fill = S.response_index(b2, a2, S.abundance_reference(b2, f))
    r_cov = S.response_index(before[~miss], after[~miss], ref[~miss])
    check('response index over cells covered in both runs: unbiased when cells are missed at random',
          abs(r_cov - r_true) < 0.01, f'{r_cov:.3f} vs {r_true:.3f}')
    check('response index with filled cells is pulled toward 0', r_fill < r_true - 0.05, f'{r_fill:.3f}')


def by_cell_reference(X, y, folds=5, k=15, seed=0):
    """A deliberately wrong reference, cross-fitted by cell instead of by clone: the control of the leak test."""
    from sklearn.neighbors import NearestNeighbors
    f = np.random.default_rng(seed).permutation(len(X)) % folds
    out = np.full_like(y, np.nan)
    for q in range(folds):
        tr, te = f != q, f == q
        idx = NearestNeighbors(n_neighbors=k).fit(X[tr]).kneighbors(X[te], return_distance=False)
        out[te] = y[tr][idx].mean(1)
    return out


def test_clone_reference_no_leak():
    """Sister cells close in state, and a clone's composition unrelated to state otherwise: a reference that lets a
    cell's sisters inform its prediction gains skill from the clone label alone. Cross-fitted by clone it must not; a
    version cross-fitted by cell must, or the test could not see a leak (independent review, finding 6)."""
    rng = np.random.default_rng(4)
    n_cl, per = 300, 6
    clone = np.repeat(np.arange(n_cl), per)
    X = rng.normal(size=(n_cl, 5))[clone] + 0.05 * rng.normal(size=(n_cl * per, 5))   # sisters close in state
    yc = rng.dirichlet([1, 1], size=n_cl)                                # composition unrelated to state
    y = yc[clone]
    floor = y.mean(0)
    s_floor = ((floor - y) ** 2).sum(1)
    m = T.clone_reference(X, y, clone, folds=5, k=15)
    skl = 1 - ((m - y) ** 2).sum(1).mean() / s_floor.mean()
    leak = by_cell_reference(X, y)
    skl_leak = 1 - ((leak - y) ** 2).sum(1).mean() / s_floor.mean()
    check('reference trained on clones: no skill when only the clone label would carry fate (no leak)', skl < 0.02,
          f'skill {skl:+.3f}')
    check('control: the same reference cross-fitted by cell leaks', skl_leak > 0.1, f'skill {skl_leak:+.3f}')
    y2 = np.column_stack([1 / (1 + np.exp(-2 * X[:, 0])), 1 - 1 / (1 + np.exp(-2 * X[:, 0]))])
    m2 = T.clone_reference(X, y2, clone, folds=5, k=15)
    skl2 = 1 - ((m2 - y2) ** 2).sum(1).mean() / ((y2.mean(0) - y2) ** 2).sum(1).mean()
    check('reference trained on clones: high skill when state determines fate', skl2 > 0.6, f'skill {skl2:+.3f}')


def test_truth_reproduces_registered_sets():
    t = T.load('celltag')
    check('CellTag scored set as registered (1,834 cells, 49 clones)', (t['scored_cells'], t['scored_clones']) ==
          (1834, 49), str((t['scored_cells'], t['scored_clones'])))
    reg = np.load(os.path.join(T.ROOT, 'results', 'matrix', 'units', 'celltag', 'matched', 'full.npz'),
                  allow_pickle=False)['cells']
    check('CellTag: the same cells as the registered matrix\'s full unit', np.array_equal(np.sort(reg), t['rows']))
    saved = T.DATASETS['larry']['cohort']
    try:
        T.DATASETS['larry']['cohort'] = None
        u = T.load('larry')
    finally:
        T.DATASETS['larry']['cohort'] = saved
    check('LARRY scored set as registered without the cohort split (785 cells, 535 clones)',
          (u['scored_cells'], u['scored_clones']) == (785, 535), str((u['scored_cells'], u['scored_clones'])))
    with open(os.path.join(T.ROOT, 'results', 'matrix', 'splits', 'larry_clones.json')) as fh:
        split = json.load(fh)
    raw = T.read_obs('larry')['clone'][u['rows']]
    held = np.isin(raw, split['heldout'])
    check('LARRY: the clones of the registered split, and its held-out half (404 cells, 268 clones; '
          'PREREGISTRATION.md section 1.6)', set(raw.tolist()) == set(split['development']) | set(split['heldout'])
          and (int(held.sum()), len(np.unique(raw[held]))) == (404, 268), f'{int(held.sum())} cells')
    v = T.load('larry')
    check('LARRY with clones within a cohort (section 17)', v['clones_split_by_cohort'] > 0,
          f"{v['scored_cells']} cells, {v['scored_clones']} clones, {v['clones_split_by_cohort']} labels split")


def test_read_shares():
    """The scorer's reader: fates reordered by name, CSV with blanks as no estimate, and refusals (wrong number of
    rows; a fate that is not one of the dataset's ends) instead of silent changes (independent review, finding 12)."""
    ends = ['A', 'B']
    with tempfile.TemporaryDirectory() as d:
        _read_shares_checks(d, ends)


def _read_shares_checks(d, ends):
    P = np.array([[0.2, 0.8], [0.6, 0.4], [0.5, 0.5]])
    np.savez(os.path.join(d, 'shares.npz'), shares=P[:, ::-1], fates=np.array(['B', 'A']))
    check('reader: fates put in the dataset\'s order', np.allclose(SD.read_shares(d, ends, 3), P))
    for bad, why in ((dict(shares=P, fates=np.array(['A', 'B'])), 4), (dict(shares=np.c_[P, P[:, :1]],
                                                                           fates=np.array(['A', 'B', 'Other'])), 3)):
        np.savez(os.path.join(d, 'shares.npz'), **bad)
        try:
            SD.read_shares(d, ends, why)
            ok = False
        except ValueError:
            ok = True
        check(f'reader refuses {"a wrong number of rows" if why == 4 else "a fate outside the ends"}', ok)
    os.remove(os.path.join(d, 'shares.npz'))
    with open(os.path.join(d, 'shares.csv'), 'w') as fh:
        fh.write('cell,A,B\n0,0.2,0.8\n2,,\n')
    Q = SD.read_shares(d, ends, 3)
    check('reader: CSV rows by cell, blanks and absent cells as no estimate',
          np.allclose(Q[0], [0.2, 0.8]) and np.isnan(Q[1]).all() and np.isnan(Q[2]).all())


def main():
    for t in (test_single_cell_stratum_rule, test_plugin_overcorrection_estimate, test_fill_rule, test_fill_moves_slope_cref_response,
              test_clone_reference_no_leak, test_truth_reproduces_registered_sets, test_read_shares):
        t()
    print('FAILED: ' + ', '.join(FAIL) if FAIL else 'all checks passed')
    return 1 if FAIL else 0


if __name__ == '__main__':
    sys.exit(main())
