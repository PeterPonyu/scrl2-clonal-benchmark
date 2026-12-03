"""The mixing ratio's index in the confirmation scorer (benchmark/confirm/score.py: parse_tag's 'mix', mixing_kept,
mixing_draw, mixing_index, mixing_cells and confirmation()'s block; sections 6.1 and 6.3, deviations 6 and 8), on a
synthetic tree in a temporary folder: no dataset and no run of the benchmark is read.
- known answers: a perturbed run at the abundance reference has index 1, one equal to the run on all cells 0, one half
  way 0.5, each against an independent computation (the reference p'_k = p_k w_k / sum_j p_j w_j, the fate with the
  largest clone-weighted sum of |p' - p|, the signed index over the cells whose reference change exceeds 0.01, each
  clone counting once among them);
- the kept fractions from each input's manifest over the snapshot's end populations; the scored population's cells
  alone; a share outside [0, 1] kept as returned (deviation 8);
- section 6.1 over a fraction's draws: a draw covering fewer than half of the scored cells it keeps, a draw without a
  run, fewer than half of the draws left;
- the populations' table is perturb.py's; an unknown cohort, or inputs naming two thinned populations, stop the
  scorer; confirmation() tables the index apart."""
import ast
import inspect
import json
import os
import sys
import tempfile

import numpy as np
import pandas as pd
import pytest

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'benchmark', 'confirm'))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import score as SC  # noqa: E402
import test_confirm_score as TC  # noqa: E402

ENDS = ['Neu', 'Mono', 'Ery']


def tree(tmp, n_clones=40, per=3, seed=0):
    """A snapshot of scored cells (cohorts A and B, the scored population) and unscored cells of both populations
    (cohort LK, the thinned one), with end populations; returns the folders, the truth's rows and clones."""
    rng = np.random.default_rng(seed)
    n_sc = n_clones * per
    n_lk, n_end = 60, 90
    cohort = np.array(['A' if i % 2 else 'B' for i in range(n_sc)] + ['LK'] * n_lk + ['A'] * (n_end // 2)
                      + ['LK'] * (n_end - n_end // 2))
    end = np.array([''] * (n_sc + n_lk) + [ENDS[i % 3] for i in range(n_end)])
    n = len(cohort)
    snap = os.path.join(tmp, 'snapshot')
    os.makedirs(snap)
    pd.DataFrame(dict(cell=np.arange(n), full_cell=np.arange(n), end=end, cohort=cohort)).to_csv(
        os.path.join(snap, 'obs.csv'), index=False)
    rows = np.arange(n_sc)
    clone = np.repeat(np.arange(n_clones), per)
    return dict(snap=snap, rows=rows, clone=clone, n=n, cohort=cohort, end=end, rng=rng)


def mix_input(t, tmp, tag, frac, seed, thinned='Lin-Kit'):
    """A mixing input: the thinned population's unscored cells kept at frac, every other cell kept."""
    rng = np.random.default_rng(seed)
    pop = np.array([SC.MIX_POPULATIONS[c] for c in t['cohort']])
    keep = np.ones(t['n'], bool)
    cand = np.flatnonzero((pop == thinned) & (np.arange(t['n']) >= len(t['rows'])))
    keep[rng.choice(cand, len(cand) - int(round(frac * len(cand))), replace=False)] = False
    d = os.path.join(tmp, 'perturbed', tag)
    os.makedirs(d)
    idx = np.flatnonzero(keep)
    pd.DataFrame(dict(cell=np.arange(len(idx)), full_cell=idx, end=t['end'][idx], cohort=t['cohort'][idx])).to_csv(
        os.path.join(d, 'obs.csv'), index=False)
    with open(os.path.join(d, 'manifest.json'), 'w') as fh:
        json.dump(dict(end_cells={e: int((t['end'][idx] == e).sum()) for e in ENDS}, mix_thinned_population=thinned),
                  fh)
    return idx


def kept_fraction(t, idx):
    return np.array([(t['end'][idx] == e).sum() / (t['end'] == e).sum() for e in ENDS], float)


def by_hand(A, B, w_k, clone):
    """The index written out from section 6.3 (not scores.py's functions)."""
    ref = A * w_k[None, :]
    ref = ref / ref.sum(1, keepdims=True)
    d_ref = ref - A
    _, inv, cnt = np.unique(clone, return_inverse=True, return_counts=True)
    w_all = 1.0 / cnt[inv]
    j = int(np.argmax((w_all[:, None] * np.abs(d_ref)).sum(0)))
    use = np.abs(d_ref[:, j]) > 0.01
    _, inv2, cnt2 = np.unique(clone[use], return_inverse=True, return_counts=True)
    w = 1.0 / cnt2[inv2]
    return float((w * np.sign(d_ref[use, j]) * (B[use, j] - A[use, j])).sum() / (w * np.abs(d_ref[use, j])).sum()), j


def dataset(tmp, t):
    return SC.Dataset(t['snap'], os.path.join(tmp, 'defaults'), os.path.join(tmp, 'perturbed'),
                      os.path.join(tmp, 'runs'), t['rows'], t['clone'], ENDS)


def test_known_answers():
    with tempfile.TemporaryDirectory() as tmp:
        t = tree(tmp)
        rng = t['rng']
        A_file = rng.dirichlet(np.ones(3) * 2, t['n'])
        TC.write_run(os.path.join(tmp, 'defaults'), 'pba', 'finished', A_file, ENDS)
        D = dataset(tmp, t)
        A = A_file[t['rows']]
        for k, (tag, mode) in enumerate((('mix_0.5_0@pca', 'full'), ('mix_0.5_1@pca', 'none'),
                                          ('mix_0.25_0@pca', 'half'))):
            idx = mix_input(t, tmp, tag, 0.5 if '0.5' in tag else 0.25, k)
            w_k = kept_fraction(t, idx)
            ref = A_file * w_k[None, :]
            ref = ref / ref.sum(1, keepdims=True)
            Bf = {'full': ref, 'none': A_file, 'half': A_file + 0.5 * (ref - A_file)}[mode][idx]
            TC.write_run(os.path.join(tmp, 'runs', tag), 'pba', 'finished', Bf, ENDS)
            r = SC.mixing_draw(D, tag, 'pba')
            want, j = by_hand(A, {'full': ref, 'none': A_file, 'half': A_file + 0.5 * (ref - A_file)}[mode][t['rows']],
                              w_k, t['clone'])
            assert np.isclose(r['mixing_index'], want, rtol=1e-12) and r['fate'] == ENDS[j]
            assert np.isclose(r['mixing_index'], {'full': 1.0, 'none': 0.0, 'half': 0.5}[mode], atol=1e-12)
            assert np.allclose(list(r['kept_fraction_by_end'].values()), w_k)
            assert r['covered_in_both'] == 1.0 and r['scored_cells_kept'] == len(t['rows'])


def test_population_shares_as_returned_and_rows():
    with tempfile.TemporaryDirectory() as tmp:
        t = tree(tmp, seed=3)
        rng = t['rng']
        A_file = rng.dirichlet(np.ones(3) * 2, t['n'])
        A_file[t['rows'][30:34]] *= 1.3                      # rows summing above 1, inside the mask: as returned
        A_file[t['rows'][34], 0] = 1.4                        # and a share above 1 (deviation 8 leaves them so)
        TC.write_run(os.path.join(tmp, 'defaults'), 'statot', 'finished', A_file, ENDS)
        D = dataset(tmp, t)
        idx = mix_input(t, tmp, 'mix_0.75_0@pca', 0.75, 0)
        B_file = np.clip(A_file + 0.05 * rng.normal(size=A_file.shape), 1e-3, None)[idx]
        B_file[np.isin(idx, t['rows'][40:46])] = np.nan          # six cells of the population not covered
        TC.write_run(os.path.join(tmp, 'runs', 'mix_0.75_0@pca'), 'statot', 'finished', B_file, ENDS)
        cells = np.arange(len(t['rows'])) >= 30                 # a mask: the first 30 rows are not the population's
        r = SC.mixing_draw(D, 'mix_0.75_0@pca', 'statot', cells)
        pos = {c: i for i, c in enumerate(idx)}
        B = np.array([B_file[pos[c]] for c in t['rows']])
        both = cells & np.all(np.isfinite(B), 1)
        want, j = by_hand(A_file[t['rows']][both], B[both], kept_fraction(t, idx), t['clone'][both])
        assert np.isclose(r['mixing_index'], want, rtol=1e-12) and r['scored_cells_kept'] == int(cells.sum())
        assert np.isclose(r['covered_in_both'], both.sum() / cells.sum())   # over the population's kept cells


def test_section_6_1_over_the_draws():
    with tempfile.TemporaryDirectory() as tmp:
        t = tree(tmp, seed=5)
        rng = t['rng']
        A_file = rng.dirichlet(np.ones(3) * 2, t['n'])
        TC.write_run(os.path.join(tmp, 'defaults'), 'scrl', 'finished', A_file, ENDS)
        D = dataset(tmp, t)
        for s in range(3):
            idx = mix_input(t, tmp, f'mix_0.1_{s}@pca', 0.1, s)
            B = np.clip(A_file + 0.05 * rng.normal(size=A_file.shape), 1e-3, None)[idx]
            if s == 1:                                          # covers 40% of the scored cells it keeps
                sc = np.isin(idx, t['rows'])
                hole = np.flatnonzero(sc)[: int(0.6 * sc.sum())]
                B[hole] = np.nan
            TC.write_run(os.path.join(tmp, 'runs', f'mix_0.1_{s}@pca'), 'scrl', 'finished', B, ENDS)
        out = SC.mixing_index(D, fractions=(0.1,), entrants=('scrl',))['scrl']['0.1']
        assert out['per_draw'][1] is None and 'fewer than half' in out['left_out'][1]
        assert out['value'] == pytest.approx(np.mean([out['per_draw'][0], out['per_draw'][2]]))
        import shutil
        shutil.rmtree(os.path.join(tmp, 'runs', 'mix_0.1_2@pca'))   # a draw without a run: one draw of three left
        out = SC.mixing_index(D, fractions=(0.1,), entrants=('scrl',))['scrl']['0.1']
        assert out['value'] is None and out['left_out'][2] == 'no run'


def test_populations_table_and_refusals():
    src = open(os.path.join(ROOT, 'benchmark', 'confirm', 'perturb.py')).read()
    node = next(n for n in ast.parse(src).body if isinstance(n, ast.Assign) and
                any(getattr(x, 'id', None) == 'MIX_POPULATIONS' for x in n.targets))
    assert ast.literal_eval(node.value) == SC.MIX_POPULATIONS
    assert SC.MIX_FRACTIONS == ast.literal_eval(next(n for n in ast.parse(src).body if isinstance(n, ast.Assign) and
                                                     any(getattr(x, 'id', None) == 'MIX_FRACTIONS'
                                                         for x in n.targets)).value)
    with pytest.raises(ValueError):                     # scored apart: the generic reader refuses a mixing input
        SC.parse_tag('mix_0.75_2@pca')
    with tempfile.TemporaryDirectory() as tmp:
        t = tree(tmp)
        obs = pd.read_csv(os.path.join(t['snap'], 'obs.csv'), keep_default_na=False)
        cells = SC.mixing_cells(t['snap'], t['rows'], 'Lin-Kit')
        assert cells.all()                                     # every scored cell is of cohorts A or B
        obs.loc[0, 'cohort'] = 'X'
        obs.to_csv(os.path.join(t['snap'], 'obs.csv'), index=False)
        with pytest.raises(SC.ScorerError):
            SC.mixing_cells(t['snap'], t['rows'], 'Lin-Kit')
    body = inspect.getsource(SC.confirmation)
    assert "mb = mixing_block(D, inputs, rows, clone)" in body
    # the perturbed records are the matrix's perturbed inputs (H1), which hold no mixing input: scored apart
    assert "for tag, tools in sorted(matrix_perturbed(man['tier'], man).items()):" in body
    man = dict(tier='1', ends=['a', 'b', 'c'], end_cells=dict(a=3, b=2, c=1))
    assert not [t for t in SC.matrix_perturbed('1', man) if t.startswith(('mix_', 'medium_')) or t == 'snapshot']


def test_the_block_and_its_refusals():
    with tempfile.TemporaryDirectory() as tmp:
        t = tree(tmp, seed=7)
        rng = t['rng']
        A_file = rng.dirichlet(np.ones(3) * 2, t['n'])
        TC.write_run(os.path.join(tmp, 'defaults'), 'pba', 'finished', A_file, ENDS)
        D = dataset(tmp, t)
        for s in range(3):
            idx = mix_input(t, tmp, f'mix_0.5_{s}@pca', 0.5, s)
            B = np.clip(A_file + 0.03 * rng.normal(size=A_file.shape), 1e-3, None)[idx]
            TC.write_run(os.path.join(tmp, 'runs', f'mix_0.5_{s}@pca'), 'pba', 'finished', B, ENDS)
        b = SC.mixing_block(D, t['snap'], t['rows'], t['clone'])
        assert b['thinned_population'] == 'Lin-Kit' and b['scored_cells'] == len(t['rows'])
        assert b['entrants']['pba']['0.5']['value'] is not None
        assert all(r['per_draw'] == [None] * 3 for f, r in b['entrants']['pba'].items() if f != '0.5')
        # the re-check from the scored clones: thinning the population with more scored clones stops the scorer
        with pytest.raises(SC.ScorerError):
            SC.mixing_cells(t['snap'], t['rows'], 'Lin-Kit+Sca1hi', t['clone'])
        # a manifest without the thinned population, or two populations named: the scorer stops
        man = os.path.join(tmp, 'perturbed', 'mix_0.5_1@pca', 'manifest.json')
        m = json.load(open(man))
        json.dump({k: v for k, v in m.items() if k != 'mix_thinned_population'}, open(man, 'w'))
        with pytest.raises(SC.ScorerError):
            SC.mixing_block(D, t['snap'], t['rows'], t['clone'])
        json.dump(dict(m, mix_thinned_population='Lin-Kit+Sca1hi'), open(man, 'w'))
        with pytest.raises(SC.ScorerError):
            SC.mixing_block(D, t['snap'], t['rows'], t['clone'])
    with tempfile.TemporaryDirectory() as tmp:                # no mixing input: no block
        t = tree(tmp)
        assert SC.mixing_block(dataset(tmp, t), t['snap'], t['rows'], t['clone']) is None


def test_the_root_and_the_near_singular_note_beside():
    with tempfile.TemporaryDirectory() as tmp:
        t = tree(tmp, seed=9)
        obs = pd.read_csv(os.path.join(t['snap'], 'obs.csv'), keep_default_na=False)
        obs['is_root'] = np.arange(len(obs)) == 3
        obs.to_csv(os.path.join(t['snap'], 'obs.csv'), index=False)
        rng = t['rng']
        A_file = rng.dirichlet(np.ones(3) * 2, t['n'])
        A_file[t['rows'][5]] = [1.2, 0.1, 0.1]               # a value above 1.05 in a run that took the dense inverse
        TC.write_run(os.path.join(tmp, 'defaults'), 'palantir', 'finished', A_file, ENDS, log=SC.DENSE_FALLBACK)
        D = dataset(tmp, t)
        idx = mix_input(t, tmp, 'mix_0.25_0@pca', 0.25, 0)
        o = pd.read_csv(os.path.join(tmp, 'perturbed', 'mix_0.25_0@pca', 'obs.csv'), keep_default_na=False)
        o['is_root'] = o['full_cell'].to_numpy() == 7          # the input's root another cell than the snapshot's
        o.to_csv(os.path.join(tmp, 'perturbed', 'mix_0.25_0@pca', 'obs.csv'), index=False)
        B = np.clip(A_file + 0.03 * rng.normal(size=A_file.shape), 1e-3, None)[idx]
        TC.write_run(os.path.join(tmp, 'runs', 'mix_0.25_0@pca'), 'palantir', 'finished', B, ENDS)
        r = SC.mixing_draw(D, 'mix_0.25_0@pca', 'palantir')
        assert r['root_is_base'] is False
        assert 'reference' in r['near_singular_notes'] and 'perturbed' not in r['near_singular_notes']


if __name__ == '__main__':
    for t in (test_known_answers, test_population_shares_as_returned_and_rows, test_section_6_1_over_the_draws,
              test_populations_table_and_refusals):
        t()
        print('ok ', t.__name__, flush=True)


def ends_thinned(t, tmp, tag, keep_by_end, seed=0):
    """A mixing input whose end populations keep the given fractions (keep_by_end: {end: fraction}), every other cell
    kept: the kept fractions the reference reads (mixing_kept) set exactly."""
    rng = np.random.default_rng(seed)
    keep = np.ones(t['n'], bool)
    for e, f in keep_by_end.items():
        cells = np.flatnonzero(t['end'] == e)
        keep[rng.choice(cells, len(cells) - int(round(f * len(cells))), replace=False)] = False
    d = os.path.join(tmp, 'perturbed', tag)
    os.makedirs(d)
    idx = np.flatnonzero(keep)
    pd.DataFrame(dict(cell=np.arange(len(idx)), full_cell=idx, end=t['end'][idx], cohort=t['cohort'][idx])).to_csv(
        os.path.join(d, 'obs.csv'), index=False)
    with open(os.path.join(d, 'manifest.json'), 'w') as fh:
        json.dump(dict(end_cells={e: int((t['end'][idx] == e).sum()) for e in ENDS}, mix_thinned_population='Lin-Kit'),
                  fh)
    return idx


def test_readings_6_and_7_beside():
    """DEVIATIONS, readings 6 and 7 (2026-11-29), beside the index and conditioning nothing: the fate the choice would
    take over every scored cell of the population with a reference in the run on all cells, against the fate chosen over
    the cells covered in both runs, per draw; for an entrant whose rows are returned as is (Palantir here), the part of
    the denominator the row sums alone give, the row-sum range, and the index with the reference that keeps each row's
    sum, which is the protocol's where rows sum to 1 and gives no change with nothing thinned."""
    with tempfile.TemporaryDirectory() as tmp:
        t = tree(tmp, seed=5)
        n_sc = len(t['rows'])
        A_file = np.tile([1 / 3, 1 / 3, 1 / 3], (t['n'], 1))
        A_file[t['rows'][:60]] = [0.9, 0.05, 0.05]            # the first 60 rows lean to the first end (fate 0) ...
        A_file[t['rows'][60:]] = [0.05, 0.9, 0.05]            # ... the others to the second, which the reference
        A_file[t['rows'][60:]] *= 0.9                          # moves most in the third (rows summing to 0.9, as returned)
        A_norm = A_file / A_file.sum(1, keepdims=True)         # scRL's rows sum to 1
        TC.write_run(os.path.join(tmp, 'defaults'), 'palantir', 'finished', A_file, ENDS)
        TC.write_run(os.path.join(tmp, 'defaults'), 'scrl', 'finished', A_norm, ENDS)
        D = dataset(tmp, t)
        idx = ends_thinned(t, tmp, 'mix_0.5_0@pca', {ENDS[0]: 0.3, ENDS[1]: 0.6})
        idx_b = ends_thinned(t, tmp, 'mix_0.5_1@pca', {ENDS[1]: 0.3}, seed=1)   # a draw thinning the second end instead
        w_k = kept_fraction(t, idx)
        rng = np.random.default_rng(9)
        for tag, ix in (('mix_0.5_0@pca', idx), ('mix_0.5_1@pca', idx_b)):
            for tool, A0 in (('palantir', A_file), ('scrl', A_norm)):
                B_file = np.clip(A0 + 0.03 * rng.normal(size=A0.shape), 1e-3, None)[ix]
                B_file[np.isin(ix, t['rows'][:60])] = np.nan  # the leaning-to-0 cells are not covered here
                TC.write_run(os.path.join(tmp, 'runs', tag), tool, 'finished', B_file, ENDS)
        r = SC.mixing_draw(D, 'mix_0.5_0@pca', 'palantir')
        A = A_file[t['rows']]
        _, inv, cnt = np.unique(t['clone'], return_inverse=True, return_counts=True)
        ref = A * w_k / (A * w_k).sum(1, keepdims=True)
        j0 = int(np.argmax(((1.0 / cnt[inv])[:, None] * np.abs(ref - A)).sum(0)))
        assert r['fate_over_cells_with_a_reference'] == ENDS[j0] == ENDS[0] and r['fate'] != ENDS[0]
        assert r['fate_differs'] is True
        s0, s1 = SC.mixing_draw(D, 'mix_0.5_0@pca', 'scrl'), SC.mixing_draw(D, 'mix_0.5_1@pca', 'scrl')
        assert (s0['fate'], s1['fate']) == (ENDS[2], ENDS[1])    # chosen per draw: another draw, another fate
        # reading 7 by hand over the cells covered in both
        pos = {c: i for i, c in enumerate(idx)}
        B = np.array([np.full(3, np.nan) if c not in pos else np.array(SC.read_shares(os.path.join(tmp, 'runs', 'mix_0.5_0@pca', 'palantir'), ENDS, len(idx))[0][pos[c]]) for c in t['rows']])
        both = np.all(np.isfinite(B), 1)
        p, q, cl = A[both], B[both], t['clone'][both]
        _, invc, cntc = np.unique(cl, return_inverse=True, return_counts=True)
        rc = p * w_k / (p * w_k).sum(1, keepdims=True)
        j = int(np.argmax(((1.0 / cntc[invc])[:, None] * np.abs(rc - p)).sum(0)))
        assert r['fate'] == ENDS[j]                              # the choice over the cells covered in both, by hand
        rp = p * w_k / (p * w_k).sum(1, keepdims=True)
        use = np.abs(rp[:, j] - p[:, j]) > 0.01
        _, inv2, cnt2 = np.unique(cl[use], return_inverse=True, return_counts=True)
        w = 1.0 / cnt2[inv2]
        rs = p.sum(1)
        part = (w * np.abs(p[use, j] / rs[use] - p[use, j])).sum() / (w * np.abs(rp[use, j] - p[use, j])).sum()
        x = r['rows_as_returned']
        assert np.isclose(x['row_sum_part_of_the_denominator'], part, rtol=1e-12) and part > 0
        assert np.allclose(x['row_sum_range'], [rs[use].min(), rs[use].max()]) and np.isclose(rs[use].max(), 0.9)
        r2 = p * w_k * rs[:, None] / (p * w_k).sum(1, keepdims=True)
        _, inv3, cnt3 = np.unique(cl, return_inverse=True, return_counts=True)
        j2 = int(np.argmax(((1.0 / cnt3[inv3])[:, None] * np.abs(r2 - p)).sum(0)))
        u2 = np.abs(r2[:, j2] - p[:, j2]) > 0.01
        _, inv4, cnt4 = np.unique(cl[u2], return_inverse=True, return_counts=True)
        w2 = 1.0 / cnt4[inv4]
        want = (w2 * np.sign(r2[u2, j2] - p[u2, j2]) * (q[u2, j2] - p[u2, j2])).sum() / (w2 * np.abs(r2[u2, j2] - p[u2, j2])).sum()
        assert np.isclose(x['index_with_the_row_sum_kept'], want, rtol=1e-12) and x['fate_with_the_row_sum_kept'] == ENDS[j2]
        assert 'rows_as_returned' not in SC.mixing_draw(D, 'mix_0.5_0@pca', 'scrl')    # scRL's rows are normalised
        # nothing thinned: the protocol's reference moves rows summing to 0.9, the row-sum-keeping one does not
        idx1 = ends_thinned(t, tmp, 'mix_1.0_0@pca', {})
        TC.write_run(os.path.join(tmp, 'runs', 'mix_1.0_0@pca'), 'palantir', 'finished', A_file[idx1], ENDS)
        r1 = SC.mixing_draw(D, 'mix_1.0_0@pca', 'palantir')
        assert r1['rows_as_returned']['index_with_the_row_sum_kept'] is None and r1['mixing_index'] is not None
        # the block counts the draws in which the choice would differ
        b = SC.mixing_block(D, t['snap'], t['rows'], t['clone'])
        c = b['fate_choice_over_cells_with_a_reference_differs']
        assert c['draws'] == sum(1 for tl in b['entrants'] for f, v in b['entrants'][tl].items() for d in v['draws']
                                 if d.get('fate_differs')) and c['draws'] >= 1 and c['note'] != 'none'
