"""Round 8, claim 2's bottleneck: why the clone-trained reference has no skill in the earliest third, on the stored
timing simulation (post hoc, outside the protocol; plan in
results/benchmark/beside/round8/claim2_reference_diagnosis/PLAN.md, written before this code).

Reads only the 240 stored base members of benchmark/beside/timing.py (results/benchmark/beside/timing/sims/) and its
recorded scores; no method is run and no real data is read. The reference's earliest-third skill is rebuilt as
score.claim2_table1 computes it and must equal the record of every member (gate) before anything new is reported.

  env/matrix/bin/python -I benchmark/beside/round8/claim2_reference_diagnosis.py
Writes results/benchmark/beside/round8/claim2_reference_diagnosis/{analysis.json,REPORT.md}.
"""
import json
import os
import sys
import time

import numpy as np
from sklearn.linear_model import RidgeCV
from sklearn.neighbors import NearestNeighbors

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import common as C  # noqa: E402

SC, S, T = C.SC, C.S, C.T
TIMING = os.path.join(C.OUT, 'timing')
SIMS, SCORES = os.path.join(TIMING, 'sims'), os.path.join(TIMING, 'scores')
OUT = os.path.join(C.OUT, 'round8', 'claim2_reference_diagnosis')
FAMILIES = (('wf', 's', (0.0, 0.195, 0.39, 1.0)), ('diff', 'v', (0.0, 0.295, 0.59, 1.0)))
LEVELS = ('hidden', 'intermediate', 'calibrated', 'higher')
DEPTHS = (0.5, 1.0, 2.0)
SEEDS = range(1101, 1111)
ALPHAS = 10.0 ** np.arange(-2, 5)
TOL = 1e-9


def cell_name(fam, prefix, v, d):
    return f'{fam}_{prefix}{int(round(v * 1000)):04d}_d{int(round(d * 100)):03d}'


def folds_of(clone, folds=5, seed=0):
    u = np.unique(clone)
    fold_of = dict(zip(np.random.default_rng(seed).permutation(u), np.arange(len(u)) % folds))
    return np.array([fold_of[c] for c in clone])


def knn_pair(X, y, e, clone, k=15):
    """The reference (T.clone_reference's folds and neighbours) and the same neighbours averaging e instead of y."""
    f = folds_of(clone)
    m, m0 = np.full_like(y, np.nan), np.full_like(y, np.nan)
    for q in range(5):
        tr, te = f != q, f == q
        if not te.any():
            continue
        nn = NearestNeighbors(n_neighbors=min(k, int(tr.sum()))).fit(X[tr])
        idx = nn.kneighbors(X[te], return_distance=False)
        m[te] = y[tr][idx].mean(1)
        m0[te] = e[tr][idx].mean(1)
    return m, m0


def ridge_ref(X, y, clone):
    f = folds_of(clone)
    out = np.full_like(y, np.nan)
    for q in range(5):
        tr, te = f != q, f == q
        if not te.any():
            continue
        r = RidgeCV(alphas=ALPHAS).fit(X[tr], y[tr])
        p = np.clip(r.predict(X[te]), 0, None)
        s = p.sum(1, keepdims=True)
        out[te] = np.where(s > 0, p / np.where(s > 0, s, 1), 1.0 / y.shape[1])
    return out


def constant_ref(y, clone):
    f = folds_of(clone)
    u, first = np.unique(clone, return_index=True)
    yc, fc = y[first], f[first]
    out = np.empty_like(y)
    for q in range(5):
        out[f == q] = yc[fc != q].mean(0)
    return out


def skill(P, y, counts, clone, sel, floor):
    """score.claim2_table1's skill over sel: noise-corrected Brier (pooled correction) against the floor, by clone."""
    corr = S.correction_pooled(y[sel], counts[sel].sum(1))
    _, mm = S.by_clone(((P[sel] - y[sel]) ** 2).sum(1) - corr, clone[sel])
    _, mf = S.by_clone(((floor[None, :] - y[sel]) ** 2).sum(1) - corr, clone[sel])
    return float(1 - mm.mean() / mf.mean()) if mf.mean() != 0 else None


def sqerr(P, target, clone, sel):
    """Clone-weighted mean squared error (summed over fates) against target over sel."""
    _, v = S.by_clone(((P[sel] - target[sel]) ** 2).sum(1), clone[sel])
    return float(v.mean())


def signal_var(e, clone, sel):
    u, first = np.unique(clone[sel], return_index=True)
    ec = e[sel][first]
    return float(((ec - ec.mean(0)) ** 2).sum(1).mean())


def member(name, recorded):
    folder = os.path.join(SIMS, name)
    snap = SC.Snapshot(folder)
    ends = list(SC.read_manifest(folder)['ends'])
    with np.load(os.path.join(folder, 'truth.npz'), allow_pickle=False) as z:
        rows, counts, clone = np.asarray(z['scored'], int), np.asarray(z['counts'], float), np.asarray(z['clone_of_scored'])
        x = np.asarray(z['p_true'], float)[rows]
        ec = np.asarray(z['expected_counts'], float)
        assert [str(v) for v in z['fates']] == ends
    y = counts / counts.sum(1, keepdims=True)
    es = ec.sum(1, keepdims=True)
    e = np.where(es > 0, ec / np.where(es > 0, es, 1), y)
    X = snap.array('pca50.npy')[rows]
    m_ref = T.clone_reference(X, y, clone)
    m, m0 = knn_pair(X, y, e, clone)
    assert np.allclose(m, m_ref, atol=1e-12, equal_nan=True)
    dpt = snap.array('dpt.npy')[rows]
    early = dpt <= np.quantile(dpt, 1 / 3)
    floor = snap.floor(ends)
    s_ref = skill(m_ref, y, counts, clone, early, floor)
    if recorded is None or s_ref is None or not abs(s_ref - recorded) <= TOL:
        raise C.Mismatch(f'{name}: rebuilt earliest-third skill {s_ref!r}, recorded {recorded!r}')
    rr = ridge_ref(X, y, clone)
    cc = constant_ref(y, clone)
    fl = np.tile(floor, (len(y), 1))
    out = dict(member=name, scored_cells=int(len(rows)), early_cells=int(early.sum()),
               early_clones=int(len(np.unique(clone[early]))),
               later_cells_per_early_clone=float(S.by_clone(counts[early].sum(1), clone[early])[1].mean()),
               skill=dict(reference=s_ref, oracle_expected=skill(e, y, counts, clone, early, floor),
                          oracle_p_true=skill(x, y, counts, clone, early, floor),
                          knn_noise_free=skill(m0, y, counts, clone, early, floor),
                          ridge=skill(rr, y, counts, clone, early, floor),
                          constant=skill(cc, y, counts, clone, early, floor),
                          reference_all=skill(m_ref, y, counts, clone, np.ones(len(y), bool), floor),
                          ridge_all=skill(rr, y, counts, clone, np.ones(len(y), bool), floor)),
               error=dict(reference=sqerr(m_ref, e, clone, early), knn_noise_free=sqerr(m0, e, clone, early),
                          label_noise=sqerr(m_ref, m0, clone, early), ridge=sqerr(rr, e, clone, early),
                          p_true=sqerr(x, e, clone, early),
                          floor=sqerr(fl, e, clone, early), constant=sqerr(cc, e, clone, early),
                          signal_variance=signal_var(e, clone, early)))
    return out


def med(vals):
    v = [x for x in vals if x is not None and np.isfinite(x)]
    return float(np.median(v)) if v else None


def main():
    started = time.strftime('%Y-%m-%d %H:%M:%S')
    cells, n_checked = [], 0
    for fam, prefix, levels in FAMILIES:
        for lv_name, v in zip(LEVELS, levels):
            for d in DEPTHS:
                cn = cell_name(fam, prefix, v, d)
                with open(os.path.join(SCORES, f'{cn}.json')) as fh:
                    rec = json.load(fh)
                per_seed = rec['unequalised']['per_seed']
                members = []
                for s in SEEDS:
                    name = f'{cn}_r{s}'
                    recorded = per_seed[name]['claim2']['table1']['skill_early']
                    members.append(member(name, recorded))
                    n_checked += 1
                keys_s = members[0]['skill'].keys()
                keys_e = members[0]['error'].keys()
                cells.append(dict(cell=cn, family='Wright-Fisher' if fam == 'wf' else 'diffusion', level=lv_name,
                                  visibility=v, depth=d,
                                  median_skill={k: med([m['skill'][k] for m in members]) for k in keys_s},
                                  seeds_above_zero={k: int(sum((m['skill'][k] or -1) > 0 for m in members))
                                                    for k in keys_s},
                                  median_error={k: med([m['error'][k] for m in members]) for k in keys_e},
                                  label_noise_exceeds_signal=int(sum(m['error']['label_noise'] >
                                                                     m['error']['signal_variance'] for m in members)),
                                  median_early_clones=med([m['early_clones'] for m in members]),
                                  median_later_cells_per_early_clone=med([m['later_cells_per_early_clone']
                                                                          for m in members]),
                                  members=members))
    def rng(key, sub='median_skill', where=lambda c: True):
        vals = [c[sub][key] for c in cells if where(c) and c[sub][key] is not None]
        return [min(vals), max(vals)] if vals else None
    summary = dict(members_checked=n_checked, cells=len(cells),
                   reference_range=rng('reference'), oracle_expected_range=rng('oracle_expected'),
                   oracle_p_true_range=rng('oracle_p_true'), knn_noise_free_range=rng('knn_noise_free'),
                   ridge_range=rng('ridge'), constant_range=rng('constant'),
                   cells_ridge_median_above_zero=int(sum((c['median_skill']['ridge'] or -1) > 0 for c in cells)),
                   cells_knn_noise_free_median_above_zero=int(sum((c['median_skill']['knn_noise_free'] or -1) > 0
                                                                  for c in cells)),
                   cells_oracle_expected_median_above_zero=int(sum((c['median_skill']['oracle_expected'] or -1) > 0
                                                                   for c in cells)),
                   cells_label_noise_above_signal_in_most_seeds=int(sum(c['label_noise_exceeds_signal'] >= 6
                                                                        for c in cells)),
                   label_noise_range=rng('label_noise', 'median_error'),
                   signal_variance_range=rng('signal_variance', 'median_error'),
                   p_true_share_of_signal_variance_explained=[
                       min(1 - c['median_error']['p_true'] / c['median_error']['signal_variance'] for c in cells),
                       max(1 - c['median_error']['p_true'] / c['median_error']['signal_variance'] for c in cells)],
                   visible_cells=[c['cell'] for c in cells if c['level'] in ('calibrated', 'higher')])
    vis = [c for c in cells if c['level'] in ('calibrated', 'higher')]
    summary['visible'] = dict(
        reference=rng('reference', where=lambda c: c in vis),
        oracle_expected=rng('oracle_expected', where=lambda c: c in vis),
        knn_noise_free=rng('knn_noise_free', where=lambda c: c in vis),
        ridge=rng('ridge', where=lambda c: c in vis),
        ridge_cells_above_zero=int(sum((c['median_skill']['ridge'] or -1) > 0 for c in vis)),
        knn_noise_free_cells_above_zero=int(sum((c['median_skill']['knn_noise_free'] or -1) > 0 for c in vis)),
        ridge_seed_counts=[c['seeds_above_zero']['ridge'] for c in vis],
        knn_noise_free_seed_counts=[c['seeds_above_zero']['knn_noise_free'] for c in vis])
    out = dict(generated=time.strftime('%Y-%m-%d %H:%M:%S'), started=started, post_hoc_outside_protocol=True,
               real_data_read=False, plan='PLAN.md', summary=summary, cells=cells)
    C.write_json(os.path.join(OUT, 'analysis.json'), out)
    md = ['# Round 8: the clone-trained reference in the earliest third (post hoc, stored timing simulation)', '',
          f'Generated {out["generated"]} from `analysis.json`; plan in `PLAN.md`. The 240 stored base members of the '
          'timing simulation; the reference\'s earliest-third skill was rebuilt and matched the record on every member '
          'before anything else was computed. Skills: noise-corrected Brier (pooled correction) against the floor, '
          'earliest third, each clone once; medians over ten seeds (count of seeds above zero in brackets). Errors: '
          'squared error against the clone\'s expected composition e, medians over seeds.', '',
          '| cell | level | depth | reference | oracle e | oracle p_true | noise-free kNN | ridge | constant | '
          'err ref | err noise-free kNN | label noise | err p_true | Var(e) | err floor |', '|---' * 16 + '|']
    for c in cells:
        ms, sa, me = c['median_skill'], c['seeds_above_zero'], c['median_error']
        def f(k):
            return f"{ms[k]:+.3f} ({sa[k]})" if ms[k] is not None else '—'
        md.append(f"| {c['cell']} | {c['level']} | {c['depth']} | {f('reference')} | {f('oracle_expected')} | "
                  f"{f('oracle_p_true')} | {f('knn_noise_free')} | {f('ridge')} | {f('constant')} | "
                  f"{me['reference']:.4f} | {me['knn_noise_free']:.4f} | {me['label_noise']:.4f} | "
                  f"{me['p_true']:.4f} | {me['signal_variance']:.4f} | {me['floor']:.4f} |")
    md += ['', '## Summary', '', '```', json.dumps(C.jsonable(summary), indent=1), '```']
    with open(os.path.join(OUT, 'REPORT.md'), 'w') as fh:
        fh.write('\n'.join(md) + '\n')
    print(json.dumps(C.jsonable(summary), indent=1))


if __name__ == '__main__':
    main()
