"""Round 8, recalibration: the fitted linear weights and a temperature-and-bias alternative (post hoc, outside the
protocol; plan in results/benchmark/beside/round8/recalibration_temperature/PLAN.md, written before this code).

The folds, anchors, fills and the linear mix are those of manuscript_benchmark/reviews/round3_2026_12_02/calibration.py,
imported; its seed-0 gains over the constant are reproduced for all 52 pairs before anything new is reported. No method
is run; reserved clones are never read.

  env/matrix/bin/python -I benchmark/beside/round8/recalibration_temperature.py
Writes results/benchmark/beside/round8/recalibration_temperature/{analysis.json,REPORT.md}.
"""
import importlib.util
import json
import os
import sys
import time

import numpy as np
from scipy.optimize import minimize

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..', '..'))
R3 = os.path.join(ROOT, 'manuscript_benchmark', 'reviews', 'round3_2026_12_02')
spec = importlib.util.spec_from_file_location('calibration_round3', os.path.join(R3, 'calibration.py'))
CAL = importlib.util.module_from_spec(spec)
spec.loader.exec_module(CAL)
C, constant = CAL.C, CAL.constant
OUT = os.path.join(C.OUT, 'round8', 'recalibration_temperature')
SEEDS = range(21)
EPS = 1e-6
TIE = 1e-12


def fit_temperature(L, y, w, anchor):
    """beta in [0, 20] and biases (first fate 0) minimising sum_i w_i ||softmax(beta L_i + b) - y_i||^2; the better of
    the identity and constant starts."""
    K = L.shape[1]

    def f(theta):
        z = theta[0] * L + np.concatenate([[0.0], theta[1:]])
        z = z - z.max(1, keepdims=True)
        q = np.exp(z)
        q /= q.sum(1, keepdims=True)
        r = q - y
        loss = float(w @ (r ** 2).sum(1))
        gq = 2.0 * w[:, None] * r
        gz = q * (gq - (gq * q).sum(1, keepdims=True))
        return loss, np.concatenate([[float((gz * L).sum())], gz.sum(0)[1:]])

    la = np.log(np.clip(anchor, EPS, None))
    starts = (np.concatenate([[1.0], np.zeros(K - 1)]), np.concatenate([[0.0], la[1:] - la[0]]))
    best = None
    for x0 in starts:
        res = minimize(f, x0, jac=True, method='L-BFGS-B', bounds=[(0.0, 20.0)] + [(None, None)] * (K - 1))
        if best is None or res.fun < best.fun:
            best = res
    return best.x


def apply_temperature(L, theta):
    z = theta[0] * L + np.concatenate([[0.0], theta[1:]])
    z = z - z.max(1, keepdims=True)
    q = np.exp(z)
    return q / q.sum(1, keepdims=True)


def temperature_split(acc, raw, folds, anchors):
    L = np.log(np.clip(raw, EPS, None))
    out = np.empty_like(raw)
    betas = []
    for fold in range(5):
        test = folds == fold
        train = ~test
        assert not np.intersect1d(acc.clone[train], acc.clone[test]).size
        anchor = anchors[np.flatnonzero(test)[0]]
        w = C.S.clone_weights(acc.clone[train])
        w = w / w.sum()
        theta = fit_temperature(L[train], acc.y[train], w, anchor)
        betas.append(float(theta[0]))
        out[test] = apply_temperature(L[test], theta)
    return out, betas


def clone_brier(acc, shares):
    return float(C.S.by_clone(((shares - acc.y) ** 2).sum(1), acc.clone)[1].mean())


def main():
    started = time.strftime('%Y-%m-%d %H:%M:%S')
    with open(os.path.join(R3, 'calibration.json')) as fh:
        frozen_cal = json.load(fh)
    with open(os.path.join(C.OUT, 'reserved_test_selftest', 'selftest_result.json')) as fh:
        selftest = json.load(fh)
    assert selftest['reserved_clones_read'] is False and selftest['mode'] == 'OPEN_CLONES_ONLY_SELF_TEST'
    datasets, rows, checked = {}, [], 0
    for ds in C.TIER1:
        if not C.frozen(ds)['inclusion']['condition_met']:
            continue
        ctx = C.setup(ds)
        acc, t = ctx['acc'], ctx['t']
        splits = [(C.folds_of(t['clone_of_row'], seed=seed), constant.constant_shares(ctx['tp'], t, seed=seed)[0])
                  for seed in SEEDS]
        recs = {}
        for name in C.SC.ENTRANTS:
            run = C.SC.shares_at(ctx['inputs'], ctx['timed'], name, t['rows'], t['ends'])
            if run['P'] is None or not np.isfinite(run['P']).all(axis=1).any():
                continue
            raw, covered = C.T.fill_missing(run['P'], acc.floor_row)
            lin = [CAL.score_split(acc, raw, covered, folds, anchor) for folds, anchor in splits]
            ref = frozen_cal['datasets'][ds]['methods'][name]['gain_over_constant']
            if not abs(lin[0]['gain_over_constant'] - ref) <= 1e-12:
                raise C.Mismatch(f'{ds} {name}: linear gain {lin[0]["gain_over_constant"]!r}, recorded {ref!r}')
            checked += 1
            tg, tl, betas0 = [], [], None
            for (folds, anchor), li in zip(splits, lin):
                q, betas = temperature_split(acc, raw, folds, anchor)
                b_const, b_temp = clone_brier(acc, anchor), clone_brier(acc, q)
                assert abs(b_const - li['raw_brier_constant']) <= 1e-12
                tg.append(b_const - b_temp)
                tl.append(li['raw_brier_calibrated'] - b_temp)
                if betas0 is None:
                    betas0 = betas
            recs[name] = dict(run=run.get('run'), linear_alpha_folds_seed0=lin[0]['fold_coefficients'],
                              temperature_beta_folds_seed0=betas0,
                              linear_gain_over_constant_seed0=lin[0]['gain_over_constant'],
                              temperature_gain_over_constant_seed0=tg[0],
                              temperature_gain_over_linear_seed0=tl[0],
                              temperature_positive_all_21=all(g > TIE for g in tg),
                              linear_positive_all_21=all(li['gain_over_constant'] > TIE for li in lin),
                              temperature_beats_linear_all_21=all(g > TIE for g in tl),
                              temperature_gain_over_constant_by_seed=tg,
                              temperature_gain_over_linear_by_seed=tl)
            rows.append((ds, name, recs[name]))
        def n(key, cond):
            return int(sum(cond(r[key]) for r in recs.values()))
        datasets[ds] = dict(
            evaluated=len(recs),
            linear_positive_seed0=n('linear_gain_over_constant_seed0', lambda g: g > TIE),
            temperature_positive_seed0=n('temperature_gain_over_constant_seed0', lambda g: g > TIE),
            temperature_beats_linear_seed0=n('temperature_gain_over_linear_seed0', lambda g: g > TIE),
            linear_positive_all_21=n('linear_positive_all_21', bool),
            temperature_positive_all_21=n('temperature_positive_all_21', bool),
            temperature_beats_linear_all_21=n('temperature_beats_linear_all_21', bool),
            median_linear_gain_seed0=float(np.median([r['linear_gain_over_constant_seed0'] for r in recs.values()])),
            median_temperature_gain_seed0=float(np.median([r['temperature_gain_over_constant_seed0']
                                                           for r in recs.values()])),
            methods=recs)
    assert checked == 52, checked
    a_folds = np.array([a for _, _, r in rows for a in r['linear_alpha_folds_seed0']])
    a_pair = np.array([np.median(r['linear_alpha_folds_seed0']) for _, _, r in rows])
    st = np.array([p['alpha'] for p in selftest['pairs'] if p.get('evaluated')])
    b_pair = np.array([np.median(r['temperature_beta_folds_seed0']) for _, _, r in rows])
    tot = {k: int(sum(d[k] for d in datasets.values())) for k in
           ('evaluated', 'linear_positive_seed0', 'temperature_positive_seed0', 'temperature_beats_linear_seed0',
            'linear_positive_all_21', 'temperature_positive_all_21', 'temperature_beats_linear_all_21')}
    weights = dict(
        linear_fold_fits=int(len(a_folds)), linear_fold_median=float(np.median(a_folds)),
        linear_fold_quartiles=np.quantile(a_folds, [0.25, 0.75]).tolist(),
        linear_fold_zero=int((a_folds <= TIE).sum()), linear_fold_one=int((a_folds >= 1 - TIE).sum()),
        linear_pair_median=float(np.median(a_pair)), linear_pair_quartiles=np.quantile(a_pair, [0.25, 0.75]).tolist(),
        linear_pairs_zero=int((a_pair <= TIE).sum()), linear_pairs_below_0_1=int((a_pair < 0.1).sum()),
        selftest_pairs=int(len(st)), selftest_median=float(np.median(st)),
        selftest_quartiles=np.quantile(st, [0.25, 0.75]).tolist(), selftest_zero=int((st <= TIE).sum()),
        temperature_beta_pair_median=float(np.median(b_pair)),
        temperature_beta_pair_quartiles=np.quantile(b_pair, [0.25, 0.75]).tolist(),
        temperature_beta_pairs_below_1=int((b_pair < 1).sum()))
    out = dict(generated=time.strftime('%Y-%m-%d %H:%M:%S'), started=started, post_hoc_outside_protocol=True,
               reserved_clones_read=False, plan='PLAN.md', linear_gains_reproduced=checked, totals=tot,
               weights=weights, datasets=datasets)
    C.write_json(os.path.join(OUT, 'analysis.json'), out)
    md = ['# Round 8: recalibration weights and a temperature-and-bias alternative (post hoc, outside the protocol)',
          '', f'Generated {out["generated"]} from `analysis.json`; plan in `PLAN.md`. Folds, anchors and fills of '
          '`reviews/round3_2026_12_02/calibration.py`; its seed-0 linear gains were reproduced for all 52 pairs first. '
          'Raw Brier, each clone once; ties within 1e-12.', '',
          '| cohort | pairs | linear > constant, seed 0 | temperature > constant, seed 0 | temperature > linear, seed 0 | '
          'linear > constant, all 21 | temperature > constant, all 21 | temperature > linear, all 21 | median gain, '
          'linear | median gain, temperature |', '|---' * 10 + '|']
    for ds, d in datasets.items():
        md.append(f"| {ds} | {d['evaluated']} | {d['linear_positive_seed0']} | {d['temperature_positive_seed0']} | "
                  f"{d['temperature_beats_linear_seed0']} | {d['linear_positive_all_21']} | "
                  f"{d['temperature_positive_all_21']} | {d['temperature_beats_linear_all_21']} | "
                  f"{d['median_linear_gain_seed0']:+.5f} | {d['median_temperature_gain_seed0']:+.5f} |")
    md.append(f"| all | {tot['evaluated']} | {tot['linear_positive_seed0']} | {tot['temperature_positive_seed0']} | "
              f"{tot['temperature_beats_linear_seed0']} | {tot['linear_positive_all_21']} | "
              f"{tot['temperature_positive_all_21']} | {tot['temperature_beats_linear_all_21']} | | |")
    md += ['', '## Fitted weights', '', '```', json.dumps(weights, indent=1), '```']
    with open(os.path.join(OUT, 'REPORT.md'), 'w') as fh:
        fh.write('\n'.join(md) + '\n')
    print(json.dumps(dict(totals=tot, weights=weights), indent=1))


if __name__ == '__main__':
    main()
