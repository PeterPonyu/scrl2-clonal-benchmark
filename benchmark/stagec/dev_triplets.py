"""Claim 3 on the development seeds (notes/benchmark/PROTOCOL.md, sections 2.8 and 9.3): the spread between seeds of
each claim entrant's responses, and from it the power of claim 3's tests at 30, 45 and 60 seeds and what the check at
the hidden level does at 45 seeds. Reads the triplets' scores (benchmark/stagec/dev_triplets.sh score;
results/benchmark/stagec/dev_triplets/scores/).

Per generator, visibility level and entrant, over the seeds on which the entrant is evaluated (it finished, and the
progenitors it covered in all three members, over which R_P and R_B are taken, are at least half of them): the mean and standard deviation over seeds of R_B, of |R_B|,
of R_P and of R_P - R_B, the correlations, and the number of triplets whose members ran under different procedures of
rule 1.

Claim 3's tests (section 9.3): an entrant is steady under sampling if the mean over seeds of |R_B| is at most 0.2, and
responsive to propensity if the mean of R_P is at least 0.5. It is shown outside the region by the one-sided t-test of
mean |R_B| > 0.2 (p_B) or of mean R_P < 0.5 (p_P), with p_out = min(1, 2 min(p_B, p_P)); shown inside by the tests of
mean |R_B| < 0.2 and of mean R_P > 0.5 (p_in the larger), with |R_B| at most 0.2 on every evaluated seed, Holm's
factor over the evaluable entrants. Power by simulation (20,000 trials): seeds drawn from a normal distribution with
the development means, standard deviations and the correlation of R_B and R_P, |R_B| taken per seed; entrants and
families independent; also with each standard deviation at the upper end of its one-sided 80% interval.

The check at the hidden level (section 9.3) conditions the verdict in Wright-Fisher only. For each evaluable entrant,
d is the mean over seeds of R_P - R_B with its 90% t interval; the entrant is bounded if the interval lies within
+-0.1, and departs if the two-sided test of |d| <= 0.1 rejects at 0.05 over the number of evaluable entrants
(|mean| - t SE > 0.1); the check passes if at least one entrant is bounded and none departs. Printed: each entrant's
state on the development seeds (Wright-Fisher 0-17, the development seeds and the extension), and at the 45
confirmation seeds, by the same normal model, the probabilities that it is bounded and that it departs, at its
development mean and at 0; and the probabilities that at least one entrant is bounded and that the check passes
(entrants independent). The diffusion at v = 0 is printed beside, as is LineageSim at beta = 0: in the diffusion the
tilt also moves the progenitors along the trunk, and LineageSim's expression follows the tree.

Beside them: the reader of the truth's R_P (what the progenitors' states carry), and each entrant's level in the
base member (the correlation of its shares with the truth, and its largest mean share of a fate). The extension
(benchmark/stagec/dev_triplets.sh extension: Wright-Fisher seeds 6-17 at the hidden level, the seven claim entrants)
is read with seeds 0-5 for the check. And the thinned members' numbers from their manifests: at the early sample, the
cells without an end label (the progenitors: the base member's in the thinned member) against the changed member's, the
cells with an end label of both, and what was moved to the nearest bins or was short.
Writes results/benchmark/stagec/dev_triplets/summary.{json,md} and prints the tables.
Usage  env/matrix/bin/python -I benchmark/stagec/dev_triplets.py
"""
import json
import os
import re
import sys

import numpy as np
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'benchmark'))
import decide as D  # noqa: E402  (the check's states, as the decision code reads them)
BASE = os.path.join(ROOT, 'results', 'benchmark', 'stagec', 'dev_triplets')
ENTRANTS = ('cellrank', 'palantir', 'pba', 'fatecompass', 'statot', 'stemnet', 'scrl')
READER = 'reader of the truth (ridge on the base progenitors)'
REFS = ('state-only transfer reference', READER, "reference trained on each member's own clones")
NAMES = dict(cellrank='CellRank', palantir='Palantir', pba='PBA', fatecompass='FateCompass', statot='StationaryOT',
             stemnet='STEMNET', scrl='scRL')
GENERATORS = {'wf': 'Wright-Fisher', 'lineagesim': 'LineageSim', 'diffusion': 'the diffusion'}
FAMILIES = ('wf', 'lineagesim')                  # claim 3's two families
CHECKED = ('wf',)                                # the check at the hidden level conditions Wright-Fisher only
SEEDS = (30, 45, 60)                             # the calibrated level (45 fixed)
HIDDEN_SEEDS = 45                                # the hidden level in Wright-Fisher (1001-1045; the diffusion 1001-1010)
B_MAX, P_MIN, MARGIN = 0.2, 0.5, 0.1
TRIALS = 20000


def generator_of(name):
    return 'wf' if name.startswith('wf_') else ('lineagesim' if name.startswith('ls_') else 'diffusion')


def level_of(name):
    return 'hidden' if re.search(r'_[svb]000$', name) else 'calibrated'


def load(sub='scores'):
    rows = {}
    folder = os.path.join(BASE, sub)
    if not os.path.isdir(folder):
        return rows
    for f in sorted(os.listdir(folder)):
        with open(os.path.join(folder, f)) as fh:
            d = json.load(fh)
        g, lv, seed = generator_of(d['base']), level_of(d['base']), int(d['seed'])
        for r in d['entrants']:
            if r['tool'] not in ENTRANTS + REFS:
                continue
            ok = r.get('R_P') is not None and r.get('R_B') is not None
            if r['tool'] in ENTRANTS:              # evaluated: the progenitors covered in all three members, at least half
                cov = r.get('coverage_all', min(r.get('coverage_members') or [0]))
                ok = ok and cov >= 0.5
            rows.setdefault((g, lv, r['tool']), []).append(dict(
                seed=seed, evaluated=bool(ok), R_B=r.get('R_B'), R_P=r.get('R_P'), runs=r.get('runs'),
                coverage=r.get('coverage_members'), mixed=bool(r.get('mixed_rule1')),
                corr=r.get('base_corr_truth'), share=r.get('base_mean_share'), truth=r.get('base_mean_truth')))
    return rows


def describe(recs):
    ev = [r for r in recs if r['evaluated']]
    out = dict(seeds=sorted(r['seed'] for r in recs), evaluated=sorted(r['seed'] for r in ev), n=len(ev),
               evaluable=len(ev) >= 2 / 3 * len(recs) and len(ev) >= 2,
               mixed_rule1=sum(r['mixed'] for r in recs),
               per_seed={str(r['seed']): dict(R_B=r['R_B'], R_P=r['R_P'], evaluated=r['evaluated'],
                                              coverage=r['coverage'], mixed_rule1=r['mixed'])
                         for r in sorted(recs, key=lambda r: r['seed'])})
    if len(ev) >= 2:
        b, p = np.array([r['R_B'] for r in ev]), np.array([r['R_P'] for r in ev])
        a, d = np.abs(b), p - b
        out.update(R_B=[float(b.mean()), float(b.std(ddof=1))], absR_B=[float(a.mean()), float(a.std(ddof=1))],
                   R_P=[float(p.mean()), float(p.std(ddof=1))], D=[float(d.mean()), float(d.std(ddof=1))],
                   max_absR_B=float(a.max()),
                   rho=float(np.corrcoef(b, p)[0, 1]) if b.std() > 0 and p.std() > 0 else 0.0,
                   rho_abs=float(np.corrcoef(a, p)[0, 1]) if a.std() > 0 and p.std() > 0 else 0.0,
                   pairs=[[float(x), float(y)] for x, y in zip(a, p)])
        cs = [r['corr'] for r in ev if r['corr'] is not None]
        if cs:
            top = [max(r['share']) for r in ev if r['share']]
            ttop = [max(r['truth']) for r in ev if r['truth']]
            out.update(base_corr_truth=[float(min(cs)), float(max(cs))],
                       base_largest_share=[float(min(top)), float(max(top))] if top else None,
                       base_largest_truth=[float(min(ttop)), float(max(ttop))] if ttop else None)
    return out


def sd_upper(sd, n, q=0.8):
    """The upper end of a one-sided q interval for a standard deviation estimated from n values."""
    return sd * np.sqrt((n - 1) / stats.chi2.ppf(1 - q, n - 1))


def simulate(s, n, rng, model='point'):
    """Trials of n seeds of (|R_B|, R_P), with the development correlation of |R_B| and R_P:
    'point': a normal distribution with the development means and standard deviations;
    'inflated': each standard deviation at the upper end of its one-sided 80% interval, the means kept;
    'bounds': the standard deviations so, and the means at their one-sided 80% bounds towards the region (mean |R_B|
      lower, mean R_P higher), the few development seeds' least favourable reading;
    'lognormal': |R_B| log-normal with the development mean and standard deviation of |R_B|, R_P normal."""
    nd = s['n']
    ma, sb = s['absR_B']
    mp, sp_ = s['R_P']
    if model in ('inflated', 'bounds'):
        sb, sp_ = sd_upper(sb, nd), sd_upper(sp_, nd)
    if model == 'bounds':
        t80 = stats.t.ppf(0.8, nd - 1)
        ma = max(1e-6, ma - t80 * s['absR_B'][1] / np.sqrt(nd))
        mp = mp + t80 * s['R_P'][1] / np.sqrt(nd)
    rho = float(np.clip(s.get('rho_abs', 0.0), -0.95, 0.95))
    z = rng.standard_normal((TRIALS, n, 2))
    zp = rho * z[..., 0] + np.sqrt(1 - rho ** 2) * z[..., 1]
    if model == 'lognormal':
        sl = np.sqrt(np.log(1 + (sb / ma) ** 2))
        a = np.exp(np.log(ma) - sl ** 2 / 2 + sl * z[..., 0])
    else:
        a = ma + sb * z[..., 0]
    return a, mp + sp_ * zp


def resample(s, n, rng):
    """Trials of n seeds drawn with replacement from the development seeds' (|R_B|, R_P), heavy tails kept."""
    pr = np.array(s['pairs'])
    x = pr[rng.integers(0, len(pr), (TRIALS // 4, n))]
    return x[..., 0], x[..., 1]


def tstat(x, mu):
    return (x.mean(1) - mu) / (x.std(1, ddof=1) / np.sqrt(x.shape[1]))


def entrant_power(s, n, alpha, m, rng, model='point'):
    """At the calibrated level: the power of the tests of mean |R_B| > 0.2 and of mean R_P < 0.5 (each at alpha / 2),
    of 'shown outside' (p_out below alpha), and the probability of 'shown inside' (at 0.05/3 over m entrants), under the
    model of simulate, or resampling the development values ('resampled')."""
    a, p = resample(s, n, rng) if model == 'resampled' else simulate(s, n, rng, model)
    with np.errstate(divide='ignore', invalid='ignore'):
        tb, tp = tstat(a, B_MAX), tstat(p, P_MIN)
    pB, pP = stats.t.sf(tb, n - 1), stats.t.cdf(tp, n - 1)
    p_out = np.minimum(1, 2 * np.minimum(pB, pP))
    p_in = np.maximum(stats.t.cdf(tb, n - 1), stats.t.sf(tp, n - 1))
    every = (a <= B_MAX).all(1)
    return dict(test_B=float((pB < alpha / 2).mean()), test_P=float((pP < alpha / 2).mean()),
                outside=float((p_out < alpha).mean()), inside=float(((p_in * m < 0.05 / 3) & every).mean()))


def check_rule(mu, sd, n, k, rng):
    """At the hidden level, n seeds of R_P - R_B from N(mu, sd): the probabilities that the entrant is bounded (its 90%
    t interval within +-0.1) and that it departs (the two-sided test of |d| <= 0.1 rejects at 0.05 / k, that is
    |mean| - t SE > 0.1), at mu and at 0, and the half-width of the 90% interval at the standard deviation sd."""
    t90, tk = stats.t.ppf(0.95, n - 1), stats.t.ppf(1 - 0.05 / k / 2, n - 1)

    def rule(dd):
        m, se = dd.mean(1), dd.std(1, ddof=1) / np.sqrt(n)
        return (float(((m - t90 * se > -MARGIN) & (m + t90 * se < MARGIN)).mean()),
                float((np.abs(m) - tk * se > MARGIN).mean()))
    z = rng.standard_normal((TRIALS, n))
    (b_mu, d_mu), (b_0, d_0) = rule(mu + sd * z), rule(sd * z)
    return dict(bounded_at_mean=b_mu, departs_at_mean=d_mu, bounded_at_0=b_0, departs_at_0=d_0,
                half_width_90=float(t90 * sd / np.sqrt(n)))


def state_of(d, k):
    """An entrant's state on the seeds it has (bounded, departs or neither): the decision code's (benchmark/decide.py)."""
    return D.check_state(d, k)['state']


def verdict_conditions(rows, key_b, key_d, in_E, need=5):
    """With entrants independent, each bounded, departing or neither with its probability: the probability that no
    entrant departs, and that the verdict's conditions hold, at least one entrant bounded and at least `need` entrants
    of E left once every departing entrant is set aside (E: the entrants evaluable in both families). By enumeration of
    the entrants' states."""
    import itertools
    ents = list(rows)
    probs = [(rows[e][key_b], rows[e][key_d], max(0.0, 1 - rows[e][key_b] - rows[e][key_d])) for e in ents]
    none_departs = float(np.prod([1 - pr[1] for pr in probs]))
    holds = 0.0
    for states in itertools.product(range(3), repeat=len(ents)):       # 0 bounded, 1 departs, 2 neither
        pr = float(np.prod([probs[i][st] for i, st in enumerate(states)]))
        if pr == 0.0:
            continue
        left = sum(1 for i, st in enumerate(states) if ents[i] in in_E and st != 1)
        if any(st == 0 for st in states) and left >= need:
            holds += pr
    return none_departs, holds


def check_joint(rows, key_b, key_d, skip=()):
    """With entrants independent: the probability that at least one is bounded, and that the check passes (at least
    one bounded and none departs; bounded and departing exclude each other)."""
    b = [r[key_b] for t, r in rows.items() if t not in skip]
    d = [r[key_d] for t, r in rows.items() if t not in skip]
    one = 1 - float(np.prod([1 - x for x in b]))
    passes = float(np.prod([1 - y for y in d]) - np.prod([1 - x - y for x, y in zip(b, d)]))
    return one, passes


def f2(v):
    return '-' if v is None else (f'{v[0]:.3f}' + (f' ({v[1]:.3f})' if v[1] is not None else ''))


def main():
    rows = load()
    summ = {f'{g}|{lv}|{t}': describe(r) for (g, lv, t), r in rows.items()}
    rng = np.random.default_rng(0)
    out = dict(rule='evaluated on a seed where it finished and covered at least half of the progenitors in all three '
                    'members; evaluable in a generator with at least two thirds of its seeds; steadiness by mean |R_B|',
               summary=summ, power={}, check={})
    md = ['## Development seeds: means and standard deviations over seeds', '']
    for g in GENERATORS:
        for lv in ('hidden', 'calibrated'):
            have = [t for t in ENTRANTS + REFS if f'{g}|{lv}|{t}' in summ]
            if not have:
                continue
            seeds = summ[f'{g}|{lv}|{have[0]}']['seeds']
            md += [f"**{GENERATORS[g]}, {lv} level** (seeds {', '.join(map(str, seeds))})", '',
                   '| Entrant | Seeds evaluated | R_B mean (sd) | abs(R_B) mean (sd) | R_P mean (sd) | R_P - R_B mean (sd) '
                   '| r(R_B, R_P) | Rule 1 mixed |', '|---|---|---|---|---|---|---|---|']
            for t in have:
                s = summ[f'{g}|{lv}|{t}']
                md.append(f"| {NAMES.get(t, t)} | {s['n']} of {len(s['seeds'])}"
                          f"{'' if s['evaluable'] or t in REFS else ' (not evaluable)'} | {f2(s.get('R_B'))} | "
                          f"{f2(s.get('absR_B'))} | {f2(s.get('R_P'))} | {f2(s.get('D'))} | "
                          f"{s.get('rho', float('nan')):.2f} | {s['mixed_rule1'] if t in ENTRANTS else '-'} |")
            md += ['', 'Per seed, R_B / R_P (an asterisk: not evaluated on that seed):', '',
                   '| Entrant | ' + ' | '.join(f'seed {k}' for k in seeds) + ' |', '|---|' + '---|' * len(seeds)]
            for t in have:
                ps = summ[f'{g}|{lv}|{t}']['per_seed']
                cells = []
                for k in seeds:
                    r = ps.get(str(k))
                    cells.append('-' if not r or r['R_B'] is None or r['R_P'] is None else
                                 f"{r['R_B']:.2f} / {r['R_P']:.2f}{'' if r['evaluated'] else '*'}")
                md.append(f'| {NAMES.get(t, t)} | ' + ' | '.join(cells) + ' |')
            md.append('')
    # each entrant's level in the base member, at the calibrated level
    md += ['## Each entrant\'s level in the base member (calibrated level): the correlation of its share of fate 0 with '
           'the truth over the progenitors, and its largest mean share of a fate against the truth\'s', '',
           '| Generator | Entrant | Correlation with the truth (range over seeds) | Largest mean share (range) | '
           'Truth\'s largest mean (range) |', '|---|---|---|---|---|']
    for g in GENERATORS:
        for t in ENTRANTS:
            s = summ.get(f'{g}|calibrated|{t}', {})
            if s.get('base_corr_truth'):
                c, a, b = s['base_corr_truth'], s.get('base_largest_share'), s.get('base_largest_truth')
                md.append(f"| {GENERATORS[g]} | {NAMES[t]} | {c[0]:.2f} to {c[1]:.2f} | "
                          f"{'-' if not a else f'{a[0]:.2f} to {a[1]:.2f}'} | {'-' if not b else f'{b[0]:.2f} to {b[1]:.2f}'} |")
    md.append('')
    # what the progenitors' states carry
    md += ['## What the progenitors\' states carry: the reader of the truth\'s R_P (R_B is 0 by construction)', '',
           '| Generator | Level | R_P mean (range over seeds) |', '|---|---|---|']
    for g in GENERATORS:
        for lv in ('hidden', 'calibrated'):
            ps = summ.get(f'{g}|{lv}|{READER}', {}).get('per_seed', {})
            v = [r['R_P'] for r in ps.values() if r['R_P'] is not None]
            if v:
                md.append(f'| {GENERATORS[g]} | {lv} | {np.mean(v):.2f} ({min(v):.2f} to {max(v):.2f}) |')
                out.setdefault('reader_R_P', {})[f'{g}|{lv}'] = dict(mean=float(np.mean(v)), lo=float(min(v)),
                                                                     hi=float(max(v)))
    md.append('')
    # Power at the calibrated level
    md += ['## Power at the calibrated level (claim 3: "supported" needs every evaluable entrant shown outside in both '
           'families; steadiness read by mean |R_B|)', '']
    for key in ('point', 'inflated', 'bounds', 'lognormal', 'resampled'):
        label = {'point': 'at the development standard deviations (a normal model of |R_B| and R_P)',
                 'inflated': 'with each standard deviation at the upper end of its one-sided 80% interval, the means kept',
                 'bounds': 'with the standard deviations so and the means at their one-sided 80% bounds towards the '
                           'region (mean |R_B| lower, mean R_P higher)',
                 'lognormal': 'with |R_B| log-normal (the development mean and standard deviation of |R_B|)',
                 'resampled': 'resampling the development seeds\' values with replacement (it cannot show tails '
                              'beyond the development values)'}[key]
        md += [f'*{label}*', '',
               '| Generator | Entrant | Outside by | ' + ' | '.join(
                   f'{n} seeds: |R_B| > 0.2 / R_P < 0.5 / outside / inside' for n in SEEDS) + ' |',
               '|---|---|---|' + '---|' * len(SEEDS)]
        joint = {}
        for g in GENERATORS:
            ev = [t for t in ENTRANTS if summ.get(f'{g}|calibrated|{t}', {}).get('evaluable')
                  and summ[f'{g}|calibrated|{t}'].get('R_B')]
            for t in ENTRANTS:
                s = summ.get(f'{g}|calibrated|{t}')
                if t not in ev:
                    if s is not None:
                        md.append(f"| {GENERATORS[g]} | {NAMES[t]} | not evaluable on the development seeds" +
                                  ' |' * (len(SEEDS) + 1))
                    continue
                cells, by = [], None
                for n in SEEDS:
                    for alpha in (0.05 / 3, 0.05):
                        pw = entrant_power(s, n, alpha, len(ev), rng, key)
                        out['power'].setdefault(key, {})[f'{g}|{t}|{n}|{alpha:.4f}'] = pw
                        joint.setdefault((g, n, alpha), {})[t] = pw['outside']
                    pw = out['power'][key][f'{g}|{t}|{n}|{0.05 / 3:.4f}']
                    if by is None:
                        by = '|R_B| > 0.2' if pw['test_B'] >= pw['test_P'] else 'R_P < 0.5'
                    cells.append(f"{pw['test_B']:.2f} / {pw['test_P']:.2f} / {pw['outside']:.2f} / {pw['inside']:.2f}")
                md.append(f"| {GENERATORS[g]} | {NAMES[t]} | {by} | " + ' | '.join(cells) + ' |')
        md += ['', 'Each cell: the power of the test of mean |R_B| > 0.2 and of mean R_P < 0.5 (each at half the '
               'level), of "shown outside", at 0.05/3; and the probability of "shown inside" at 0.05/3 over the '
               'evaluable entrants. "Outside by": the test with the higher power.', '',
               '| Joint power | ' + ' | '.join(f'{n} seeds at 0.05/3 / at 0.05' for n in SEEDS) + ' |',
               '|---|' + '---|' * len(SEEDS)]
        claim = {}
        for g in GENERATORS:
            cells = []
            for n in SEEDS:
                v = [float(np.prod(list(joint.get((g, n, a), {0: 0.0}).values()))) for a in (0.05 / 3, 0.05)]
                if g in FAMILIES:
                    claim.setdefault(n, []).append(v)
                cells.append(f'{v[0]:.2f} / {v[1]:.2f}')
            low = joint.get((g, SEEDS[0], 0.05 / 3), {})
            worst = min(low, key=low.get) if low else None
            md.append(f'| {GENERATORS[g]}{"" if g in FAMILIES else " (beside)"}: every evaluable entrant outside '
                      f'(lowest at {SEEDS[0]} seeds: {NAMES.get(worst, "-")} {low.get(worst, float("nan")):.2f}) | '
                      + ' | '.join(cells) + ' |')
        md.append('| The claim: both families | ' + ' | '.join(
            f'{np.prod([c[0] for c in claim[n]]):.2f} / {np.prod([c[1] for c in claim[n]]):.2f}' for n in SEEDS) + ' |')
        out['power'].setdefault('joint', {})[key] = {
            str(n): dict(claim=[float(np.prod([c[0] for c in claim[n]])), float(np.prod([c[1] for c in claim[n]]))])
            for n in SEEDS}
        md.append('')
    # The check at the hidden level: Wright-Fisher, over the development seeds and the extension
    ext = load(os.path.join('extension', 'scores'))
    recs = {t: rows.get(('wf', 'hidden', t), []) + ext.get(('wf', 'hidden', t), []) for t in ENTRANTS}
    chk = {t: describe(r) for t, r in recs.items() if r}
    ev = [t for t in ENTRANTS if t in chk and chk[t]['evaluable'] and chk[t].get('D')]
    k = len(ev)
    seeds = sorted({x for t in ev for x in chk[t]['seeds']})
    md += [f'## The check at the hidden level, Wright-Fisher (seeds {seeds[0]}-{seeds[-1]}): bounded if the 90% '
           f'interval of d lies within +-0.1; departs if |d| - t SE > 0.1, two-sided at 0.05/{k}', '',
           '| Entrant | Seeds evaluated | d = R_P - R_B: mean (sd), SE, 90% interval | On these seeds | At '
           f'{HIDDEN_SEEDS} seeds: P(bounded) at the mean / at 0 | P(departs) at the mean / at 0 | 90% half-width |',
           '|---|---|---|---|---|---|---|']
    for t in ev:
        s_ = chk[t]
        mu, sd = s_['D']
        n0 = s_['n']
        se = sd / np.sqrt(n0)
        half0 = stats.t.ppf(0.95, n0 - 1) * se
        c = check_rule(mu, sd, HIDDEN_SEEDS, k, rng)
        ev_recs = [r for r in recs[t] if r['evaluated']]
        st = state_of(np.array([r['R_P'] - r['R_B'] for r in ev_recs]), k)
        out['check'][t] = dict(seeds=s_['evaluated'], n=n0, mean=mu, sd=sd, se=float(se),
                               ci90=[float(mu - half0), float(mu + half0)], state=st, **c)
        md.append(f"| {NAMES[t]} | {n0} of {len(s_['seeds'])} | {mu:+.3f} ({sd:.3f}), {se:.3f}, {mu - half0:+.3f} to "
                  f"{mu + half0:+.3f} | {st} | {c['bounded_at_mean']:.2f} / {c['bounded_at_0']:.2f} | "
                  f"{c['departs_at_mean']:.2f} / {c['departs_at_0']:.2f} | {c['half_width_90']:.3f} |")
    one_mu, pass_mu = check_joint(out['check'], 'bounded_at_mean', 'departs_at_mean')
    one_ns, _ = check_joint(out['check'], 'bounded_at_mean', 'departs_at_mean', skip=('statot',))
    one_0, pass_0 = check_joint(out['check'], 'bounded_at_0', 'departs_at_0')
    dep0 = max(r['departs_at_0'] for r in out['check'].values()) if out['check'] else float('nan')
    now = [t for t in ev if out['check'][t]['state'] == 'departs']
    # E on the development seeds: the entrants evaluable in both families at the calibrated level
    E_dev = [t for t in ENTRANTS if all(summ.get(f'{g}|calibrated|{t}', {}).get('evaluable') for g in FAMILIES)]
    nd_mu, vc_mu = verdict_conditions(out['check'], 'bounded_at_mean', 'departs_at_mean', E_dev)
    nd_0, vc_0 = verdict_conditions(out['check'], 'bounded_at_0', 'departs_at_0', E_dev)
    out['check_joint'] = dict(at_least_one_bounded_at_means=one_mu, without_statot=one_ns, passes_at_means=pass_mu,
                              at_least_one_bounded_at_0=one_0, passes_at_0=pass_0, largest_departure_at_0=dep0,
                              departing_on_development_seeds=now, E_development=E_dev,
                              no_departure_at_means=nd_mu, no_departure_at_0=nd_0,
                              verdict_conditions_at_means=vc_mu, verdict_conditions_at_0=vc_0)
    md += ['', f'At {HIDDEN_SEEDS} seeds, at the development means: no entrant departs with probability {nd_mu:.2f}, and '
               f'the verdict\'s conditions hold (at least one entrant bounded, and at least five of the entrants '
               f'evaluable in both families, {", ".join(NAMES[t] for t in E_dev)}, left once every departing entrant is '
               f'set aside) with probability {vc_mu:.2f}. With every true difference 0: {nd_0:.2f} and {vc_0:.2f}. At '
               f'least one entrant is bounded with probability {one_mu:.2f} ({one_ns:.2f} without StationaryOT), and an '
               f'entrant whose true difference is 0 departs with probability at most {dep0:.3f}. On the development '
               f'seeds ' + (f"{', '.join(NAMES[t] for t in now)} {'departs' if len(now) == 1 else 'depart'}." if now
                            else 'no entrant departs.')]
    md += ['', '**The diffusion at v = 0, beside (seeds 0-3; it conditions nothing: the tilt also moves the '
               'progenitors along the trunk, so their states differ between the changed and the thinned members):**',
           '', '| Entrant | d = R_P - R_B: mean (sd), SE, 90% interval |', '|---|---|']
    for t in ENTRANTS:
        s_ = summ.get(f'diffusion|hidden|{t}')
        if s_ and s_.get('D') and s_['evaluable']:
            mu, sd = s_['D']
            se = sd / np.sqrt(s_['n'])
            h = stats.t.ppf(0.95, s_['n'] - 1) * se
            out.setdefault('diffusion_beside', {})[t] = dict(mean=mu, sd=sd, se=float(se), n=s_['n'])
            md.append(f"| {NAMES[t]} | {mu:+.3f} ({sd:.3f}), {se:.3f}, {mu - h:+.3f} to {mu + h:+.3f} |")
    md += ['', '**LineageSim at beta = 0, beside (not checked: its expression follows the tree, so the end cells near a '
               'progenitor show the realised fates of its clade):**', '',
           '| Entrant | R_P - R_B mean (sd) |', '|---|---|']
    for t in ENTRANTS + REFS:
        s_ = summ.get(f'lineagesim|hidden|{t}')
        if s_ and s_.get('D'):
            md.append(f"| {NAMES.get(t, t)} | {f2(s_['D'])} |")
    # The tests of |R_B| at the boundary: |R_B| log-normal with mean exactly 0.2, at the levels the rule uses (the test of
    # "above" at half of 0.05/3, from p_out; the test of "below" at 0.05/3 over the six entrants of E, with and without
    # the condition on every seed)
    md += ['', '## The tests of mean |R_B| at the boundary (45 seeds; |R_B| log-normal with mean 0.2)', '',
           '| sigma on the log scale | Shown above 0.2 (nominal 0.0083) | Shown below 0.2 (nominal 0.0028) | Below, '
           'with |R_B| <= 0.2 on every seed |', '|---|---|---|---|']
    nb = 45
    for sl in (0.5, 1.0, 1.5):
        a = np.exp(np.log(B_MAX) - sl ** 2 / 2 + sl * rng.standard_normal((TRIALS * 5, nb)))
        t = tstat(a, B_MAX)
        above = float((stats.t.sf(t, nb - 1) < 0.05 / 3 / 2).mean())
        below = stats.t.cdf(t, nb - 1) < 0.05 / 3 / 6
        every = (a <= B_MAX).all(1)
        out.setdefault('boundary_levels', {})[str(sl)] = dict(above=above, below=float(below.mean()),
                                                              below_every_seed=float((below & every).mean()))
        md.append(f'| {sl} | {above:.4f} | {below.mean():.4f} | {(below & every).mean():.5f} |')
    # The thinned members, from their manifests
    md += ['', '## The thinned members (Wright-Fisher and the diffusion): the early sample and the bins', '',
           '| Generator | Level | Seeds | Early cells without an end label: changed / base (= thinned), ratio '
           '(range) | Early cells with an end label: thinned = changed on every seed | Later samples: per-label '
           'totals agree on every seed | Moved to the nearest bins (mean per member) | Short (all members) |',
           '|---|---|---|---|---|---|---|---|']
    folders = dict(wf='wf', diffusion='diffusion')
    names = {}
    for sub in ('scores', os.path.join('extension', 'scores')):
        d0 = os.path.join(BASE, sub)
        for f in sorted(os.listdir(d0)) if os.path.isdir(d0) else []:
            with open(os.path.join(d0, f)) as fh:
                d = json.load(fh)
            g = generator_of(d['base'])
            if g in folders:
                names.setdefault((g, level_of(d['base'])), []).append((int(d['seed']), d['thinned']))
    for (g, lv), items in sorted(names.items()):
        ratios, early_ok, later_ok, moved, short, seeds = [], True, True, [], 0.0, []
        for seed, name in sorted(items):
            mf = os.path.join(ROOT, 'results', 'benchmark', 'sims', folders[g], name, 'manifest.json')
            if not os.path.exists(mf):
                continue
            with open(mf) as fh:
                th = json.load(fh).get('thinning') or {}
            if 'early_base_per_label' not in th:
                continue
            seeds.append(seed)
            eb, ec, et = th['early_base_per_label'], th['early_changed_per_label'], th['early_thinned_per_label']
            ratios.append(ec[-1] / eb[-1])
            early_ok &= et[:-1] == ec[:-1] and et[-1] == eb[-1]
            later_ok &= th['realised_thinned_per_label'] == th['realised_changed_per_label']
            moved.append(sum(th['moved_to_nearest_bins']))
            short += sum(th['shortfall'])
        if not seeds:
            continue
        out.setdefault('thinned_members', {})[f'{g}|{lv}'] = dict(
            seeds=seeds, early_progenitors_changed_over_base=[float(np.mean(ratios)), float(min(ratios)),
                                                              float(max(ratios))],
            early_committed_match=bool(early_ok), later_totals_match=bool(later_ok),
            moved_mean=float(np.mean(moved)), shortfall=float(short))
        md.append(f"| {GENERATORS[g]} | {lv} | {len(seeds)} | {np.mean(ratios):.3f} ({min(ratios):.3f} to "
                  f"{max(ratios):.3f}) | {'yes' if early_ok else 'no'} | {'yes' if later_ok else 'no'} | "
                  f"{np.mean(moved):.0f} | {short:.0f} |")
    with open(os.path.join(BASE, 'summary.json'), 'w') as fh:
        json.dump(out, fh, indent=1)
    with open(os.path.join(BASE, 'summary.md'), 'w') as fh:
        fh.write('\n'.join(md) + '\n')
    print('\n'.join(md))


if __name__ == '__main__':
    sys.exit(main())
