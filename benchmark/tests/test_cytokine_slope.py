"""R_P on the cytokine experiment (benchmark/confirm/score.py: media_pair, cytokine_block; section 9.3) by the
coordinating session's reading 4 (DEVIATIONS, 2026-11-29: a pair of media compared over the fates they share), on
synthetic truths and shares: no dataset and no run is read.
- each run's rows over the shared fates divided by their sum there, in both media (a row whose sum there is not
  positive, or not finite, without an estimate), every entrant alike, nothing clipped;
- a clone's minimum of later cells counted over the shared fates in each medium; each medium's own count beside;
- the slope by hand through the origin, the denominator corrected within each medium's strata over the shared fates;
  the pooled slope without renormalising beside;
- the media in: two fates and 50 analysed clones on each medium alone; R_P the mean over the pairs with a slope."""
import os
import sys
import tempfile

import numpy as np

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'benchmark', 'confirm'))
sys.path.insert(0, os.path.join(ROOT, 'benchmark', 'staged'))
import score as SC  # noqa: E402


def test_the_media_are_the_drivers():
    import real_plan as RP
    assert SC.MEDIA == RP.MEDIA and SC.MIN_CLONES == 50


def medium(rng, rows, keys, ends, n_strata=2, extra_rows=()):
    """A medium's truth: the day-2 cells (rows, full-file numbering) with their clones' later counts over its ends."""
    K = len(ends)
    uk = sorted(set(keys))
    comp = {k: rng.dirichlet(np.ones(K)) for k in uk}
    per_stratum = {s: {k: rng.multinomial(rng.integers(1, 5), comp[k]) for k in uk} for s in range(n_strata)}
    strata = {f'4|L{s}': np.array([per_stratum[s][k] for k in keys], float) for s in range(n_strata)}
    counts = sum(strata.values())
    all_rows = np.r_[rows, np.asarray(extra_rows, int)]
    if len(extra_rows):
        ek = [f'x{i}' for i in range(len(extra_rows))]
        extra = np.tile(np.eye(K)[0] * 3, (len(extra_rows), 1))
        counts = np.vstack([counts, extra])
        strata = {k: np.vstack([v, extra / n_strata]) for k, v in strata.items()}
        keys = list(keys) + ek
    return dict(rows=all_rows, counts=counts, n=counts.sum(1), ends=list(ends), clone_key_of_row=np.array(keys),
                strata_counts=strata, scored_clones=len(set(keys)), scored_cells=len(all_rows))


def plugin_over(strata, idx):
    """Section 5.2 within strata, written out: per stratum of two or more cells (n_s/n)^2 sum over idx of
    y_sk (1 - y_sk) / (n_s - 1), y over every fate of the medium; a one-cell stratum takes the pooled composition's
    term with its factor n / (n - 1), times (1/n)^2."""
    rows = len(next(iter(strata.values())))
    out = np.zeros(rows)
    for i in range(rows):
        ms = [np.asarray(v[i], float) for v in strata.values()]
        n = sum(m.sum() for m in ms)
        pooled = sum(ms) / n
        vp = (pooled * (1 - pooled))[idx].sum() * n / (n - 1)
        for m in ms:
            ns = m.sum()
            if ns >= 2:
                y = m / ns
                out[i] += (ns / n) ** 2 * (y * (1 - y))[idx].sum() / (ns - 1)
            elif ns == 1:
                out[i] += (1 / n) ** 2 * vp
    return out


def by_hand(qa, qb, ya, yb, va, vb, keys):
    use = np.all(np.isfinite(qa), 1) & np.all(np.isfinite(qb), 1)
    _, inv, cnt = np.unique(keys[use], return_inverse=True, return_counts=True)
    w = 1.0 / cnt[inv]
    dp, dy = (qb - qa)[use], (yb - ya)[use]
    return (w * (dp * dy).sum(1)).sum() / ((w * (dy * dy).sum(1)).sum() - (w * (va + vb)[use]).sum())


def test_the_pair_over_the_shared_fates():
    rng = np.random.default_rng(3)
    n = 120
    rows = np.arange(1000, 1000 + n)
    keys = [f'c{i // 2}' for i in range(n)]                      # two day-2 cells per clone
    a = medium(rng, rows, keys, ['Ba', 'Er', 'Mo', 'Neu', 'Eos'], extra_rows=[5, 6])   # Eos in a only
    b = medium(rng, rows, keys, ['Ba', 'Er', 'Mo', 'Neu', 'cDC'], extra_rows=[7])      # cDC in b only
    # a clone with two later cells over a's own fates but one over the shared ones: out of the pair (reading 4)
    a['counts'][:2] = [0, 0, 0, 1, 1]
    for st in a['strata_counts'].values():
        st[:2] = [0, 0, 0, 0.5, 0.5]
    Pa = rng.dirichlet(np.ones(5), len(a['rows'])) * 0.9          # rows as returned, summing to 0.9 over a's ends
    Pb = rng.dirichlet(np.ones(5), len(b['rows'])) * 1.1
    Pa[10, :4] = 0.0                                              # no share on the shared fates: no estimate there
    Pb[20, 2] = np.nan                                            # not finite: no estimate
    r = SC.media_pair(a, b, Pa, Pb)
    S_ = ['Ba', 'Er', 'Mo', 'Neu']
    assert r['fates'] == S_
    ca, cb = a['counts'][:n, :4], b['counts'][:n, :4]
    keep = (ca.sum(1) >= 2) & (cb.sum(1) >= 2)
    assert not keep[0] and not keep[1] and r['cells'] == int(keep.sum())
    assert r['own_count']['a']['cells'] == n + 2 and r['own_count']['b']['clones'] == 61
    kk = np.array(keys)[keep]
    qa = Pa[:n][keep][:, :4] / Pa[:n][keep][:, :4].sum(1, keepdims=True)
    qb = Pb[:n][keep][:, :4] / Pb[:n][keep][:, :4].sum(1, keepdims=True)
    qa[~np.isfinite(qa).all(1)] = np.nan
    ya, yb = ca[keep] / ca[keep].sum(1, keepdims=True), cb[keep] / cb[keep].sum(1, keepdims=True)
    sa = {k: v[:n][keep][:, :4] for k, v in a['strata_counts'].items()}
    sb = {k: v[:n][keep][:, :4] for k, v in b['strata_counts'].items()}
    va, vb = SC.S.correction_strata_plugin(sa), SC.S.correction_strata_plugin(sb)
    want = by_hand(qa, qb, ya, yb, va, vb, kk)
    assert np.isclose(r['slope'], want, rtol=1e-10)
    # renormalising one medium only, or neither, gives another number: the footing matters here
    qa1 = Pa[:n][keep][:, :4]
    assert abs(by_hand(qa1, qb, ya, yb, va, vb, kk) - want) > 1e-6
    assert r['cells_used'] == int((np.isfinite(qa).all(1) & np.isfinite(qb).all(1)).sum())
    # beside: pooled without renormalising (shares as stored, compositions over each medium's own fates), on the cells
    # the analysis uses and with its correction within strata over the shared fates: it differs in the footing alone
    na, nb = a['counts'][:n][keep], b['counts'][:n][keep]
    pa, pb = Pa[:n][keep][:, :4], Pb[:n][keep][:, :4]
    ya0, yb0 = (na / na.sum(1, keepdims=True))[:, :4], (nb / nb.sum(1, keepdims=True))[:, :4]
    va0 = plugin_over({k: v[:n][keep] for k, v in a['strata_counts'].items()}, [0, 1, 2, 3])
    vb0 = plugin_over({k: v[:n][keep] for k, v in b['strata_counts'].items()}, [0, 1, 2, 3])
    pa_use = np.where(np.isfinite(qa).all(1)[:, None], pa, np.nan)        # the analysis's cells
    assert np.isclose(r['beside']['pooled_without_renormalising'], by_hand(pa_use, pb, ya0, yb0, va0, vb0, kk), rtol=1e-10)
    full = {k: v[:n][keep] for k, v in a['strata_counts'].items()}
    assert np.allclose(SC._variance_over(full, list(range(5))), SC.S.correction_strata_plugin(full))   # every fate


def test_the_media_in_and_the_mean_over_pairs(monkeypatch):
    rng = np.random.default_rng(5)
    n = 160
    rows = np.arange(n)
    keys = [f'c{i // 2}' for i in range(n)]
    ends = ['Ba', 'Er', 'Mo', 'Neu']
    T = {m: medium(rng, rows, keys, ends) for m in SC.MEDIA}
    T['Epo']['scored_clones'] = 47                                # below the minimum on its own: no estimate
    T['SCF'] = dict(T['SCF'], ends=['Ba'])                        # one fate: no estimate
    P = {m: rng.dirichlet(np.ones(4), n) for m in SC.MEDIA}
    with tempfile.TemporaryDirectory() as tmp:
        for m in SC.MEDIA:
            d = os.path.join(tmp, f"C2_{m.replace(' ', '_')}_{SC.L}")
            os.makedirs(d)
            open(os.path.join(d, 'manifest.json'), 'w').write('{}')
        monkeypatch.setitem(SC.PATHS, 'inputs', tmp)
        monkeypatch.setattr(SC, 'truth', lambda ds, ml, medium=None, **k: dict(T[medium], medium=medium))
        med_of = {os.path.join(tmp, f"C2_{m.replace(' ', '_')}_{SC.L}"): m for m in SC.MEDIA}
        monkeypatch.setattr(SC, 'shares_at', lambda inputs, runs, tool, r, e: dict(P=P[med_of[inputs]], run=tool))
        out = SC.cytokine_block(entrants=('scrl',))
    assert out['media_in'] == ['full cocktail', 'G-csf', 'M-csf'] and set(out['media_out']) == {'Epo', 'SCF'}
    assert out['pairs'] == [['full cocktail', 'G-csf'], ['full cocktail', 'M-csf'], ['G-csf', 'M-csf']]
    e = out['entrants']['scrl']
    want = [SC.media_pair(dict(T[a], medium=a), dict(T[b], medium=b), P[a], P[b])['slope'] for a, b in out['pairs']]
    assert e['pairs_with_a_slope'] == sum(v is not None for v in want)
    assert np.isclose(e['R_P'], np.mean([v for v in want if v is not None]))


def test_R_P_over_all_of_the_datasets_pairs(monkeypatch):
    """R_P in R14's form (the coordinating session, 2026-11-29): the mean over all of the dataset's pairs (the media
    that meet the minimum), none for an entrant without a slope on one of them; beside, the mean over the pairs with a
    slope, their number, and each pair without one with why; a pair without a slope for every entrant said in one
    line."""
    rng = np.random.default_rng(5)
    n = 160
    rows = np.arange(n)
    keys = [f'c{i // 2}' for i in range(n)]
    ends = ['Ba', 'Er', 'Mo', 'Neu']
    T = {m: medium(rng, rows, keys, ends) for m in SC.MEDIA}
    T['Epo']['scored_clones'] = 47
    T['SCF'] = dict(T['SCF'], ends=['Ba'])
    P = {m: rng.dirichlet(np.ones(4), n) for m in SC.MEDIA}
    with tempfile.TemporaryDirectory() as tmp:
        for m in SC.MEDIA:
            d = os.path.join(tmp, f"C2_{m.replace(' ', '_')}_{SC.L}")
            os.makedirs(d)
            open(os.path.join(d, 'manifest.json'), 'w').write('{}')
        monkeypatch.setitem(SC.PATHS, 'inputs', tmp)
        monkeypatch.setattr(SC, 'truth', lambda ds, ml, medium=None, **k: dict(T[medium], medium=medium))
        med_of = {os.path.join(tmp, f"C2_{m.replace(' ', '_')}_{SC.L}"): m for m in SC.MEDIA}
        monkeypatch.setattr(SC, 'shares_at', lambda inputs, runs, tool, r, e: dict(P=P[med_of[inputs]], run=tool))
        real = SC.media_pair

        def pair(ta, tb, Pa, Pb):                  # the second pair has no slope: its denominator not above 0
            r = real(ta, tb, Pa, Pb)
            if (ta['medium'], tb['medium']) == ('full cocktail', 'M-csf'):
                r = dict(r, slope=None, why='the corrected denominator not above 0 (the uncorrected slope 0.1)')
            return r
        monkeypatch.setattr(SC, 'media_pair', pair)
        out = SC.cytokine_block(entrants=('scrl', 'fatecompass'))
        e = out['entrants']['scrl']
        assert e['R_P'] is None and e['beside_pairs_with_a_slope']['pairs'] == 2 and e['beside_pairs_with_a_slope']['of'] == 3
        two = [e['pairs'][k]['slope'] for k in ('full cocktail | G-csf', 'G-csf | M-csf')]
        assert np.isclose(e['beside_pairs_with_a_slope']['mean'], np.mean(two))
        assert list(e['beside_pairs_with_a_slope']['without']) == ['full cocktail | M-csf']
        assert 'denominator not above 0' in e['beside_pairs_with_a_slope']['without']['full cocktail | M-csf']
        assert out['pairs_without_a_slope_for_every_entrant'] == ['full cocktail | M-csf'] and 'no entrant' in out['note']
        monkeypatch.setattr(SC, 'media_pair', real)
        out = SC.cytokine_block(entrants=('scrl',))
        assert out['entrants']['scrl']['R_P'] is not None or out['entrants']['scrl']['beside_pairs_with_a_slope']['without']
