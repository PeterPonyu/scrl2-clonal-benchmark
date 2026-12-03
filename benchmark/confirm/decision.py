"""Stage E's decision (notes/benchmark/PROTOCOL.md, sections 7 and 9): the three claims' verdicts from the confirmation
scorer's results on each dataset (benchmark/confirm/score.py's confirmation, results/benchmark/confirm/scores/<id>.json)
and the simulations' summaries, through benchmark/decide.py's decide, which combines everything that decides (each
dataset's effect and eligibility, the tests over datasets, Holm's procedure, "contradicted", the simulations' condition
and labels, the labels "not robust to the unit", "to the pipeline" and "to the snapshot size").

Beside each claim's test, as section 7 prints them and nothing decides by them:
- the weighted random-effects summary over the eligible datasets (benchmark/stats.py's random_effects, REML and the
  Hartung-Knapp variance, no floor), each dataset's variance from the scorer: claim 1's SE_c^2 + s_d^2 / n (s_d^2 / n
  in tier 2; score.claim1_variance), claim 2's D and E from their percentile intervals (score.claim2); a dataset
  without a variance is named and left out of the summary;
- the test with each source's datasets left out in turn, over every eligible dataset, and the summary beside it over
  those of them with a variance: Weinreb; Jindal; Xie; Gao and Barile; and, for claim 1, each tier-2 dataset
  (section 7).
Every claim is decided without Watermelon (section 2.4: beside tier 1, outside every verdict) and reported with it
beside. The datasets by tier: tier 1 the six of section 2.4 (C1 in vivo, C2 cytokine, C3 and C4 CellTag-multi, C5
CREST, C8 cord blood), tier 2 the four records built (T1 setty, T2 pancreas, T4 lung, T5 hemato; T3, dentate, left out
under section 2.4 and reported so); claim 1 reads both tiers (section 9.1), claim 2 tier 1 (section 9.2). A dataset
with no result file is absent and named; a result file of no dataset here is named and not read. A dataset with clones
whose reference trained on clones fails section 2.3's point 4 (its skill's 95% interval not above 0 on its analysed
clones: benchmark/confirm/inclusion.py's record as ledgered, by ruling R3 and DEVIATIONS reading 14) is reported
outside every verdict; one without that record has no decision.

The simulations' summaries (one file, results/benchmark/confirm/simulations.json) are the inputs decide takes:
claim1: dict(simulations={'wf': [L per seed], 'lineagesim': [...]}, seeds={...}); claim2: dict(simulations={'wf':
dict(D=[...], E=[...]), 'diffusion': ...}, seeds={...}) (claim 2's families, section 2.8); claim3: dict(families=..., hidden=..., seeds=...[,
fault_found][, rerun]). Without that file there is no decision.

Nothing here reads a run.
Usage  env/matrix/bin/python -I -W ignore benchmark/confirm/decision.py
    writes results/benchmark/confirm/decision.json
"""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'benchmark'))
import decide as DEC  # noqa: E402
import stats as BS  # noqa: E402

SCORES = os.path.join(ROOT, 'results', 'benchmark', 'confirm', 'scores')
SIMULATIONS = os.path.join(ROOT, 'results', 'benchmark', 'confirm', 'simulations.json')
OUT = os.path.join(ROOT, 'results', 'benchmark', 'confirm', 'decision.json')
# H8 (the coordinating session, 2026-11-29): section 2.3's point 4 as ledgered, benchmark/confirm/inclusion.py's
# record per dataset (reading 14); None only on synthetic results, where the scorer's recomputation stands in for it
INCLUSION_DIR = os.path.join(ROOT, 'results', 'benchmark', 'confirm', 'inclusion')
TIER1 = ('C1', 'C2', 'C3', 'C4', 'C5', 'C8')
TIER2 = ('T1', 'T2', 'T4', 'T5')
BESIDE = ('C7',)                                     # Watermelon (section 2.4)
FIVE_OF_SEVEN = 5                                    # section 9: a dataset counts towards claim 3's real-data
                                                     # estimates with five of its seven entrants having a value
# section 2.4's datasets by study; section 7's sources: a study's laboratory and pipeline, each tier-2 dataset its own
SOURCES = {'C1': 'Weinreb', 'C2': 'Weinreb', 'C3': 'Jindal', 'C4': 'Jindal', 'C5': 'Xie', 'C8': 'Gao and Barile',
           'C7': 'Oren', 'T1': 'setty', 'T2': 'pancreas', 'T4': 'lung', 'T5': 'hemato'}
CREST = 'C5'                                         # section 2.4: its estimates on a line of their own
LEFT_OUT = {'T3': 'dentate: its public record could not be fetched (a bot-protection page, the ledger), so it is left '
                  'out (section 2.4), and that is reported'}


def claim1_datasets(scores, names):
    """decide's claim-1 inputs per dataset (score.confirmation's claim1 inputs: the ratios per draw and the runs on all
    cells), the native arm not run, and each dataset's variance (claim1_variance's)."""
    out, var = {}, {}
    for ds in names:
        c1 = (scores.get(ds) or {}).get('claim1')
        if not c1 or c1.get('not_in_the_matrix'):      # K1: a block the matrix does not name is no input of decide's
            continue
        ratios = {e: [np.nan if x is None else x for x in r] for e, r in c1['inputs']['ratios'].items()}
        out[ds] = dict(source=SOURCES[ds], ratios=ratios, runs=c1['inputs']['runs'], native=DEC.NOT_RUN)
        var[ds] = (c1.get('variance') or {}).get('variance')
    return out, var


def claim2_datasets(scores, names):
    """decide's claim-2 inputs per dataset (score.claim2's at the primary minimum: c_ref, spread, the condition, the
    native arm's values, the values at 49,116 cells) and each dataset's variances of D and E."""
    out, var = {}, {}
    for ds in names:
        c2 = (scores.get(ds) or {}).get('claim2')
        if not c2:
            continue
        for k in ('c_ref', 'spread', 'condition', 'native', 'larger'):      # as the scorer writes them: decide refuses
            if k not in c2:                                                  # what is not its input
                raise KeyError(f'{ds}: claim 2\'s result without {k!r}')
        larger = c2['larger']
        if isinstance(larger, dict):            # point 3: each entrant's spread of its run at 49,116 cells, beside
            larger = dict(larger, spread_all=(c2.get('larger_detail') or {}).get('spread_all'))
        out[ds] = dict(source=SOURCES[ds], c_ref=c2['c_ref'], spread=c2['spread'], condition=c2['condition'],
                       native=c2['native'], larger=larger, spread_all=c2.get('spread_all'))
        v = c2.get('variance') or {}
        var[ds] = (v.get('var_D'), v.get('var_E'))
    return out, var


def beside(effects, variances, why=None):
    """Section 7's summary beside a test (effects: {eligible dataset: its effect}): the random-effects summary over the
    eligible datasets with a variance (those without one named, with the reason the scorer gives, `why`), and the
    claim with each source's datasets left out in turn: the t-test over every other eligible dataset and the summary
    over those of them with a variance (each None where fewer than two datasets remain for it). A dataset without a
    variance leaves the weighted summary only; the t-test keeps it, and the summary's k is printed beside the test's
    (R2, the coordinating session, 2026-11-29)."""
    have = [d for d in effects if variances.get(d) is not None and np.isfinite(variances[d])]
    why = why or {}
    out = dict(datasets=list(effects), without_a_variance=[d for d in effects if d not in have],
               without_a_variance_why={d: why.get(d) or 'no variance recorded' for d in effects if d not in have},
               k_test=len(effects), k_summary=len(have),
               random_effects=BS.random_effects([effects[d] for d in have], [variances[d] for d in have])
               if len(have) >= 2 else None, leave_one_source_out={})
    if len(have) < 2:
        out['note'] = 'fewer than two eligible datasets with a variance: no summary'
    for src in dict.fromkeys(SOURCES[d] for d in effects):
        keep = [d for d in effects if SOURCES[d] != src]
        kv = [d for d in keep if d in have]
        out['leave_one_source_out'][src] = dict(
            datasets=keep, t_test=BS.t_test([effects[d] for d in keep]) if len(keep) >= 2 else None,
            random_effects=BS.random_effects([effects[d] for d in kv], [variances[d] for d in kv])
            if len(kv) >= 2 else None, without_a_variance=[d for d in keep if d not in have], k_test=len(keep),
            k_summary=len(kv))
    return out


def variance_why(scores, ds, claim, effect=None, entrant=None):
    """The scorer's reason a dataset has no variance for a summary (R2): claim 1's or claim 2's variance record, or
    claim 3's per entrant."""
    r = scores.get(ds) or {}
    if claim == 'claim3':
        return ((r.get('claim3_variance') or {}).get(entrant) or {}).get('why')
    v = (r.get(claim) or {}).get('variance') or {}
    if v.get('why'):
        return v['why']
    und = (v.get('draws_undefined') or {}).get(effect) if effect else None
    return f'{und} of the bootstrap draws undefined: no interval, so no variance' if und else None


def outside_every_verdict(scores, names):
    """Section 2.3, point 4: each dataset with clones (every one but tier 2's) whose reference trained on clones has no
    skill with its 95% interval above 0 on its analysed clones is reported outside every verdict, with why (score.py's
    inclusion record). A dataset with a result and without that record stops the decision."""
    out = {}
    for ds in names:
        r = scores.get(ds)
        if r is None or ds in TIER2:
            continue
        inc = r.get('inclusion')
        if not inc or not isinstance(inc.get('condition_met'), bool):
            raise KeyError(f'{ds}: no result of section 2.3\'s condition (point 4): no decision')
        if INCLUSION_DIR is not None:                # H8: the ledgered record decides; the scorer's must equal it
            path = os.path.join(INCLUSION_DIR, f'{ds}.json')
            if not os.path.exists(path):
                raise KeyError(f'{ds}: no ledgered record of section 2.3\'s condition (point 4) ({path}): no decision')
            with open(path) as fh:
                rec = json.load(fh)
            same = rec.get('condition_met') is inc['condition_met'] and _close(rec.get('skill'), inc.get('skill')) \
                and all(_close(a, b) for a, b in zip(rec.get('ci95') or [None, None], inc.get('ci95') or [None, None]))
            if not same:
                raise ValueError(f'{ds}: the scorer\'s recomputation of section 2.3\'s point 4 differs from its ledgered '
                                 f'record ({path}): no decision')
            inc = rec
        if not inc['condition_met']:
            out[ds] = (f"the reference trained on clones: skill {inc.get('skill')}, 95% interval {inc.get('ci95')}, "
                       f"not above 0 (section 2.3, point 4)")
    return out


def _close(a, b, tol=1e-12):
    if a is None or b is None:
        return a is None and b is None
    return abs(float(a) - float(b)) <= tol * max(1.0, abs(float(a)))


def claim3_real(scores, names, outside=None):
    """Claim 3's real-data estimates beside its verdict (section 9.3; section 9's eligible datasets): per entrant, its
    R_B (score.claim3: the mean of its response indices over the conditions) on every dataset of tiers 1 and 2 where at
    least five of the seven entrants have one, combined as a mean over those datasets with its t interval, the weighted
    random-effects summary beside (each dataset's variance from score.claim3_variance), the signed mean kept and the
    mean of |index| over the draws beside it; the mixing ratio's index printed for its one dataset; R_P from the
    cytokine experiment (score.cytokine_block: the mean over the pairs of media, DEVIATIONS, reading 4)."""
    eligible, why = [], {}
    for ds in names:
        c3 = (scores.get(ds) or {}).get('claim3')
        if not c3:
            continue
        n = sum(1 for e in DEC.CLAIM23 if (c3.get(e) or {}).get('R_B') is not None)
        if n >= FIVE_OF_SEVEN:
            eligible.append(ds)
        else:
            why[ds] = f'{n} of the seven entrants with an R_B, fewer than five'
    out = dict(datasets=eligible, not_eligible=why, entrants={})
    for e in DEC.CLAIM23:
        vals, var, absmean = {}, {}, {}
        for ds in eligible:
            r = scores[ds]['claim3'].get(e) or {}
            if r.get('R_B') is None:
                continue
            vals[ds] = r['R_B']
            var[ds] = ((scores[ds].get('claim3_variance') or {}).get(e) or {}).get('variance')
            absmean[ds] = r.get('mean_abs_index')       # over R_B's own conditions and draws (R14)
        rec = dict(R_B=vals, mean=float(np.mean(list(vals.values()))) if vals else None,
                   mean_abs_index=float(np.mean([x for x in absmean.values() if x is not None]))
                   if any(x is not None for x in absmean.values()) else None, mean_abs_index_by_dataset=absmean,
                   beside_conditions_with_an_index={ds: (scores[ds]['claim3'].get(e) or {}).get(
                       'beside_conditions_with_an_index') for ds in eligible})
        rec['t_test'] = BS.t_test(list(vals.values())) if len(vals) >= 2 else None
        rec['beside'] = beside(vals, var, {ds: variance_why(scores, ds, 'claim3', entrant=e) for ds in vals})
        out['entrants'][e] = rec
    mix = {ds: scores[ds]['mixing'] for ds in names if (scores.get(ds) or {}).get('mixing')}
    gone = sorted(set(outside or ()) & set(names))
    out['mixing_index'] = mix or ((f"{', '.join(gone)} outside every verdict (section 2.3, point 4): its mixing index "
                                   f"is printed beside, named (beside.outside_every_verdict)") if gone else
                                  'no dataset with mixing inputs scored')
    cy = (scores.get('C2') or {}).get('cytokine')                 # R_P from the cytokine experiment (section 9.3)
    def pairs_of(e):
        return {k: {x: v.get(x) for x in ('slope', 'slope_uncorrected', 'cells', 'clones', 'fates', 'why')} |
                {'pooled_without_renormalising': (v.get('beside') or {}).get('pooled_without_renormalising')}
                for k, v in ((cy['entrants'].get(e) or {}).get('pairs') or {}).items()}
    out['R_P'] = (dict(entrants={e: dict(R_P=(cy['entrants'].get(e) or {}).get('R_P'),
                                         pairs_with_a_slope=(cy['entrants'].get(e) or {}).get('pairs_with_a_slope'),
                                         beside_pairs_with_a_slope=(cy['entrants'].get(e) or {}).get(
                                             'beside_pairs_with_a_slope'),
                                         pairs=pairs_of(e))
                                 for e in DEC.CLAIM23},
                       pairs=cy.get('pairs'), media_out=cy.get('media_out'),
                       pairs_note=cy.get('note'),
                       note='the mean over all of the dataset\'s pairs of media, none for an entrant without a slope on '
                            'one of them, no interval (the pairs are not independent; section 9.3)')
                  if cy else ('the cytokine experiment (C2) is outside every verdict (section 2.3, point 4): its R_P is '
                              'printed beside, named (beside.outside_every_verdict)' if 'C2' in (outside or ()) else
                              'the cytokine experiment (C2) has no R_P scored'))
    return out


def claim1_umap3(scores, eligible):
    """Beside claim 1 (section 9.1: the 3-D UMAP gives the same ratio, reported beside): each eligible dataset's L from
    the 3-D UMAP's draws as decide reads them (score.confirmation's claim1_umap3_beside), and their mean; nothing
    decides by it."""
    L = {d: ((scores[d].get('claim1_umap3_beside') or {}).get('decision') or {}).get('L') for d in eligible}
    have = [v for v in L.values() if v is not None]
    outside = [d for d in eligible if (scores[d].get('claim1_umap3_beside') or {}).get('not_in_the_matrix')]
    return dict(L=L, mean=float(np.mean(have)) if have else None, datasets_with_an_L=len(have),
                not_in_the_matrix=outside)              # K1: tier 2 has no 3-D UMAP in the matrix


def claim2_readings(scores, names, minimum='min2'):
    """Beside claim 2 (section 9.2): every entrant's reading in every dataset (section 5.7's, from its row's block over
    the earliest third: score.confirmation's entrants at the primary minimum, the run rule 1 gives it) and the pooled
    slope b with its interval; an entrant without a run, or without a block, says so. Nothing decides by them."""
    out = {}
    for ds in names:
        ents = ((scores.get(ds) or {}).get(minimum) or {}).get('entrants')
        if not ents or not (scores.get(ds) or {}).get('claim2'):
            continue
        out[ds] = {}
        for e in DEC.CLAIM23:
            rec = ents.get(e) or {}
            b = (rec.get('row') or {}).get('c2_early_third')
            out[ds][e] = (dict(run=rec.get('run'), reading=b.get('reading'), b=b.get('b'), b_ci95=b.get('b_ci95'),
                               coverage_early_third=(rec.get('row') or {}).get('coverage_early_third'))
                          if b else dict(run=rec.get('run'), reading=None,
                                         why='no run with an estimate' if rec.get('run') is None else
                                         'no block over the earliest third (fewer than 10 covered cells)'))
    return out


def minimum_5(scores, names):
    """Beside the verdicts (section 9: the decision at the primary minimum, the sensitivity analysis at a minimum of 5
    later cells on the same datasets): each dataset's estimates at 5 as the scorer records them, claim 1's L (decide's
    reading of its draws there), claim 2's D and E (its decision at 5), each entrant's R_B; nothing decides by them."""
    out = {}
    for ds in names:
        r = scores.get(ds) or {}
        b = r.get('beside_min5') or {}
        c2 = (r.get('claim2_min5') or {}).get('decision') or {}
        if not b and not c2:
            continue
        out[ds] = dict(scored_cells=b.get('scored_cells'), scored_clones=b.get('scored_clones'),
                       L=((b.get('claim1') or {}).get('decision') or {}).get('L'),
                       D=c2.get('D'), E=c2.get('E'),
                       R_B={e: (v or {}).get('R_B') for e, v in (b.get('claim3') or {}).items()}, note=b.get('note'))
    return out


def crest_line(scores, res, outside):
    """Section 2.4: every claim's estimate for CREST, the one tier-1 dataset from a system absent from the discovery
    data, on its own line with its interval: claim 2's D and E with their percentile intervals within the dataset
    (score.claim2, section 7); claim 1's L and each entrant's R_B with their variances (SE_c^2 + s_d^2 / n, section 7)
    and standard errors; L's and each R_B's interval the percentile interval over the clones' bootstrap with the
    draws held fixed, labelled so, with s_d, n and sqrt(SE_c^2 + s_d^2 / n) beside, no normal interval from three draws
    (R9, the coordinating session, 2026-11-29); its eligibility for each claim, and section 2.3's point 4 where it
    fails it."""
    r = scores.get(CREST)
    if r is None:
        return dict(note='CREST (C5) has no result')
    out = dict(dataset=CREST, outside_every_verdict=outside.get(CREST))
    if CREST in outside:                                 # decide's own reading of its inputs, outside the verdicts
        d1, _ = claim1_datasets({CREST: r}, (CREST,))
        d2, _ = claim2_datasets({CREST: r}, (CREST,))
        c1 = DEC.claim1_dataset(d1[CREST]['ratios'], d1[CREST]['runs']) if d1 else None
        c2 = DEC.claim2_dataset(d2[CREST]['c_ref'], d2[CREST]['spread'], d2[CREST]['condition']) if d2 else None
    else:                                                # among them: the verdicts' own
        c1, c2 = res['claim1']['datasets'].get(CREST), res['claim2']['datasets'].get(CREST)
    v1 = (r.get('claim1') or {}).get('variance') or {}
    out['claim1'] = None if c1 is None else dict(L=c1['L'], eligible=c1['eligible'], **held_fixed(v1))
    v2 = (r.get('claim2') or {}).get('variance') or {}
    out['claim2'] = None if c2 is None else dict(D=c2['D'], E=c2['E'], eligible=c2['eligible'],
                                                  ci95_D=v2.get('ci95_D'), ci95_E=v2.get('ci95_E'))
    c3, v3 = r.get('claim3') or {}, r.get('claim3_variance') or {}
    out['claim3_R_B'] = {e: dict(R_B=(c3.get(e) or {}).get('R_B'), **held_fixed(v3.get(e) or {}))
                         for e in DEC.CLAIM23} if c3 else None
    return out


HELD_FIXED = ("the percentile interval over the clones' bootstrap with the perturbation draws held fixed; it leaves "
              "out the draws' spread s_d^2 / n, given beside")


def held_fixed(v):
    """CREST's interval for L or an R_B (R9): the scorer's percentile interval over the clones' bootstrap with the draws
    held fixed, labelled so; beside it s_d, n and sqrt(SE_c^2 + s_d^2 / n) (the summary's variance, as 'se' with
    'variance'). No normal interval is formed."""
    var = v.get('variance')
    return dict(ci95=v.get('ci95_clones_draws_held_fixed'), ci95_is=HELD_FIXED if v.get('ci95_clones_draws_held_fixed')
                else 'no interval: ' + (v.get('why') or 'no bootstrap'), s_d=v.get('s_d'), n=v.get('draws_defined'),
                SE_c=v.get('SE_c'), variance=var, se=float(np.sqrt(var)) if var is not None else None)


def decision(scores, simulations, with_beside=False):
    """decide.decide on the datasets present (scores: {dataset: score.confirmation's result}), with section 7's
    summaries beside each claim's test; with_beside: Watermelon among the datasets (reported beside, never the
    verdict)."""
    extra = BESIDE if with_beside else ()
    outside = outside_every_verdict(scores, TIER1 + TIER2 + extra)
    every = scores
    scores = {d: r for d, r in scores.items() if d not in outside}
    c1, v1 = claim1_datasets(scores, TIER1 + TIER2 + extra)
    c2, v2 = claim2_datasets(scores, TIER1 + extra)
    res = DEC.decide(claim1=dict(datasets=c1, **simulations['claim1']),
                     claim2=dict(datasets=c2, **simulations['claim2']),
                     claim3=dict(simulations['claim3'], record=claim3_record()))
    e1, e2 = res['claim1']['eligible'], res['claim2']['eligible']
    res['beside'] = dict(
        claim1=beside({d: res['claim1']['datasets'][d]['L'] for d in e1}, v1,
                      {d: variance_why(scores, d, 'claim1') for d in e1}),
        claim2_D=beside({d: res['claim2']['datasets'][d]['D'] for d in e2}, {d: v2[d][0] for d in e2},
                        {d: variance_why(scores, d, 'claim2', 'D') for d in e2}),
        claim2_E=beside({d: res['claim2']['datasets'][d]['E'] for d in e2}, {d: v2[d][1] for d in e2},
                        {d: variance_why(scores, d, 'claim2', 'E') for d in e2}),
        claim1_umap3=claim1_umap3(scores, e1),
        claim2_readings=claim2_readings(scores, TIER1 + extra),
        minimum_5=minimum_5(scores, TIER1 + extra),
        claim3_simulations=simulations.get('claim3_beside', 'not in the simulations\' summaries'),
        claim3_time_tier=simulations.get('claim3_time_tier_beside', 'not in the simulations\' summaries'),
        claim2_simulations=dict(calibrated=simulations.get('claim2_beside', 'not in the simulations\' summaries'),
                                higher_level=simulations.get('claim2_higher_level_beside',
                                                             'not in the simulations\' summaries')),
        diffusion=DIFFUSION_LINE,
        claim2_flat=claim2_flat(scores, TIER1 + extra))
    res['datasets'] = dict(claim1=sorted(c1), claim2=sorted(c2), outside_every_verdict=outside, left_out=LEFT_OUT,
                           absent=sorted((set(TIER1 + TIER2 + extra) - set(c1) | set(TIER1 + extra) - set(c2)) -
                                         set(outside)))
    res['claim3_real'] = claim3_real(scores, TIER1 + TIER2 + extra, outside)   # beside the verdict (section 9.3)
    res['crest'] = crest_line(every, res, outside)                         # its own line (section 2.4)
    res['beside']['outside_every_verdict'] = outside_estimates(every, outside)
    return res


AT_49116_FLAT = ("beside the comparison at 49,116 cells (decide's snapshot size: per effect over the entrants with a "
                 "value at both sizes, each size by its own run; point 3)")


def claim2_flat(scores, names):
    """Beside each dataset's D and E, deciding nothing (the coordinating session, 2026-11-29: claim 2 keeps no flatness
    floor): the scorer's flat entrants and D and E without them, in the matched arm and the native arm. At 49,116 cells
    the line follows the comparison (point 3): decide's snapshot size gives it per effect over the entrants with a value
    at both sizes, beside the comparison's D and E."""
    out = {}
    for ds in names:
        c2 = (scores.get(ds) or {}).get('claim2')
        if c2:
            out[ds] = dict(matched=c2.get('flat_beside'), native=c2.get('native_flat_beside'),
                           at_49116=AT_49116_FLAT,
                           left_by_the_floor=dict(matched=c2.get('left_by_the_floor'),
                                                  native=c2.get('native_left_by_the_floor'),
                                                  at_49116=(c2.get('larger_detail') or {}).get('left_by_the_floor')))
    return out


# R11 (the coordinating session, 2026-11-29): section 2.8's "the diffusion is reported beside" claims 1 and 3
DIFFUSION_LINE = ('Claim 1 has no diffusion run in the frozen counts (section 2.8); the diffusion stands beside claim 3 '
                  '(claim3_simulations).')


# R8 (the coordinating session, 2026-11-29): claim 3's record of the search for a fault of our code (section 9.3), set
# by the coordinating session, committed and named in the ledger: {"departs": [entrants], "fault_found": bool, "rerun":
# bool, "test": the test that fails before and passes after (where a fault was found), "date": ...}
CLAIM3_RECORD = os.path.join(ROOT, 'notes', 'benchmark', 'claim3_check_record.json')


def claim3_record(path=None):
    """The committed record of claim 3's search for a fault (CLAIM3_RECORD), or None where there is none: with an entrant
    departing in the check and no record, decide prints no verdict for claim 3 and says why."""
    path = path or CLAIM3_RECORD
    if not os.path.exists(path):
        return None
    with open(path) as fh:
        rec = json.load(fh)
    for k, t in (('departs', list), ('fault_found', bool), ('rerun', bool)):
        if not isinstance(rec.get(k), t):
            raise ValueError(f'{path}: {k!r} must be a {t.__name__}')
    return rec


def outside_estimates(every, outside):
    """R3 (the coordinating session, 2026-11-29): each dataset that fails section 2.3's point 4 is outside every verdict
    and every summary over datasets (claims 1 and 2, claim 3's mean R_B, the weighted summaries, leaving a source out);
    its own estimates are printed here, named: claim 1's L, claim 2's D and E (decide's reading of its inputs), each
    entrant's R_B, with its inclusion record. No summary is formed with it included."""
    out = {}
    for ds in outside:
        r = every.get(ds) or {}
        d1, _ = claim1_datasets({ds: r}, (ds,))
        d2, _ = claim2_datasets({ds: r}, (ds,))
        c1 = DEC.claim1_dataset(d1[ds]['ratios'], d1[ds]['runs']) if d1 else None
        c2 = DEC.claim2_dataset(d2[ds]['c_ref'], d2[ds]['spread'], d2[ds]['condition']) if d2 else None
        c3 = r.get('claim3') or {}
        cy = r.get('cytokine') or {}
        out[ds] = dict(why=outside[ds], inclusion=r.get('inclusion'), L=None if c1 is None else c1['L'],
                       D=None if c2 is None else c2['D'], E=None if c2 is None else c2['E'],
                       R_B={e: (c3.get(e) or {}).get('R_B') for e in DEC.CLAIM23} if c3 else None,
                       R_P={e: dict(R_P=v.get('R_P'), beside_pairs_with_a_slope=v.get('beside_pairs_with_a_slope'))
                            for e, v in (cy.get('entrants') or {}).items()} if cy else None,
                       mixing_index=r.get('mixing'))       # H7: named as outside, never "not scored"
    return out


def read_scores(folder=None):
    folder = folder or SCORES
    out = {}
    for ds in TIER1 + TIER2 + BESIDE:
        path = os.path.join(folder, f'{ds}.json')
        if os.path.exists(path):
            with open(path) as fh:
                out[ds] = json.load(fh)
    return out


def not_read(folder=None):
    """The result files in the scores' folder of no dataset read here (a left-out dataset's among them), named in the
    decision; the truth reports (truth_<id>.json) are not results."""
    folder = folder or SCORES
    if not os.path.isdir(folder):
        return []
    return sorted(f for f in os.listdir(folder) if f.endswith('.json') and not f.startswith('truth_')
                  and f[:-len('.json')] not in TIER1 + TIER2 + BESIDE)


def main():
    """The decision on the real scores. Guard 2 (the coordinating session, 2026-11-29): the ledgered inclusion records
    decide (H8), so this entry stops where INCLUSION_DIR is None (which only a test sets, for decision() alone); guard
    1: and in a process that imported the scorer check."""
    if INCLUSION_DIR is None:
        raise RuntimeError('decision.main: INCLUSION_DIR is None: the decision on the real scores reads the ledgered '
                           'inclusion records (H8; guard 2)')
    import score as SC                                 # its jsonable, for the result file; guard 1
    SC.confirmation_guard('decision.main')
    if not os.path.exists(SIMULATIONS):
        sys.exit(f'no decision: the simulations\' summaries ({SIMULATIONS}) are not written')
    with open(SIMULATIONS) as fh:
        sims = json.load(fh)
    scores = read_scores()
    res = dict(without_watermelon=decision(scores, sims), with_watermelon_beside=decision(scores, sims, True),
               files_not_read=not_read())
    tmp = OUT + '.tmp'
    with open(tmp, 'w') as fh:
        json.dump(SC.jsonable(res), fh, indent=1)
    os.replace(tmp, OUT)
    r = res['without_watermelon']
    print('verdicts:', r['verdicts'], '\nreasons:', r['reasons'], '\nlabels:', r['labels'])
    return 0


if __name__ == '__main__':
    sys.path.insert(0, HERE)
    sys.exit(main())
