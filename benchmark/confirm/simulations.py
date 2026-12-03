"""The simulations' summaries for stage E's decision (benchmark/confirm/decision.py reads results/benchmark/confirm/
simulations.json): decide.decide's simulation inputs, from stage D's simulated runs (results/benchmark/staged/).
- claim 1 (sections 9 and 9.1): per family, Wright-Fisher seeds 1001-1010 and LineageSim seeds 1001-1030 at the
  calibrated level (benchmark/staged/sims.sh's claim1_bases: the base members), each seed's L from its one draw of 90%
  (score.claim1_simulated; None for a seed with fewer than three entrants with a value), and the numbers of seeds;
- claim 3 (section 9.3): the triplets' scores (benchmark/stagec/score_triplet.py's JSON, one per triplet), the
  families at the calibrated level and the check at Wright-Fisher's hidden level, each triplet's level by its base
  member's suffix (LEVELS: sims.sh's levels; the higher level and LineageSim at beta = 0 are beside and never pooled):
  per entrant of claims 2 and 3, R_B, R_P and whether it is evaluated on each of the protocol's seeds (R_P and R_B
  defined and its coverage of the progenitors in all three members at least half), as stage C's
  decide_dryrun.claim3_inputs reads them; a seed without a score is not evaluated and still one of the family's
  seeds, a seed scored twice or outside the protocol's refused;
- claim 2 (section 9.2; correction C13; DEVIATIONS, readings 1-3): its families Wright-Fisher and the diffusion at the
  calibrated level, seeds 1001-1030, each seed's D and E with five of the seven entrants (claim2), the reading without a
  minimum, the known-answer bracket and c_ref against the truth beside, and table 1's columns per seed (the reference
  and the truth alone); the higher level's members beside. Its rule frozen (the coordinating session, 2026-11-29: the
  special hold ended; the general rule remains: no entrant's score is read before the matrix is complete and the
  pieces are installed after its reading).
simulations.json is written only with every part; the parts made go to simulations_partial.json, with what is
missing. No dataset of the confirmation data is read.
Usage  env/matrix/bin/python -I -W ignore benchmark/confirm/simulations.py
"""
import glob
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, HERE)
import score as SC  # noqa: E402
import stats as BS  # noqa: E402  (benchmark/stats.py, on score's path)

DEC = SC.DEC
STAGED = os.path.join(ROOT, 'results', 'benchmark', 'staged')
OUT = os.path.join(ROOT, 'results', 'benchmark', 'confirm', 'simulations.json')
PARTIAL = os.path.join(ROOT, 'results', 'benchmark', 'confirm', 'simulations_partial.json')
CLAIM1_SEEDS = dict(wf=range(1001, 1011), lineagesim=range(1001, 1031))   # sims.sh's C1_WF and C1_LS


def claim1_members(sims=os.path.join(STAGED, 'sims')):
    """sims.sh's claim1_bases: (family, the base member's folder) at the calibrated level (Wright-Fisher s 0.39,
    LineageSim b 0.40)."""
    return ([('wf', os.path.join(sims, 'wf', f'wf_M100_K3_r{s}_base_s039')) for s in CLAIM1_SEEDS['wf']] +
            [('lineagesim', os.path.join(sims, 'lineagesim', f'ls_r{s}_base_b040')) for s in CLAIM1_SEEDS['lineagesim']])


def claim1(members, defaults_root, inputs_root, runs_root):
    """Each seed's L (score.claim1_simulated) per family, in decide's form: dict(simulations={family: [L per seed]},
    seeds={family: number of seeds}), with each seed's record beside. defaults_root: the base members' runs
    (<root>/<member>/<tool>); inputs_root, runs_root: the claim-1 inputs and their runs (<root>/<member><tag>)."""
    sims, per = {f: [] for f in DEC.FAMILIES}, {f: {} for f in DEC.FAMILIES}
    for f, m in members:
        name = os.path.basename(os.path.normpath(m))
        with np.load(os.path.join(m, 'truth.npz'), allow_pickle=False) as z:   # the base member's scored cells
            rows = np.asarray(z['scored'], int)
        r = SC.claim1_simulated(m, rows, os.path.join(defaults_root, name), inputs_root, runs_root)
        sims[f].append(r['L'])
        per[f][name] = r
    return dict(simulations=sims, seeds={f: len(v) for f, v in sims.items()}), per


# claim 2's seeds (DEVIATIONS, reading 1): the base members every entrant runs on for accuracy at the calibrated level,
# 1001-1030 in each of its families (section 2.8, "Runs on simulated data"); two thirds is then 20 of 30
CLAIM2_SEEDS = dict(wf=range(1001, 1031), diffusion=range(1001, 1031))


def claim2_members(sims=None):
    """Claim 2's families at the calibrated level (section 2.8: Wright-Fisher and the diffusion; LineageSim "cannot
    serve claim 2"; correction C13): their base members on seeds 1001-1030 (DEVIATIONS, reading 1), Wright-Fisher at
    s 0.39 and the diffusion at v 0.59 (sims: STAGED/sims, read when called)."""
    sims = sims or os.path.join(STAGED, 'sims')
    return ([('wf', os.path.join(sims, 'wf', f'wf_M100_K3_r{s}_base_s039')) for s in CLAIM2_SEEDS['wf']] +
            [('diffusion', os.path.join(sims, 'diffusion', f'diff_K2_r{s}_base_v059')) for s in CLAIM2_SEEDS['diffusion']])


# beside claim 2, conditioning nothing (section 2.8: "the higher level is reported beside"): its two families at the
# higher level (s = 1, v = 1), seeds 1001-1010 (sims.sh's BESIDE and DIFF_HID), their triplets' base members
CLAIM2_BESIDE = dict(wf=('s100', range(1001, 1011)), diffusion=('v100', range(1001, 1011)))
# the known-answer test's label for a family with a seed whose truth.npz holds no p_true (the coordinating session,
# 2026-11-29): the seed's bracket cannot be read, so the family has none of the three readings
NO_TRUTH_READING = 'no reading: a seed without its truth'


def claim2_beside_members(sims=None):
    sims = sims or os.path.join(STAGED, 'sims')
    names = dict(wf=lambda s, lv: f'wf_M100_K3_r{s}_base_{lv}', diffusion=lambda s, lv: f'diff_K2_r{s}_base_{lv}')
    return [(f, os.path.join(sims, f, names[f](s, lv))) for f, (lv, seeds) in CLAIM2_BESIDE.items() for s in seeds]


def _summary(vals):
    """Over the seeds with a value: their number, the mean and its t interval (two or more), as benchmark/stats.py's
    t_test gives them."""
    v = [float(x) for x in vals if x is not None]
    if len(v) < 2:
        return dict(n=len(v), mean=float(np.mean(v)) if v else None, ci95=None)
    t = BS.t_test(v)
    return dict(n=len(v), mean=t['mu'], ci95=t['ci95'])


def claim2(members, runs_root):
    """Each seed's D and E (score.claim2_simulated; DEVIATIONS, readings 2 and 3 with its amendment) per family, in
    decide's form: dict(simulations={family: dict(D=[per seed], E=[per seed])}, seeds={family: number}), None for an
    undefined seed; each seed's record; and beside (conditioning nothing): the reading without a minimum (the seeds it
    would define per family, and whether decide's simulations' condition would come out otherwise); the known-answer
    test per family as reading 3's amendment has it (the all-seeds mean of Cov(m, x) with its t interval; lambda_low
    and lambda_up summarised over the seeds with Cov(m, x) > 0, conditioned so, with medians; 'shown' or
    'contradicted' only where every seed has Cov(m, x) > 0, else 'not shown by the bracket'; the seeds without a bracket
    named with their two numbers and bounds, the seeds without a truth apart); the c_ref difference (c_ref_x_summary);
    table 1's columns per seed with family means; and the flat entrants per family (the defined seeds in the claim's
    direction as frozen and without them; those left by the floor of 10 cells)."""
    fams = DEC.CLAIM2_FAMILIES
    sims = {f: dict(D=[], E=[]) for f in fams}
    nomin = {f: dict(D=[], E=[]) for f in fams}
    lam = {f: dict(low=[], up=[], cov=[], seeds=[], bounds=[]) for f in fams}
    cx = {f: [] for f in fams}                    # per seed: {entrant: (c_ref with x, c_ref with y)} where both
    dx = {f: [] for f in fams}
    per = {f: {} for f in fams}
    table1 = {f: {} for f in fams}
    flat = {f: dict(as_frozen=0, without_the_flat=0, defined=0, seeds_with_a_flat_entrant={}) for f in fams}
    for f, m in members:
        name = os.path.basename(os.path.normpath(m))
        with np.load(os.path.join(m, 'truth.npz'), allow_pickle=False) as z:
            rows, counts, clone = np.asarray(z['scored'], int), z['counts'], z['clone_of_scored']
            truths = {'p_true': z['p_true'][rows]} if 'p_true' in z.files else None
            fates = [str(v) for v in z['fates']]
        ends = list(SC.read_manifest(m)['ends'])
        if fates != ends:                    # the counts' and the truths' columns are the fates in truth.npz's order
            raise ValueError(f'{name}: truth.npz\'s fates {fates} are not the manifest\'s ends {ends} in order')
        r = SC.claim2_simulated(m, rows, counts, clone, os.path.join(runs_root, name), truths)
        sims[f]['D'].append(r['D'])
        sims[f]['E'].append(r['E'])
        nomin[f]['D'].append(r['no_minimum']['D'])
        nomin[f]['E'].append(r['no_minimum']['E'])
        b = r['bracket'] or {}
        lam[f]['low'].append(b.get('lambda_low'))
        lam[f]['up'].append(b.get('lambda_up'))
        lam[f]['cov'].append(b.get('cov_m_x'))
        lam[f]['seeds'].append(name)
        lam[f]['bounds'].append(b.get('bounds'))
        both = {e: (r['c_ref_x'][e], r['c_ref'][e]) for e in DEC.CLAIM23
                if r['c_ref_x'].get(e) is not None and r['c_ref'].get(e) is not None}
        cx[f].append(both)
        dx[f].append(float(np.mean([a - c for a, c in both.values()])) if both else None)
        per[f][name] = r
        table1[f][name] = r['table1']
        fb = r['flat_beside']
        if r.get('left_by_the_floor'):                     # the fixed version's floor, not the coverage (beside)
            flat[f].setdefault('left_by_the_floor', {})[name] = r['left_by_the_floor']
        if fb['flat']:
            flat[f]['seeds_with_a_flat_entrant'][name] = sorted(fb['flat'])
        if r['D'] is not None and r['E'] is not None:      # a defined seed, as frozen
            flat[f]['defined'] += 1
            flat[f]['as_frozen'] += int(r['D'] > 0 and r['E'] > 0)
            flat[f]['without_the_flat'] += int(fb['D_without_the_flat'] is not None and fb['E_without_the_flat'] is
                                               not None and fb['D_without_the_flat'] > 0 and fb['E_without_the_flat'] > 0)
    seeds = {f: len(v['D']) for f, v in sims.items()}
    out = dict(simulations=sims, seeds=seeds)

    def condition(s):
        mD, _ = DEC.simulations_condition({f: [np.nan if v is None else v for v in s[f]['D']] for f in fams}, +1, seeds,
                                          fams)
        mE, _ = DEC.simulations_condition({f: [np.nan if v is None else v for v in s[f]['E']] for f in fams}, +1, seeds,
                                          fams)
        return bool(mD and mE)
    beside = dict(seeds=seeds)
    if all(seeds[f] for f in fams):
        met, met0 = condition(sims), condition(nomin)
        beside['no_minimum'] = dict(
            defined={f: sum(1 for D_, E_ in zip(nomin[f]['D'], nomin[f]['E']) if D_ is not None and E_ is not None)
                     for f in fams},
            defined_with_five_of_seven={f: sum(1 for D_ in sims[f]['D'] if D_ is not None) for f in fams},
            condition_met=met0, condition_met_with_five_of_seven=met, outcome_differs=met != met0)
    ka = {}
    for f in fams:
        # reading 3 as amended and the family reading (the coordinating session, 2026-11-29): both labels need every
        # seed; the summaries of lambda_low and lambda_up run over the seeds with Cov(m, x) > 0 (conditioned on its
        # sign), with their medians; the all-seeds mean is that of Cov(m, x)
        pos = [i for i, c in enumerate(lam[f]['cov']) if c is not None and c > 0]
        no_truth = [i for i, c in enumerate(lam[f]['cov']) if c is None]     # no p_true in the seed's truth.npz
        every = len(pos) == len(lam[f]['cov']) and bool(pos)
        low = _summary([lam[f]['low'][i] for i in pos])
        up = _summary([lam[f]['up'][i] for i in pos])
        reading = (NO_TRUTH_READING if no_truth else      # the coordinating session, 2026-11-29: named, no bracket
                   'shown' if every and up['ci95'] is not None and up['ci95'][1] <= 1 else
                   'contradicted' if every and low['ci95'] is not None and low['ci95'][0] > 1 else
                   'not shown by the bracket')
        none = [i for i in range(len(lam[f]['cov'])) if i not in pos and i not in no_truth]
        ka[f] = dict(reading=reading, seeds=len(lam[f]['cov']), seeds_with_a_bracket=len(pos),
                     seeds_without_a_bracket=len(none),
                     without_a_bracket=[dict(seed=lam[f]['seeds'][i], cov_m_x=lam[f]['cov'][i],
                                             bounds=lam[f]['bounds'][i], reading=SC.NO_BRACKET) for i in none],
                     seeds_without_a_truth=[lam[f]['seeds'][i] for i in no_truth],   # the second reading: no p_true,
                     # so no known-answer test there (never "Cov(m, x) not above 0"); a family with one is labelled
                     # NO_TRUTH_READING
                     cov_m_x_over_every_seed=dict(_summary(lam[f]['cov']), of=len(lam[f]['cov'])),
                     conditioned=dict(lambda_low=dict(low, median=_median([lam[f]['low'][i] for i in pos])),
                                      lambda_up=dict(up, median=_median([lam[f]['up'][i] for i in pos])),
                                      seeds=len(pos), of=len(lam[f]['cov']),
                                      note='conditioned on the sign of Cov(m, x), which raises both bounds where the '
                                           'true covariance is near 0'),
                     why_without=('Cov(m, x) over the earliest third not above 0 at the point estimate: lambda is not '
                                  'above 0 there, so the seed shows nothing about lambda <= 1') if none else None)
    beside['known_answer'] = ka
    beside['c_ref_with_x_less_with_y'] = {f: c_ref_x_summary(cx[f], dx[f]) for f in fams}
    # beside the condition, conditioning nothing (the coordinating session, 2026-11-29): table 1's columns per family
    # and seed, from the reference and the truth alone, with each column's mean over the family's seeds
    beside['table1'] = {f: dict(seeds=table1[f], means={k: _summary([t[k] for t in table1[f].values()])['mean']
                                                        for k in TABLE1_COLUMNS}) for f in fams}
    # beside the families' condition, deciding nothing (the coordinating session, 2026-11-29: claim 2 keeps no
    # flatness floor): per family, the defined seeds whose D and E both lie in the claim's direction (above 0) as
    # frozen and with the flat entrants left out, and the seeds with a flat entrant, named
    beside['flat_entrants'] = {f: dict(flat[f], note='defined seeds with D and E both above 0: as frozen, and with the '
                                                     'entrants flat by section 6.1\'s measure left out; deciding '
                                                     'nothing') for f in fams}
    return out, per, beside


def _median(vals):
    v = [float(x) for x in vals if x is not None]
    return float(np.median(v)) if v else None


def c_ref_x_summary(per_seed, dx):
    """The c_ref difference (the coordinating session, 2026-11-29; it decides nothing): per seed the mean over the
    entrants with a value under both x and y of c_ref with x less c_ref with y (dx), its mean and 95% t interval over
    the seeds where both are defined, with their number; beside, each entrant's own mean difference over those seeds,
    and D with x in place of y next to D on the same seeds and entrants (1 less the median over the entrants with both,
    per seed, and the mean over those seeds)."""
    seeds = [i for i, d in enumerate(dx) if d is not None]
    own = {}
    for e in DEC.CLAIM23:
        v = [per_seed[i][e][0] - per_seed[i][e][1] for i in seeds if e in per_seed[i]]
        own[e] = dict(mean=float(np.mean(v)) if v else None, seeds=len(v))
    Dx = [1 - float(np.median([a for a, _ in per_seed[i].values()])) for i in seeds]
    Dy = [1 - float(np.median([c for _, c in per_seed[i].values()])) for i in seeds]
    return dict(_summary(dx), seeds=len(seeds), per_entrant=own,
                D_with_x=dict(per_seed=Dx, mean=float(np.mean(Dx)) if Dx else None),
                D_with_y=dict(per_seed=Dy, mean=float(np.mean(Dy)) if Dy else None),
                note='the same seeds and entrants for both D; it decides nothing')


TABLE1_COLUMNS = ('cov_m_y_early', 'cov_m_y_all', 'cov_m_x_early', 'cov_m_x_all', 'sd_x_early', 'sd_x_all',
                  'earliest_third_clones', 'their_later_cells', 'skill_all', 'skill_early')


# section 2.8's levels by a member's suffix (benchmark/staged/sims.sh's levels and member_name): the hidden level, the
# calibrated one, and those reported beside (the higher level; LineageSim at beta = 0), never pooled with the calibrated
LEVELS = dict(wf=dict(s000='hidden', s039='calibrated', s100='higher'),
              diffusion=dict(v000='hidden', v059='calibrated', v100='higher'),
              lineagesim=dict(b040='calibrated', b050='higher', b000='beta 0'))
# claim 3's seeds (sims.sh's WF_SEEDS and LS_SEEDS at the calibrated level, WF_HID at Wright-Fisher's hidden level)
CLAIM3_SEEDS = dict(wf=range(1001, 1046), lineagesim=range(1001, 1046), hidden=range(1001, 1046))


def family_of(base):
    for prefix, f in (('wf_', 'wf'), ('ls_', 'lineagesim'), ('diff_', 'diffusion')):
        if base.startswith(prefix):
            return f
    raise ValueError(f'{base}: no generator of section 2.8')


def level_of(base):
    """(family, level) of a triplet's base member by its name's suffix (LEVELS); another suffix is refused."""
    f = family_of(base)
    lv = LEVELS[f].get(base.rsplit('_', 1)[-1])
    if lv is None:
        raise ValueError(f'{base}: not a level of section 2.8 for {f} ({", ".join(LEVELS[f])})')
    return f, lv


def claim3(score_folders, tools=None):
    """The triplets' scores in the given folders (as stage C's decide_dryrun.claim3_inputs reads them): {(family,
    level): {entrant: dict(seed=[], R_B=[], R_P=[], evaluated=[])}}, the level by the base member's suffix (level_of),
    each entrant evaluated on a seed where R_P and R_B are defined and its coverage of the progenitors in all three
    members (coverage_all) is at least half; an undefined R_B or R_P is NaN. A seed scored twice for one entrant at
    one level is refused. tools: the entrants read (claim 3's seven by default; the time tier for R16's table)."""
    tools = DEC.CLAIM23 if tools is None else tuple(tools)
    fam = {}
    for folder in score_folders:
        for f in sorted(glob.glob(os.path.join(folder, '*.json'))):
            with open(f) as fh:
                d = json.load(fh)
            g, lv = level_of(d['base'])
            seed = int(d['seed'])
            for r in d['entrants']:
                if r['tool'] not in tools:
                    continue
                cov = r.get('coverage_all')
                ok = r.get('R_P') is not None and r.get('R_B') is not None and cov is not None and cov >= 0.5
                rec = fam.setdefault((g, lv), {}).setdefault(r['tool'], dict(seed=[], R_B=[], R_P=[], evaluated=[]))
                if seed in rec['seed']:
                    raise ValueError(f'{f}: seed {seed} of {g} at the {lv} level is scored twice for {r["tool"]}')
                rec['seed'].append(seed)
                rec['R_B'].append(r['R_B'] if r.get('R_B') is not None else np.nan)
                rec['R_P'].append(r['R_P'] if r.get('R_P') is not None else np.nan)
                rec['evaluated'].append(bool(ok))
    return fam


def _over_seeds(recs, want, what, entrants=None):
    """Each entrant of claims 2 and 3 (or the entrants given) over the seeds `want`, in that order: a seed without its
    score is NaN and not evaluated; a seed outside `want` is refused."""
    want = [int(x) for x in want]
    out = {}
    for e in (DEC.CLAIM23 if entrants is None else entrants):
        r = recs.get(e, dict(seed=[], R_B=[], R_P=[], evaluated=[]))
        extra = sorted(set(r['seed']) - set(want))
        if extra:
            raise ValueError(f'{what}: {e} has seeds {extra} outside the protocol\'s')
        at = {x: i for i, x in enumerate(r['seed'])}
        out[e] = dict(R_B=[r['R_B'][at[x]] if x in at else np.nan for x in want],
                      R_P=[r['R_P'][at[x]] if x in at else np.nan for x in want],
                      evaluated=[bool(r['evaluated'][at[x]]) if x in at else False for x in want])
    return out


def claim3_inputs(fam, seeds=CLAIM3_SEEDS):
    """decide's claim3 dict from claim3's families: the calibrated level's families and Wright-Fisher's hidden level
    for the check, every entrant of claims 2 and 3 over the protocol's seeds (seeds: {family: ..., 'hidden': ...}), and
    the numbers of seeds, which are the protocol's whatever the files hold."""
    cal = {f: _over_seeds(fam.get((f, 'calibrated'), {}), seeds[f], f'{f} at the calibrated level')
           for f in DEC.FAMILIES}
    hid = _over_seeds(fam.get(('wf', 'hidden'), {}), seeds['hidden'], 'Wright-Fisher at the hidden level')
    return dict(families=cal, hidden=hid, seeds=dict({f: len(seeds[f]) for f in DEC.FAMILIES},
                                                     hidden=len(seeds['hidden'])))


# beside claim 3, conditioning nothing (sections 2.8 and 9.3): the diffusion at the calibrated level (1001-1045) and at
# its hidden level (1001-1010), the higher level in each generator and LineageSim at beta = 0 (1001-1010; sims.sh's
# DIFF_SEEDS, DIFF_HID and BESIDE)
CLAIM3_BESIDE = {('diffusion', 'calibrated'): range(1001, 1046), ('diffusion', 'hidden'): range(1001, 1011),
                 ('wf', 'higher'): range(1001, 1011), ('diffusion', 'higher'): range(1001, 1011),
                 ('lineagesim', 'higher'): range(1001, 1011), ('lineagesim', 'beta 0'): range(1001, 1011)}


def claim3_beside(fam, seeds=CLAIM3_BESIDE):
    """Claim 3's results beside its verdict, at the levels and in the family that condition nothing: per (family,
    level), each entrant of claims 2 and 3 over its seeds as decide.claim3_entrant reads a family (evaluability, the
    means, p_B, p_P, p_out, p_in), the seeds without a score, and at a hidden level decide.claim3_check's states (the
    diffusion at v = 0, printed beside: section 9.3)."""
    out = {}
    for (f, lv), want in seeds.items():
        recs = _over_seeds(fam.get((f, lv), {}), want, f'{f} at the {lv} level (beside)')
        got = set().union(*[set(r['seed']) for r in fam.get((f, lv), {}).values()]) if fam.get((f, lv)) else set()
        rec = dict(entrants={e: DEC.claim3_entrant(seeds=len(want), **r) for e, r in recs.items()},
                   seeds=len(want), without_a_score=sorted(set(int(x) for x in want) - got))
        if lv == 'hidden':
            rec['check'] = DEC.claim3_check(recs, len(want))
        if (f, lv) == ('lineagesim', 'beta 0'):         # printed beside with its reason (sections 2.8 and 9.3)
            rec['reason'] = ('LineageSim has no hidden level: at beta = 0 expression still follows the tree and fates '
                             'are drawn per clade, so the end cells near a progenitor show its relatives\' realised '
                             'fates, and a method can tell a change of those fates from a change of sampling with '
                             'nothing of propensity in state (section 2.8)')
        out[f'{f} at the {lv} level'] = rec
    return out


# R16 (the coordinating session, 2026-11-29): the time tier on the triplets beside claim 3 (section 2.8), at the
# calibrated level on seeds 1001-1010, per family
TIME_TIER = ('moscot', 'wot')
TIME_TIER_SEEDS = range(1001, 1011)


def _time_tier_seeds_only(recs, seeds):
    """The time tier's records on its own seeds (R16: 1001-1010; correction C17, 2026-11-30). score_triplet writes a
    record of every tool on every triplet, so the calibrated level's triplets of seeds 1011-1045 carry moscot's and
    Waddington-OT's records too, without a run on all three members (on 1011-1030 the accuracy stage ran them on the
    base member alone; on 1031-1045 nothing ran them): those records are left out. One evaluated on a seed outside
    (a run on all three members there) is refused, never left out."""
    want = {int(x) for x in seeds}
    out = {}
    for e, r in recs.items():
        stray = sorted(int(s) for s, ev in zip(r['seed'], r['evaluated']) if int(s) not in want and ev)
        if stray:
            raise ValueError(f'the time tier: {e} is evaluated on seeds {stray}, outside {min(want)}-{max(want)}')
        keep = [i for i, s in enumerate(r['seed']) if int(s) in want]
        out[e] = {k: [r[k][i] for i in keep] for k in ('seed', 'R_B', 'R_P', 'evaluated')}
    return out


def claim3_time_tier(fam_time, seeds=TIME_TIER_SEEDS):
    """moscot's and Waddington-OT's R_P and R_B per family at the calibrated level on seeds 1001-1010, through the same
    functions as the claim's entrants (score_triplet's R_P and R_B per seed, decide.claim3_entrant per family:
    evaluability, the means, p_B, p_P, p_out, p_in), in a table beside claim 3; they enter no set E (decide's claim 3
    takes the seven entrants of claims 2 and 3 alone). fam_time: claim3(..., tools=TIME_TIER)."""
    out = {}
    for f in DEC.FAMILIES:
        recs = _over_seeds(_time_tier_seeds_only(fam_time.get((f, 'calibrated'), {}), seeds), seeds,
                           f'{f} at the calibrated level (the time tier)', entrants=TIME_TIER)
        rows = {}
        for e, r in recs.items():
            rec = DEC.claim3_entrant(seeds=len(seeds), **r)
            rows[e] = dict(rec, R_P_per_seed=r['R_P'], R_B_per_seed=r['R_B'], evaluated_per_seed=r['evaluated'])
        out[f] = dict(entrants=rows, seeds=[int(x) for x in seeds],
                      note='beside claim 3, deciding nothing: the time tier enters no set E (section 2.8)')
    return out


def claim3_missing(fam, seeds=CLAIM3_SEEDS):
    """The protocol's seeds without a score, per family at the calibrated level and at the hidden level (beside the
    inputs: each is not evaluated there)."""
    def have(k):
        return set().union(*[set(r['seed']) for r in fam.get(k, {}).values()]) if fam.get(k) else set()
    out = {f: sorted(set(seeds[f]) - have((f, 'calibrated'))) for f in DEC.FAMILIES}
    out['hidden'] = sorted(set(seeds['hidden']) - have(('wf', 'hidden')))
    return out


def main():
    SC.confirmation_guard('simulations.main')      # guard 1: not in a process that imported the scorer check
    out, missing = {}, []
    c1, per1 = claim1(claim1_members(), os.path.join(STAGED, 'runs'), os.path.join(STAGED, 'claim1_inputs'),
                      os.path.join(STAGED, 'runs'))
    out['claim1'] = c1
    folders = [os.path.join(STAGED, 'scores', x) for x in ('calibrated', 'hidden')]
    if not os.path.isdir(folders[0]) or not glob.glob(os.path.join(folders[0], '*.json')):
        missing.append('claim 3: the calibrated triplets are not scored (results/benchmark/staged/scores/calibrated)')
    else:
        fam = claim3(folders)
        out['claim3'] = claim3_inputs(fam)
        out['claim3_seeds_without_a_score'] = claim3_missing(fam)
        out['claim3_beside'] = claim3_beside(fam)          # decides nothing (decision.py prints it beside)
        out['claim3_time_tier_beside'] = claim3_time_tier(claim3(folders[:1], tools=TIME_TIER))     # R16, beside
    # claim 2 by its frozen rule (the coordinating session, 2026-11-29: the special hold ends; the general rule remains,
    # this summary being made only once the matrix is complete and the pieces installed after its reading); the
    # higher level's members beside, conditioning nothing
    per2 = {}
    members, higher = claim2_members(), claim2_beside_members()
    absent = [m for _, m in members + higher if not os.path.exists(os.path.join(m, 'truth.npz'))]
    if absent:
        missing.append(f'claim 2: {len(absent)} members not generated (the first {absent[0]})')
    else:
        out['claim2'], per2, out['claim2_beside'] = claim2(members, os.path.join(STAGED, 'runs'))
        hi, _, hi_beside = claim2(higher, os.path.join(STAGED, 'runs'))
        out['claim2_higher_level_beside'] = dict(simulations=hi, beside=hi_beside)
    res = dict(SC.jsonable(out), claim1_per_seed=SC.jsonable(per1), claim2_per_seed=SC.jsonable(per2),
               missing=missing)
    path = OUT if not missing else PARTIAL
    tmp = path + '.tmp'
    with open(tmp, 'w') as fh:
        json.dump(res, fh, indent=1)
    os.replace(tmp, path)
    print(f'written {path}; missing: {missing}')
    return 0


if __name__ == '__main__':
    sys.exit(main())
