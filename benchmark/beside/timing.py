"""Item 4 beside the frozen verdicts (notes/benchmark/BESIDE_2026-12-01.md): the timing simulation, as the author
accepted it. Claim 2, commitment timing (sections 5.7 and 9.2), read again on simulated members that vary the early
signal and the clone depth, with the scorer's own functions. It decides nothing, and no verdict, rule or frozen file
changes.

**The design (fixed).**
- Families: claim 2's two (section 2.8), Wright-Fisher (benchmark/sims/wf_clones.py) and the diffusion
  (benchmark/sims/branching_diffusion.py).
- Early signal, four visibility levels: hidden (s = 0, v = 0); intermediate, half the calibrated level (s = 0.195,
  v = 0.295); calibrated (s = 0.39, v = 0.59); higher (s = v = 1).
- Clone depth: the later samples' fractions times 0.5, 1 and 2 (the generators' --later-scale; the early sample's
  fraction unchanged).
- Seeds 1101-1110, never used before: the confirmation simulations use 1001-1045, and a rerun after a corrected fault
  takes the same numbers of seeds from 1046 (section 2.8), so at most 1046-1090.
- The base member alone, generated with its seed alone: 2 x 4 x 3 x 10 = 240 datasets.
- Entrants: claim 2's seven (decide.CLAIM23) at their defaults with rule 1's remedies, run as benchmark/staged/sims.sh
  runs them on a member (benchmark/beside/timing_sims.sh).

**What the depth changes.** The later samples observe more or fewer cells, and so each clone's later end-state cells;
the early sample is the same cells. A clone is scored only with two or more later end-state cells (section 4's primary
minimum), so a shallower sampling mostly removes scored clones rather than thinning each clone: depth changes the
number of scored clones much more than the later cells per clone, and read as it is, depth is confounded with the
number of clones, the sample size.

**The equal-clones readout, the main readout across depths** (the coordinating session's condition, 2026-12-01). For
each family, level and seed, the target n is the fewest scored clones over its three depths, the clones counted as
claim 2's reading uses them (the distinct clones of claim2_simulated's inputs, truth.npz's clone_of_scored). At each
depth, ten draws (d = 0-9) each keep n of the member's scored clones, chosen without replacement by
np.random.default_rng([seed, the depth in hundredths, d]) from the sorted clones (DRAW_RULE). Claim 2's inputs (the
scored rows, their counts, their clones, p_true at them) are restricted to the chosen clones' cells, in their order, and
every per-seed quantity is computed as in the unequalised reading: score.claim2_simulated (D, E), each entrant's reading
(score.c2_block_text) and the checks between them. A depth with n clones is drawn whole: the same set in every draw, so
one computation stands for the ten and its spread over the draws is 0, never a spread made up; its record must equal the
unequalised one (Mismatch). Per cell and entrant, over the ten draws: the mean, standard deviation (ddof 1), minimum and
maximum of the usable seeds, of each reading's count, and of the medians of D and of E over the seeds; beside them, n
per seed with its range per cell, and the scored clones and later cells per clone at each depth.

**Names.** A dataset is <family>_<level>_<depth>_r<seed>: wf or diff (the generators' prefixes), s or v and the
visibility in thousandths (s0195: s = 0.195), d and the later samples' scale in hundredths (d050: 0.5). Its cell of the
grid is the name less the seed.

**Per dataset,** claim 2's quantities exactly as benchmark/confirm/simulations.py's claim2 computes them: that
function itself, at each level and depth over both families' ten seeds (the layout in which it reads the calibrated
level), which calls score.claim2_simulated on each member's truth.npz (scored cells, clone counts, clones, p_true), the
fates checked against the manifest's ends. score.claim2_simulated holds no reading of section 5.7 per entrant, so each
entrant's reading is score.c2_block_text's over the same cells (its covered cells of the earliest third, the clone
weights there, 2,000 draws of the earliest third's clones, seed 0), as the real data's rows hold it
(score.Accuracy.score's c2_early_third). The block's point c_ref and spread ratio, and the reference's Cov(m, y), must
equal claim2_simulated's; a difference stops the analysis (Mismatch). Beside them, the clone depth realised: the
cells, the scored cells and clones, and the later end-state cells per scored cell.

**The unequalised reading, beside it: per cell (family, level, depth) and entrant,** each member read on all its scored
clones:
- the number of seeds with each reading of section 5.7 (READINGS; 'no reading' where the entrant has no run with an
  estimate for a scored cell, or fewer than 10 covered cells in the earliest third);
- the usable seeds: those whose D and E are defined (claim2_simulated's eligible: Cov(m, y) above 0 at the point
  estimate and five of the seven entrants with a value for both quantities), as simulations.claim2 counts a defined
  seed, and beside them the seeds defined without a minimum; per entrant, the seeds with a value for c_ref, for the
  spread ratio and for both (coverage of the earliest third at least one half, 10 covered cells, the quantity
  defined), which are what the five of seven counts;
- the medians over the seeds of every per-seed value reported, each over the seeds with a value, with their number.

Beside them, simulations.claim2's own summaries of each family at that level and depth (the seeds' D and E, the
known-answer test, the c_ref difference, table 1's means, the flat entrants), and decide.simulations_condition over both
families as claim 2 reads its simulations: printed, deciding nothing.

**The guards.** As benchmark/beside/claim1_more.py gives the scorer a list of every run it reads: every member of the
plan must hold the files read (MEMBER_FILES) and its runs folder a run of each of the seven entrants, and nothing that
is not on the plan may lie under sims/ or runs/; otherwise the analysis stops (Missing, a NotAResultYet) before
anything is read, naming what is absent or extra. Each member's manifest must be the plan's (base member, seed,
visibility, later scale). Then the scorer's own guards: a record not yet a result is refused (finding F1), an absent
run of the seven is not made (K4), a remedy that stands without its run stops the reading (H2).

**Rule 1 for the driver.** `remedies` names the remedied runs to make where a default stopped, as
benchmark/staged/remedy_needed.py does on a triplet, here on the lone base member: the default not finished, or with
no estimate for any of the member's scored cells (the cells claim 2 reads), the rows as stored.

  env/matrix/bin/python -I benchmark/beside/timing.py plan
  env/matrix/bin/python -I benchmark/beside/timing.py remedies --runs DIR <member folder> ...
  env/matrix/bin/python -I -W ignore benchmark/beside/timing.py score

Writes results/benchmark/beside/timing/scores/: <cell>.json (24: the equal-clones readout under equal_clones, with each
draw's record, and the unequalised reading under unequalised, with every seed's record), summary.md (the equal-clones
readout first, the unequalised reading beside it) and record.md.
"""
import argparse
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common as C  # noqa: E402

SC = C.SC
DEC = SC.DEC
T = C.T
SD = SC.SD
import simulations as SIM  # noqa: E402  (benchmark/confirm, on common's path)
from score_perturbed import REMEDIED, read_run  # noqa: E402  (benchmark/stageb, on score's path)

OUT = os.path.join(C.OUT, 'timing')
SIMS = os.path.join(OUT, 'sims')
RUNS = os.path.join(OUT, 'runs')
SCORES = os.path.join(OUT, 'scores')

FAMILIES = DEC.CLAIM2_FAMILIES                      # ('wf', 'diffusion'): claim 2's two families (section 2.8)
GENERATOR = dict(wf='benchmark/sims/wf_clones.py', diffusion='benchmark/sims/branching_diffusion.py')
PREFIX = dict(wf=('wf', 's'), diffusion=('diff', 'v'))      # the generators' prefixes and visibility letters
LEVELS = (('hidden', dict(wf=0.0, diffusion=0.0)),
          ('intermediate', dict(wf=0.195, diffusion=0.295)),     # half the calibrated level
          ('calibrated', dict(wf=0.39, diffusion=0.59)),          # section 2.8's calibrated level
          ('higher', dict(wf=1.0, diffusion=1.0)))
DEPTHS = (0.5, 1.0, 2.0)                            # the later samples' fractions times these
SEEDS = tuple(range(1101, 1111))
FIRST_NEW_SEED = 1101                               # section 2.8: confirmation 1001-1045, a rerun 1046-1090 at most
MEMBER_FILES = ('manifest.json', 'truth.npz', 'obs.csv', 'pca50.npy', 'dpt.npy')     # what the scorer reads
NO_READING = 'no reading'
# section 5.7's readings in its order (its readings 1 and 3 share the label 'not readable'), then no reading
READINGS = ('not readable', 'opposite direction', 'c_ref above 1: not later', 'later', 'wrong rather than late',
            'undecided', NO_READING)
SHORT = {'later': 'L', 'wrong rather than late': 'W', 'c_ref above 1: not later': 'A', 'undecided': 'U',
         'opposite direction': 'O', 'not readable': 'N', NO_READING: 'X'}
DRAWS = 10                                          # the equal-clones draws per member, d = 0-9
DRAW_RULE = ("n per (family, level, seed): the fewest scored clones over its depths (the distinct clones of "
             "claim2_simulated's inputs, truth.npz's clone_of_scored); at each depth, draw d keeps the n clones "
             "np.sort(np.random.default_rng([seed, round(100 * depth), d]).choice(np.unique(clone_of_scored), n, "
             "replace=False)), and claim 2's inputs (scored rows, counts, clones, p_true at them) are restricted to "
             "their cells, in their order; a depth with n clones is drawn whole")
WHOLE_NOTE = ('drawn whole: its n clones are every scored clone, the same set in every draw, so one computation stands '
              'for the ten draws and their spread is 0')
ID_KEYS = ('cell', 'family', 'level', 'visibility', 'later_scale', 'seeds', 'datasets')
# what a draw's record keeps of claim2_simulated's record, and of each entrant's block (with the intervals)
DRAW_CLAIM2 = ('D', 'E', 'eligible', 'why_not', 'cov_my', 'entrants_D', 'entrants_E', 'entrants_both', 'c_ref',
               'spread', 'why_no_value', 'no_minimum', 'earliest_third_cells')
DRAW_BLOCK = ('cov_py', 'c_ref', 'sd_ratio', 'cov_my', 'b')


class Missing(SC.NotAResultYet):
    """A member or run of the plan that is not made, or a folder that is not on the plan: nothing is read."""


# ---------------------------------------------------------------------------------------------------------- the plan
def level_tag(family, v):
    return f'{PREFIX[family][1]}{int(round(1000 * v)):04d}'


def depth_tag(d):
    return f'd{int(round(100 * d)):03d}'


def cell_of(family, v, d):
    return f'{PREFIX[family][0]}_{level_tag(family, v)}_{depth_tag(d)}'


def name_of(family, v, d, seed):
    return f'{cell_of(family, v, d)}_r{seed}'


def plan():
    """The 240 datasets, seed by seed (each seed's 24 cells together, so that a stage stopped part way leaves every cell
    with nearly the same number of seeds): name, cell, family, level, visibility, later_scale, seed, generator."""
    rows = []
    for seed in SEEDS:
        for f in FAMILIES:
            for label, vis in LEVELS:
                for d in DEPTHS:
                    rows.append(dict(name=name_of(f, vis[f], d, seed), cell=cell_of(f, vis[f], d), family=f,
                                     level=label, visibility=vis[f], later_scale=d, seed=seed, generator=GENERATOR[f]))
    if len({r['name'] for r in rows}) != len(rows) or min(r['seed'] for r in rows) < FIRST_NEW_SEED:
        raise ValueError('the plan repeats a name or takes a seed below 1101')
    return rows


PLAN_COLUMNS = ('name', 'family', 'level', 'visibility', 'later_scale', 'seed', 'generator')


def plan_lines(rows=None):
    """The plan as the driver reads it: a header line starting with '#', then one tab-separated line per dataset."""
    rows = plan() if rows is None else rows
    return ['# ' + '\t'.join(PLAN_COLUMNS)] + ['\t'.join(f'{r[k]:g}' if isinstance(r[k], float) else str(r[k])
                                                         for k in PLAN_COLUMNS) for r in rows]


# ------------------------------------------------------------------------------------------- rule 1 for the driver
def remedies_needed(member, runs):
    """The remedied runs to make on one base member (benchmark/staged/remedy_needed.py's rule, on a lone member): for
    each entrant with a remedy (score_perturbed.REMEDIED), where its default stopped (not finished, or no estimate for
    any of the member's scored cells, the rows as stored: score_perturbed.read_run) and the remedied run has no record
    yet. Returns [(member, remedied tool)]."""
    name = os.path.basename(os.path.normpath(member))
    base = os.path.join(runs, name)
    with np.load(os.path.join(member, 'truth.npz'), allow_pickle=False) as z:
        rows = np.asarray(z['scored'], int)
    man = SC.read_manifest(member)
    ends, n = list(man['ends']), int(man['cells'])
    out = []
    for tool, remedy in REMEDIED.items():
        P, _ = read_run(base, tool, ends, n)
        stopped = P is None or not np.all(np.isfinite(P[rows]), 1).any()
        if stopped and not os.path.exists(os.path.join(base, remedy, 'run_status.json')):
            out.append((member, remedy))
    return out


# -------------------------------------------------------------------------------------------------------- the guards
def listed(rows, sims, runs):
    """The list of what the analysis reads: every member of the plan with MEMBER_FILES, and in its runs folder a run of
    each of the seven entrants (a folder, whose record the scorer then reads under its own guards); nothing under sims/
    or runs/ that is not on the plan. Raises Missing, naming what is absent or extra, before anything is read."""
    names = [r['name'] for r in rows]
    want = set(names)
    missing = []
    for nm in names:
        missing += [os.path.join(sims, nm, f) for f in MEMBER_FILES if not os.path.exists(os.path.join(sims, nm, f))]
        missing += [os.path.join(runs, nm, t) for t in DEC.CLAIM23 if not os.path.isdir(os.path.join(runs, nm, t))]
    extra = [os.path.join(root, x) for root in (sims, runs) if os.path.isdir(root) for x in sorted(os.listdir(root))
             if os.path.isdir(os.path.join(root, x)) and x not in want]
    if missing or extra:
        what = ([f'{len(missing)} absent (the first: {", ".join(C.relative(p) for p in missing[:5])})'] if missing
                else []) + ([f'{len(extra)} not on the plan ({", ".join(C.relative(p) for p in extra[:5])})']
                            if extra else [])
        raise Missing(f'the timing simulation: {"; ".join(what)}: an absent member or run is never an outcome, and '
                      f'nothing off the plan is read')
    return dict(members=[os.path.join(sims, n) for n in names],
                runs=[os.path.join(runs, n, t) for n in names for t in DEC.CLAIM23])


def check_manifest(r, member):
    """The member is the plan's: the base member of its seed, at its visibility and later scale (a scale of 1 is not
    recorded), from its family's generator."""
    man = SC.read_manifest(member)
    scale = float((man.get('later_scale') or {}).get('scale', 1.0))
    got = (man.get('member'), int(man.get('seed', -1)), float(man.get('visibility', np.nan)), scale,
           man.get('generator'))
    want = ('base', r['seed'], r['visibility'], r['later_scale'], r['generator'])
    if got != want:
        raise C.Mismatch(f'{r["name"]}: its manifest gives (member, seed, visibility, later scale, generator) {got}, '
                         f'the plan {want}')
    return man


# ------------------------------------------------------------------------------------------------- per dataset
def clone_inputs(member):
    """Claim 2's inputs on a member as simulations.claim2 reads them: truth.npz's scored rows, their clones' later
    counts, their clones, and p_true at them (None without it); truth.npz's fates must be the manifest's ends, in
    order."""
    name = os.path.basename(os.path.normpath(member))
    with np.load(os.path.join(member, 'truth.npz'), allow_pickle=False) as z:
        rows, counts, clone = np.asarray(z['scored'], int), z['counts'], z['clone_of_scored']
        x = z['p_true'][rows] if 'p_true' in z.files else None
        fates = [str(v) for v in z['fates']]
    ends = list(SC.read_manifest(member)['ends'])
    if fates != ends:
        raise ValueError(f'{name}: truth.npz\'s fates {fates} are not the manifest\'s ends {ends} in order')
    return rows, counts, clone, x


def readings(member, rows, counts, clone, rec, runs):
    """Each entrant's reading of section 5.7 on one member (score.c2_block_text, as the real data's rows hold it), over
    the cells score.claim2_simulated read for rec (rows, counts, clone: its inputs): the reference trained on those
    clones, the earliest third by their pseudotime, the run by rule 1 (score.shares_at). rec: claim2_simulated's record,
    against which the reference's Cov(m, y) and each block's point c_ref and spread ratio are checked (Mismatch)."""
    name = os.path.basename(os.path.normpath(member))
    snap = SC.Snapshot(member)
    ends = list(SC.read_manifest(member)['ends'])
    rows, counts, clone = np.asarray(rows, int), np.asarray(counts, float), np.asarray(clone)
    y = counts / counts.sum(1, keepdims=True)
    mhat = T.clone_reference(snap.array('pca50.npy')[rows], y, clone)
    dpt = snap.array('dpt.npy')[rows]
    early = dpt <= np.quantile(dpt, 1 / 3)
    cov_my = float(SD.c2_quantities(mhat[early], y[early], mhat[early], C.S.clone_weights(clone[early]))[3])
    if not abs(cov_my - rec['cov_my']) <= 1e-12 * max(1.0, abs(rec['cov_my'])):
        raise C.Mismatch(f'{name}: the reference rebuilt gives Cov(m, y) {cov_my!r}, claim2_simulated '
                         f'{rec["cov_my"]!r}')
    out = {}
    for tool in DEC.CLAIM23:
        ch = SC.shares_at(member, os.path.join(runs, name), tool, rows, ends)
        rd = dict(run=ch['run'], verdict=ch['verdict'])
        P = ch['P']
        if P is None:
            out[tool] = dict(rd, reading=NO_READING, why='no run with an estimate for a scored cell (rule 2)')
            continue
        rd['coverage_early_third'] = float(np.all(np.isfinite(P), 1)[early].mean())
        blk = SC.c2_block_text(P, y, mhat, clone, early)
        if blk is None:
            out[tool] = dict(rd, reading=NO_READING, why=SC.FLOOR_WHY)
            continue
        for k, kk in (('c_ref', 'c_ref'), ('sd_ratio', 'spread')):
            v = rec[kk][tool]
            if v is not None and not abs(blk[k] - v) <= 1e-12 * max(1.0, abs(v)):
                raise C.Mismatch(f'{name}: {tool}\'s block gives {k} {blk[k]!r}, claim2_simulated {v!r}')
        out[tool] = dict(rd, reading=blk['reading'], block=blk)
    return out


def realised_depth(member):
    """The clone depth realised in a member: its cells (the early sample's and the later samples'), its scored cells
    and clones, and the later end-state cells per scored cell (truth.npz's counts)."""
    man = SC.read_manifest(member)
    with np.load(os.path.join(member, 'truth.npz'), allow_pickle=False) as z:
        n = np.asarray(z['counts'], float).sum(1)
        clones = len(np.unique(z['clone_of_scored']))
    by_day = {int(k): int(v) for k, v in man['cells_by_day'].items()}
    early = int(man['early_days'][0])
    return dict(cells=int(man['cells']), early_cells=by_day.get(early, 0),
                later_cells=int(sum(v for k, v in by_day.items() if k != early)), scored_cells=int(len(n)),
                scored_clones=int(clones), later_cells_per_scored_mean=float(n.mean()) if len(n) else None,
                later_cells_per_scored_median=float(np.median(n)) if len(n) else None)


def score_level_depth(rows, sims, runs):
    """One level and depth in both families: simulations.claim2 over their members (the families' ten seeds each), then
    each member's readings and realised depth. Returns (claim2's family summaries, its beside, {name: record})."""
    members = []
    for r in rows:
        m = os.path.join(sims, r['name'])
        check_manifest(r, m)
        members.append((r['family'], m))
    out, per, beside = SIM.claim2(members, runs)
    recs = {}
    for r, (f, m) in zip(rows, members):
        rec = per[f][r['name']]
        rows_, counts, clone, _ = clone_inputs(m)
        recs[r['name']] = dict(claim2=rec, readings=readings(m, rows_, counts, clone, rec, runs),
                               depth=realised_depth(m))
    return out, beside, recs


# ------------------------------------------------------------------------------------------- the equal-clones readout
def target_counts(rows, sims):
    """n per (family, level, seed): the fewest scored clones over its depths on the plan (its three in the whole plan),
    each counted as claim 2's reading uses them, the distinct clones of claim2_simulated's inputs; beside it, at each
    depth, the scored clones and their mean later end-state cells per clone. Returns {(family, level, seed): dict}."""
    out = {}
    for r in rows:
        _, counts, clone, _ = clone_inputs(os.path.join(sims, r['name']))
        uc, first = np.unique(clone, return_index=True)       # a clone's later counts are the same in each of its cells
        t = out.setdefault((r['family'], r['level'], r['seed']), dict(scored_clones={}, later_cells_per_clone={}))
        t['scored_clones'][r['later_scale']] = int(len(uc))
        t['later_cells_per_clone'][r['later_scale']] = (float(np.asarray(counts, float)[first].sum(1).mean())
                                                        if len(uc) else None)
    for key, t in out.items():
        t['n'] = min(t['scored_clones'].values())
        if t['n'] < 1:
            raise ValueError(f'{key}: a depth without a scored clone, so no equal-clones readout')
        t['depths'] = sorted(t['scored_clones'])
        t['drawn_whole'] = [d for d in t['depths'] if t['scored_clones'][d] == t['n']]
    return out


def draw_clones(clone, n, seed, scale, d):
    """The clones kept by draw d at a depth (sorted): n of the distinct clones given, chosen without replacement by
    np.random.default_rng([seed, the depth in hundredths, d]) from the sorted clones (DRAW_RULE); with n all of them,
    every clone, the same set in every draw."""
    uc = np.unique(np.asarray(clone))
    n = int(n)
    if not 0 < n <= len(uc):
        raise ValueError(f'{n} clones asked of {len(uc)}')
    if n == len(uc):
        return uc
    rng = np.random.default_rng([int(seed), int(round(100 * scale)), int(d)])
    return np.sort(rng.choice(uc, size=n, replace=False))


def draw_record(rec, rd):
    """What a draw keeps: claim2_simulated's per-seed values (DRAW_CLAIM2) and each entrant's reading, run, coverage and
    block values with their intervals (DRAW_BLOCK)."""
    out = {}
    for e, x in rd.items():
        out[e] = {k: v for k, v in x.items() if k != 'block'}
        if 'block' in x:
            out[e].update({k: x['block'][k] for k in DRAW_BLOCK})
            out[e].update({f'{k}_ci95': x['block'][f'{k}_ci95'] for k in DRAW_BLOCK})
    return dict(claim2={k: rec[k] for k in DRAW_CLAIM2}, readings=out)


def equal_member(r, sims, runs, n, unequal, draws=DRAWS):
    """A member's equal-clones draws: for each draw, claim 2's inputs restricted to the cells of the clones it keeps
    (draw_clones), score.claim2_simulated on them and each entrant's reading (readings), as in the unequalised reading.
    A member with n scored clones is drawn whole once (WHOLE_NOTE), and its record must equal the unequalised one
    (unequal: its record there)."""
    m = os.path.join(sims, r['name'])
    rows, counts, clone, x = clone_inputs(m)
    uc = np.unique(clone)
    whole = len(uc) == n
    out = []
    for d in ([0] if whole else range(draws)):
        keep = np.isin(clone, draw_clones(clone, n, r['seed'], r['later_scale'], d))
        args = (rows[keep], counts[keep], clone[keep])
        rec = SC.claim2_simulated(m, *args, os.path.join(runs, r['name']), None if x is None else {'p_true': x[keep]})
        rd = readings(m, *args, rec, runs)
        if whole and (SC.jsonable(rec) != SC.jsonable(unequal['claim2']) or
                      SC.jsonable(rd) != SC.jsonable(unequal['readings'])):
            raise C.Mismatch(f'{r["name"]}: drawn whole, its record is not the unequalised reading\'s')
        out.append(dict(draw=f'0-{draws - 1}' if whole else d, clones=int(len(np.unique(clone[keep]))),
                        cells=int(keep.sum()), **draw_record(rec, rd)))
    return dict(n=int(n), scored_clones=int(len(uc)), drawn_whole=bool(whole), note=WHOLE_NOTE if whole else None,
                draws=out)


def spread_of(values):
    """Over the draws: the mean, the standard deviation (ddof 1), the minimum and the maximum of the values, a draw
    without a value (None) left out; their number, and every draw's value. Values all equal (a member drawn whole,
    or draws that agree) have that value as their mean and a standard deviation of exactly 0, not a rounding's."""
    v = [float(x) for x in values if x is not None and np.isfinite(x)]
    out = dict(draws=len(v), of=len(values), per_draw=list(values))
    if not v:
        return dict(out, mean=None, sd=None, min=None, max=None)
    same = min(v) == max(v)
    return dict(out, mean=v[0] if same else float(np.mean(v)),
                sd=(0.0 if same else float(np.std(v, ddof=1))) if len(v) > 1 else None, min=min(v), max=max(v))


def equal_cell(rows, eq, targets, draws=DRAWS):
    """One cell's equal-clones readout over its seeds and the draws: per draw, the usable seeds (D and E defined), the
    medians of D and of E over them and each entrant's count of seeds per reading; over the draws, spread_of each. A
    member drawn whole gives its one record to every draw."""
    per = [eq[r['name']] for r in rows]
    usable, med_D, med_E = [], [], []
    counts = {e: {k: [] for k in READINGS} for e in DEC.CLAIM23}
    for d in range(draws):
        recs = [p['draws'][0] if p['drawn_whole'] else p['draws'][d] for p in per]
        ok = [x['claim2'] for x in recs if x['claim2']['D'] is not None and x['claim2']['E'] is not None]
        usable.append(len(ok))
        med_D.append(float(np.median([c['D'] for c in ok])) if ok else None)
        med_E.append(float(np.median([c['E'] for c in ok])) if ok else None)
        for e in DEC.CLAIM23:
            for k in READINGS:
                counts[e][k].append(sum(1 for x in recs if x['readings'][e]['reading'] == k))
    tg = [targets[(r['family'], r['level'], r['seed'])] for r in rows]
    s = rows[0]['later_scale']
    ns = [t['n'] for t in tg]
    return dict(rule=DRAW_RULE, draws=draws, whole_note=WHOLE_NOTE,
                target=dict(per_seed={str(r['seed']): dict(n=t['n'], scored_clones_by_depth=t['scored_clones'],
                                                           later_cells_per_clone_by_depth=t['later_cells_per_clone'],
                                                           drawn_whole_at=t['drawn_whole']) for r, t in zip(rows, tg)},
                            range=[int(min(ns)), int(max(ns))], median=float(np.median(ns))),
                scored_clones=over_seeds([t['scored_clones'][s] for t in tg]),
                later_cells_per_clone=over_seeds([t['later_cells_per_clone'][s] for t in tg]),
                drawn_whole_seeds=[r['seed'] for r, p in zip(rows, per) if p['drawn_whole']],
                usable=spread_of(usable), median_D=spread_of(med_D), median_E=spread_of(med_E),
                readings={e: {k: spread_of(v) for k, v in c.items()} for e, c in counts.items()},
                per_seed={r['name']: dict(seed=r['seed'], **eq[r['name']]) for r in rows})


def over_seeds(values):
    """Over a cell's seeds: the median, the minimum and the maximum of the values (a seed without one left out)."""
    v = [float(x) for x in values if x is not None]
    return dict(median=float(np.median(v)) if v else None, min=min(v) if v else None, max=max(v) if v else None,
                per_seed=list(values))


# ------------------------------------------------------------------------------------------------- per cell
def leaves(x, prefix=''):
    """Every number of a record by its path ('claim2.c_ref.pba'): the per-seed values whose medians are reported
    (booleans, texts and lists are not values)."""
    out = {}
    if isinstance(x, dict):
        for k, v in x.items():
            out.update(leaves(v, f'{prefix}{k}.'))
    elif isinstance(x, (int, float, np.integer, np.floating)) and not isinstance(x, (bool, np.bool_)):
        out[prefix[:-1]] = float(x)
    return out


def medians(records):
    """The median of each per-seed value over the seeds where it is a finite number, with their number."""
    vals = {}
    for rec in records:
        for k, v in leaves(rec).items():
            if np.isfinite(v) and k.rsplit('.', 1)[-1] != 'seed':
                vals.setdefault(k, []).append(v)
    return {k: dict(median=float(np.median(v)), n=len(v)) for k, v in sorted(vals.items())}


def condition_both(out):
    """decide.simulations_condition over both families at one level and depth, as claim 2 reads its simulations (the
    means of D and of E over seeds above 0 at 0.05 one-sided, two thirds of the seeds defined): beside, deciding
    nothing. Where one family has no member at this level and depth (a part of the plan), there is no condition."""
    if not all(out['seeds'].get(f) for f in FAMILIES):
        return dict(met=None, why='not both families at this level and depth')
    res = {}
    for k in ('D', 'E'):
        met, fam = DEC.simulations_condition({f: [np.nan if v is None else v for v in out['simulations'][f][k]]
                                              for f in FAMILIES}, +1, out['seeds'], FAMILIES)
        res[k] = dict(met=bool(met), families=fam)
    return dict(res, met=bool(res['D']['met'] and res['E']['met']),
                note='decide.simulations_condition over both families at this level and depth; deciding nothing')


def cell_record(rows, out, beside, recs, cond):
    """One cell (family, level, depth) over its seeds: the readings' counts, the usable seeds, the entrants' values and
    the medians; simulations.claim2's summaries of the family beside."""
    r0 = rows[0]
    f = r0['family']
    per = [recs[r['name']] for r in rows]
    n = len(per)
    defined = sum(1 for p in per if p['claim2']['D'] is not None and p['claim2']['E'] is not None)
    if defined != beside['flat_entrants'][f]['defined']:
        raise C.Mismatch(f'{r0["cell"]}: {defined} seeds with D and E, simulations.claim2 counts '
                         f'{beside["flat_entrants"][f]["defined"]}')
    counts = {e: {k: sum(1 for p in per if p['readings'][e]['reading'] == k) for k in READINGS}
              for e in DEC.CLAIM23}
    for e, c in counts.items():
        if sum(c.values()) != n:
            raise ValueError(f'{r0["cell"]}: {e} has a reading outside section 5.7\'s: '
                             f'{[p["readings"][e]["reading"] for p in per]}')
    values = {e: dict(c_ref=sum(1 for p in per if p['claim2']['c_ref'][e] is not None),
                      spread=sum(1 for p in per if p['claim2']['spread'][e] is not None),
                      both=sum(1 for p in per if e in p['claim2']['entrants_both']))
              for e in DEC.CLAIM23}
    no_min = sum(1 for p in per if p['claim2']['no_minimum']['D'] is not None)
    return dict(cell=r0['cell'], family=f, level=r0['level'], visibility=r0['visibility'],
                later_scale=r0['later_scale'], seeds=[r['seed'] for r in rows], datasets=[r['name'] for r in rows],
                usable=dict(seeds=n, defined=defined, defined_without_a_minimum=no_min,
                            rule='D and E defined: Cov(m, y) above 0 and five of the seven entrants with a value for '
                                 'both quantities (score.claim2_simulated\'s eligible), as simulations.claim2 counts '
                                 'a defined seed'),
                readings=counts, entrant_values=values, medians=medians(per),
                family_summaries=dict(simulations=out['simulations'][f], known_answer=beside['known_answer'][f],
                                      c_ref_with_x_less_with_y=beside['c_ref_with_x_less_with_y'][f],
                                      table1=beside['table1'][f], flat_entrants=beside['flat_entrants'][f]),
                condition_both_families=cond,
                per_seed={r['name']: dict(seed=r['seed'], **recs[r['name']]) for r in rows})


# ------------------------------------------------------------------------------------------------------ the outputs
def _m(cell, key, nd=3, signed=True):
    """A median of the cell as the summary prints it: signed to nd decimals (a quantity) or plain (a number of cells
    or clones), with the number of seeds behind it where that is not every seed."""
    v = cell['medians'].get(key)
    if v is None:
        return '—'
    s = C.fmt(v['median'], nd) if signed else f"{v['median']:.{nd}f}"
    return s if v['n'] == len(cell['seeds']) else f'{s} ({v["n"]})'


def _readings_text(c):
    return ' '.join(f'{v}{SHORT[k]}' for k, v in c.items() if v) or '—'


def _condition_text(cond):
    if cond.get('met') is None:
        return '—'
    return ', '.join(f"{k} {'met' if cond[k]['met'] else 'not met'}" for k in ('D', 'E'))


NAMES = dict(wf='Wright-Fisher (s)', diffusion='the diffusion (v)')


def _spread(s, nd=1, signed=False, count=False):
    """A value over the draws as the summary prints it: mean ± standard deviation [minimum, maximum], with the number of
    draws that have a value where not every one has."""
    if not s or s.get('mean') is None:
        return '—'
    f = (lambda v: C.fmt(v, nd)) if signed else (lambda v: f'{v:.{nd}f}')
    g = (lambda v: f'{v:.0f}') if count else f
    sd = '—' if s['sd'] is None else f"{s['sd']:.{nd}f}"
    txt = f"{f(s['mean'])} ± {sd} [{g(s['min'])}, {g(s['max'])}]"
    return txt if s['draws'] == s['of'] else f"{txt} ({s['draws']} of {s['of']} draws)"


def _seeds(s, nd=0):
    """A value over a cell's seeds: median [minimum, maximum]."""
    if not s or s.get('median') is None:
        return '—'
    return f"{s['median']:.{nd}f} [{s['min']:.{nd}f}, {s['max']:.{nd}f}]"


def _equal_readings_text(c):
    """An entrant's readings over the draws: each reading met in some draw, its count's mean ± sd [min, max]."""
    return '; '.join(f"{SHORT[k]} {_spread(s, 1, count=True)}" for k, s in c.items() if s['max']) or '—'


def depth_statement(cells):
    """The plain statement of what depth changes here, from the members' scored clones and later end-state cells per
    clone (each cell's median over its seeds): per family, the factor from the shallowest depth to the deepest of each,
    the median over the levels."""
    lo, hi = min(DEPTHS), max(DEPTHS)
    fac = {}
    for f in FAMILIES:
        r_cl, r_lc = [], []
        for label, _ in LEVELS:
            a = [c['equal_clones'] for c in cells if (c['family'], c['level'], c['later_scale']) == (f, label, lo)]
            b = [c['equal_clones'] for c in cells if (c['family'], c['level'], c['later_scale']) == (f, label, hi)]
            if a and b:
                r_cl.append(b[0]['scored_clones']['median'] / a[0]['scored_clones']['median'])
                r_lc.append(b[0]['later_cells_per_clone']['median'] / a[0]['later_cells_per_clone']['median'])
        if r_cl:
            fac[f] = (float(np.median(r_cl)), float(np.median(r_lc)))
    why = ('A clone is scored only with two or more later end-state cells, so a shallower sampling mostly removes '
           'scored clones rather than thinning each clone, and read as it is, depth is confounded with the number of '
           'clones, the sample size. The equal-clones readout therefore reads every depth of a family, level and seed '
           'on the same number of clones, n.')
    if not fac:
        return f'{why} (The cells read here do not hold depths {lo:g} and {hi:g} of a family, so no factor is given.)'
    detail = '; '.join(f'{NAMES[f]}, the scored clones {v[0]:.2f} times and the later cells per clone {v[1]:.2f} times'
                       for f, v in fac.items())
    head = ('**Depth here changes the number of scored clones much more than the later cells per clone.**'
            if all(v[0] > v[1] for v in fac.values()) else
            '**Depth here does not change the number of scored clones more than the later cells per clone in every '
            'family.**')
    return (f'{head} From depth {lo:g} to depth {hi:g} (each cell\'s median over its seeds, the median over the '
            f'levels): {detail}. {why}')


def summary(cells, draws=DRAWS):
    """summary.md: the equal-clones readout first, the main readout across depths, with the plain statement of what
    depth changes and each cell's clone counts and later cells per clone; the unequalised reading beside it, per family
    the cells' usable seeds and medians, the entrants' readings, and their c_ref and spread ratio."""
    md = ['# The timing simulation beside the frozen verdicts (item 4)', '',
          'Claim 2 (sections 5.7 and 9.2) read again on base members whose early signal (visibility) and clone depth '
          '(the later samples\' fractions times 0.5, 1 and 2) vary, seeds 1101-1110, claim 2\'s seven entrants at '
          'their defaults with rule 1\'s remedies. It decides nothing.', '',
          '## The equal-clones readout: the main readout across depths', '', depth_statement(cells), '',
          '- **n:** for each family, level and seed, the fewest scored clones over its depths, the clones counted as '
          'claim 2\'s reading uses them (the distinct clones of claim2_simulated\'s inputs).',
          f'- **Draws:** at each depth, {draws} draws (d = 0-{draws - 1}), each keeping n of the member\'s scored '
          f'clones without replacement: np.sort(np.random.default_rng([seed, depth in hundredths, d]).choice(the '
          f'sorted scored clones, n, replace=False)). Claim 2\'s inputs are restricted to the chosen clones\' cells, '
          f'and every per-seed quantity (D, E, each entrant\'s reading, the checks between them) is computed as in the '
          f'unequalised reading.',
          '- **Drawn whole:** a depth with n clones keeps every clone, the same set in every draw: one computation '
          'stands for the draws, so its spread is 0 and none is made up; its record equals the unequalised one.',
          '- **Over the draws:** mean ± standard deviation (ddof 1) [minimum, maximum] of the usable seeds (D and E '
          'defined), of the medians of D and of E over the usable seeds, and of each entrant\'s seeds per reading.',
          '- **Readings (section 5.7):** L later, W wrong rather than late, A c_ref above 1: not later, U undecided, O '
          'opposite direction, N not readable, X no reading (no run with an estimate, or fewer than 10 covered cells '
          'in the earliest third), each from score.c2_block_text over the entrant\'s covered cells of the earliest '
          'third, whatever its coverage there, as the real data\'s rows hold it.', '']
    for f in FAMILIES:
        fc = [c for c in cells if c['family'] == f]
        md += [f'### {NAMES[f][0].upper() + NAMES[f][1:]}', '',
               '| level | visibility | depth | scored clones: median [range] | later cells per clone: median [range] | '
               'n: median [range] | drawn whole | usable seeds | median D | median E |',
               '|---|---|---|---|---|---|---|---|---|---|']
        for c in fc:
            q = c['equal_clones']
            md.append(f"| {c['level']} | {c['visibility']:g} | {c['later_scale']:g} | {_seeds(q['scored_clones'])} | "
                      f"{_seeds(q['later_cells_per_clone'], 2)} | {q['target']['median']:.0f} "
                      f"[{q['target']['range'][0]}, {q['target']['range'][1]}] | "
                      f"{len(q['drawn_whole_seeds'])}/{len(c['seeds'])} | {_spread(q['usable'], 1, count=True)} | "
                      f"{_spread(q['median_D'], 3, True)} | {_spread(q['median_E'], 3, True)} |")
        md += ['', '#### Readings: seeds per reading over the draws', '',
               '| level | depth | ' + ' | '.join(DEC.CLAIM23) + ' |', '|---|---|' + '---|' * len(DEC.CLAIM23)]
        for c in fc:
            md.append(f"| {c['level']} | {c['later_scale']:g} | " + ' | '.join(
                _equal_readings_text(c['equal_clones']['readings'][e]) for e in DEC.CLAIM23) + ' |')
        md.append('')
    md += ['## The unequalised reading, beside it', '',
           'Each member read on all its scored clones, so that the number of clones differs between depths.', '',
           '- **Usable seeds:** D and E defined (Cov(m, y) above 0 at the point estimate, and five of the seven '
           'entrants with a value for both quantities), as simulations.claim2 counts a defined seed.',
           '- **Medians:** over the seeds with a value; their number follows in brackets where it is not every seed.',
           '- **Condition:** decide.simulations_condition over both families at that level and depth (D and E), '
           'beside and deciding nothing.',
           '- **Readings:** seeds per reading, the letters as above.', '']
    for f in FAMILIES:
        fc = [c['unequalised'] for c in cells if c['family'] == f]
        md += [f'### {NAMES[f][0].upper() + NAMES[f][1:]}', '',
               '| level | visibility | depth | usable | D | E | Cov(m, y) | condition | scored clones | later cells '
               'per scored cell | earliest third: clones | reference skill, earliest third |',
               '|---|---|---|---|---|---|---|---|---|---|---|---|']
        for c in fc:
            md.append(f"| {c['level']} | {c['visibility']:g} | {c['later_scale']:g} | "
                      f"{c['usable']['defined']}/{c['usable']['seeds']} | {_m(c, 'claim2.D')} | {_m(c, 'claim2.E')} | "
                      f"{_m(c, 'claim2.cov_my', 4)} | {_condition_text(c['condition_both_families'])} | "
                      f"{_m(c, 'depth.scored_clones', 1, False)} | "
                      f"{_m(c, 'depth.later_cells_per_scored_mean', 2, False)} | "
                      f"{_m(c, 'claim2.table1.earliest_third_clones', 1, False)} | "
                      f"{_m(c, 'claim2.table1.skill_early')} |")
        md += ['', '#### Readings', '', '| level | depth | ' + ' | '.join(DEC.CLAIM23) + ' |',
               '|---|---|' + '---|' * len(DEC.CLAIM23)]
        for c in fc:
            md.append(f"| {c['level']} | {c['later_scale']:g} | " +
                      ' | '.join(_readings_text(c['readings'][e]) for e in DEC.CLAIM23) + ' |')
        md += ['', '#### c_ref / spread ratio (medians; seeds with a value for both)', '',
               '| level | depth | ' + ' | '.join(DEC.CLAIM23) + ' |', '|---|---|' + '---|' * len(DEC.CLAIM23)]
        for c in fc:
            md.append(f"| {c['level']} | {c['later_scale']:g} | " + ' | '.join(
                f"{_m(c, f'claim2.c_ref.{e}', 2)} / {_m(c, f'claim2.spread.{e}', 2)} [{c['entrant_values'][e]['both']}]"
                for e in DEC.CLAIM23) + ' |')
        md.append('')
    return '\n'.join(md) + '\n'


def record(cells, started, argv, sims, runs, draws=DRAWS):
    used = {}
    for c in cells:
        for p in c['unequalised']['per_seed'].values():
            for e, rd in p['readings'].items():
                k = 'remedied run used' if rd['run'] and rd['run'] != e else 'default run used' if rd['run'] else \
                    'no run with an estimate'
                used[k] = used.get(k, 0) + 1
    seeds = sorted({s for c in cells for s in c['seeds']})
    eq = [p for c in cells for p in c['equal_clones']['per_seed'].values()]
    whole = sum(1 for p in eq if p['drawn_whole'])
    return ('# Record: the timing simulation beside the frozen verdicts (item 4)\n\n'
            f'- Code: benchmark/beside/timing.py at {C.commit()}.\n'
            f"- Run: {started} to {C.stamp()}, `env/matrix/bin/python -I -W ignore benchmark/beside/timing.py "
            f"{' '.join(argv)}`.\n"
            f'- Readouts: the equal-clones readout, the main readout across depths ({DRAW_RULE}); {draws} draws per '
            f'member, {sum(len(p["draws"]) for p in eq)} computed, {whole} of the {len(eq)} members drawn whole (one '
            f'computation standing for the {draws} draws). Beside it, the unequalised reading: every member on all '
            f'its scored clones.\n'
            f'- Read, under the scorer\'s guards and the list of every member and run (timing.listed): '
            f'{sum(len(c["seeds"]) for c in cells)} base members in {C.relative(sims)}/ (manifest.json, truth.npz, '
            f'obs.csv, pca50.npy, dpt.npy), and the runs of claim 2\'s seven entrants on each in '
            f'{C.relative(runs)}/ by rule 1 ({", ".join(f"{v} {k}" for k, v in sorted(used.items()))}); all read '
            f'only.\n'
            f'- Seeds {seeds[0]}-{seeds[-1]}; {len(cells)} cells (family, level, depth).\n'
            f'- Wrote: {len(cells)} cell files (<cell>.json: the equal-clones readout with each draw\'s record under '
            f'equal_clones, the unequalised reading with every seed\'s record under unequalised), summary.md (the '
            f'equal-clones readout first), record.md.\n')


def score(rows=None, sims=SIMS, runs=RUNS, out=SCORES, argv=('score',), draws=DRAWS):
    """Reads the plan's members and runs (rows: the plan, or a part of it for the tests) and writes the outputs: the
    unequalised reading per level and depth, then the equal-clones readout of every member (draws per member)."""
    SC.confirmation_guard('timing.score')         # guard 1: not in a process that imported the scorer check
    started = C.stamp()
    rows = plan() if rows is None else list(rows)
    listed(rows, sims, runs)
    unequal, recs = [], {}
    pairs = {}
    for r in rows:
        pairs.setdefault((r['level'], r['later_scale']), []).append(r)
    for (level, scale), rr in pairs.items():
        rr = sorted(rr, key=lambda r: (FAMILIES.index(r['family']), r['seed']))
        fam_out, beside, rec = score_level_depth(rr, sims, runs)
        recs.update(rec)
        cond = condition_both(fam_out)
        for f in FAMILIES:
            fr = [r for r in rr if r['family'] == f]
            if fr:
                unequal.append((fr, cell_record(fr, fam_out, beside, rec, cond)))
    targets = target_counts(rows, sims)
    eq = {r['name']: equal_member(r, sims, runs, targets[(r['family'], r['level'], r['seed'])]['n'], recs[r['name']],
                                  draws) for r in rows}
    cells = [dict({k: u[k] for k in ID_KEYS}, equal_clones=equal_cell(fr, eq, targets, draws), unequalised=u)
             for fr, u in unequal]
    order = [cell_of(f, vis[f], d) for f in FAMILIES for _, vis in LEVELS for d in DEPTHS]
    cells.sort(key=lambda c: order.index(c['cell']))
    os.makedirs(out, exist_ok=True)
    for c in cells:
        C.write_json(os.path.join(out, f"{c['cell']}.json"), c)
    with open(os.path.join(out, 'summary.md'), 'w') as fh:
        fh.write(summary(cells, draws))
    with open(os.path.join(out, 'record.md'), 'w') as fh:
        fh.write(record(cells, started, list(argv), sims, runs, draws))
    return cells


def main(argv):
    ap = argparse.ArgumentParser(description='the timing simulation beside the frozen verdicts (item 4)')
    sub = ap.add_subparsers(dest='what', required=True)
    sub.add_parser('plan')
    p = sub.add_parser('remedies')
    p.add_argument('--runs', required=True)
    p.add_argument('members', nargs='*')
    sub.add_parser('score')
    a = ap.parse_args(argv)
    if a.what == 'plan':
        print('\n'.join(plan_lines()))
    elif a.what == 'remedies':
        for m in a.members:
            if not os.path.exists(os.path.join(m, 'truth.npz')):
                print(f'{m}: not generated; no remedy chosen', file=sys.stderr)
                continue
            for folder, remedy in remedies_needed(m, a.runs):
                print(folder, remedy)
    else:
        score(argv=argv)
    return 0


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))
