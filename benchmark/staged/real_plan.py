"""Stage D's perturbed runs on real data, outside the window (notes/benchmark/PROTOCOL.md, sections 6, 8.1 and 8.3;
notes/benchmark/DEVIATIONS.md, deviation 4; plan, section 36): the runs to make next, one line each,
'<dataset id> <inputs folder> <runs folder> <tool>', for benchmark/staged/run_real.sh, with rules 1 and 2 applied from
the runs already made.

Tier 1 and C7 (the kinds of section 8.1 as the matrix makes them; benchmark/stagec/hours.py), on the perturbed
snapshots of benchmark/staged/build_perturbed.sh (results/benchmark/confirm/perturbed/<id>_12000/<tag>/) and on the
snapshot itself (results/benchmark/confirm/inputs/<id>_12000/):
  the cells kept: 90% (seeds 0-9) and 50% (seeds 0-4) on the principal components; the nine entrants rerun (all but
    Slingshot and PRESCIENT, which are for accuracy only);
  claim 1: the 2-D UMAP on all cells, then its draws at 90% (0-9) and its UMAP seeds 1-4; the 3-D UMAP on all cells,
    then its draws at 90% (0-2); claim 1's four entrants (CellRank, Palantir, PBA, StationaryOT);
  the method's own seed, 1-4, on the snapshot: Palantir, scRL, STEMNET, FateCompass (<tool>_seed<k>; listed with
    --seeds, once benchmark/staged/run_real.sh runs seeded names);
  the root cell, root 1-4: CellRank, Palantir, FateCompass;
  the pseudotime used, Palantir's (<...>/pseudotime_palantir@pca/): CellRank;
  depletion at 50%, the end cluster only and the whole committed branch, draws 0-2, of the three ends with the most
    cells: claim 3's seven entrants (the snapshot entrants but Slingshot). Where the two forms coincide (the branch's
    manifest names the draw it equals), the end cluster's runs stand for both and the branch is recorded as not run
    (section 6.3: such a condition counts once).
Deviation 4: every entrant's perturbed runs are listed on every dataset before its run at the defaults on the snapshot
(the window's timed part, results/benchmark/staged/timed/<id>/) has its verdict; only the order is free (dataset by
dataset, kind by kind). Until every such default has its verdict (with rule 1's remedied run where rule 1 makes one),
no output of a perturbed run is read: rule 1 on a perturbed input follows the default run's verdict and its log's
message alone, and the draws in an embedding follow the verdict of the run on all cells there (after its remedied run
where rule 1 makes one). Rule 1 is benchmark/staged/remedy_real.py's (rule1; correction C8, the confirmation scorer's
condition): a remedied run only where the default was stopped by the tool's own check with the message that names the
remedy, or where Palantir's default finished without an estimate for an end (rule 3); none after a cap, the time limit,
a run not made or any other error (rule 2), and one made so before C8 is not the entrant's result. Once every default
has its verdict:
  rule 2 (section 8.3): an entrant whose run on the dataset did not finish, or finished without an estimate for any
    scored cell (after rule 1), has no perturbed runs there: every one already made is moved, unread, to
    results/benchmark/staged/real_superseded/<id>/<tag>/<run>/ (records kept; a line per move in
    results/benchmark/staged/real_superseded/moves.log), and every one of them, made or not, is recorded in the matrix's
    folder as not run with that reason;
  rule 2 in an embedding (section 6.1): an entrant whose run on all cells there did not finish with an estimate for a
    scored cell after rule 1 has no draws and no other UMAP seeds there; the same move and record;
  rule 1 in full: Palantir's remedied run is also listed where its default finished without an estimate for an end.
A run already made (finished, failed, over time, killed at its cap, or recorded as not run) is not listed. A run that
needs the 32 GiB cap was refused outside a window: it is left for the window's further part (notes/benchmark/
DEVIATIONS.md, deviation 1) and listed only with --further. So is a run over its time limit while sharing the machine
(its record's 'alone' not 1), of any entrant in any stage (correction C11; section 8.3: "repeated alone before it is
called unfinished"): until it is made alone, rules 1 and 2 take it as not yet known, so that no remedied run follows it
and nothing that depends on it is moved; benchmark/staged/run_real.sh makes it again in the window.
Tier 2 (tier2, notes/benchmark/DEVIATIONS.md, deviation 5): see tier2() below.
The settings grid (grid; notes/benchmark/SETTINGS_GRID.md, section 2): see grid() below.
The cytokine experiment's five media (media; section 9.3): see media() below.
Usage  env/matrix/bin/python -I benchmark/staged/real_plan.py tier1|tier2|grid|media [--datasets C2,C3] [--seeds] [--further]
       [--dry]
  --dry: nothing is written or moved (the records and moves are printed instead, with '#').
"""
import json
import os
import shutil
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'benchmark', 'stageb'))
from score_perturbed import read_run  # noqa: E402
sys.path.insert(0, HERE)
import remedy_real  # noqa: E402

L = 12000
TIER1 = ('C2', 'C3', 'C5', 'C1', 'C8', 'C4', 'C7')
ENTRANTS = ('cellrank', 'palantir', 'pba', 'fatecompass', 'statot', 'stemnet', 'slingshot', 'scrl', 'moscot', 'wot',
            'prescient')
RERUN = ('cellrank', 'palantir', 'pba', 'fatecompass', 'statot', 'stemnet', 'scrl', 'moscot', 'wot')
CLAIM1 = ('cellrank', 'palantir', 'pba', 'statot')
CLAIM3 = ('cellrank', 'palantir', 'pba', 'fatecompass', 'statot', 'stemnet', 'scrl')
SEEDED = ('palantir', 'scrl', 'stemnet', 'fatecompass')
ROOTED = ('cellrank', 'palantir', 'fatecompass')
REMEDY = {'cellrank': 'cellrank_remedy_direct', 'palantir': 'palantir_fallback'}
PATHS = dict(inputs=os.path.join(ROOT, 'results', 'benchmark', 'confirm', 'inputs'),
             perturbed=os.path.join(ROOT, 'results', 'benchmark', 'confirm', 'perturbed'),
             timed=os.path.join(ROOT, 'results', 'benchmark', 'staged', 'timed'),
             runs=os.path.join(ROOT, 'results', 'benchmark', 'staged', 'real'),
             superseded=os.path.join(ROOT, 'results', 'benchmark', 'staged', 'real_superseded'),
             grid=os.path.join(ROOT, 'results', 'benchmark', 'staged', 'grid'),
             discovery=os.path.join(ROOT, 'results', 'benchmark', 'stageb', 'perturbed'))
# The settings grid (notes/benchmark/SETTINGS_GRID.md): its five datasets at L, the discovery data first (section 2), and
# each entrant's settings beyond the defaults in the file's order (section 3; benchmark/tests/test_settings_grid.py
# checks that they are the runners' own tables). Setting 1 is the primary arm's run, the window's timed part.
GRID = ('celltag', 'larry', 'C2', 'C5', 'C3')
GRID_IDS = dict(
    cellrank=('CR-2', 'CR-3', 'CR-4', 'CR-5'), palantir=('PAL-2', 'PAL-3', 'PAL-4', 'PAL-5'),
    pba=('PBA-A1', 'PBA-A2'), fatecompass=('FC-2',), statot=('STOT-2', 'STOT-3', 'STOT-A1', 'STOT-A2'),
    stemnet=('STEM-2', 'STEM-3'), slingshot=tuple(f'SL-{k}' for k in range(2, 10)),
    scrl=('SCRL-2', 'SCRL-3', 'SCRL-4', 'SCRL-5'), moscot=tuple(f'MOS-{k}' for k in range(2, 9)),
    wot=('WOT-2', 'WOT-3', 'WOT-4', 'WOT-5'), prescient=('PRE-2', 'PRE-3'))
SETTING_ID = __import__('re').compile(r'^(.+)_((?:CR|PAL|SCRL|STOT|MOS|PBA|FC|WOT|PRE|SL|STEM)-A?[0-9]+)$')
FURTHER = 'not started: a run under the 32 GiB cap'
RULE2 = ('rule 2 (deviation 4: its run at the defaults on the snapshot at L did not finish with an estimate for a scored '
         'cell, after rule 1)')
RULE2_SPACE = 'rule 2 (its run on all cells in this space did not finish with an estimate for a scored cell, after rule 1)'


def verdict(runs, name):
    try:
        with open(os.path.join(runs, name, 'run_status.json')) as fh:
            return json.load(fh).get('verdict', '')
    except (OSError, ValueError):
        return None


def made(v):
    return v is not None and (v == 'finished' or v.startswith(('failed (exit', 'exceeded', 'killed by the memory limit',
                                                                'not run')))


def over_time_sharing(runs, name):
    """A run over its time limit while sharing the machine (its record's verdict 'exceeded ...' and its 'alone' 0, as
    benchmark/stageb/run_capped.sh writes it for every run outside a window): no result yet. Section 8.3: "A run that
    exceeds its time limit while sharing the machine is repeated alone before it is called unfinished"; it is listed
    for the window's further part (with --further), and until then rules 1 and 2 take it as not yet known (correction
    C11). A run over its limit alone (in a window, 'alone' 1) is unfinished: a result."""
    v = verdict(runs, name)
    if v is None or not v.startswith('exceeded'):
        return False
    try:
        with open(os.path.join(runs, name, 'run_status.json')) as fh:
            return str(json.load(fh).get('alone', '')) == '0'
    except (OSError, ValueError):
        return False


_INPUTS = {}


def Inputs(folder):
    """An inputs folder's fates, number of cells and scored cells (obs.csv's column 'scored'; a discovery dataset's
    snapshot at L, which has none, the discovery truth's: benchmark/staged/remedy_real.py's scored_rows, the same rule
    as rule 1's decision)."""
    if folder not in _INPUTS:
        import types
        with open(os.path.join(folder, 'manifest.json')) as fh:
            man = json.load(fh)
        rows = remedy_real.scored_rows(folder)
        _INPUTS[folder] = types.SimpleNamespace(ends=list(man['ends']), n=int(man['cells']), rows=rows)
    return _INPUTS[folder]


def estimates(inp, runs, name):
    """Whether a run finished with an estimate for at least one scored cell (section 5.4): reads its shares under
    deviation 7 (a row finite and zero for every end is no estimate: score_dryrun.no_estimate_zero_rows, through
    read_run, the scorer's own function). Whether a remedy follows (rule1) is asked of the rows as stored."""
    P, _ = read_run(runs, name, inp.ends, inp.n, zero_rows_none=True)
    return P is not None and bool(np.all(np.isfinite(P[inp.rows]), 1).any())


def split_seed(name):
    base, _, k = name.rpartition('_seed')
    return (base, f'_seed{k}') if base and k.isdigit() else (name, '')


def split_name(name):
    """(the entrant's name, its suffix): '<tool>_<id>_seed<k>' -> ('<tool>', '_<id>_seed<k>'), the suffix that a
    remedied run of rule 1 takes from its default run's name."""
    base, seed = split_seed(name)
    m = SETTING_ID.match(base)
    return (m.group(1), '_' + m.group(2) + seed) if m else (base, seed)


def rule1(folder, runs, tool, read=True):
    """Rule 1 for the default run `tool` on an input (benchmark/staged/remedy_real.py's rule1, correction C8): True
    (its remedied run is to be made), False (none follows it), None (not known: with read=False, only the shares could
    tell)."""
    inp = Inputs(folder) if read else None
    return remedy_real.rule1(runs, tool, inp.ends if inp else None, inp.n if inp else None, read=read)[0]


def outcome(folder, runs, tool, read=True):
    """Rules 1 and 2 for one entrant on one input: True (its run finished, the default's or, where rule 1 makes one,
    the remedied one's), False (it did not), None (not yet known: a run it depends on not yet made). read=False
    (deviation 4, before every default's verdict exists): from the verdicts and the logs' messages alone, no shares
    read ('finished' counts as finished). A remedied run made where rule 1 makes none (before correction C8, after a
    cap, the time limit or another error) is not the entrant's result."""
    v = verdict(runs, tool)
    if not made(v) or over_time_sharing(runs, tool):     # over its limit while sharing: repeated alone first (C11)
        return None
    if v.startswith('not run'):
        return False
    base, suffix = split_name(tool)
    if base in REMEDY and rule1(folder, runs, tool, read):
        rem = REMEDY[base] + suffix
        vr = verdict(runs, rem)
        if not made(vr) or over_time_sharing(runs, rem):
            return None
        if vr.startswith('not run'):
            return False
        return (vr == 'finished') if not read else estimates(Inputs(folder), runs, rem)
    return (v == 'finished') if not read else estimates(Inputs(folder), runs, tool)


class Plan:
    def __init__(self, dry=False, read=True):
        self.lines, self.further, self.records, self.waiting = [], [], [], []
        self.dry, self.read = dry, read

    def not_run(self, runs, tool, why):
        v = verdict(runs, tool)
        if v is not None and v.startswith('not run'):
            return
        if os.path.isdir(os.path.join(runs, tool)):    # made, or begun: moved unread before the record is written
            self.move(runs, tool, why)
        rec = {'tool': tool, 'exit_code': None, 'verdict': f'not run: {why}', 'elapsed': '0:00', 'max_rss_kb': None,
               'recorded': time.strftime('%Y-%m-%d %H:%M:%S')}
        self.records.append(f'# {os.path.relpath(os.path.join(runs, tool), ROOT)}: not run: {why}')
        if not self.dry:
            os.makedirs(os.path.join(runs, tool), exist_ok=True)
            with open(os.path.join(runs, tool, 'run_status.json'), 'w') as fh:
                json.dump(rec, fh)

    def move(self, runs, tool, why):
        src = os.path.join(runs, tool)
        rel = os.path.relpath(src, PATHS['runs'])
        dst = os.path.join(PATHS['superseded'], rel)
        v = verdict(runs, tool)
        self.records.append(f'# moved {os.path.relpath(src, ROOT)} -> {os.path.relpath(dst, ROOT)} (verdict {v!r})')
        if self.dry:
            return
        if os.path.exists(dst):
            dst = f'{dst}.{time.strftime("%Y%m%d%H%M%S")}'
        os.makedirs(os.path.dirname(dst), exist_ok=True)
        shutil.move(src, dst)
        with open(os.path.join(PATHS['superseded'], 'moves.log'), 'a') as fh:
            fh.write(f'{time.strftime("%Y-%m-%d %H:%M:%S")}  {rel} -> {os.path.relpath(dst, PATHS["superseded"])}  '
                     f'(its verdict {v!r}; {why}); unread\n')

    def exclude(self, runs, name, why):
        """A run that rule 2 leaves out: recorded as not run (moved unread first where it was made), with its remedied
        run where one was made."""
        self.not_run(runs, name, why)
        base, seed = split_seed(name)
        if base in REMEDY and os.path.isdir(os.path.join(runs, REMEDY[base] + seed)):
            self.not_run(runs, REMEDY[base] + seed, why)

    def run(self, ds, folder, runs, tool):
        """The run and, where its default stopped, its remedied run (rule 1 on this input)."""
        v = verdict(runs, tool)
        if v is not None and (v.startswith(FURTHER) or over_time_sharing(runs, tool)):
            self.further.append((ds, folder, runs, tool))  # the window's further part: the 32 GiB cap, or a run over
            return                                         # its time limit while sharing, repeated alone (C11)
        if v is not None and v.startswith('not run'):
            return
        if not made(v):
            self.lines.append((ds, folder, runs, tool))
            return
        base, suffix = split_name(tool)
        if base not in REMEDY:
            return
        if not rule1(folder, runs, tool, self.read):         # rule 1 (correction C8)
            return
        rem = REMEDY[base] + suffix
        vr = verdict(runs, rem)
        if vr is not None and (vr.startswith(FURTHER) or over_time_sharing(runs, rem)):
            self.further.append((ds, folder, runs, rem))
        elif not made(vr):
            self.lines.append((ds, folder, runs, rem))


def defaults_known(datasets):
    """Whether every default at L of every entrant on these datasets has its verdict (and rule 1's remedied run where
    rule 1 makes one: after the tool's own check, from its log; after Palantir's default without an estimate for an end,
    from its shares): the moment after which outputs may be read (deviation 4)."""
    for ds in datasets:
        snap = os.path.join(PATHS['inputs'], f'{ds}_{L}')
        timed = os.path.join(PATHS['timed'], ds)
        for t in ENTRANTS:
            if not made(verdict(timed, t)):
                return False
            if t in REMEDY and rule1(snap, timed, t, read=False) and not made(verdict(timed, REMEDY[t])):
                return False
        for t in REMEDY:                               # Palantir's default without an estimate for an end: its remedy
            if outcome(snap, timed, t) is None:
                return False
    return True


def depletion_tags(man):
    """The depletion inputs of a snapshot, as benchmark/confirm/perturb.py's specs() and tag() name them: both forms at
    50%, draws 0-2, of the three ends with the most cells in the snapshot, ties by name."""
    from urllib.parse import quote
    ec, out = man['end_cells'], []
    for e in sorted(man['ends'], key=lambda e: (-ec[e], e))[:3]:
        q = quote(e, safe='')
        out += [f'deplete_{q}_0.5_{s}@pca' for s in range(3)] + [f'branch_{q}_0.5_{s}@pca' for s in range(3)]
    return out


def tier1(plan, datasets, seeds=False):
    for ds in datasets:
        snap = os.path.join(PATHS['inputs'], f'{ds}_{L}')
        pert = os.path.join(PATHS['perturbed'], f'{ds}_{L}')
        timed = os.path.join(PATHS['timed'], ds)
        runs = os.path.join(PATHS['runs'], ds)
        # rule 2 once every default's verdict exists; before then every entrant is listed (deviation 4)
        fin = {t: (outcome(snap, timed, t) if plan.read else True) for t in RERUN}

        def kind(tag, tools, space_ok=None):
            folder = os.path.join(pert, tag)
            if not os.path.exists(os.path.join(folder, 'manifest.json')):
                plan.waiting.append(f'{ds}: the input {tag} not yet built')
                return
            for t in tools:
                if fin[t] is None:
                    plan.waiting.append(f'{ds}: {t}\'s run at the defaults on the snapshot (rule 2)')
                    continue
                if fin[t] is False:
                    plan.exclude(os.path.join(runs, tag), t, RULE2)
                    continue
                if space_ok is not None:
                    ok = space_ok(t)
                    if ok is None:
                        continue
                    if ok is False:
                        plan.exclude(os.path.join(runs, tag), t, RULE2_SPACE)
                        continue
                plan.run(ds, folder, os.path.join(runs, tag), t)

        for s in range(10):
            kind(f'keep_0.9_{s}@pca', RERUN)
        for s in range(5):
            kind(f'keep_0.5_{s}@pca', RERUN)
        for space, draws, useeds in (('umap2', 10, 4), ('umap3', 3, 0)):
            kind(f'full@{space}', CLAIM1)
            full = os.path.join(pert, f'full@{space}')

            def space_ok(t, full=full, space=space):
                if not os.path.exists(os.path.join(full, 'manifest.json')):
                    return None
                return outcome(full, os.path.join(runs, f'full@{space}'), t, read=plan.read)
            for s in range(draws):
                kind(f'keep_0.9_{s}@{space}', CLAIM1, space_ok)
            for k in range(1, useeds + 1):
                kind(f'full@{space}_{k}', CLAIM1, space_ok)
        for s in range(1, 5):
            kind(f'root_{s}@pca', ROOTED)
        kind('pseudotime_palantir@pca', ('cellrank',))
        with open(os.path.join(snap, 'manifest.json')) as fh:
            man = json.load(fh)
        for tag in depletion_tags(man):
            mf = os.path.join(pert, tag, 'manifest.json')
            if tag.startswith('branch_') and os.path.exists(mf):
                with open(mf) as fh:
                    same = json.load(fh).get('coincides_with')
                if same:
                    for t in CLAIM3:
                        plan.not_run(os.path.join(runs, tag), t, f'the two forms of depletion coincide (section 6.3): '
                                                                f'the end cluster\'s run ({same}) stands for both')
                    continue
            kind(tag, CLAIM3)
        for k in range(1, 5):                           # the method's own seed, on the snapshot
            for t in SEEDED:
                here, name = os.path.join(runs, 'snapshot'), f'{t}_seed{k}'
                if fin[t] is False and (seeds or os.path.isdir(os.path.join(here, name))):
                    plan.exclude(here, name, RULE2)
                elif fin[t] is True and seeds:
                    plan.run(ds, snap, here, name)


TIER2 = ('T1', 'T2', 'T4', 'T5')
NO_TIMES = 'no sampling times (deviation 5: the time tier in tier 2 only where a record has sampling times)'


def tier2(plan, datasets):
    """Tier 2 (section 6; deviation 5): the nine on all cells of each snapshot, the time tier only where the record has
    sampling times (its manifest's time_tier), else recorded as not run; then, once every one of those runs on these
    records has its verdict (rule 1 in full), claim 1's draws (90%, seeds 0-9, on the principal components and on the
    2-D UMAP after the run on all cells there: claim 1's four entrants) and the depletion of the end cluster (50%,
    draws 0-2, the three ends with the most cells: claim 3's seven entrants), with rule 2 as in tier 1."""
    fins, mans = {}, {}
    for ds in datasets:
        snap = os.path.join(PATHS['inputs'], f'{ds}_{L}')
        if not os.path.exists(os.path.join(snap, 'manifest.json')):
            plan.waiting.append(f'{ds}: no snapshot yet')
            continue
        with open(os.path.join(snap, 'manifest.json')) as fh:
            mans[ds] = man = json.load(fh)
        here = os.path.join(PATHS['runs'], ds, 'snapshot')
        timed = str(man.get('time_tier', {}).get('status', '')).startswith('run')
        nine = tuple(t for t in RERUN if timed or t not in ('moscot', 'wot'))
        for t in RERUN:
            if t not in nine:
                plan.not_run(here, t, NO_TIMES)
        for t in nine:
            plan.run(ds, snap, here, t)
        fins[ds] = {t: outcome(snap, here, t) for t in nine}
    if len(fins) < len(datasets) or any(f is None for fin in fins.values() for f in fin.values()):
        plan.waiting.append('tier 2: the runs on all cells not all made yet (the perturbed runs wait for them)')
        return
    for ds in datasets:
        pert = os.path.join(PATHS['perturbed'], f'{ds}_{L}')
        runs = os.path.join(PATHS['runs'], ds)
        fin = fins[ds]

        def kind(tag, tools, space_ok=None):
            folder = os.path.join(pert, tag)
            if not os.path.exists(os.path.join(folder, 'manifest.json')):
                plan.waiting.append(f'{ds}: the input {tag} not yet built')
                return
            for t in tools:
                if fin[t] is False:
                    plan.exclude(os.path.join(runs, tag), t, RULE2_T2)
                    continue
                if space_ok is not None:
                    ok = space_ok(t)
                    if ok is None:
                        continue
                    if ok is False:
                        plan.exclude(os.path.join(runs, tag), t, RULE2_SPACE)
                        continue
                plan.run(ds, folder, os.path.join(runs, tag), t)

        for s in range(10):
            kind(f'keep_0.9_{s}@pca', CLAIM1)
        kind('full@umap2', CLAIM1)
        full = os.path.join(pert, 'full@umap2')

        def space_ok(t, full=full):
            if not os.path.exists(os.path.join(full, 'manifest.json')):
                return None
            return outcome(full, os.path.join(runs, 'full@umap2'), t)
        for s in range(10):
            kind(f'keep_0.9_{s}@umap2', CLAIM1, space_ok)
        for tag in depletion_tags(mans[ds]):
            if tag.startswith('deplete_'):
                kind(tag, CLAIM3)


RULE2_T2 = 'rule 2 (its run on all cells of the snapshot did not finish with an estimate for a scored cell, after rule 1)'


MEDIA = ('full cocktail', 'Epo', 'G-csf', 'M-csf', 'SCF')      # section 14


def media(plan):
    """The cytokine experiment's five media (section 9.3; the coordinating session's order of 2026-11-27: listed after
    the window's timed part, deviation 4 not extended to them): claim 3's seven entrants on each medium's snapshot at L
    (results/benchmark/confirm/inputs/C2_<medium>_12000/, spaces written '_'), into
    results/benchmark/staged/real/C2/medium_<medium>/<tool>/. Rule 2 by the entrant's run at the defaults on C2's
    snapshot at L (the timed part), shares read: an entrant whose run there did not finish with an estimate for a
    scored cell, after rule 1, has no runs on the media, each recorded as not run (moved unread first where made). Rule
    1 on each medium's own runs. Epo and SCF are run, though below 50 clones (section 2.5: they enter no estimate)."""
    ds = 'C2'
    snap = os.path.join(PATHS['inputs'], f'{ds}_{L}')
    timed = os.path.join(PATHS['timed'], ds)
    for med in MEDIA:
        slug = med.replace(' ', '_')
        folder = os.path.join(PATHS['inputs'], f'{ds}_{slug}_{L}')
        if not os.path.exists(os.path.join(folder, 'manifest.json')):
            plan.waiting.append(f'{ds}: the snapshot of the medium {med} is not built')
            continue
        runs = os.path.join(PATHS['runs'], ds, f'medium_{slug}')
        for tool in CLAIM3:
            o = outcome(snap, timed, tool, read=True)
            if o is None:
                plan.waiting.append(f"{ds}: {tool}'s run at the defaults on the snapshot at L has no verdict yet")
            elif o is False:
                plan.exclude(runs, tool, RULE2)
            else:
                plan.run(ds, folder, runs, tool)


def grid_inputs(ds):
    """A dataset's snapshot at L: the discovery data's (benchmark/stageb/data/prepare.py's limit) or a confirmation
    dataset's (benchmark/confirm/inputs.py)."""
    return (os.path.join(PATHS['discovery'], ds, f'limit_{L}_0@pca') if ds in ('celltag', 'larry') else
            os.path.join(PATHS['inputs'], f'{ds}_{L}'))


def grid(plan, datasets=GRID):
    """The settings grid (notes/benchmark/SETTINGS_GRID.md, section 2): every entrant's settings beyond the defaults on
    each dataset's snapshot at L, the dataset's runs in results/benchmark/staged/grid/<dataset>/<tool>_<id>/, with rule
    1's remedied run (<remedy>_<id>) where a setting's run stopped at the tool's own check or left an end without a
    terminal state (the default's remedy; the file's section 2). A setting is not a perturbation (section 6), so rule 2
    leaves none out: each is run whatever the defaults did, and one that does not finish has no score (rule 2 for its
    score; on the culture it cannot be the tuned setting). The scheduling cap is the entrant's (the size model of its
    runs at the defaults, section 8.2)."""
    for ds in datasets:
        folder = grid_inputs(ds)
        if not os.path.exists(os.path.join(folder, 'manifest.json')):
            plan.waiting.append(f'{ds}: its snapshot at L is not built')
            continue
        runs = os.path.join(PATHS['grid'], ds)
        for tool in ENTRANTS:
            for sid in GRID_IDS[tool]:
                plan.run(ds, folder, runs, f'{tool}_{sid}')


def main(argv):
    if not argv or argv[0] not in ('tier1', 'tier2', 'grid', 'media'):
        sys.exit(__doc__)
    if argv[0] == 'media':
        plan = Plan(dry='--dry' in argv, read=True)
        media(plan)
        out = plan.further if '--further' in argv else plan.lines
        for ds, folder, runs, tool in out:
            print(ds, os.path.relpath(folder, ROOT), os.path.relpath(runs, ROOT), tool)
        if plan.dry:
            for r in plan.records:
                print(r)
        print("phase: the cytokine experiment's media (rules 1 and 2 in full)", file=sys.stderr)
        for w in sorted(set(plan.waiting)):
            print('waiting:', w, file=sys.stderr)
        return 0
    if argv[0] == 'grid':
        datasets = GRID
        if '--datasets' in argv:
            datasets = tuple(argv[argv.index('--datasets') + 1].split(','))
        plan = Plan(dry='--dry' in argv, read=True)
        grid(plan, datasets)
        out = plan.further if '--further' in argv else plan.lines
        for ds, folder, runs, tool in out:
            print(ds, os.path.relpath(folder, ROOT), os.path.relpath(runs, ROOT), tool)
        print('phase: the settings grid (rule 1 in full)', file=sys.stderr)
        for w in sorted(set(plan.waiting)):
            print('waiting:', w, file=sys.stderr)
        return 0
    if argv[0] == 'tier2':
        datasets = TIER2
        if '--datasets' in argv:
            datasets = tuple(argv[argv.index('--datasets') + 1].split(','))
        read = True                                   # tier 2's defaults are its own runs on all cells, made first
        plan = Plan(dry='--dry' in argv, read=read)
        tier2(plan, datasets)
        out = plan.further if '--further' in argv else plan.lines
        for ds, folder, runs, tool in out:
            print(ds, os.path.relpath(folder, ROOT), os.path.relpath(runs, ROOT), tool)
        if plan.dry:
            for r in plan.records:
                print(r)
        print('phase: tier 2 (its runs on all cells first; rules 1 and 2 in full)', file=sys.stderr)
        for w in sorted(set(plan.waiting)):
            print('waiting:', w, file=sys.stderr)
        return 0
    datasets = TIER1
    if '--datasets' in argv:
        datasets = tuple(argv[argv.index('--datasets') + 1].split(','))
    read = defaults_known(datasets)
    plan = Plan(dry='--dry' in argv, read=read)
    tier1(plan, datasets, seeds='--seeds' in argv)
    out = plan.further if '--further' in argv else plan.lines
    for ds, folder, runs, tool in out:
        print(ds, os.path.relpath(folder, ROOT), os.path.relpath(runs, ROOT), tool)
    if plan.dry:
        for r in plan.records:
            print(r)
    print(f'phase: {"every default at L has its verdict: rules 1 and 2 in full" if read else "deviation 4: before the defaults at L have their verdicts; verdicts only"}',
          file=sys.stderr)
    for w in sorted(set(plan.waiting)):
        print('waiting:', w, file=sys.stderr)
    return 0


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))
