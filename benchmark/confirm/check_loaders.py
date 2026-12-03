"""The loaders' counts against the data record, before a dataset's first run (plan, section 36; the coordinating
session's condition of 2026-11-26): for each built input (benchmark/confirm/inputs.py), the dataset's cells, time
points, clones, cohorts, the analysed clones and their early cells at the primary minimum, the set-aside quarter, the
scored clones and cells, and the fates with at least 30 cells in the snapshot, beside the inclusion check's record
(results/benchmark/gate1b/structure/<id>.json); the snapshot's rules recomputed here independently of
benchmark/confirm/snapshot.py (the analysed clones, the set-aside by its SHA-256 hash, the scored cells, the fates, the
draw keeping every scored cell); and the storage rule's record (the slot, the case, the totals, the genes). Reads the
metadata and the built inputs (obs.csv, manifest.json); no method's output.
Usage  env/matrix/bin/python -I benchmark/confirm/check_loaders.py <dataset>:<inputs folder> [...] [--out <name>]
       env/matrix/bin/python -I benchmark/confirm/check_loaders.py --tier2 setty:<folder> ... --out check_loaders_tier2
       env/matrix/bin/python -I benchmark/confirm/check_loaders.py --media 'full cocktail:<folder>' ... --out
           check_loaders_media   (the cytokine experiment's media, check_medium)
Writes results/benchmark/confirm/<name>.{json,md} (name: check_loaders) and prints the table; exits 1 if a check fails.
"""
import hashlib
import json
import os
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, HERE)
import meta as META  # noqa: E402

# Where the record was made under another reading than the loader's (section 14 as ruled since): the record's count is
# recomputed under the record's reading and compared with it, the loader's count printed beside.
RECORD_READING = dict(invivo=dict(split=False, why="the record's: clones not split by the cultures A, B and LK"),
                      scgestalt=dict(extra_ends=('Unknown', 'Nascent neurons'),
                                     why="the record's: Unknown and Nascent neurons counted as end states (plan, "
                                         "section 26 ruled them neither)"))
PRIMARY = dict(crest='eligible_without_recurrent_strings',     # section 14's primary readings, where the record
               cordblood='eligible_without_erythroid')          # holds more than one: CREST's clones; cord blood's ends


def independent(m, fates=None, split=True, extra_ends=(), held=None, minimum=2):
    """Section 2.3, point 3, and section 2.6, recomputed: the analysed clones (at least one early progenitor cell and at
    least `minimum` later end-state cells, every end state counting, or only the `fates` where given), the set-aside
    (or the dataset's, `held`, for a part of it), the scored cells."""
    label = np.asarray(m['label']).astype(str)
    day = np.asarray(m['day'], float)
    clone = np.asarray(m['clone']).astype(str)
    cohort = np.asarray(m['cohort']).astype(str)
    has = clone != ''
    key = np.where(has, np.char.add(np.char.add(cohort, '|'), clone) if split else clone, '')
    start = np.isin(label, m['start_states'])
    end_lab = np.asarray(m['end_of'](label)).astype(str)
    end = (end_lab != '') if fates is None else np.isin(end_lab, list(fates))
    end = end | np.isin(label, list(extra_ends))
    if m['early_days'] is None:                         # tier 1b: one sample, clone-mates anywhere
        early, later = start, end
    else:
        early = start & np.isin(day, m['early_days'])
        later = end & np.isin(day, m['later_days'])
    e = pd.Series(early[has]).groupby(key[has]).sum()
    lt = pd.Series(later[has]).groupby(key[has]).sum()
    analysed = set(e.index[(e >= 1) & (lt.reindex(e.index) >= minimum)])
    if held is None:
        hashed = {k for k in analysed
                  if int(hashlib.sha256(f"{m['short']}|{k}".encode('utf-8')).hexdigest()[:8], 16) % 4 == 0}
        held = hashed if len(analysed - hashed) >= 50 else set()
    scored = early & np.isin(key, list(analysed - held))
    return dict(key=key, early=early, analysed=analysed, held=held, scored=scored)


def check(dataset, folder):
    m = META.READERS[dataset]()
    rid = META.RECORD[dataset]
    with open(os.path.join(ROOT, 'results', 'benchmark', 'gate1b', 'structure', f'{rid}.json')) as fh:
        rec = json.load(fh)
    with open(os.path.join(folder, 'manifest.json')) as fh:
        man = json.load(fh)
    obs = pd.read_csv(os.path.join(folder, 'obs.csv'), keep_default_na=False)
    ind = independent(m)
    rows = obs['full_cell'].to_numpy()
    days = pd.Series(np.asarray(m['day'], float)).value_counts().sort_index()
    cohorts = pd.Series(np.asarray(m['cohort']).astype(str)).value_counts()
    elig = rec.get(PRIMARY.get(dataset, 'eligible'), rec.get('eligible', {})).get('n>=2', {})
    out, fails = {}, []

    def row(name, loader, record=None, ok=None):
        out[name] = dict(loader=loader, record=record, agrees=ok)
        if ok is False:
            fails.append(name)

    row('cells in the file', int(m['cells']), rec.get('cells'), int(m['cells']) == rec.get('cells'))
    rtp = {float(k): v for k, v in rec.get('time_points', {}).items()}
    row('cells per time point', {str(k): int(v) for k, v in days.items()}, rtp,
        {float(k): int(v) for k, v in days.items()} == rtp if rtp else None)
    n_clones = len(set(ind['key'][ind['key'] != '']))
    row('clones (cohort and label)', n_clones, rec.get('clones'), None)
    row('cohorts', {k if k else '(one cohort)': int(v) for k, v in cohorts.items()}, None, None)
    n_early = int((ind['early'] & np.isin(ind['key'], list(ind['analysed']))).sum())
    if dataset in RECORD_READING:                      # the record's reading recomputed, compared with the record
        rr = RECORD_READING[dataset]
        alt = independent(m, split=rr.get('split', True), extra_ends=rr.get('extra_ends', ()))
        a_early = int((alt['early'] & np.isin(alt['key'], list(alt['analysed']))).sum())
        row('analysed clones at the primary minimum (2 later end-state cells)', len(ind['analysed']),
            f"{elig.get('clones')}; {len(alt['analysed'])} under {rr['why']}", len(alt['analysed']) == elig.get('clones'))
        row('their early cells', n_early, f"{elig.get('early_cells')}; {a_early} under the record's reading",
            a_early == elig.get('early_cells'))
    else:
        row('analysed clones at the primary minimum (2 later end-state cells)', len(ind['analysed']),
            elig.get('clones'), len(ind['analysed']) == elig.get('clones') if elig else None)
        row('their early cells', n_early, elig.get('early_cells'), n_early == elig.get('early_cells') if elig else None)
    row('set aside by the hash (section 2.6)', len(ind['held']), f"about a quarter ({elig.get('clones_at_three_quarters')}"
        ' kept at three quarters)' if elig else None, len(ind['held']) == man['set_aside_clones'])
    row('scored clones (analysed, not set aside)', len(ind['analysed'] - ind['held']), None,
        len(ind['analysed'] - ind['held']) == man['analysed_clones_kept'])
    # section 2.5: a later cell in an end state that is not a fate counts neither towards a clone's composition nor
    # towards the minimum; the scored clones were chosen over every end state (the coordinating session, 2026-11-26)
    ind_f = independent(m, fates=man['ends'])
    row('analysed clones counted over the fates only (section 2.5)', len(ind_f['analysed']),
        f"{len(ind['analysed'])} over every end state", man.get('analysed_clones_over_fates', len(ind_f['analysed']))
        == len(ind_f['analysed']))
    below = sorted(set(ind['key'][ind['scored']]) - ind_f['analysed'])
    row('scored clones below the minimum over the fates (the loader stops on any)', len(below), None, not below)
    scored_full = int(ind['scored'].sum())
    row('scored cells in the file', scored_full, None, scored_full == man['scored_cells_before_cap'])
    # the snapshot
    sc_obs = obs['scored'].astype(str).isin(['True', 'true']).to_numpy()
    row('scored cells in the snapshot (every one kept, the cap per clone)', int(sc_obs.sum()),
        f"cap {man['cap_per_clone']}", (man['cap_per_clone'] is not None) or (int(sc_obs.sum()) == scored_full))
    row('scored cells: those the rules give', None, None, bool(np.array_equal(ind['scored'][rows], sc_obs)
                                                               or man['cap_per_clone'] is not None))
    sa_obs = obs['set_aside'].astype(str).isin(['True', 'true']).to_numpy()
    row('set-aside cells in the snapshot: those of the hashed clones', int(sa_obs.sum()), None,
        bool(np.array_equal(np.isin(ind['key'][rows], list(ind['held'])), sa_obs)))
    row('cells in the snapshot', int(len(obs)), f"min(L, cells) = {min(man['limit'], int(m['cells']))}",
        len(obs) == min(man['limit'], int(m['cells'])))
    endlab = np.asarray(m['end_of'](np.asarray(m['label'])[rows])).astype(str)
    counts = pd.Series(endlab[endlab != '']).value_counts()
    fates = sorted(counts.index[counts >= 30])
    row('fates (end states with at least 30 cells in the snapshot)', {f: int(counts[f]) for f in fates},
        f"not fates: {sorted(set(counts.index) - set(fates))}", sorted(man['ends']) == fates)
    st = man.get('storage', {})
    row('expression: slot, case, totals, genes',
        dict(slots=[f"{f['file'].split('/')[-1]}: {f['slot']}" for f in st.get('files', [])], case=st.get('case'),
             totals=st.get('totals_found'), genes=st.get('genes'), handed_on=st.get('handed_on'),
             max_stored=[f.get('max_stored') for f in st.get('files', [])]), None, bool(st))
    return dict(dataset=dataset, id=rid, folder=os.path.relpath(folder, ROOT), checks=out, fails=fails)


# ---------------------------------------------------------------------------------------------- tier 2
# Section 2.4's cells of each tier-2 record, section 14's annotation column, and what the ledger records of each file
TIER2_RECORD = dict(setty=dict(cells=5780, column='clusters'), pancreas=dict(cells=2531, column='clusters'),
                    lung=dict(cells=24882, column='clusters'), hemato=dict(cells=22602, column='Cell type'))
TIER2_NOTES = dict(
    setty="the bone marrow: the public copy (figshare 35826944) has the workstation copy's byte count and another MD5; "
          "every dataset in it equal in value, the bytes differing only in the storage of variable-length strings; the "
          "public copy is the record (ledger, f3dce4b)",
    pancreas='one recorded day (15.5): the time tier not run (deviation 5)',
    lung='sampling times: the record\'s days as recorded (deviation 5); a day with too few cells for a tool is a result '
         'under rule 2, nothing regrouped',
    hemato='GEO GSE255019: the 22,602 annotated cells (its metadata table) of the 22,790 barcodes of its counts; two ages '
           'and sixteen samples, not sampling times (deviation 5: the time tier not run); DC progenitor holds 22 cells in '
           'the file, so it can never be a fate (fewer than 30)')
ABSENT = 'dentate (the dentate gyrus, GSE95753): not downloaded (its server answers scripts with a bot-protection page)'


def check_tier2(dataset, folder):
    """Tier 2's loader against section 14 and the record: the annotation column and every label as stored with its
    cells, the start and end populations, the fates in the snapshot (at least 30 cells), the draw at L recomputed here
    (every start cell kept, the others drawn with seed 0), the storage rule's record, the days and the time tier."""
    m = META.READERS[dataset]()
    rec = TIER2_RECORD[dataset]
    with open(os.path.join(folder, 'manifest.json')) as fh:
        man = json.load(fh)
    obs = pd.read_csv(os.path.join(folder, 'obs.csv'), keep_default_na=False)
    label = np.asarray(m['label']).astype(str)
    out, fails = {}, []

    def row(name, loader, record=None, ok=None):
        out[name] = dict(loader=loader, record=record, agrees=ok)
        if ok is False:
            fails.append(name)

    n = int(m['cells'])
    row('cells in the file', n, rec['cells'], n == rec['cells'])
    cats = pd.Series(label).value_counts()
    row(f'the annotation column ({rec["column"]}): every label as stored, with its cells', {k: int(v) for k, v in cats.items()})
    start = np.isin(label, m['start_states'])
    row('the start population (section 14): its labels and cells in the file',
        {s: int((label == s).sum()) for s in m['start_states']}, m['start_states'],
        all((label == s).any() for s in m['start_states']))
    end_lab = np.asarray(m['end_of'](label)).astype(str)
    row('the end populations (section 14): their labels and cells in the file',
        {e: int((end_lab == e).sum()) for e in m['end_states']}, m['end_states'],
        all((end_lab == e).any() for e in m['end_states']))
    # the draw at L, recomputed: every start cell, then the others drawn with seed 0
    L = int(man['limit'])
    keep = start.copy()
    if L < n:
        rest = np.flatnonzero(~start)
        keep[np.random.default_rng(0).choice(rest, L - int(start.sum()), replace=False)] = True
    else:
        keep[:] = True
    rows = obs['full_cell'].to_numpy()
    row('the draw at L (section 2.7): the snapshot\'s cells, every start cell kept, the others drawn with seed 0',
        int(len(obs)), f'min(L, cells) = {min(L, n)}', bool(np.array_equal(rows, np.flatnonzero(keep))))
    sc_obs = obs['scored'].astype(str).isin(['True', 'true']).to_numpy()
    row('the scored cells (tier 2: the start population, every one kept)', int(sc_obs.sum()), int(start.sum()),
        int(sc_obs.sum()) == int(start.sum()) == man['scored_cells'] and bool(np.array_equal(sc_obs, start[rows])))
    in_snap = pd.Series(end_lab[rows][end_lab[rows] != '']).value_counts()
    fates = sorted(e for e in m['end_states'] if in_snap.get(e, 0) >= 30)
    row('fates: end populations with at least 30 cells in the snapshot', {e: int(in_snap.get(e, 0)) for e in m['end_states']},
        f"fates {fates}; not fates {[e for e in m['end_states'] if e not in fates]}", sorted(man['ends']) == fates)
    st = man.get('storage', {})
    row('expression: slot, case, totals, genes, handed on',
        dict(slots=[f"{f['file'].split('/')[-1]}: {f['slot']}" for f in st.get('files', [])], case=st.get('case'),
             totals=st.get('totals_found'), genes=st.get('genes'), handed_on=st.get('handed_on'),
             candidates=[[(c['slot'], c['case'], c['genes']) for c in f.get('candidates', [])] for f in st.get('files', [])]),
        None, bool(st))
    days = pd.Series(obs['day'].astype(float)).value_counts().sort_index()
    single = len(days) == 1
    row('cells per day in the snapshot; the time tier (deviation 5)',
        dict(cells_per_day={str(k): int(v) for k, v in days.items()}, time_tier=man.get('time_tier')),
        'sampling times' if m['sampling_times'] else 'no sampling times: a single day, the time tier not run',
        (not m['sampling_times'] and single and str(man['time_tier']['status']).startswith('not run'))
        or (m['sampling_times'] and str(man['time_tier']['status']).startswith('run')))
    row('note', TIER2_NOTES[dataset])
    return dict(dataset=dataset, id=META.RECORD[dataset], folder=os.path.relpath(folder, ROOT), checks=out, fails=fails)


MEDIA_RECORD = os.path.join(ROOT, 'results', 'benchmark', 'stagec', 'fates_at_limit_L12000.json')
UNSCORED_MEDIA = {'Epo': ('|2640',), 'SCF': ('|1269', '|997')}   # the ruling of 2026-11-27, written again here
MEDIA_BELOW = {'Epo': 47, 'SCF': 33}     # section 2.5: analysed clones after the set-aside, below the minimum of 50


def check_medium(medium, folder):
    """One medium of the cytokine experiment (section 2.5): its snapshot as built (inputs.py, cytokine@<medium>) against
    the rules recomputed here (independent(), the dataset's set-aside decided on the whole file), stage C's record of the
    media at L (results/benchmark/stagec/fates_at_limit_L12000.json) and section 2.5's statements."""
    whole, m = META.cytokine(), META.cytokine(medium)
    held = independent(whole)['held']
    ind, ind5 = independent(m, held=held), independent(m, held=held, minimum=5)
    with open(MEDIA_RECORD) as fh:
        rec = {r['dataset']: r for r in json.load(fh)['rows']}[f'cytokine, {medium}']
    with open(os.path.join(folder, 'manifest.json')) as fh:
        man = json.load(fh)
    obs = pd.read_csv(os.path.join(folder, 'obs.csv'), keep_default_na=False)
    out, fails = {}, []

    def row(name, loader, record=None, ok=None):
        out[name] = dict(loader=loader, record=record, agrees=ok)
        if ok is False:
            fails.append(name)

    fr = np.asarray(m['file_row'])
    fc = obs['full_cell'].to_numpy()
    at = np.minimum(np.searchsorted(fr, fc), len(fr) - 1)
    row("full_cell: the file's rows of cells of the medium's reading", int(len(fc)), None,
        bool(np.array_equal(fr[at], fc)) and man.get('medium') == medium)
    rows = at
    row("cells of the medium (the day-2 cells and the medium's later cells)", int(m['cells']), rec['cells'],
        int(m['cells']) == rec['cells'] == man['cells_full'])
    day = np.asarray(m['day'], float)
    cond = obs['condition'].astype(str).to_numpy()
    row("every later cell of the snapshot is the medium's, every day-2 cell the full cocktail's",
        sorted(set(cond[obs['day'].to_numpy() > 2])) + sorted(set(cond[obs['day'].to_numpy() == 2])), None,
        set(cond[obs['day'].to_numpy() > 2]) <= {medium} and set(cond[obs['day'].to_numpy() == 2]) <= {'full cocktail'})
    row("the day-2 cells: every day-2 cell of the file", int((day == 2).sum()), None,
        int((day == 2).sum()) == int((np.asarray(whole['day']) == 2).sum()))
    row("set aside: the dataset's (section 2.6), decided on the whole file", len(held), rec['set_aside_clones'],
        len(held) == rec['set_aside_clones'] == man['set_aside_clones'])
    fates = list(man['ends'])
    ind_f, ind_f5 = independent(m, fates=fates, held=held), independent(m, fates=fates, held=held, minimum=5)
    for n, a, b in ((2, ind, ind_f), (5, ind5, ind_f5)):
        r = rec[f'clones_{n}']
        row(f'analysed clones at {n}: every end state / the fates / the fates after the set-aside',
            [len(a['analysed']), len(b['analysed']), len(b['analysed'] - held)],
            [r['all_end_states'], r['fates'], r['fates_after_set_aside']],
            [len(a['analysed']), len(b['analysed']), len(b['analysed'] - held)] == [r['all_end_states'], r['fates'],
                                                                                  r['fates_after_set_aside']])
    kept = len(ind_f['analysed'] - held)
    row('analysed clones after the set-aside: section 2.5 (Epo 47 and SCF 33, below the minimum of 50)', kept,
        MEDIA_BELOW.get(medium, 'at least 50'), kept == MEDIA_BELOW[medium] if medium in MEDIA_BELOW else kept >= 50)
    row('scored cells in the reading', int(ind['scored'].sum()), rec['scored'],
        int(ind['scored'].sum()) == rec['scored'] == man['scored_cells_before_cap'])
    below = sorted(set(ind['key'][ind['scored']]) - ind_f['analysed'])
    named = sorted(UNSCORED_MEDIA.get(medium, ()))
    unsc = man.get('unscored_below_minimum_over_fates', {})
    row("clones below the minimum over the fates, left unscored (section 2.5; the coordinating session's ruling of "
        "2026-11-27: the named media's clones only, the loader stops on any other)",
        dict(clones=below, day2_cells=int(np.isin(ind['key'][rows], below).sum())),
        dict(named=named, manifest=unsc.get('clones', [])), below == named == sorted(unsc.get('clones', [])))
    scored_rules = ind['scored'] & ~np.isin(ind['key'], below)
    sc_obs = obs['scored'].astype(str).isin(['True', 'true']).to_numpy()
    in_snap = np.zeros(int(m['cells']), bool)
    in_snap[rows] = True
    n_clones = len(set(ind['key'][scored_rules]) - {''})
    row("scored clones and cells in the snapshot (every scored cell of the rules kept; the unscored clones' cells kept, "
        "unscored)", dict(clones=n_clones, cells=int(sc_obs.sum())),
        dict(clones=man.get('scored_clones'), cells=man.get('scored_cells')),
        bool(in_snap[ind['scored']].all()) and bool(np.array_equal(scored_rules[rows], sc_obs))
        and int(sc_obs.sum()) == int(scored_rules.sum()) == man.get('scored_cells') and n_clones == man.get('scored_clones'))
    sa_obs = obs['set_aside'].astype(str).isin(['True', 'true']).to_numpy()
    row('set-aside cells in the snapshot: those of the hashed clones', int(sa_obs.sum()), None,
        bool(np.array_equal(np.isin(ind['key'][rows], list(held)), sa_obs)))
    row('cells in the snapshot', int(len(obs)), rec['snapshot'], len(obs) == rec['snapshot'] == min(man['limit'],
                                                                                                    int(m['cells'])))
    endlab = np.asarray(m['end_of'](np.asarray(m['label'])[rows])).astype(str)
    counts = pd.Series(endlab[endlab != '']).value_counts()
    got = sorted(counts.index[counts >= 30])
    row('fates (end states with at least 30 cells in the snapshot)', {f: int(counts[f]) for f in got},
        dict(fates=rec['fates'], left_out={e: rec['end_counts'][e] for e in rec['left_out']}),
        sorted(man['ends']) == got == sorted(rec['fates']) and all(int(counts.get(e, 0)) == rec['end_counts'][e]
                                                                   for e in rec['end_counts']))
    enters = len(got) >= 2 and kept >= 50
    row("enters section 9.3's estimates (at least two fates, at least 50 clones after the set-aside)", enters,
        medium not in MEDIA_BELOW, enters == (medium not in MEDIA_BELOW))
    st = man.get('storage', {})
    row('expression: the case of the whole file', st.get('case'), 'linear normalised', st.get('case') ==
        'linear normalised')
    return dict(dataset=f'cytokine, {medium}', id='C2', folder=os.path.relpath(folder, ROOT), checks=out, fails=fails)


def main(argv):
    name = argv[argv.index('--out') + 1] if '--out' in argv else 'check_loaders'
    pairs = [a for a in argv if ':' in a and not a.startswith('--')]
    tier2 = '--tier2' in argv
    media = '--media' in argv
    res = [(check_medium if media else check_tier2 if tier2 else check)(*p.split(':', 1)) for p in pairs]
    with open(os.path.join(ROOT, 'results', 'benchmark', 'confirm', f'{name}.json'), 'w') as fh:
        json.dump(res, fh, indent=1, default=str)
    md = ['# The loaders against the data record', '',
          'Each dataset\'s counts from its loader (benchmark/confirm/inputs.py) beside the inclusion check\'s record '
          '(results/benchmark/gate1b/structure/), the snapshot\'s rules recomputed independently '
          '(benchmark/confirm/check_loaders.py). No method\'s output read.', '']
    if media:
        md = ['# The cytokine experiment\'s media against section 2.5 and the record', '',
              'Each medium\'s snapshot (benchmark/confirm/inputs.py, cytokine@<medium>) beside stage C\'s record of the '
              'media at L (results/benchmark/stagec/fates_at_limit_L12000.json) and section 2.5, the rules recomputed '
              'independently with the dataset\'s set-aside (benchmark/confirm/check_loaders.py --media). No method\'s '
              'output read.', '']
    if tier2:
        md = ['# Tier 2\'s loaders against section 14 and the record', '',
              'Each record\'s counts from its loader (benchmark/confirm/inputs.py, build_tier2) beside section 14 and '
              'section 2.4, the draw at L recomputed independently (benchmark/confirm/check_loaders.py --tier2). No '
              'method\'s output read. Absent: ' + ABSENT + '.', '']
    for r in res:
        md += [f"## {r['id']} ({r['dataset']}), {r['folder']}", '', '| Count | Loader | Record | Agrees |', '|---|---|---|---|']
        for k, v in r['checks'].items():
            md.append(f"| {k} | {json.dumps(v['loader'], default=str) if v['loader'] is not None else ''} | "
                      f"{json.dumps(v['record'], default=str) if v['record'] is not None else ''} | "
                      f"{'' if v['agrees'] is None else ('yes' if v['agrees'] else 'NO')} |")
        md += ['', 'Fails: ' + (', '.join(r['fails']) if r['fails'] else 'none'), '']
    with open(os.path.join(ROOT, 'results', 'benchmark', 'confirm', f'{name}.md'), 'w') as fh:
        fh.write('\n'.join(md) + '\n')
    print('\n'.join(md))
    return 1 if any(r['fails'] for r in res) else 0


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))
