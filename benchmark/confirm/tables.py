"""The tables of the report (section 10), rendered from the scoring's result files alone: decision.json (both forms,
without Watermelon and with it beside), scores/<id>.json, the sampling check (sampling_check.json, piece 17) and, for
the cost, the run records (run_status.json) copied whole with their snapshots' manifests (A8); beside them two
committed text sources, the entrant table (T13b) and the tools that did not enter (T14), printed as text. It computes no new number: every value it prints is a value of those files, as written or by the fixed rounding below, and
each printed cell names its file and its place in the file (provenance.tsv.gz). Written after the first reading of the
confirmation results (2026-11-30 20:20:07), by the coordinating session's ruling that replaces section 13's order for
the tables' code (DEVIATIONS A2).

The rules (fixed here before the first run on the confirmation data):
- No table selects by value. A table's rows are the files' entries in a fixed order: the protocol's dataset order
  (DATASET_ORDER), the entrants in score.ENTRANTS' order (claims 1, 2 and 3: decide's CLAIM1 and CLAIM23), the
  references and the abundance floor beside them; every other entry (a run, a condition, a perturbation, a source) in
  the order the file holds it. A table's columns are the entries' values in the order the files first hold them.
- Rounding: three significant digits ('.3g'); a p-value (a value under a key p, p_..., or ..._p) below 0.001 in
  two-digit scientific form ('.1e'). An integer is printed as it is. None is printed '—', a truth value 'yes' or 'no',
  an empty list or dict '(none)', a list of values joined by '; ' (an interval, a list of two under a key ci95 or
  ..._ci95, by ' to '), and a text as written.
- Every value of every file is printed once at least: in the table that holds its block, else in the last table, every
  other value by its file and place (T12). An entrant's row under min<k>'s entrants or native is the row of the run
  rule 1 gives it (score.entrant_choice), printed in full in T4; its parts that T2 and T3 leave out are printed there.
- Each beside note the protocol or a ruling names is in its table's notes. Which tables go in the main text and which
  in the supplement is the author's, not the code's.
- A fact the protocol or the notes state rather than a result is printed as text in a column of its own
  (manifest.json's fixed_columns), never computed: section 2.4's datasets and tiers and section 10's kinds of extra
  input, each quoted from notes/benchmark/PROTOCOL.md (a test checks each quote is a passage of it); each tool's row of
  the entrant table (notes/benchmark/A1_ENTRANTS.md); the tools that did not enter, from
  notes/benchmark/TOOLS_NOT_ENTERED.tsv (each row naming its source lines). Each such cell names its file and place.

The tables (each a TSV; those marked * are named in tables.md with their file, rows and columns, not printed there,
for their length, and so is any other table of more than MD_MAX_ROWS rows, A10):
  T1   the datasets: section 2.4's list with each one's tier (quoted), and for each scored one its end states, the
       truth's counts and checks and section 2.3's point 4 (scores' inclusion); the dataset left out with its reason
  T2a  each minimum: the scored cells and clones, the abundance floor, the plug-in's over-correction, the earliest third
  T2   accuracy, the matched-input arm, at both minima: each entrant's run by rule 1 and its scores (section 5), the
       references and the abundance floor beside
  T2b* the per-fate calibration of each entrant's run by rule 1 and of the references; T2c* their reliability curves
  T2g  what each kind of extra input buys (section 10): T2's scores regrouped by the kind of extra input
  T3   accuracy, the native arm, at both minima
  T4*  every run at the defaults, at each minimum: its verdict and its scores (the reference rows among them)
  T4b* rule 1's records: every run considered for each entrant, its verdict, the remedy (stands, why, the message)
  T4c* the per-fate calibration of every run; T4d* its reliability curve; T4e* the neutrophil-or-monocyte task;
  T4f* claim 2's block over the earliest third of every run
  T4g  the folders outside the matrix's list, the strata beside C7's, and the runs at 49,116 cells
  T5   stability: per source of instability, each entrant's scale-free change over its draws, the median, and beside
       it the median without the flat entrants
  T5b* every perturbed record
  T6*  claim 1 per dataset: L, its draws, the entrants' ratios, the variance, the 3-D UMAP, the UMAP seeds, the graph
       overlap, the minimum of 5
  T7   claim 2 per dataset: the condition, D and E with their intervals, each entrant's c_ref, spread and run, the flat
       entrants, the native arm, the values at 49,116 cells, the minimum of 5
  T8*  claim 3 per dataset: each entrant's response index per condition, R_B, its variance, the minimum of 5, the
       mixing ratio (C1), the cytokine experiment's slopes (C2)
  T9   the decision, in each form: each claim's verdict, reason and labels; the datasets of each claim, left out,
       absent and outside every verdict; CREST's line; the files not read; the tools that did not enter, with the
       stage at which they stopped (section 3.2, quoted)
  T9b  claim 1 across datasets: each dataset's L, the test, the simulations' condition, the native arm's label, the
       summary beside, each source left out, the 3-D UMAP
  T9c* claim 2 across datasets: each dataset's D and E, the tests, the simulations' condition, the native arm's label,
       the comparison at 49,116 cells with the flat line (point 3), the summaries, each source left out, the readings,
       the flat entrants, the minimum of 5, the simulations' tables
  T9d  claim 3: the check at the hidden level, the verdict per family, the real-data R_P and mixing index, the
       simulations' tables and the time tier
  T9e* the estimates of each dataset outside every verdict (A11, out of T9)
  T9f* claim 3's real-data estimates per entrant, R_B per dataset with the summaries (A11, out of T9d)
  T10* the settings grid (C2, C3, C5): each setting's row, each entrant's range, its tuned setting
  T11  the sampling check and the divergence of sister cells (piece 17)
  T12* every other value of the files, by its file and place
  T13  cost: each run's record copied whole (verdict, elapsed time, peak memory, threads, cores, cap, 'alone', limits)
       against its snapshot's cells, at L and at 49,116 cells (C2, C3, C5 and the culture; the scaling result named);
       T13b each tool's requirements, its row of the entrant table as text, its environment and lock files; T13c* the
       snapshots' manifests
  T14  the tools that did not enter, with the stage at which they stopped, the reason and the source lines, as text

Usage  env/matrix/bin/python -I -W ignore benchmark/confirm/tables.py
    renders the confirmation results into results/benchmark/confirm/tables/ (tables.md, one TSV per table,
    provenance.tsv.gz, manifest.json), only once the development outputs (benchmark/confirm/tables_dev.py,
    results/benchmark/confirm/tables_dev) are committed and named in the ledger at their commit. It reads
    decision.json, scores/<id>.json for the sixteen and sampling_check.json; for T13 each run's record
    (run_status.json) at the defaults (staged/timed/<id>/, tier 2's real/<id>/snapshot/) and at 49,116 cells
    (staged/scale/<id>/ for C2, C3, C5, and staged/scale/larry/), with the snapshots' manifests
    (confirm/inputs/<id>_12000/ and <id>_49116/, stageb/perturbed/larry/full@pca/); and the two text sources. No
    shares, no run's output.
"""
import gzip
import hashlib
import json
import os
import re
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
for _p in (os.path.join(ROOT, 'benchmark'), os.path.join(ROOT, 'benchmark', 'stageb'), HERE):
    if _p not in sys.path:
        sys.path.insert(0, _p)
import decide as DEC  # noqa: E402
import score as SC  # noqa: E402

CONFIRM = os.path.join(ROOT, 'results', 'benchmark', 'confirm')
DECISION = os.path.join(CONFIRM, 'decision.json')
SCORES = os.path.join(CONFIRM, 'scores')
SAMPLING = os.path.join(CONFIRM, 'sampling_check.json')
OUT = os.path.join(CONFIRM, 'tables')
DEV = os.path.join(CONFIRM, 'tables_dev')
LEDGER = os.path.join(ROOT, 'notes', 'benchmark', 'LEDGER.md')

# the protocol's dataset order (section 2.4: tier 1, Watermelon beside it, tier 1b, tier 2; T3 left out)
DATASET_ORDER = ('C1', 'C2', 'C3', 'C4', 'C5', 'C8', 'C7', 'B1', 'B2', 'B6', 'B9', 'B11', 'T1', 'T2', 'T4', 'T5')
ENTRANTS, NATIVE, CLAIM1, CLAIM23 = SC.ENTRANTS, SC.NATIVE, DEC.CLAIM1, DEC.CLAIM23
REFERENCES = ('reference trained on clones', 'reference trained on clones (held-out clones)') + SC.HELD_OUT_SCORED
FLOOR = 'abundance floor'
FORMS = (('without_watermelon', 'without Watermelon'), ('with_watermelon_beside', 'with Watermelon beside'))
DRY_RUN = 'the dry run'
MINIMA = ('min2', 'min5')
MD_MAX_ROWS = 500           # A10: a table of more rows is named in tables.md (its file, rows and columns), not printed
# a row's parts printed in tables of their own (T4's companions), never twice in one row
COMPANIONS = (('calibration_by_fate',), ('reliability',), ('neutrophil_or_monocyte',), ('c2_early_third',))

PROTOCOL = 'notes/benchmark/PROTOCOL.md'                  # quoted text: each quote a passage of the file named
STAGED = os.path.join(ROOT, 'results', 'benchmark', 'staged')
# the culture's runs at 49,116 cells (section 2.7's fourth dataset), made by the window on the culture's full build;
# H1's list names the confirmation datasets' only, so its runs are its folder's (score.run_folders: not_a_run applied)
CULTURE_SCALE = dict(dataset='larry', folder=os.path.join(STAGED, 'scale', 'larry'),
                     manifest=os.path.join(ROOT, 'results', 'benchmark', 'stageb', 'perturbed', 'larry', 'full@pca',
                                           'manifest.json'))
RUN_DRIVER = 'benchmark/staged/run_real.sh'                # the confirmation's run driver (each tool's environment)
STAGEB_DRIVER = 'benchmark/stageb/dryrun.sh'                # LineageOT's two environments
PINS = 'benchmark/box/pins'                                 # each environment's lock files (conda, pip, R)
# each tool's environment as its driver calls it, and the folder of its lock files
TOOL_ENV = dict(cellrank=('env/bench-main', 'main'), palantir=('env/bench-main', 'main'), pba=('env/bench-pba', 'pba'),
                fatecompass=('env/bench-fatecompass', 'fatecompass'), statot=('env/bench-statot', 'statot'),
                stemnet=('env/bench-r-conda/stemnet', 'r-stemnet'), slingshot=('env/bench-r-conda/include', 'r-include'),
                scrl=('env/bench-main', 'main'), moscot=('env/bench-moscot', 'moscot'), wot=('env/bench-wot', 'wot'),
                prescient=('env/bench-prescient', 'prescient'), lineageot=('env/bench-lineageot', 'lineageot'))
ENTRANT_TABLE = 'notes/benchmark/A1_ENTRANTS.md'            # the committed entrant table (each tool's requirements)
NOT_ENTERED_TSV = 'notes/benchmark/TOOLS_NOT_ENTERED.tsv'   # T14's source (piece A6)
# the entrant table's own tables of the entrants and of the references, by their header rows, and each tool's row
# there by its first cell
ENTRANT_HEADS = ('| Tool | Class | Inputs |', '| Tool | Class | Extra input |', '| Reference | What it marks |')
ENTRANT_ROWS = dict(cellrank='CellRank 2', palantir='Palantir', pba='PBA (population balance)',
                    fatecompass='FateCompass', statot='StationaryOT', stemnet='STEMNET', slingshot='Slingshot',
                    scrl='scRL 2.0.0', moscot="moscot (TemporalProblem, with CellRank's RealTimeKernel)",
                    wot='Waddington-OT', prescient='PRESCIENT', lineageot='LineageOT')
# section 2.4's datasets in its order: (id, its name there, its tier there, what became of it, quoted)
SECTION_2_4 = (
    ('C1', 'In vivo (Weinreb et al. 2020)', 'Tier 1', ''),
    ('C2', 'Cytokine (Weinreb et al. 2020)', 'Tier 1', ''),
    ('C3', 'CellTag-multi, LSK (Jindal et al. 2023)', 'Tier 1', ''),
    ('C4', 'CellTag-multi, iEP (Jindal et al. 2023)', 'Tier 1', ''),
    ('C5', 'CREST (Xie et al. 2023)', 'Tier 1', ''),
    ('C8', 'Cord blood (Gao, Barile et al. 2025, the data of LineageFlow)', 'Tier 1', ''),
    ('C7', 'Watermelon (Oren et al. 2021; lung-cancer cells under osimertinib)',
     'Beside tier 1, outside every verdict', ''),
    ('B1', 'the transplant clones of Rodriguez-Fraticelli et al. 2020', 'Tier 1b', ''),
    ('B2', 'DARLIN (Li et al. 2023)', 'Tier 1b', ''),
    ('B6', 'scGESTALT (zebrafish brain)', 'Tier 1b', ''),
    ('B9', 'TREX (mouse forebrain)', 'Tier 1b', ''),
    ('B11', 'iTracer (human cerebral organoids)', 'Tier 1b', ''),
    ('CARLIN', 'CARLIN', 'Tier 1b', 'enters only if it meets the minimum, which it does not by these counts'),
    ('T1', 'human CD34+ bone marrow (Setty et al. 2019)', 'Tier 2', ''),
    ('T2', 'pancreatic endocrinogenesis (GEO GSE132188)', 'Tier 2', ''),
    ('T3', 'dentate gyrus neurogenesis (GSE95753)', 'Tier 2', ''),
    ('T4', 'alveolar regeneration of the lung (GSE141259)', 'Tier 2', ''),
    ('T5', 'young and old mouse haematopoiesis (GSE255019)', 'Tier 2', ''),
    ('SISBAR', 'SISBAR', 'Assessed and not included', 'its barcode lists chain most barcoded cells together, and the '
                                                         'file holds no per-cell barcode counts to separate them'),
    ('Hurley', 'the lung clones of Hurley et al. 2020', 'Assessed and not included',
     'no clone holds a progenitor-state cell'),
    ('PolyloxExpress', 'PolyloxExpress', 'Assessed and not included', 'no end state in the files'),
    ('TrackerSeq', 'TrackerSeq', 'Assessed and not included', 'no clone label in the processed object'),
    ('KP-Tracer', 'KP-Tracer', 'Assessed and not included', 'no terminal state in the annotation'),
    ('worm embryo atlas', 'the worm embryo atlas', 'Assessed and not included',
     'an invariant lineage rather than clones: a different kind of truth'),
)
# section 10's kinds of extra input, in its order, and each entrant's and reference's (quoted)
EXTRA_KINDS = ('expression only', 'a pseudotime', 'sampling times', 'clone labels')
EXTRA_INPUT = dict({e: 'expression only' for e in ('palantir', 'pba', 'fatecompass', 'statot', 'stemnet',
                                                   'slingshot', 'scrl')},
                   cellrank='a pseudotime', moscot='sampling times', wot='sampling times', prescient='sampling times',
                   **{r: 'clone labels' for r in REFERENCES})
PART_L, PART_LARGER = 'at L: the runs at the defaults', 'at 49,116 cells'     # the cost table's parts
FIXED_LABELS = {FLOOR, DRY_RUN, 'all', PART_L, PART_LARGER} | {lab for _, lab in FORMS} | \
    {d for d, _, _, _ in SECTION_2_4} | set(EXTRA_KINDS)

P_KEY = re.compile(r'^(p|p_.+|.+_p)$')
CI_KEY = re.compile(r'(^|_)ci(95)?$')
NOTE_TEXT = {
    'outside': "Outside every verdict (section 2.3, point 4: the reference trained on clones without skill above 0 on "
               "its analysed clones, by its ledgered inclusion record): {}. Their rows are printed; no summary over "
               "datasets holds them.",
    'watermelon': "C7 (Watermelon) is beside tier 1 and outside every verdict (section 2.4); the decision is printed "
                  "without it and with it beside, and only the first decides.",
    'left_out': "Left out of the datasets (section 2.4), and reported so: {}.",
    'not_in_matrix': "'not in the matrix': a run, condition or space the matrix does not name on that dataset (H1, K1); "
                     "its folders, where any exist, are named beside and not read.",
    'flat': "The flat entrants (spread below 0.01 on all cells) are named beside D and E, and D and E without them are "
            "printed beside, deciding nothing: claim 2 keeps no flatness floor (DEVIATIONS, reading 28).",
    'flat_stability': "Beside each median of the scale-free change, the same median over the entrants whose spread on "
                      "all cells is at least 0.01, the flat ones named (ruling R15).",
    'at_49116': "Claim 2 at 49,116 cells beside the limit (section 9.2; section 2.7): per dataset run there and per "
                "effect, over the entrants with a value at both sizes, each size by its own run; beside it, the flat "
                "line (point 3), deciding nothing.",
    'sources': "Section 7's test with each source's datasets left out in turn, and the weighted random-effects summary "
               "beside, over the datasets with a variance (the others named, with the scorer's reason); neither "
               "decides.",
    'minimum5': "At the minimum of 5 later cells (section 9's sensitivity analysis), beside, deciding nothing.",
    'crest': "CREST (C5), the one tier-1 dataset from a system absent from the discovery data, on its own line with "
             "its intervals (section 2.4; ruling R9).",
    'native': "The native arm (section 3.4), beside the matched-input arm.",
    'rule1': "Rule 1 (section 8.3): the remedied run is used only where the tool's own check stopped the default with "
             "the message that names the remedy; every run considered is printed with its verdict, and a remedy made "
             "and not used is printed as made.",
    'sampling': "Section 5.2's sampling check and the divergence of sister cells (ruling R13; piece 17, written after "
                "the first reading): printed beside, deciding nothing. B1 is outside every verdict.",
    'grid': "The settings grid (notes/benchmark/SETTINGS_GRID.md) at the primary minimum, beside the primary arm; the "
            "tuned setting is the culture's, frozen.",
    'dry_run': "Stage C's dry run of the decision code on the discovery data and the development triplets "
               "(results/benchmark/stagec/decision_dryrun.json): development data, not a result of the confirmation "
               "data.",
    'remainder': "Every value of the files that no table above prints, by its file and its place in the file.",
    'section_2_4': "Section 2.4's datasets in its order, with the tier it gives each and, for a dataset that is not "
                   "scored, what became of it, quoted (notes/benchmark/PROTOCOL.md); a scored dataset's values beside, "
                   "and the left-out dataset's reason from the decision.",
    'extra': "Each entrant's kind of extra input, as section 10 names them: expression only (the snapshot entrants); "
             "a pseudotime (CellRank); sampling times (the time tier); clone labels (LineageOT and the reference "
             "trained on clones).",
    'by_kind': "T2's values regrouped by the kind of extra input (section 10: what each kind of extra input buys, on "
               "the same data); no new number.",
    'not_entered': "The tools that did not enter, with the stage at which they stopped, the reason and the source "
                   "lines: text, not computed, from notes/benchmark/TOOLS_NOT_ENTERED.tsv (written from section 3.2 "
                   "and the stage B include check's and gate 1b's notes).",
    'cost': "Cost (section 10): each run's record (run_status.json) copied whole, as the run wrapper wrote it (its "
            "verdict, its elapsed wall-clock time as written, its peak memory, max_rss_kb and the scope's peak, its "
            "threads, cores, cap, 'alone' and limits), with its snapshot's cells from the snapshot's manifest (T13c); "
            "no number computed. At L, each dataset's runs at the defaults (H1's list) and every other run its scored "
            "rows hold with a record of its own (rule 1's remedies, LineageOT, the floors); at 49,116 cells, the runs "
            "H1's list names on C2, C3 and C5, and the culture's (results/benchmark/staged/scale/larry, section 2.7's "
            "fourth dataset). At 49,116 cells a run's verdict is its entrant's scaling result: an unfinished run "
            "there is named so.",
    'alone': "Only the window's timed part at L and the runs at 49,116 cells were made alone. A row with 'alone' 0 is "
             "printed as it is, and its time is not a cost comparable with the others.",
    'culture_set_aside': "Set aside on the culture at 49,116 cells and not read, as score.not_a_run leaves out the "
                         "drivers' earlier attempts: slingshot_run1_superseded, an attempt over its 30-minute limit "
                         "while this session's tests shared the machine (the coordinating session's ruling 1 of "
                         "2026-11-30: not yet a result), and moscot_run1_superseded, a finished run whose time was "
                         "taken beside those tests (ruling 2 of 2026-11-30); both made again alone on 2026-11-30 "
                         "(DEVIATIONS, correction C16; the ledger's lines of the window again).",
    'requirements': "Each tool's row of the committed entrant table (notes/benchmark/A1_ENTRANTS.md), as text: its "
                    "inputs (a GPU where it needs one), its install route, its source and release; beside it, its "
                    "environment as the run driver calls it (benchmark/staged/run_real.sh; LineageOT: "
                    "benchmark/stageb/dryrun.sh, with env/bench-wot for its fates) and its lock files (conda's "
                    "explicit list, pip's, R's) as benchmark/box/pins holds them; not computed.",
}


# ----------------------------------------------------------------------------------------------- formatting
def is_p(path):
    return any(isinstance(k, str) and P_KEY.match(k) for k in path)


def fmt_scalar(x, p=False):
    if x is None:
        return '—'
    if isinstance(x, bool):
        return 'yes' if x else 'no'
    if isinstance(x, int):
        return str(x)
    if isinstance(x, float):
        return f'{x:.1e}' if (p and abs(x) < 1e-3 and x != 0) else f'{x:.3g}'
    return re.sub(r'[\t\r\n]+', ' ', str(x))


def fmt(x, path=()):
    """The fixed rounding and form of a leaf (a scalar, a list of scalars, or an empty dict or list)."""
    p = is_p(path)
    if isinstance(x, (list, dict)) and not x:
        return '(none)'
    if isinstance(x, list):
        last = path[-1] if path else ''
        sep = ' to ' if (len(x) == 2 and isinstance(last, str) and CI_KEY.search(last)) else '; '
        return sep.join(fmt_scalar(v, p) for v in x)
    return fmt_scalar(x, p)


def leaves(obj, path=()):
    """(path, value) of every leaf of obj in file order: a scalar, a list of scalars, or an empty dict or list."""
    if isinstance(obj, dict):
        if not obj:
            yield path, obj
            return
        for k, v in obj.items():
            yield from leaves(v, path + (k,))
    elif isinstance(obj, list) and any(isinstance(v, (dict, list)) for v in obj):
        for i, v in enumerate(obj):
            yield from leaves(v, path + (i,))
    else:
        yield path, obj


def entrant_maps(obj, ents, path=()):
    """The places in obj of the dicts keyed by entrants (each a per-entrant map), the first found on each branch."""
    if isinstance(obj, dict):
        if obj and set(obj) <= ents:
            return [path]
        out = []
        for k, v in obj.items():
            out += entrant_maps(v, ents, path + (k,))
        return out
    return []


def per_entrant(t, idv, src, base, obj, ents, order, exclude=()):
    """A block's own values on one row (its per-entrant maps left out), then one row per entrant holding each map's
    value for it, the entrants in `order`, then the others in the order the maps first hold them."""
    maps = [p for p in entrant_maps(obj, ents) if p and not any(p[:len(e)] == tuple(e) for e in exclude)]
    t.add(idv + ['all'], src, base, obj, exclude=tuple(maps) + tuple(exclude))
    seen = []
    for p in maps:
        for e in at(obj, p):
            if e not in seen:
                seen.append(e)
    for e in ordered(seen, order):
        t.add_cells(idv + [e], src, [('.'.join(str(k) for k in p), tuple(base) + p + (e,)) for p in maps
                                     if e in at(obj, p)])


def at(obj, path):
    for k in path:
        obj = obj[k]
    return obj


def ordered(keys, first=()):
    """keys with those of `first` in its order, then the rest in the order given (the file's)."""
    keys = list(keys)
    return [k for k in first if k in keys] + [k for k in keys if k not in first]


def dataset_order(names):
    names = list(names)
    return [d for d in DATASET_ORDER if d in names] + sorted(d for d in names if d not in DATASET_ORDER)


def pos(i):
    return f'#{i + 1}'


# ------------------------------------------------------------------------------------------------- tables
class Report:
    """The tables, every cell with its file and place, and the leaves each file holds."""

    def __init__(self, sources):
        self.sources = sources            # {file label: its content}
        self.tables = []
        self.printed = set()              # (file label, path)
        self.texts = set()                # the committed text sources read (T13b, T14)

    def table(self, key, title, ids, notes=(), md=True):
        t = Table(self, key, title, ids, notes, md)
        self.tables.append(t)
        return t


class Table:
    def __init__(self, report, key, title, ids, notes, md):
        self.report, self.key, self.title, self.ids, self.notes, self.md = report, key, title, list(ids), list(notes), md
        self.rows, self.cols, self.fixed = [], [], set()

    def add(self, idv, src, base, obj=None, exclude=(), prefix=()):
        """One row: the ids, and every leaf of the file `src` under `base` (or of obj, its value there) but those
        under an excluded part, each a column named by its place below base; src None: a row of ids alone. Returns
        the row's index."""
        if src is None:
            self.rows.append(([str(x) for x in idv], {}))
            return len(self.rows) - 1
        if obj is None:
            obj = at(self.report.sources[src], base)
        cells = {}
        for rel, v in leaves(obj):
            if any(rel[:len(e)] == tuple(e) for e in exclude):
                continue
            col = self.column('.'.join(str(k) for k in prefix + rel) or '(value)', cells)
            cells[col] = (fmt(v, tuple(base) + rel), src, tuple(base) + rel)
            self.report.printed.add((src, tuple(base) + rel))
            if col not in self.cols:
                self.cols.append(col)
        self.rows.append(([str(x) for x in idv], cells))
        return len(self.rows) - 1

    def quote(self, i, col, src, text, kind='quote'):
        """A cell of row i quoted from the repository file src (kind 'quote': a passage of it), or naming a path of
        the repository (kind 'path': src is that path). Its column is a fixed one: no value of a result."""
        cells = self.rows[i][1]
        col = self.column(col, cells)
        cells[col] = (text, src, (kind,))
        self.fixed.add(col)
        if col not in self.cols:
            self.cols.append(col)

    def text_cell(self, i, col, text, src, where):
        """A cell of row i holding a committed text source's cell as written (src: the file; where: ('tsv', row,
        column) or ('md', line, cell)): text, not computed; its column a fixed one."""
        cells = self.rows[i][1]
        col = self.column(col, cells)
        cells[col] = (re.sub(r'[\t\r\n]+', ' ', text), src, tuple(where))
        self.fixed.add(col)
        self.report.texts.add(src)
        if col not in self.cols:
            self.cols.append(col)

    def add_multi(self, idv, parts):
        """One row from parts of several files: [(column prefix, file, place)]."""
        cells = {}
        for colp, src, base in parts:
            for rel, v in leaves(at(self.report.sources[src], base)):
                col = self.column('.'.join([colp] + [str(k) for k in rel]) if colp else
                                  '.'.join(str(k) for k in rel) or '(value)', cells)
                cells[col] = (fmt(v, tuple(base) + rel), src, tuple(base) + rel)
                self.report.printed.add((src, tuple(base) + rel))
                if col not in self.cols:
                    self.cols.append(col)
        self.rows.append(([str(x) for x in idv], cells))
        return len(self.rows) - 1

    def copy_row(self, idv, other, i, cols):
        """A row of another table's cells, as printed there (the same file and place), for the columns named."""
        src_cells = other.rows[i][1]
        cells = {c: src_cells[c] for c in cols if c in src_cells}
        for c in cells:
            if c not in self.cols:
                self.cols.append(c)
            if c in other.fixed:
                self.fixed.add(c)
        self.rows.append(([str(x) for x in idv], cells))
        return len(self.rows) - 1

    def column(self, name, cells=None):
        """A value's column, never one of the row's ids (a file's own 'dataset' beside the row's), and never two of a
        row's values in one column (keys holding a dot could join alike: the second is numbered)."""
        name = f'{name} (in the file)' if name in self.ids else name
        k, base = 2, name
        while cells is not None and name in cells:
            name, k = f'{base} [{k}]', k + 1
        return name

    def add_cells(self, idv, src, parts):
        """One row from named parts of the file `src`: parts [(column prefix, place)], each place's leaves as columns
        named by the prefix and their place below it."""
        cells = {}
        for colp, base in parts:
            for rel, v in leaves(at(self.report.sources[src], base)):
                col = self.column('.'.join([colp] + [str(k) for k in rel]) if colp else
                                  '.'.join(str(k) for k in rel) or '(value)', cells)
                cells[col] = (fmt(v, tuple(base) + rel), src, tuple(base) + rel)
                self.report.printed.add((src, tuple(base) + rel))
                if col not in self.cols:
                    self.cols.append(col)
        self.rows.append(([str(x) for x in idv], cells))
        return len(self.rows) - 1

    def grid(self):
        head = self.ids + self.cols
        body = [idv + [cells[c][0] if c in cells else '' for c in self.cols] for idv, cells in self.rows]
        return head, body


def entrant_row_alias(scores):
    """The entrant's row (min<k>.<entrants|native>.<e>.row) is rows[run] (score.entrant_choice): {its place: the
    run's place}, checked equal."""
    out = {}
    for ds, r in scores.items():
        for m in MINIMA:
            blk = r.get(m) or {}
            for arm in ('entrants', 'native'):
                for e, rec in (blk.get(arm) or {}).items():
                    if isinstance(rec, dict) and 'row' in rec:
                        if rec['row'] != blk['rows'].get(rec['run']):
                            raise ValueError(f'{ds} {m} {arm} {e}: its row is not rows[{rec["run"]!r}]')
                        out[(f'scores/{ds}.json', (m, arm, e, 'row'))] = (f'scores/{ds}.json', (m, 'rows', rec['run']))
    return out


def build(decision, scores, sampling, dry_run=False, cost=None, files=None):
    """The report's tables from the files' contents: decision (decision.json's, or stage C's dry run with dry_run),
    scores ({dataset: scores/<id>.json's}), sampling (sampling_check.json's or None), cost (the runs whose records T13
    prints, read_cost's: [dict(dataset=, part=, manifest=its snapshot's manifest's label, runs=[(run, its record's
    label)])], in their order) and files ({label: content} of those records and manifests); beside them the committed
    text sources of T13b and T14."""
    sources = {}
    if decision is not None:
        sources['decision.json' if not dry_run else 'decision_dryrun.json'] = decision
    for ds, r in scores.items():
        sources[f'scores/{ds}.json'] = r
    if sampling is not None:
        sources['sampling_check.json'] = sampling
    sources.update(files or {})
    R = Report(sources)
    dsrc = next((k for k in sources if k.startswith('decision')), None)
    forms = ([(DRY_RUN, ())] if dry_run else [(lab, (key,)) for key, lab in FORMS if key in decision]) \
        if decision is not None else []
    order = dataset_order(scores)
    first = decision and (decision if dry_run else decision.get('without_watermelon'))
    outside = sorted(((first or {}).get('datasets') or {}).get('outside_every_verdict') or {}) if first else []
    left = sorted(((first or {}).get('datasets') or {}).get('left_out') or {}) if first else []
    common = [NOTE_TEXT['watermelon']] + ([NOTE_TEXT['outside'].format(', '.join(dataset_order(outside)))]
                                          if outside else []) \
        + ([NOTE_TEXT['left_out'].format(', '.join(left))] if left else [])
    if dry_run:
        common = [NOTE_TEXT['dry_run']] + common

    # T1: the datasets: section 2.4's list, each scored one's values, the left-out one's reason
    t = R.table('T1', 'The datasets: section 2.4\'s list with each one\'s tier, and for each scored one its end '
                      'states, the truth and section 2.3\'s point 4; the dataset left out with its reason',
                ['dataset'], common + [NOTE_TEXT['section_2_4']])
    left_root = (() if dry_run else ('without_watermelon',)) + ('datasets', 'left_out')
    left_of = {}
    if decision is not None:
        try:
            left_of = at(decision, left_root) or {}
        except (KeyError, TypeError):
            left_of = {}
    head = ('dataset', 'name', 'tier', 'ends', 'truth', 'inclusion')
    listed = []
    for ds, name, tier, what in SECTION_2_4:
        listed.append(ds)
        if ds in scores:
            i = t.add([ds], f'scores/{ds}.json', (), {k: v for k, v in scores[ds].items() if k in head})
        elif ds in left_of:
            i = t.add([ds], dsrc, left_root + (ds,), prefix=('left out (the decision)',))
        else:
            i = t.add([ds], None, ())
        t.quote(i, 'name (section 2.4)', PROTOCOL, name)
        t.quote(i, 'tier (section 2.4)', PROTOCOL, tier)
        if what:
            t.quote(i, 'section 2.4', PROTOCOL, what)
    for ds in order:
        if ds not in listed:
            t.add([ds], f'scores/{ds}.json', (), {k: v for k, v in scores[ds].items() if k in head})

    # T2a: each minimum's header (the scored cells and clones, the floor, the correction's printout)
    t = R.table('T2a', 'Each minimum: the scored cells and clones, the abundance floor, the plug-in\'s over-correction '
                       'and the earliest third', ['dataset', 'minimum'], common)
    for ds in order:
        for m in MINIMA:
            if m in scores[ds]:
                t.add([ds, m], f'scores/{ds}.json', (m,), exclude=(('rows',), ('entrants',), ('native',),
                                                                    ('strata_as_written',),
                                                                    ('beside_not_the_protocols_strata',)))

    # T2: accuracy, the matched-input arm; T3: the native arm
    for key, arm, ents, title, notes in (
            ('T2', 'entrants', ENTRANTS, 'Accuracy, the matched-input arm, at both minima: each entrant\'s run by '
                                         'rule 1, the references and the abundance floor beside', [NOTE_TEXT['rule1'],
                                                                                                   NOTE_TEXT['not_in_matrix']]),
            ('T3', 'native', NATIVE, 'Accuracy, the native arm, at both minima', [NOTE_TEXT['native'],
                                                                                  NOTE_TEXT['rule1']])):
        t = R.table(key, title, ['dataset', 'minimum', 'entrant'], common + notes +
                    ([NOTE_TEXT['extra']] if arm == 'entrants' else []))
        if arm == 'entrants':
            t2, kinds, places = t, [], []       # T2's rows by kind of extra input; each row's run's place
        for ds in order:
            for m in MINIMA:
                blk = scores[ds].get(m)
                if not isinstance(blk, dict) or arm not in blk:
                    continue
                for e in ordered(blk[arm], ents):
                    i = t.add([ds, m, e], f'scores/{ds}.json', (m, arm, e),
                              exclude=(('verdicts',), ('remedy',)) + tuple(('row',) + c for c in COMPANIONS))
                    if arm == 'entrants':
                        if e in EXTRA_INPUT:
                            t.quote(i, 'extra input (section 10)', PROTOCOL, EXTRA_INPUT[e])
                            kinds.append((EXTRA_INPUT[e], ds, m, e, i))
                        if isinstance(blk[arm][e], dict) and 'row' in blk[arm][e]:
                            places.append((ds, m, e, (m, arm, e, 'row')))
                if arm == 'entrants':
                    for ref in ordered([k for k in blk['rows'] if k in REFERENCES], REFERENCES):
                        i = t.add([ds, m, ref], f'scores/{ds}.json', (m, 'rows', ref), exclude=COMPANIONS,
                                  prefix=('row',))
                        t.quote(i, 'extra input (section 10)', PROTOCOL, EXTRA_INPUT[ref])
                        kinds.append((EXTRA_INPUT[ref], ds, m, ref, i))
                        places.append((ds, m, ref, (m, 'rows', ref)))
                    t.add([ds, m, FLOOR], f'scores/{ds}.json', (m,),
                          {k: blk[k] for k in ('floor_score_mean', 'floor_abundance') if k in blk})
    t = R.table('T2g', 'What each kind of extra input buys (section 10): T2\'s scores regrouped by the kind of extra '
                       'input, on the same data', ['extra input (section 10)', 'dataset', 'minimum', 'entrant'],
                common + [NOTE_TEXT['by_kind'], NOTE_TEXT['extra']])
    main_cols = ('run', 'verdict', 'row.verdict', 'row.cells', 'row.clones', 'row.coverage', 'row.skill',
                 'row.skill_ci95', 'row.skill_uncorrected', 'row.skill_covered', 'row.S2', 'row.calibration_slope')
    for kind in EXTRA_KINDS:
        for k, ds, m, e, i in kinds:
            if k == kind:
                t.copy_row([kind, ds, m, e], t2, i, main_cols)
    for key, comp, title in (('T2b', 'calibration_by_fate', 'The per-fate calibration of each entrant\'s run by rule 1 '
                                                            'and of the references (section 5.6), at both minima'),
                             ('T2c', 'reliability', 'The reliability curve of each entrant\'s run by rule 1 and of the '
                                                    'references (section 5.6): per fate and bin, the mean share; the '
                                                    'mean truth; the cells; the weight')):
        t = R.table(key, title, ['dataset', 'minimum', 'entrant', 'fate'], common, md=False)
        for ds, m, e, place in places:
            v = at(scores[ds], place).get(comp)
            if isinstance(v, dict) and v:
                for fate in v:
                    if comp == 'reliability' and isinstance(v[fate], list) and v[fate]:
                        for j in range(len(v[fate])):
                            t.add([ds, m, e, f'{fate} {pos(j)}'], f'scores/{ds}.json', place + (comp, fate, j),
                                  prefix=('bin',))
                    else:
                        t.add([ds, m, e, fate], f'scores/{ds}.json', place + (comp, fate))
            elif comp in at(scores[ds], place):
                t.add([ds, m, e, ''], f'scores/{ds}.json', place + (comp,))

    # T4: every run: its row at each minimum, rule 1's records, the companions, the folders outside the matrix
    t = R.table('T4', 'Every run at the defaults: its verdict and its scores at each minimum (the reference rows '
                      'among them)', ['dataset', 'minimum', 'run'], common + [NOTE_TEXT['not_in_matrix']], md=False)
    for ds in order:
        for m in MINIMA:
            blk = scores[ds].get(m)
            if isinstance(blk, dict) and 'rows' in blk:
                for run in blk['rows']:
                    t.add([ds, m, run], f'scores/{ds}.json', (m, 'rows', run), exclude=COMPANIONS)
    t = R.table('T4b', 'Rule 1\'s records: every run considered for each entrant, its verdict, and the remedy',
                ['dataset', 'minimum', 'arm', 'entrant'], common + [NOTE_TEXT['rule1']], md=False)
    for ds in order:
        for m in MINIMA:
            blk = scores[ds].get(m)
            for arm, ents in (('entrants', ENTRANTS), ('native', NATIVE)):
                if not isinstance(blk, dict) or arm not in blk:
                    continue
                for e in ordered(blk[arm], ents):
                    rec = blk[arm][e]
                    t.add([ds, m, arm, e], f'scores/{ds}.json', (m, arm, e),
                          {k: rec[k] for k in ('verdicts', 'remedy') if k in rec})
    for comp, title in ((('calibration_by_fate',), 'The per-fate calibration of every run (section 5.6)'),
                        (('reliability',), 'The reliability curve of every run (section 5.6): per fate and bin, the '
                                           'mean share; the mean truth; the cells; the weight'),
                        (('neutrophil_or_monocyte',), 'The neutrophil-or-monocyte task of every run (section 5.5)'),
                        (('c2_early_third',), 'Claim 2\'s block over the earliest third of every run (section 5.7)')):
        t = R.table(f'T4{"cdef"[COMPANIONS.index(comp)]}', title, ['dataset', 'minimum', 'run'] +
                    (['fate'] if comp[0] in ('calibration_by_fate', 'reliability') else []), common, md=False)
        for ds in order:
            for m in MINIMA:
                blk = scores[ds].get(m)
                if not isinstance(blk, dict) or 'rows' not in blk:
                    continue
                for run, row in blk['rows'].items():
                    if comp[0] not in row:
                        continue
                    v = row[comp[0]]
                    if comp[0] in ('calibration_by_fate', 'reliability') and isinstance(v, dict) and v:
                        for fate in v:
                            if comp[0] == 'reliability' and isinstance(v[fate], list) and v[fate]:
                                for i in range(len(v[fate])):
                                    t.add([ds, m, run, f'{fate} {pos(i)}'], f'scores/{ds}.json',
                                          (m, 'rows', run, comp[0], fate, i), prefix=('bin',))
                            else:
                                t.add([ds, m, run, fate], f'scores/{ds}.json', (m, 'rows', run, comp[0], fate))
                    else:
                        t.add([ds, m, run], f'scores/{ds}.json', (m, 'rows', run, comp[0]))
    t = R.table('T4g', 'The runs outside the matrix\'s list (named beside, not read), the strata beside C7\'s, and the '
                       'runs at 49,116 cells', ['dataset', 'part', 'item'],
                common + [NOTE_TEXT['not_in_matrix'], NOTE_TEXT['at_49116']])
    for ds in order:
        if 'not_in_the_matrix' in scores[ds]:
            t.add([ds, 'not_in_the_matrix', ''], f'scores/{ds}.json', ('not_in_the_matrix',))
        for m in MINIMA:
            blk = scores[ds].get(m)
            for part in ('strata_as_written', 'beside_not_the_protocols_strata'):
                if isinstance(blk, dict) and part in blk:
                    explode(t, [ds], f'{m} {part}', f'scores/{ds}.json', (m, part), blk[part])
        c2 = scores[ds].get('claim2')
        if isinstance(c2, dict):
            for part in ('larger', 'larger_detail'):
                if part in c2:
                    explode(t, [ds], f'claim2 {part}', f'scores/{ds}.json', ('claim2', part), c2[part])

    # T5: stability; T5b: every perturbed record
    t = R.table('T5', 'Stability (sections 6.1 and 6.2): per source of instability, each entrant\'s scale-free change '
                      'over its draws and the median over the entrants', ['dataset', 'source', 'entrant'],
                common + [NOTE_TEXT['flat_stability']])
    for ds in order:
        st = scores[ds].get('stability')
        if not isinstance(st, dict) or not st:
            if 'stability' in scores[ds]:
                t.add([ds, 'stability', ''], f'scores/{ds}.json', ('stability',))
            continue
        for src in st:
            blk = st[src]
            if isinstance(blk, dict) and isinstance(blk.get('entrants'), dict):
                for e in ordered(blk['entrants'], ENTRANTS):
                    t.add([ds, src, e], f'scores/{ds}.json', ('stability', src, 'entrants', e))
                t.add([ds, src, 'all'], f'scores/{ds}.json', ('stability', src), exclude=(('entrants',),))
            else:
                t.add([ds, src, ''], f'scores/{ds}.json', ('stability', src))
    t = R.table('T5b', 'Every perturbed record (section 6): the run on all cells and the perturbed run, their verdicts, '
                       'and the change', ['dataset', 'record'], common, md=False)
    for ds in order:
        if scores[ds].get('perturbed') == []:
            t.add([ds, ''], f'scores/{ds}.json', ('perturbed',))
        for i, _ in enumerate(scores[ds].get('perturbed') or []):
            t.add([ds, pos(i)], f'scores/{ds}.json', ('perturbed', i))

    # T6: claim 1 per dataset; T7: claim 2 per dataset; T8: claim 3 per dataset
    t = R.table('T6', 'Claim 1 per dataset (section 9.1): L and its draws, the entrants\' ratios, the variance, and '
                      'beside it the 3-D UMAP, the UMAP seeds, the inputs\' graph overlap and the minimum of 5',
                ['dataset', 'part', 'entrant'], common + [NOTE_TEXT['not_in_matrix'], NOTE_TEXT['minimum5']], md=False)
    for ds in order:
        r = scores[ds]
        for part in ('claim1', 'claim1_umap3_beside'):
            c = r.get(part)
            if not isinstance(c, dict):
                continue
            for sub in c:
                v = c[sub]
                if sub in ('entrants', 'beside') and isinstance(v, dict):
                    for e in ordered(v, CLAIM1):
                        explode(t, [ds], f'{part}.{sub}', f'scores/{ds}.json', (part, sub, e), v[e], e)
                elif sub == 'inputs' and isinstance(v, dict):
                    for k in v:
                        if isinstance(v[k], dict) and v[k]:
                            for e in ordered(v[k], CLAIM1):
                                explode(t, [ds], f'{part}.inputs.{k}', f'scores/{ds}.json', (part, sub, k, e),
                                        v[k][e], e)
                        else:
                            explode(t, [ds], f'{part}.inputs.{k}', f'scores/{ds}.json', (part, sub, k), v[k])
                else:
                    explode(t, [ds], f'{part}.{sub}', f'scores/{ds}.json', (part, sub), v)
        b5 = r.get('beside_min5')
        if isinstance(b5, dict):
            c = b5.get('claim1')
            if isinstance(c, dict) and isinstance(c.get('entrants'), dict):
                for e in ordered(c['entrants'], CLAIM1):
                    explode(t, [ds], 'beside_min5.claim1.entrants', f'scores/{ds}.json',
                            ('beside_min5', 'claim1', 'entrants', e), c['entrants'][e], e)
                rest = {k: v for k, v in c.items() if k != 'entrants'}
                if rest:
                    explode(t, [ds], 'beside_min5.claim1', f'scores/{ds}.json', ('beside_min5', 'claim1'), rest)
            elif 'claim1' in b5:
                explode(t, [ds], 'beside_min5.claim1', f'scores/{ds}.json', ('beside_min5', 'claim1'), b5['claim1'])
            rest = {k: v for k, v in b5.items() if k not in ('claim1', 'claim3')}
            if rest:
                explode(t, [ds], 'beside_min5', f'scores/{ds}.json', ('beside_min5',), rest)

    t = R.table('T7', 'Claim 2 per dataset (section 9.2): the condition, D and E with their intervals, each entrant\'s '
                      'c_ref and spread, the flat entrants beside, the native arm, the values at 49,116 cells, and the '
                      'minimum of 5 beside', ['dataset', 'part', 'entrant'],
                common + [NOTE_TEXT['flat'], NOTE_TEXT['at_49116'], NOTE_TEXT['native'], NOTE_TEXT['minimum5']])
    for ds in order:
        for part in ('claim2', 'claim2_min5'):
            c = scores[ds].get(part)
            if isinstance(c, dict):
                per_entrant(t, [ds, part], f'scores/{ds}.json', (part,), c, set(CLAIM23) | set(ENTRANTS), CLAIM23,
                            exclude=(('larger_detail',),))

    t = R.table('T8', 'Claim 3 per dataset (section 9.3): each entrant\'s response index per condition, R_B, its '
                      'variance, the minimum of 5 beside, the mixing ratio (C1) and the cytokine experiment\'s slopes (C2)',
                ['dataset', 'part', 'entrant'], common + [NOTE_TEXT['not_in_matrix'], NOTE_TEXT['minimum5']], md=False)
    for ds in order:
        r = scores[ds]
        for part in ('claim3', 'claim3_variance'):
            c = r.get(part)
            if isinstance(c, dict):
                for e in ordered(c, CLAIM23):
                    explode(t, [ds], part, f'scores/{ds}.json', (part, e), c[e], e)
        b5 = r.get('beside_min5')
        if isinstance(b5, dict) and isinstance(b5.get('claim3'), dict):
            for e in ordered(b5['claim3'], CLAIM23):
                explode(t, [ds], 'beside_min5.claim3', f'scores/{ds}.json', ('beside_min5', 'claim3', e),
                        b5['claim3'][e], e)
        for part in ('mixing', 'cytokine'):
            c = r.get(part)
            if isinstance(c, dict):
                if isinstance(c.get('entrants'), dict):
                    for e in ordered(c['entrants'], CLAIM23):
                        split_rows(t, [ds], f'{part}.entrants', f'scores/{ds}.json', (part, 'entrants', e),
                                   c['entrants'][e], depth=3, item=e)
                rest = {k: v for k, v in c.items() if k != 'entrants'}
                if rest:
                    split_rows(t, [ds], part, f'scores/{ds}.json', (part,), rest)
            elif part in r:
                t.add([ds, part, ''], f'scores/{ds}.json', (part,))

    # T9 and T9b-T9d: the decision and the claims across datasets, in each form
    if forms:
        claim_tables(R, dsrc, decision, forms, common)

    # T10: the settings grid
    t = R.table('T10', 'The settings grid on the datasets that table it (each setting\'s row, each entrant\'s range '
                       'and its tuned setting)', ['dataset', 'part', 'entrant'], common + [NOTE_TEXT['grid']],
                md=False)
    for ds in order:
        g = scores[ds].get('grid')
        if not isinstance(g, dict):
            if 'grid' in scores[ds]:
                t.add([ds, 'grid', ''], f'scores/{ds}.json', ('grid',))
            continue
        for part in g:
            v = g[part]
            if isinstance(v, dict):
                for tool in ordered(v, ENTRANTS):
                    if part == 'rows' and isinstance(v[tool], list):
                        for i in range(len(v[tool])):
                            explode(t, [ds], f'rows {pos(i)}', f'scores/{ds}.json', ('grid', part, tool, i),
                                    v[tool][i], tool)
                    else:
                        explode(t, [ds], part, f'scores/{ds}.json', ('grid', part, tool), v[tool], tool)
            else:
                t.add([ds, part, ''], f'scores/{ds}.json', ('grid', part))

    # T11: the sampling check (piece 17)
    if sampling is not None:
        t = R.table('T11', 'The sampling check and the divergence of sister cells (section 5.2; piece 17)',
                    ['dataset', 'part'], [NOTE_TEXT['sampling']])
        for ds in ('B1', 'C3'):
            s = sampling.get(ds)
            if not isinstance(s, dict):
                continue
            t.add([ds, 'all'], 'sampling_check.json', (ds,), exclude=(('groups',),))
            for g in (s.get('groups') or {}):
                t.add([ds, g], 'sampling_check.json', (ds, 'groups', g))
        for part in ('not_qualifying', 'undecided'):
            for ds in dataset_order(sampling.get(part) or {}):
                t.add([ds, part], 'sampling_check.json', (part, ds))
        if 'note' in sampling:
            t.add(['', 'note'], 'sampling_check.json', ('note',))

    # T13: cost (each run's record whole, A8); T13b: each tool's requirements (the entrant table, its environment
    # and lock files); T13c: the snapshots' manifests; T14: the tools that did not enter (TOOLS_NOT_ENTERED.tsv)
    t = R.table('T13', 'Cost (section 10): each run\'s time and peak memory against its snapshot\'s cells, at L and '
                       'at 49,116 cells, its record copied whole', ['dataset', 'part', 'entrant', 'run'],
                [NOTE_TEXT['cost'], NOTE_TEXT['alone'], NOTE_TEXT['culture_set_aside']])
    for item in cost or ():
        for run, label in item['runs']:
            parts = ([('cells', item['manifest'], ('cells',))] if item.get('manifest') else []) + [('', label, ())]
            t.add_multi([item['dataset'], item['part'], SC.tool_of(run), run], parts)
    t = R.table('T13b', 'Each tool\'s requirements: its row of the committed entrant table, as text, its environment '
                        'and its lock files', ['entrant'], [NOTE_TEXT['requirements']])
    for tool, place in entrant_rows(R):
        i = t.add([tool], None, ())
        for col, (text, src, where) in place.items():
            t.text_cell(i, col, text, src, where)
        env, pin = TOOL_ENV[tool]
        t.quote(i, 'environment (its driver)', STAGEB_DRIVER if tool == 'lineageot' else RUN_DRIVER, env)
        t.quote(i, 'lock files', f'{PINS}/{pin}', f'{PINS}/{pin}', kind='path')
    t = R.table('T13c', 'The snapshots whose runs T13 prints: each one\'s manifest', ['dataset', 'part', 'item'],
                [NOTE_TEXT['cost']], md=False)
    for item in cost or ():
        if item.get('manifest'):
            explode(t, [item['dataset']], item['part'], item['manifest'], (), R.sources[item['manifest']])
    t = R.table('T14', 'The tools that did not enter, with the stage at which they stopped', ['tool'],
                [NOTE_TEXT['not_entered']])
    for i_row, row in enumerate(read_tsv_source(NOT_ENTERED_TSV)):
        i = t.add([row['tool']], None, ())
        for col in row:
            if col != 'tool':
                t.text_cell(i, col, row[col], NOT_ENTERED_TSV, ('tsv', i_row + 1, col))

    # T12: every other value
    alias = entrant_row_alias(scores)
    t = R.table('T12', 'Every other value of the files, by its file and its place', ['file', 'place'],
                [NOTE_TEXT['remainder']], md=False)
    for src, content in sources.items():
        for path, v in leaves(content):
            if is_printed(src, path, v, R.printed) or aliased(alias, src, path, R.printed):
                continue
            t.add([src, json.dumps(list(path))], src, path, v)
    R.tables.sort(key=table_rank)
    return R


def table_rank(t):
    """T1, T2, T2a, ..., T9d, T10, ..., T14: by number, then letter."""
    m = re.match(r'^T(\d+)([a-z]?)$', t.key)
    return (int(m.group(1)), m.group(2))


def read_tsv_source(path):
    """A committed text source's rows ({column: text}): its lines but '#' comments, the first of them the header."""
    with open(os.path.join(ROOT, path)) as fh:
        lines = [ln for ln in fh.read().split('\n') if ln and not ln.startswith('#')]
    head = lines[0].split('\t')
    return [dict(zip(head, ln.split('\t'))) for ln in lines[1:]]


def md_cells(line):
    """A Markdown table row's cells, as written between its bars."""
    return [c.strip() for c in line.strip().strip('|').split('|')]


def entrant_rows(R):
    """Each tool's row of the entrant table (ENTRANT_ROWS, ENTRANTS' order, LineageOT last): [(tool, {column: (text,
    file, ('md', line, cell))})], the columns the table's own header names; a tool without its row stops it."""
    with open(os.path.join(ROOT, ENTRANT_TABLE)) as fh:
        lines = fh.read().split('\n')
    found, head = {}, None
    for n, ln in enumerate(lines, 1):
        if any(ln.startswith(h) for h in ENTRANT_HEADS):
            head = md_cells(ln)
            continue
        if head is None or not ln.startswith('|'):
            if not ln.startswith('|'):
                head = None
            continue
        cells = md_cells(ln)
        if set(''.join(cells)) <= set('-: '):
            continue
        for tool, first in ENTRANT_ROWS.items():
            if cells[0] == first and tool not in found:
                found[tool] = {f'{head[c]} (entrant table)': (cells[c], ENTRANT_TABLE, ('md', n, c))
                               for c in range(len(cells)) if c < len(head)}
    missing = [t for t in ENTRANT_ROWS if t not in found]
    if missing:
        raise KeyError(f'{ENTRANT_TABLE}: no row for {missing}')
    R.texts.add(ENTRANT_TABLE)
    return [(t, found[t]) for t in ordered(found, ENTRANTS)]


def is_printed(src, path, v, printed):
    """A leaf printed as itself, or a list printed item by item."""
    if (src, path) in printed:
        return True
    return isinstance(v, list) and bool(v) and all((src, path + (i,)) in printed for i in range(len(v)))


def aliased(alias, src, path, printed):
    for n in range(len(path), 0, -1):
        tgt = alias.get((src, path[:n]))
        if tgt is not None:
            return (tgt[0], tgt[1] + path[n:]) in printed
    return False


def claim_tables(R, dsrc, decision, forms, common):
    """T9 (the decision), T9b-T9d (claims 1, 2 and 3 across datasets) in each form of the decision file."""
    t9 = R.table('T9', 'The decision: each claim\'s verdict, its reason and its labels, the datasets of each claim, and '
                       'the beside estimates of the datasets outside every verdict', ['form', 'part', 'item'],
                 common + [NOTE_TEXT['crest']])
    t1 = R.table('T9b', 'Claim 1 across datasets: each dataset\'s L and eligibility, the test over datasets, the '
                        'simulations\' condition, the native arm\'s label, and beside the summary, each source left '
                        'out and the 3-D UMAP', ['form', 'part', 'item'], common + [NOTE_TEXT['sources']])
    t2 = R.table('T9c', 'Claim 2 across datasets: each dataset\'s D and E and eligibility, the tests over datasets, the '
                        'simulations\' condition, the native arm\'s label, the comparison at 49,116 cells with the flat '
                        'line (point 3), and beside the summaries, each source left out, the readings, the flat '
                        'entrants and the minimum of 5', ['form', 'part', 'item'],
                 common + [NOTE_TEXT['sources'], NOTE_TEXT['flat'], NOTE_TEXT['at_49116'], NOTE_TEXT['minimum5']],
                 md=False)
    t9e = R.table('T9e', 'The estimates of each dataset outside every verdict (section 2.3, point 4; ruling R3), in each '
                         'form: its own L, D, E, R_B and R_P, its inclusion record and its mixing index, no summary '
                         'formed with it', ['form', 'part', 'item'], common, md=False)
    t9f = R.table('T9f', 'Claim 3\'s real-data estimates per entrant (claim3_real\'s entrants), in each form: R_B per '
                         'dataset, its mean and t interval, the mean |index|, the summary beside and each source left '
                         'out', ['form', 'part', 'item'], common + [NOTE_TEXT['sources']], md=False)
    t3 = R.table('T9d', 'Claim 3: the check at the hidden level, the verdict per family, the real-data estimates (R_B, '
                        'R_P, the mixing index) and beside them the simulations\' tables and the time tier',
                 ['form', 'part', 'item'], common + [NOTE_TEXT['sources']])
    if 'files_not_read' in decision:
        t9.add(['', 'files_not_read', ''], dsrc, ('files_not_read',))
    for label, root in forms:
        d = at(decision, root)
        for i, c in enumerate(('claim1', 'claim2', 'claim3')):          # one row per claim: verdict, reason, labels
            t9.add_cells([label, 'verdict', c], dsrc, [(col, root + (k, i)) for col, k in
                                                      (('verdict', 'verdicts'), ('reason', 'reasons'),
                                                       ('labels', 'labels')) if k in d])
        for k in d:                                                      # the rest of the decision: datasets, CREST
            if k not in ('verdicts', 'reasons', 'labels', 'claim1', 'claim2', 'claim3', 'beside', 'claim3_real'):
                explode(t9, [label], k, dsrc, root + (k,), d[k])
        bes = d.get('beside') or {}
        for k, t in (('outside_every_verdict', t9e), ('diffusion', t9)):      # A11: the estimates outside, in T9e
            if k in bes:
                explode(t, [label], f'beside.{k}', dsrc, root + ('beside', k), bes[k])
        for t, claim, besides in ((t1, 'claim1', ('claim1', 'claim1_umap3')),
                                  (t2, 'claim2', ('claim2_D', 'claim2_E', 'claim2_readings', 'minimum_5',
                                                  'claim2_flat', 'claim2_simulations')),
                                  (t3, 'claim3', ('claim3_simulations', 'claim3_time_tier'))):
            for k, v in (d.get(claim) or {}).items():
                explode(t, [label], k, dsrc, root + (claim, k), v)
            if claim == 'claim3' and 'claim3_real' in d:                  # A11: its per-entrant estimates in T9f
                cr = d['claim3_real']
                rest = {k: v for k, v in cr.items() if k != 'entrants'} if isinstance(cr, dict) else cr
                if rest != {}:
                    explode(t, [label], 'claim3_real', dsrc, root + ('claim3_real',), rest)
                if isinstance(cr, dict) and 'entrants' in cr:
                    explode(t9f, [label], 'claim3_real.entrants', dsrc, root + ('claim3_real', 'entrants'),
                            cr['entrants'])
            for k in besides:
                if k in bes:
                    explode(t, [label], f'beside.{k}', dsrc, root + ('beside', k), bes[k])


def split_rows(t, idv, part, src, path, obj, depth=2, item=''):
    """A block on rows by its parts (A9: explode's rows; depth kept for its callers)."""
    explode(t, idv, part, src, path, obj, item)


FIELD_KEY = re.compile(r'^[a-z][a-z0-9_]*$')
FAMILIES = ('wf', 'lineagesim', 'diffusion', 'hidden')
# the lower-case names of data: the entrants, the references, the simulations' families, the datasets' short names
# (the discovery data's two, stage C's dry run, and the confirmation data's)
DATA_NAMES = set(ENTRANTS) | set(REFERENCES) | set(FAMILIES) | {'lineageot', 'celltag', 'larry'} | set(SC.NAME_OF.values())


def data_key(k):
    """A key that names a piece of data (a draw, a seed, a condition, an end, a dataset, an entrant, a family, a pair
    of media, a fraction), not a field of a record: not a lower-case name, or one of DATA_NAMES."""
    k = str(k)
    return not FIELD_KEY.match(k) or k in DATA_NAMES


def is_leaf(v):
    return not isinstance(v, (dict, list)) or (isinstance(v, list) and not any(isinstance(x, (dict, list))
                                                                             for x in v)) or v in ({}, [])


def explode(t, idv, part, src, path, obj, item=''):
    """A block on rows of its own (A9): its own values at this level on one row (ids + part, item); each dict below
    it, and each item of a list of dicts or of lists, on rows of their own (part.key, part.key #n); a dict keyed by
    data whose values are values (a map: per draw, condition, end, dataset, ...) one row per key, its value in the
    column '(value)'. Every leaf printed once, at its own place; no value moves a row."""
    if not isinstance(obj, dict) or not obj:
        t.add(idv + [part, item], src, path, obj)
        return
    if all(data_key(k) for k in obj):
        if all(is_leaf(v) for v in obj.values()):           # a map of values keyed by data: one row per key
            for k, v in obj.items():
                t.add(idv + ([f'{part}.{k}', item] if item else [part, k]), src, tuple(path) + (k,), v)
            return
        if not item:                                        # records keyed by data: the key is the row's item
            for k, v in obj.items():
                explode(t, idv, part, src, tuple(path) + (k,), v, str(k))
            return
    own = [k for k, v in obj.items() if is_leaf(v)]
    kids = [k for k in obj if k not in own]
    t.add(idv + [part, item], src, path, obj, exclude=tuple((k,) for k in kids))
    for k in kids:
        v = obj[k]
        if isinstance(v, list):
            for i, x in enumerate(v):
                explode(t, idv, f'{part}.{k} {pos(i)}', src, tuple(path) + (k, i), x, item)
        else:
            explode(t, idv, f'{part}.{k}', src, tuple(path) + (k,), v, item)


def item_rows(t, idv, part, src, path, obj, order):
    """One block per entry of a dict (in `order`'s order), each on rows of its own; an empty dict one row, '(none)'."""
    if not isinstance(obj, dict) or not obj:
        t.add(idv + [part, ''], src, path, obj)
        return
    for k in order(obj):
        explode(t, idv, part, src, tuple(path) + (k,), obj[k], str(k))


def beside_rows(t, label, dsrc, path, v, part):
    """Section 7's summary beside a test, on rows of its own (explode): its own values, the random-effects summary,
    each dataset's effect, each source left out."""
    explode(t, [label], part, dsrc, path, v)


# --------------------------------------------------------------------------------------------------- output
def md_escape(s):
    return s.replace('|', '\\|')


def write_tables(R, out, sources_meta):
    """tables.md (every table but the long ones, which it names), one TSV per table, provenance.tsv.gz, manifest.json."""
    os.makedirs(out, exist_ok=True)
    md = ['# The report\'s tables', '',
          'Rendered by benchmark/confirm/tables.py from the files listed in manifest.json; every value is a value of '
          'those files, as written or by the fixed rounding (three significant digits; a p-value below 0.001 in '
          'two-digit scientific form). Each table is also a TSV beside this file; provenance.tsv.gz names each printed '
          'cell\'s file and place.', '']
    prov = ['table\trow\tcolumn\tfile\tplace']
    quoted = set()
    manifest = dict(sources=sources_meta, tables=[], rounding="'.3g'; a p-value below 0.001 '.1e'")
    for t in R.tables:
        head, body = t.grid()
        fn = f'{t.key}.tsv'
        with open(os.path.join(out, fn), 'w') as fh:
            fh.write('\t'.join(head) + '\n')
            for row in body:
                fh.write('\t'.join(row) + '\n')
        for i, (idv, cells) in enumerate(t.rows):
            for c, (_, src, path) in cells.items():
                prov.append(f'{t.key}\t{i + 1}\t{c}\t{src}\t{json.dumps(list(path))}')
                if path in (('quote',), ('path',)) or (path and path[0] in ('tsv', 'md')):
                    quoted.add(src)
        in_md = t.md and len(body) <= MD_MAX_ROWS            # A10: the long tables in their TSV only
        manifest['tables'].append(dict(key=t.key, title=t.title, file=fn, rows=len(body), columns=len(head),
                                       ids=t.ids, fixed_columns=[c for c in t.cols if c in t.fixed], notes=t.notes,
                                       in_markdown=in_md))
        md += [f'## {t.key}. {t.title}', '']
        md += [f'- {n}' for n in t.notes] + ([''] if t.notes else [])
        if not body:
            md += ['(no row: the files hold no entry of this table)', '']
        elif in_md:
            md += ['| ' + ' | '.join(md_escape(h) for h in head) + ' |', '|' + '---|' * len(head)]
            md += ['| ' + ' | '.join(md_escape(c) for c in row) + ' |' for row in body] + ['']
        else:
            md += [f'In {fn} ({len(body)} rows, {len(head)} columns).', '']
    with open(os.path.join(out, 'tables.md'), 'w') as fh:
        fh.write('\n'.join(md) + '\n')
    with open(os.path.join(out, 'provenance.tsv.gz'), 'wb') as raw, \
            gzip.GzipFile(fileobj=raw, mode='wb', mtime=0, filename='') as fh:     # the same bytes on every run
        fh.write(('\n'.join(prov) + '\n').encode())
    manifest['quoted'] = [dict(path=q, sha256=sha256(os.path.join(ROOT, q)) if os.path.isfile(os.path.join(ROOT, q))
                               else None) for q in sorted(quoted)]
    with open(os.path.join(out, 'manifest.json'), 'w') as fh:
        json.dump(manifest, fh, indent=1)


def sha256(path):
    h = hashlib.sha256()
    with open(path, 'rb') as fh:
        for b in iter(lambda: fh.read(1 << 20), b''):
            h.update(b)
    return h.hexdigest()


def read_scores(folder, datasets=None):
    """{dataset: its result} for each dataset named (the protocol's sixteen by default), in that order; a file named
    and missing stops the renderer."""
    out = {}
    for ds in (datasets or DATASET_ORDER):
        path = os.path.join(folder, f'{ds}.json')
        with open(path) as fh:
            out[ds] = json.load(fh)
    return out


def tool_rank(run):
    """The runs in ENTRANTS' order, then the others by name."""
    t = SC.tool_of(run)
    return (t not in ENTRANTS, ENTRANTS.index(t) if t in ENTRANTS else 0, run)


def read_cost(spec):
    """T13's runs: spec [dict(dataset=, part=, folder= the runs' folder, names= the runs, manifest= the snapshot's
    manifest)], each run's record where the scorer finds it (score._status_file). Returns (cost, files, paths): the
    items build() takes, {label: content} and {label: path}; a record that is not JSON stops the renderer."""
    cost, files, paths = [], {}, {}
    for item in spec:
        runs = []
        for run in sorted(item['names'], key=tool_rank):
            path = SC._status_file(item['folder'], run)
            label = os.path.relpath(path, ROOT)
            if label not in files:
                with open(path) as fh:
                    files[label] = json.load(fh)
                paths[label] = path
            runs.append((run, label))
        man = None
        if item.get('manifest'):
            man = os.path.relpath(item['manifest'], ROOT)
            if man not in files:
                with open(item['manifest']) as fh:
                    files[man] = json.load(fh)
                paths[man] = item['manifest']
        cost.append(dict(dataset=item['dataset'], part=item['part'], manifest=man, runs=runs))
    return cost, files, paths


def confirmation_cost(scores):
    """T13's runs on the confirmation data: each dataset's runs at the defaults at L, those the matrix names (H1:
    score.matrix_runs) and every other run the scores' rows hold there with a record of its own (rule 1's remedies,
    LineageOT, the floors); the runs at 49,116 cells the matrix names on C2, C3 and C5, and the culture's
    (CULTURE_SCALE: its folder's runs, score.run_folders leaving out the earlier attempts); with their snapshots'
    manifests. scores: {dataset: its result}, in the protocol's order."""
    spec = []
    for ds in scores:
        inputs = os.path.join(SC.PATHS['inputs'], f'{ds}_{SC.L}')
        man = SC.read_manifest(inputs)
        matrix = SC.matrix_runs(ds, man)
        dflt = os.path.normpath(SC.defaults_folder(ds, man['tier']))
        rows = ((scores[ds].get('min2') or {}).get('rows') or {}) if isinstance(scores[ds].get('min2'), dict) else {}
        names = set(matrix[dflt]) | {n for n in rows if os.path.isfile(SC._status_file(dflt, n))}
        spec.append(dict(dataset=ds, part=PART_L, folder=dflt, names=names,
                         manifest=os.path.join(inputs, 'manifest.json')))
    for ds in scores:
        if ds in SC.MATRIX_SCALE:
            man = SC.read_manifest(os.path.join(SC.PATHS['inputs'], f'{ds}_{SC.L}'))
            scale = os.path.normpath(os.path.join(SC.STAGED, 'scale', ds))
            spec.append(dict(dataset=ds, part=PART_LARGER, folder=scale, names=SC.matrix_runs(ds, man)[scale],
                             manifest=os.path.join(SC.PATHS['inputs'], f'{ds}_{SC.LARGER}', 'manifest.json')))
    spec.append(dict(dataset=CULTURE_SCALE['dataset'], part=PART_LARGER, folder=CULTURE_SCALE['folder'],
                     names=SC.run_folders(CULTURE_SCALE['folder']), manifest=CULTURE_SCALE['manifest']))
    return spec


def render(decision_path, scores_dir, sampling_path, out, datasets=None, cost_spec=None):
    """Render the files into the folder out; decision_path a decision.json or stage C's decision_dryrun.json (no
    'without_watermelon' form); scores_dir, sampling_path and cost_spec (read_cost's spec) may be None."""
    decision = None
    if decision_path is not None:
        with open(decision_path) as fh:
            decision = json.load(fh)
    dry = decision is not None and 'without_watermelon' not in decision
    scores = read_scores(scores_dir, datasets) if scores_dir else {}
    sampling = None
    if sampling_path is not None:
        with open(sampling_path) as fh:
            sampling = json.load(fh)
    cost, files, cost_paths = read_cost(cost_spec) if cost_spec else (None, {}, {})
    R = build(decision, scores, sampling, dry_run=dry, cost=cost, files=files)
    meta = []
    for label, path in ([('decision_dryrun.json' if dry else 'decision.json', decision_path)] if decision_path else []) \
            + [(f'scores/{ds}.json', os.path.join(scores_dir, f'{ds}.json')) for ds in scores] \
            + ([('sampling_check.json', sampling_path)] if sampling_path else []) \
            + sorted(cost_paths.items()):
        meta.append(dict(label=label, path=os.path.relpath(path, ROOT), bytes=os.path.getsize(path),
                         sha256=sha256(path)))
    write_tables(R, out, meta)
    return R


def dev_record_ready():
    """The development outputs (tables_dev.py's) committed unchanged and named in the committed ledger before the
    renderer's first run on the confirmation data (DEVIATIONS A2 (b))."""
    rel = os.path.relpath(DEV, ROOT)
    def git(*a):
        return subprocess.run(['git', '-C', ROOT, *a], capture_output=True, text=True)
    if not os.path.isdir(DEV) or git('ls-files', '--error-unmatch', os.path.join(rel, 'on_the_toys',
                                                                                 'manifest.json')).returncode:
        return f'{rel}: the development outputs are not committed'
    if git('status', '--porcelain', '--', rel).stdout.strip():
        return f'{rel}: the development outputs differ from the commit'
    ledger = git('show', 'HEAD:notes/benchmark/LEDGER.md').stdout
    last = git('log', '-1', '--format=%h', '--', rel).stdout.strip()
    if 'tables_dev' not in ledger or not last or last not in ledger:
        return (f'the committed ledger does not name the development outputs (tables_dev) at their commit '
                f'({last or "none"})')
    return None


def main():
    why = dev_record_ready()
    if why:
        sys.exit(f'not rendered: {why}')
    render(DECISION, SCORES, SAMPLING, OUT, cost_spec=confirmation_cost(read_scores(SCORES)))
    print(f'written: {os.path.relpath(OUT, ROOT)}')
    return 0


if __name__ == '__main__':
    sys.exit(main())
