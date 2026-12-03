"""The scorer of the confirmation data (notes/benchmark/PROTOCOL.md, sections 4, 5, 6.1, 6.3, 8.3 and 9; plan, section
36, stage D; the coordinating session's request of 2026-11-27, point 4). It scores the runs on the confirmation data
with the functions that scored the discovery data (benchmark/scores.py; benchmark/stageb/score_dryrun.py's share reader,
claim 2's block, calibration, Spearman and the neutrophil-or-monocyte task), and `check` shows, on the culture and
CellTag, that it gives stage B's and stage C's scores from their runs, before it reads any run of the confirmation data.

The truth (section 4), from the full files through benchmark/confirm/meta.py:
- the scored cells are the snapshot's (obs.csv's column scored: every one kept at L, at most m per clone where section
  2.7 caps them), and the rules of benchmark/confirm/snapshot.py are run again on the full file to check them: the
  clone key (cohort|label), the set-aside of section 2.6, the analysed clones at the primary minimum with every end
  state counting, the cap, the fates read off the drawn snapshot and each cell's fate. Any difference stops the scorer
  (TruthError);
- a scored cell's truth is the composition of its clone's later end-state cells in the full file over the fates at L
  (the manifest's ends). A later cell in an end state that is not a fate (the cytokine experiment's Eos and pDC2 at L)
  counts neither towards the composition nor towards the minimum (section 2.5). At the primary minimum every scored
  clone keeps at least 2 later cells over the fates (the loader stopped on any that did not; so does this); at 5 the
  scored cells are those whose clones have at least 5 there. Tier 1b: the clone-mates' end-state cells anywhere in the
  file (the snapshot's own rule); the scored cell is in a progenitor state, so it never counts towards its own truth;
- the strata of the noise correction (sections 5.2 and 14) are a later cell's time point and its sample in the column
  named in section 14 (meta.py's stratum and stratum_column);
- the stated sampling design (section 2.5): the in vivo experiment's reweighted truth beside the primary (cells
  annotated Neu or Mono weigh 10, Ery 2), with no noise correction;
- a medium of the cytokine experiment: the medium's own reading (meta.cytokine(medium)), with the dataset's set-aside;
- tier 2 has no clones and no truth: its scored cells are the start population's.

The runs (section 8.3): the runs at the defaults at L are the window's timed part (results/benchmark/staged/timed/<id>/),
the perturbed runs and the method's own seeds results/benchmark/staged/real/<id>/<tag>/ (the seeds in snapshot/), each
mapped to the truth by its input's obs.csv column full_cell. A run is read only where its record says 'finished', from
shares written after it started (score_dryrun.current_shares). A record of a run not made ('not run: <why>', 'not
started: <why>') is tabled with its verdict and never read. Nothing under results/benchmark/staged/real_superseded/
(the runs that rule 2 moved there under deviation 4) is read: the reader refuses that tree (ScorerError). Rule 1: the
entrant's run is its default, or the remedied run (CellRank's direct solver, Palantir's fallback; in the native arm and
under a method's own seed the same, by name) where the default did not finish or gave no estimate for any scored cell,
the record naming both. Rule 2: an entrant with no such run, or whose run gives no estimate for any scored cell, has no
score ('no estimate for any scored cell' is tabled as not finished).

The scores:
- accuracy at the defaults (sections 4 to 5.6), at both minima: coverage; skill (the noise-corrected Brier score within
  strata with the plug-in rule, a cell without an estimate filled with the abundance floor, per clone, 1 - method /
  floor), its 95% interval over 2,000 bootstrap draws of clones (seed 0; a draw whose floor score is not above 0 makes
  the interval undefined, section 5.3); skill over the covered cells; without the correction; size-weighted; with the
  pooled correction and with the culture's library residual (1.16) beside; the calibration slope per fate and pooled,
  the reliability curve, c_ref against the reference trained on clones, S2, the neutrophil-or-monocyte task where both
  ends are fates; claim 2's quantities over the earliest third (section 5.7, score_dryrun.c2_block). The floor is the
  snapshot's own end populations; the reference trained on clones is trained on the snapshot's principal components
  over the scored cells at the primary minimum (section 3.3), cross-fitted by clone in 5 folds (seed 0), and is scored
  as a row of its own. LineageOT is scored over the cells of the clones outside its development half (section 2.6),
  beside the reference over the same cells;
- the perturbed runs (sections 6.1 and 6.3), each against the same entrant's run on all cells in the same space (the
  default at L on the principal components; full@umap2 or full@umap3 on an embedding; the seed 0 run for a method's
  own seed): the share of the kept scored cells covered in both, the mean total-variation change over them, the spread
  of the run on all cells over its covered scored cells and the scale-free change; for a depletion (end cluster or
  branch), the response index of the depleted end's share, f the kept fraction of that end population (the perturbed
  manifest's end cells over the snapshot's), each clone counting once. A branch whose record says it coincides with the
  end cluster's draw is tabled so and counts once (section 6.3);
- claim 1's paired ratio per draw of 90% (2-D UMAP over the principal components; the 3-D UMAP beside), with each
  entrant's runs on all cells and their spreads, for benchmark/decide.py's claim1_dataset, and L's variance for the
  summary beside the test (section 7; claim1_variance): SE_c^2 from 2,000 draws of the scored cells' clones with the
  draws held fixed, plus s_d^2 / n (s_d^2 / n alone in tier 2); claim 3's response indices per condition and draw,
  R_B and s_d (section 6.3);
- the mixing ratio's raw index on its one dataset (the in vivo experiment; section 6.3, deviation 6; mixing_index),
  apart from the perturbed records and in no claim's verdict: per entrant of claims 2 and 3, fraction and draw, its
  run on the mixing input against its run at the defaults on the snapshot over the scored population's scored cells,
  the signed index on the fate with the largest clone-weighted reference change, the end populations' kept
  fractions from each input's manifest, the shares as returned (deviation 8), each fraction's value by section 6.1;
- the settings grid (notes/benchmark/SETTINGS_GRID.md; grid_rows, grid_tuned, grid_range, grid_block): on the grid's
  datasets every setting's scores at the primary minimum, rule 1 by each setting's own name, each entrant's range, and
  beside the primary arm its tuned setting's row, the tuned setting chosen once on the culture's development half at L
  (score.py grid, from the discovery data alone: the highest skill, ties to the first in the grid's order) and frozen;
- claim 2 on a dataset of tier 1 at the primary minimum (section 9.2; claim2): the reference condition from the
  reference's own row, each of the seven entrants' c_ref and spread ratio over the earliest third from the run rule 1
  gives it (none below one half's coverage there), decide.claim2_dataset's D, E and eligibility, their variances for
  the summary beside the test (decide.claim2_variance) from 2,000 draws of the earliest third's clones that every
  entrant shares, and the native arm's values beside; C7, tier 1 beside the verdict, is computed beside; the other
  minimum beside; the condition computed from the reference and the truth alone before any run is read (also in
  score.py truth); on the three datasets run at 49,116 cells, the entrants' values there (claim2_values_at), decide's
  'larger' input for the label 'not robust to the snapshot size'.

Usage
  env/matrix/bin/python -I -W ignore benchmark/confirm/score.py truth <id> [--medium <medium>]
      the truth of a confirmation dataset at L (no run read): the checks of the snapshot and the counts, at both minima,
      written to results/benchmark/confirm/scores/truth_<id>[_<medium>].json
  env/matrix/bin/python -I -W ignore benchmark/confirm/score.py check
      the scorer on the culture and CellTag, against stage B's and stage C's scores: results/benchmark/confirm/
      scorer_check.{json,md}
  env/matrix/bin/python -I -W ignore benchmark/confirm/score.py grid
      the culture's tuned settings from the discovery data alone (no run of the confirmation data read): results/
      benchmark/confirm/grid_tuned.json, with CellTag's grid beside
  env/matrix/bin/python -I -W ignore benchmark/confirm/score.py confirmation <id> --cleared
      the runs of one confirmation dataset scored: results/benchmark/confirm/scores/<id>.json. Refused without --cleared:
      no run of the confirmation data is read until the coordinating session has seen the tests and the check.
"""
import json
import os
import re
import sys
from urllib.parse import unquote

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'benchmark'))
sys.path.insert(0, os.path.join(ROOT, 'benchmark', 'stageb'))
sys.path.insert(0, HERE)
import decide as DEC  # noqa: E402
import meta as META  # noqa: E402
import score_dryrun as SD  # noqa: E402
import scores as S  # noqa: E402
import snapshot as SNAP  # noqa: E402
import truth as T  # noqa: E402

L = 12000
REPS = 2000
PRIMARY = T.PRIMARY_MIN_LATER                       # 2 (section 4); the sensitivity analysis at 5
SENSITIVITY = 5
RESIDUAL = SD.RESIDUAL                              # the culture's library residual (section 5.2), a sensitivity
STAGED = os.path.join(ROOT, 'results', 'benchmark', 'staged')
CONFIRM = os.path.join(ROOT, 'results', 'benchmark', 'confirm')
PATHS = dict(inputs=os.path.join(CONFIRM, 'inputs'), perturbed=os.path.join(CONFIRM, 'perturbed'),
             timed=os.path.join(STAGED, 'timed'), runs=os.path.join(STAGED, 'real'),
             superseded=os.path.join(STAGED, 'real_superseded'), out=os.path.join(CONFIRM, 'scores'))
NAME_OF = {v: k for k, v in META.RECORD.items()}    # C2 -> cytokine
DESIGN_WEIGHTS = {'invivo': {'Neu': 10.0, 'Mono': 10.0, 'Ery': 2.0}}   # section 2.5's stated sampling design
NEU_MONO = {'invivo': ('Neu', 'Mono'), 'cytokine': ('Neu', 'Mo'), 'ctm_lsk': ('Neutro', 'Mono')}   # section 5.5
REMEDY_SUFFIX = {'cellrank': '_remedy_direct', 'palantir': '_fallback'}  # rule 1 (and rule 3: Palantir's fallback)
ENTRANTS = ('cellrank', 'palantir', 'pba', 'fatecompass', 'statot', 'stemnet', 'slingshot', 'scrl', 'moscot', 'wot',
            'prescient')
NATIVE = ('cellrank', 'palantir', 'pba', 'fatecompass', 'statot', 'stemnet', 'scrl')
CLAIM1, CLAIM23 = DEC.CLAIM1, DEC.CLAIM23
HELD_OUT_SCORED = ('lineageot',)                    # given a development half of the clones (section 3.3)
DRAWS_90 = range(10)
DRAWS_UMAP3 = range(3)


class TruthError(RuntimeError):
    """The snapshot differs from the rules run again on the full file, or a scored clone falls below the minimum."""


class ScorerError(RuntimeError):
    """A run the scorer must not read (a folder under real_superseded), or confirmation runs read before clearance."""


class NotAResultYet(ScorerError):
    """A run whose record is not yet its result (result_yet): the scorer refuses it, naming the run, in every path."""


# --------------------------------------------------------------------------------------------------- inputs
def read_obs(folder):
    obs = pd.read_csv(os.path.join(folder, 'obs.csv'), keep_default_na=False)
    for c in ('is_start', 'is_root', 'scored', 'set_aside'):
        if c in obs:
            obs[c] = obs[c].astype(str).isin(['True', 'true'])
    for c in ('clone', 'end', 'cohort', 'state'):
        if c in obs:
            obs[c] = obs[c].astype(str)
    return obs


def root_cell(folder):
    """The full file's row of an input's root cell (obs.csv's is_root), or None: section 3.6 finds the root again on
    every perturbed input, so it can be another cell than the base's."""
    obs = read_obs(folder)
    if 'is_root' not in obs or not obs['is_root'].any():
        return None
    col = 'full_cell' if 'full_cell' in obs else 'cell'
    return int(obs.loc[obs['is_root'], col].iloc[0])


def read_manifest(folder):
    with open(os.path.join(folder, 'manifest.json')) as fh:
        return json.load(fh)


class Snapshot:
    """An input that runs read: obs.csv's full_cell maps its cells to the rows the truth is given in (an input
    without the column is itself the full data, as the discovery inputs are); its end populations give the abundance
    floor (section 3.3); its principal components and diffusion pseudotime serve the reference and the earliest
    third."""

    def __init__(self, folder):
        self.folder = folder
        obs = read_obs(folder)
        self.n = len(obs)
        # a simulated input keeps full_cell in a file of its own (its index, not shares: Snapshot's own reading)
        self.full_cell = (obs['full_cell'].to_numpy().astype(int) if 'full_cell' in obs else
                          np.load(os.path.join(self.folder, 'full_cell.npy')).astype(int)
                          if os.path.exists(os.path.join(folder, 'full_cell.npy')) else np.arange(self.n))
        if len(self.full_cell) != self.n:
            raise ScorerError(f'{folder}: {len(self.full_cell)} cells in full_cell, {self.n} in obs.csv')
        self.end = obs['end'].to_numpy().astype(str)

    def pos(self, rows, n_file=None):
        """The input's row of each file row in `rows` (-1 where the input does not keep it)."""
        top = max(int(self.full_cell.max()), int(np.max(rows)) if len(rows) else 0) + 1
        p = np.full(top if n_file is None else max(top, n_file), -1)
        p[self.full_cell] = np.arange(self.n)
        return p[np.asarray(rows, int)]

    def floor(self, ends):
        a = np.array([(self.end == e).sum() for e in ends], float)
        return a / a.sum()

    def array(self, name):
        return np.load(os.path.join(self.folder, name)).astype(float)


# ---------------------------------------------------------------------------------------------------- truth
_READING = {}


def reading(name, medium=None):
    """meta.py's reading of a dataset's full file (or of one medium of the cytokine experiment), read once."""
    key = (name, medium)
    if key not in _READING:
        _READING[key] = META.cytokine(medium) if medium is not None else META.READERS[name]()
    return _READING[key]


def clone_ids(key):
    """Integer ids of the clone keys in sorted order of the keys; -1 for a cell without a clone."""
    key = np.asarray(key, dtype=object).astype(str)
    out = np.full(len(key), -1)
    has = key != ''
    u, inv = np.unique(key[has], return_inverse=True)
    out[has] = inv
    return out, u


def snapshot_checks(m, obs, man, held):
    """The snapshot as the loader wrote it, against the rules of benchmark/confirm/snapshot.py run again on the full
    file. Returns the checks (all True) or raises TruthError naming those that fail."""
    full = obs['full_cell'].to_numpy().astype(int)
    key = SNAP.clone_key(m).astype(str)
    fates = list(man['ends'])
    end_all = m['end_of'](m['label']).astype(str)
    scored, _, _ = SNAP.scored_mask(m, PRIMARY, held=held)
    scored_c, cap = SNAP.cap_scored_per_clone(m, scored, int(man['limit']))
    keep = np.zeros(int(m['cells']), bool)
    keep[full] = True
    fates_again, _ = SNAP.fates(m, keep)
    try:                       # section 2.5: the named media's clones below the minimum over the fates, left unscored
        scored_u, unscored = SNAP.unscore_below_over_fates(m, scored_c, fates_again)
    except SNAP.BelowOverFates as e:
        raise TruthError(f"{man.get('dataset')}: {e} (the loader stops on this)") from None
    fate_of = np.where(np.isin(end_all, fates), end_all, '')
    checks = {
        'full_cell: distinct rows of the full file': bool(len(np.unique(full)) == len(full) and full.min() >= 0
                                                          and full.max() < int(m['cells'])),
        "cells: the manifest's": len(obs) == int(man['cells']),
        'clone: the key cohort|label of meta.py': bool(np.array_equal(obs['clone'].to_numpy().astype(str), key[full])),
        "set_aside: section 2.6's hash, decided once on the dataset": bool(np.array_equal(
            obs['set_aside'].to_numpy(), np.isin(key[full], sorted(held)))),
        'scored: every scored cell of the rules kept, and no other': bool(keep[scored_c].all() and np.array_equal(
            obs['scored'].to_numpy(), scored_u[full])),
        "unscored below the minimum over the fates: the named media's clones, as the manifest names them": (
            sorted(man.get('unscored_below_minimum_over_fates', {}).get('clones', [])) == sorted(unscored)),
        "cap per clone: the manifest's": cap == man.get('cap_per_clone'),
        'fates: the end states with at least 30 cells in the snapshot as drawn': fates_again == fates,
        "end: each cell's fate (blank in an end state that is not a fate)": bool(np.array_equal(
            obs['end'].to_numpy().astype(str), fate_of[full])),
        "end cells: the manifest's": {e: int((obs['end'] == e).sum()) for e in fates} == man['end_cells'],
    }
    bad = [k for k, v in checks.items() if not v]
    if bad:
        raise TruthError(f"{man.get('dataset')}: the snapshot differs from the rules run again on the full file: {bad}")
    return checks


# Watermelon (C7, beside tier 1): section 14 names its strata "sample", and its day-14 samples are the reporter gates,
# which are its end states, so every stratum of two or more cells is pure and its correction 0, and a one-cell stratum
# takes the plug-in's pooled term (the coordinating session's ruling of 2026-11-27: as written, no deviation). Printed
# beside, labelled as not the protocol's: the same scores with the replicate flask as the stratum.
REPLICATE_STRATA = {'watermelon': (r'rep(\d+)', 'the replicate flask (not the protocol\'s strata)')}


def truth(ds, minimum=PRIMARY, inputs=None, medium=None, strata=None):
    """The truth of a confirmation dataset of tier 1 (or beside it) or tier 1b at L (see the module's notes), in the
    layout of benchmark/truth.py's load: rows (the scored cells in the full file's numbering), counts (rows x fates),
    n, clone_of_row (integer clone ids), clone_key_of_row, strata_counts, strata, ends, scored_cells, scored_clones;
    with checks (the snapshot's), not_fates (the scored clones' later cells in an end state that is not a fate),
    weighted_counts (the stated sampling design, where there is one) and inputs (the snapshot's folder)."""
    name = NAME_OF.get(ds, ds)
    m = reading(name, medium)
    if m['tier'] == '2':
        raise TruthError(f'{ds} is in tier 2: no clones, so no truth')
    if m.get('stratum_column') is None:
        raise TruthError(f'{ds}: meta.py names no stratum (section 14)')
    if strata == 'replicate':                             # beside, not the protocol's (REPLICATE_STRATA)
        pat, label = REPLICATE_STRATA[name]
        m = dict(m, stratum=np.array([(re.search(pat, s).group(0) if re.search(pat, s) else s)
                                      for s in np.asarray(m['stratum']).astype(str)], dtype=object),
                 stratum_column=label)
    held = SNAP.dataset_set_aside(reading(name))          # the dataset's, decided once on the whole file
    if inputs is None:
        inputs = os.path.join(PATHS['inputs'], f'{ds}_{L}' if medium is None else
                              f"{ds}_{medium.replace(' ', '_')}_{L}")
    man, obs = read_manifest(inputs), read_obs(inputs)
    file_row = None
    if medium is not None:                                # full_cell is the file's row: into the medium's reading
        if man.get('medium') != medium:
            raise TruthError(f'{inputs}: not the snapshot of the medium {medium!r}')
        file_row = np.asarray(m['file_row'])
        fc = obs['full_cell'].to_numpy().astype(int)
        at = np.minimum(np.searchsorted(file_row, fc), len(file_row) - 1)
        if not np.array_equal(file_row[at], fc):
            raise TruthError(f"{inputs}: a cell that is not in the medium's reading")
        obs = obs.copy()
        obs['full_cell'] = at
    checks = snapshot_checks(m, obs, man, held)
    fates = list(man['ends'])
    key = SNAP.clone_key(m).astype(str)
    cid, keys = clone_ids(key)
    end_all = m['end_of'](m['label']).astype(str)
    _, late = SNAP.masks(m, fates)                        # later end-state cells over the fates (tier 1b: anywhere)
    _, late_any = SNAP.masks(m)                           # over every end state
    late, late_any = late & (cid >= 0), late_any & (cid >= 0)
    K = len(fates)
    E = np.zeros((len(keys), K))
    for j, e in enumerate(fates):
        np.add.at(E[:, j], cid[late & (end_all == e)], 1)
    full = obs['full_cell'].to_numpy().astype(int)
    cells = full[obs['scored'].to_numpy()]
    n_all = E[cid[cells]].sum(1)
    if (n_all < PRIMARY).any():
        raise TruthError(f'{ds}: {int((n_all < PRIMARY).sum())} scored cells whose clones have fewer than {PRIMARY} '
                         'later cells over the fates (section 2.5; the loader stops on this)')
    rows = cells[n_all >= minimum]
    c = cid[rows]
    counts = E[c]
    sk = np.char.add(np.char.add(np.asarray(m['day']).astype(str), '|'), np.asarray(m['stratum']).astype(str))
    strata = {}
    for s in np.unique(sk[late]):
        Es = np.zeros((len(keys), K))
        sel = late & (sk == s)
        for j, e in enumerate(fates):
            np.add.at(Es[:, j], cid[sel & (end_all == e)], 1)
        strata[str(s)] = Es[c]
    other = late_any & ~late                               # later cells in an end state that is not a fate
    per_clone = np.bincount(cid[other], minlength=len(keys))
    uc = np.unique(c)
    out = dict(dataset=ds, name=name, medium=medium, tier=m['tier'], ends=fates,
               rows=rows if file_row is None else file_row[rows], counts=counts,
               n=counts.sum(1), clone_of_row=c, clone_key_of_row=keys[c], strata_counts=strata,
               strata=('time point', m['stratum_column']), scored_cells=int(len(rows)), scored_clones=int(len(uc)),
               rule=dict(minimum=int(minimum), over='the fates at L', later=('the later time points' if m['later_days']
                                                                            else 'anywhere in the file (tier 1b)')),
               checks=checks, inputs=inputs,
               not_fates=dict(ends=list(man.get('not_fates', [])), clones=int((per_clone[uc] > 0).sum()),
                              cells=int(per_clone[uc].sum()),
                              by_end={e: int(np.bincount(cid[other & (end_all == e)], minlength=len(keys))[uc].sum())
                                      for e in man.get('not_fates', [])}))
    if name in DESIGN_WEIGHTS:
        w = np.array([DESIGN_WEIGHTS[name].get(e, 1.0) for e in fates])
        out['weighted_counts'] = counts * w[None, :]
        out['design_weights'] = {e: float(x) for e, x in zip(fates, w)}
    return out


def strata_purity(t):
    """For the strata of t's noise correction: the (row, stratum) pairs of two or more cells, how many of them hold a
    single fate (their correction term is then 0), and the scored rows with a one-cell stratum (which take the
    plug-in's pooled term)."""
    big = pure = 0
    one = np.zeros(len(t['rows']), bool)
    for s, C in t['strata_counts'].items():
        C = np.asarray(C, float)
        ns = C.sum(1)
        big += int((ns >= 2).sum())
        pure += int(((ns >= 2) & ((C > 0).sum(1) == 1)).sum())
        one |= ns == 1
    return dict(pairs_of_two_or_more_cells=big, of_them_pure=pure, rows_with_a_one_cell_stratum=int(one.sum()),
                rows=int(len(t['rows'])))


def tier2_rows(ds, inputs=None):
    """Tier 2 (no clones): the scored cells are the start population's (the snapshot's column scored), in the full
    file's numbering."""
    inputs = inputs or os.path.join(PATHS['inputs'], f'{ds}_{L}')
    obs = read_obs(inputs)
    return obs['full_cell'].to_numpy().astype(int)[obs['scored'].to_numpy()]


def development_half(short, clone_keys):
    """Section 2.6: the clones of the development half (not set aside; SHA-256 of '<short>|<cohort>|<label>|
    development', its first eight hexadecimal digits ending in an even digit)."""
    import hashlib
    out = set()
    for k in set(clone_keys):
        cohort, label = str(k).split('|', 1)
        h = hashlib.sha256(f'{short}|{cohort}|{label}|development'.encode('utf-8')).hexdigest()[:8]
        if int(h[-1], 16) % 2 == 0:
            out.add(k)
    return out


# ----------------------------------------------------------------------------------------------------- runs
def _guard(folder):
    p = os.path.realpath(folder)
    sup = os.path.realpath(PATHS['superseded'])
    if p == sup or p.startswith(sup + os.sep):
        raise ScorerError(f'{folder}: a run that rule 2 moved under deviation 4 is never read')


def split_seed(name):
    base, _, k = name.rpartition('_seed')
    return (base, f'_seed{k}') if base and k.isdigit() else (name, '')


# a setting of the grid (notes/benchmark/SETTINGS_GRID.md) at the end of a run's name, as benchmark/staged/
# remedy_real.py's SETTING reads it (benchmark/tests/test_grid_scores.py keeps the two the same)
SETTING = re.compile(r'^(.+)_((CR|PAL|SCRL|STOT|MOS|PBA|FC|WOT|PRE|SL|STEM)-A?[0-9]+)$')


def split_setting(name):
    """(a run's name less a setting of the grid at its end, the setting's suffix): 'cellrank_remedy_direct_CR-3' ->
    ('cellrank_remedy_direct', '_CR-3'); a name without one -> (name, '')."""
    m = SETTING.match(name)
    return (m.group(1), '_' + m.group(2)) if m else (name, '')


def remedy_of(name):
    """Rule 1's remedied run of a run's name ('cellrank' -> 'cellrank_remedy_direct', 'palantir_native_seed2' ->
    'palantir_native_fallback_seed2', a setting of the grid by its own name: 'palantir_PAL-3' ->
    'palantir_fallback_PAL-3'); None for an entrant without one."""
    base, seed = split_seed(name)
    base, setting = split_setting(base)
    native = base.endswith('_native')
    tool = base[:-len('_native')] if native else base
    if tool not in REMEDY_SUFFIX:
        return None
    return tool + ('_native' if native else '') + REMEDY_SUFFIX[tool] + setting + seed


def default_of(name):
    """The default run of a remedied run's name ('palantir_native_fallback_seed2' -> 'palantir_native_seed2',
    'cellrank_remedy_direct_CR-2' -> 'cellrank_CR-2'); None for a name that is no remedied run."""
    base, seed = split_seed(name)
    base, setting = split_setting(base)
    for tool, suffix in REMEDY_SUFFIX.items():
        if base.endswith(suffix) and base[:-len(suffix)] in (tool, tool + '_native'):
            return base[:-len(suffix)] + setting + seed
    return None


def read_shares(d, ends, n, frozen=False):
    """A finished run's shares over the ends (score_dryrun.read_shares), where a fate the tool did not estimate is
    missing, never an error (section 3.7): its column is NaN, so that every row is incomplete. A row finite and zero
    for every end is a cell without an estimate (deviation 7: score_dryrun.no_estimate_zero_rows, the one read-time
    rule of stage D's readers); every other row stays as returned, whatever its sum, and the stored file is not
    touched. frozen: the frozen code's reading, the rows as stored (no_estimate_zero_rows' flag, off by default; rules
    1 and 3 and the deviations table read so). Returns (P, the fates not estimated)."""
    P, missing = _read_shares_as_stored(d, ends, n)
    return SD.no_estimate_zero_rows(P, frozen), missing


def _read_shares_as_stored(d, ends, n):
    try:
        return SD.read_shares(d, ends, n), []
    except ValueError:
        pass
    if os.path.exists(os.path.join(d, 'shares.npz')):
        z = np.load(os.path.join(d, 'shares.npz'), allow_pickle=False)
        X = np.asarray(z['shares'], float)
        fates = [str(f) for f in z['fates']] if 'fates' in z.files else list(ends)
        cols = {f: X[:, j] for j, f in enumerate(fates)}
    else:
        frame = pd.read_csv(os.path.join(d, 'shares.csv'), keep_default_na=False)
        fates = [c for c in frame.columns if c != 'cell']
        cells = frame['cell'].to_numpy().astype(int)
        cols = {}
        for f in fates:
            v = pd.to_numeric(frame[f].replace({'NA': np.nan, 'nan': np.nan, '': np.nan}), errors='coerce')
            col = np.full(n, np.nan)
            col[cells] = v.to_numpy(float)
            cols[f] = col
    if not set(fates) <= set(ends) or any(len(c) != n for c in cols.values()):
        raise ValueError(f'{d}: fates {fates} for the ends {list(ends)} and {n} cells')
    P = np.column_stack([cols[e] if e in cols else np.full(n, np.nan) for e in ends])
    return P, [e for e in ends if e not in cols]


TOP_CAP_GIB = 32                                    # section 8.3: the last cap; a kill below it is repeated


def _status_file(runs, name):
    """A run's record: <runs>/<name>/run_status.json, or for a floor without a record of its own, the floors run's."""
    status = os.path.join(runs, name, 'run_status.json')
    if name.startswith('floor_') and not os.path.exists(status):    # the one run that wrote the three floors
        status = os.path.join(runs, 'floors', 'run_status.json')
    return status


def _alone_of(st):
    """A record's 'alone' as the wrapper writes it, 0 or 1, a number or a string; None for anything else (H5, the
    coordinating session, 2026-11-29: false, null or a missing field is unreadable, never 'made alone')."""
    a = st.get('alone')
    if isinstance(a, bool):
        return None
    if isinstance(a, (int, float)) and a in (0, 1):
        return int(a)
    if isinstance(a, str) and a.strip() in ('0', '1'):
        return int(a.strip())
    return None


def _cap_of(st):
    """A record's scheduling cap as the wrapper writes it (4, 8, 12 or 32 GiB, a number or a string), or None: by H5's
    rule, a kill at the memory limit without a readable cap is unreadable, never a kill at 32 GiB."""
    c = st.get('scheduling_cap_gib')
    if isinstance(c, bool):
        return None
    try:
        c = float(str(c).strip())
    except (TypeError, ValueError):
        return None
    return c if c in (4.0, 8.0, 12.0, 32.0) else None


def result_yet(runs, name):
    """(whether a run's record is its result for rules 1 and 2, why not), the one test of "a result yet" (the
    coordinating session's finding F1, 2026-11-29), shared by the grid and every scoring path (refuse_unless_result):
    - its record made: finished, failed, over its time limit, killed at the memory limit, or recorded as not run
      (benchmark/staged/real_plan.py's made); a record not started (no memory, or a run under the 32 GiB cap outside
      the window), a run still going (a folder without a readable record), or one killed below its cap is not;
    - not over its time limit while sharing the machine (its 'alone' 0, a number or a string): section 8.3, "repeated
      alone before it is called unfinished" (correction C11; real_plan.over_time_sharing);
    - not killed at a cap below 32 GiB (its scheduling_cap_gib below 32): section 8.3, "not a result either: it is
      repeated under the next cap". The drivers make such a run again under the next cap within the same run
      (benchmark/stageb/caps.sh), so no final record of theirs stays so;
    - an 'exceeded' record's 'alone' and a kill's cap as the wrapper writes them; anything else (false, null, a missing
      field) is unreadable and refused (H5): stage B's records without the fields are the scorer check's expectation,
      by name, not the scorer's default.
    No folder at all gives (False, 'no run')."""
    status = _status_file(runs, name)
    try:
        with open(status) as fh:
            st = json.load(fh)
    except (OSError, ValueError):
        return False, 'no run' if not os.path.isdir(os.path.join(runs, name)) else 'no readable run status'
    if not isinstance(st, dict):
        return False, 'no readable run status'
    v = st.get('verdict', '')
    if not (isinstance(v, str) and (v == 'finished' or v.startswith(
            ('failed (exit', 'exceeded', 'killed by the memory limit', 'not run')))):
        return False, f'not yet made ({v})'
    if v.startswith('exceeded'):
        a = _alone_of(st)
        if a is None:                               # H5: the wrapper writes 0 or 1; anything else is unreadable
            return False, f"{v}, its 'alone' field unreadable ({st.get('alone', '<missing>')!r}): refused (H5)"
        if a == 0:
            return False, f'{v}, while sharing the machine: repeated alone first (correction C11)'
    if v.startswith('killed by the memory limit'):
        cap = _cap_of(st)
        if cap is None:
            return False, f"{v}, its cap unreadable ({st.get('scheduling_cap_gib', '<missing>')!r}): refused (H5)"
        if cap < TOP_CAP_GIB:
            return False, f'{v} at the {cap:g} GiB cap: repeated under the next cap, not a result (section 8.3)'
    return True, None


def records_not_yet(staged=None):
    """The matrix's completeness test (the coordinating session, 2026-11-29): one pass of result_yet over every record
    the scorer will read on the confirmation data, its verdict, 'alone' and cap fields only (no shares, no score): the
    runs at the defaults (timed/<id>/), the perturbed runs, tier 2's runs on all cells, the media's and the mixing
    inputs' runs (real/<id>/<folder>/), the runs at 49,116 cells (scale/<id>/), the settings grid (grid/<id>/) and the
    simulated members' runs (runs/<member>/), each folder's runs as run_folders lists them. A run the matrix names
    without a folder is runs_not_made's (H1): the matrix is complete when both counts are 0. Returns dict(records,
    count, refused=[dict(run, why)])."""
    confirmation_guard('records_not_yet')
    staged = staged or STAGED
    folders = []
    for sub in ('timed', 'scale', 'grid'):
        folders += [os.path.join(staged, sub, ds) for ds in run_folders(os.path.join(staged, sub))]
    real = os.path.join(staged, 'real')
    for ds in run_folders(real):
        folders += [os.path.join(real, ds, x) for x in run_folders(os.path.join(real, ds))]
    folders += [os.path.join(staged, 'runs', m) for m in run_folders(os.path.join(staged, 'runs'))]
    n, refused = 0, []
    for f in folders:
        for name in run_folders(f):
            n += 1
            ok, why = result_yet(f, name)
            if not ok:
                refused.append(dict(run=os.path.relpath(os.path.join(f, name), staged), why=why))
    return dict(records=n, count=len(refused), refused=refused)


# The scorer check's expectation on the discovery data (benchmark/confirm/score_check.py sets it, by each run's path):
# stage B's records that the scorer refuses (finding F1, H5) and stage B read as no finished run; such a record is read
# as stage B read it, and each one met is recorded. Only paths under stage B's results are accepted; empty for the
# confirmation data, where every such record is refused.
EXPECTED_REFUSALS = {}
EXPECTED_MET = []


def expected_refusal(run, why):
    """Whether the scorer check expects this refusal (EXPECTED_REFUSALS, by the run's path, under stage B's results
    only): recorded in EXPECTED_MET where it does."""
    path = os.path.realpath(run)
    if path not in EXPECTED_REFUSALS:
        return False
    if not path.startswith(os.path.realpath(os.path.join(ROOT, 'results', 'benchmark', 'stageb')) + os.sep):
        raise ScorerError(f'{path}: an expected refusal outside stage B\'s discovery records')
    EXPECTED_MET.append(dict(run=path, why=why))
    return True


DRIVERS_ATTEMPT = r'^.+_run\d+_superseded$'          # the drivers' naming of an earlier attempt (H6), ATTEMPT's own


def confirmation_guard(where):
    """Guard 1 (the coordinating session, 2026-11-29): the scorer check (score_check.py) sets EXPECTED_REFUSALS and
    ATTEMPT for stage B's discovery records when it is imported; neither holds on the confirmation data. Each of the
    scorer's confirmation paths (confirmation, records_not_yet, the simulations' and the decision's entries) calls this
    first and stops in a process where they are set."""
    if EXPECTED_REFUSALS or ATTEMPT.pattern != DRIVERS_ATTEMPT:
        raise ScorerError(f'{where}: the scorer check\'s expectations for stage B are set in this process '
                          f'({len(EXPECTED_REFUSALS)} expected refusals; the attempts\' pattern {ATTEMPT.pattern!r}, '
                          f'not the drivers\' {DRIVERS_ATTEMPT!r}): no confirmation run is read here (guard 1)')


def matrix_listed(where, listed):
    """The list's guard, beside guard 1 (the coordinating session, 2026-11-30): every list of the runs the matrix names
    that confirmation() builds or hands on (the dataset's matrix; the runs at the defaults, through which the native
    arm is read; D's and D5's; the cytokine block's; the grid's; the runs at 49,116 cells) must be there. A list of
    None would read runs without H1 (absent() lets every run through without one): it stops the scorer here, with the
    place named. Returns the list."""
    if listed is None:
        raise ScorerError(f'{where}: no list of the runs the matrix names; confirmation() reads no run without one (H1)')
    return listed


def refuse_unless_result(runs, name):
    """Every scoring path's guard (finding F1): a run folder whose record is not yet its result stops the scorer with
    NotAResultYet (a ScorerError) naming the run; no folder at all is the caller's 'no run'."""
    if not os.path.isdir(os.path.join(runs, name)):
        return
    ok, why = result_yet(runs, name)
    if not ok and expected_refusal(os.path.join(runs, name), why):
        return
    if not ok:
        raise NotAResultYet(f'{os.path.join(runs, name)}: {why}; not a result yet, so the scorer does not read it '
                            f'(section 8.3; finding F1)')


def run_of(runs, name, ends, n, frozen=False):
    """(shares or None, verdict) of one run folder: shares only where its record says 'finished', from shares written
    after it started (score_dryrun.current_shares' rule; a finished record without its start time cannot date its
    shares and is refused); a record of a run not made gives None with its verdict; no folder, 'no run'. A fate the run
    did not estimate (section 3.7) is a NaN column, and the verdict says 'not estimated'. Neither the runs folder nor
    the run's own folder may lie, by its real path, under real_superseded. The shares under deviation 7 (read_shares),
    or, with frozen, as stored."""
    _guard(runs)
    d = os.path.join(runs, name)
    if not os.path.isdir(d):
        return None, 'no run'
    _guard(d)                                       # a link into the superseded tree is not read either
    refuse_unless_result(runs, name)                # a record not yet a result is never scored (finding F1)
    st = SD.read_status(_status_file(runs, name))
    if st['verdict'] != 'finished':
        return None, st['verdict']
    if not st.get('started'):
        raise ScorerError(f'{d}: a finished record without its start time: its shares cannot be dated')
    import datetime
    started = datetime.datetime.strptime(st['started'], '%Y-%m-%d %H:%M:%S').timestamp()
    for f in ('shares.npz', 'shares.csv'):
        path = os.path.join(d, f)
        if os.path.exists(path) and os.path.getmtime(path) < started:
            raise ValueError(f'{path} is older than the run that should have written it ({st["started"]})')
    if not any(os.path.exists(os.path.join(d, f)) for f in ('shares.npz', 'shares.csv')):
        return None, 'finished, no shares written'
    P, missing = read_shares(d, ends, n, frozen)
    return P, 'finished' + (f'; not estimated: {", ".join(missing)} (section 3.7)' if missing else '')


# Rule 1 (section 8.3; the coordinating session's reading of 2026-11-27): the remedied run stands for the entrant only
# where the default was stopped by the tool's own check with the message that names the remedy (CellRank: negative or
# non-summing probabilities, whose message names the direct solver), or, for Palantir (rule 3), where an end got no
# terminal cell: its run stopped with no terminal state at all, or it finished without an estimate for an end. A
# default killed at a memory cap, over the time limit, recorded as not run or not started, or failed with any other
# error did not finish (rule 2): no remedied run stands for it, and one made is tabled as made and not used.
REMEDY_MESSAGES = {'cellrank': (r'value\(s\) are negative', r'value\(s\) do not sum to 1'),
                   'palantir': (r'No cells provided for run_palantir terminal_states',)}
# The message is read in the run's final exception only (final_exception), never as a phrase anywhere in its log (a
# warning, a message the run went on from). Palantir's is matched whole: its check (normalize_cell_identifiers) words
# every refusal "No cells provided for <what>", and only the terminal states' names the end without a terminal cell.
# CellRank's is matched within its message, whose count of values varies.
WHOLE_MESSAGE = ('palantir',)
EXCEPTION = re.compile(r'[A-Za-z_][\w.]*(?:Error|Exception|Exit|Interrupt|Iteration|Warning)(?:: .*)?')


def final_exception(log):
    """The run's final exception as Python printed it ('Type: message', the message's first line), from the log's last
    traceback (with chained exceptions, the last raised); '' where the log holds no traceback (a run killed, or stopped
    without one)."""
    i = log.rfind('Traceback (most recent call last):')
    if i < 0:
        return ''
    for line in log[i:].splitlines()[1:]:
        if line and not line[0].isspace() and EXCEPTION.fullmatch(line):
            return line
    return ''


def tool_of(name):
    """The entrant of a run's name ('palantir_native_fallback_seed2' -> 'palantir', 'cellrank_remedy_direct_CR-2' ->
    'cellrank')."""
    base, _ = split_seed(name)
    base = split_setting(default_of(base) or base)[0]
    return base[:-len('_native')] if base.endswith('_native') else base


def remedy_stands(runs, name, P, verdict, ends):
    """(whether rule 1's remedied run stands for the default run `name` in `runs`, why); P and verdict are run_of's. A
    default whose record is not yet a result is refused (finding F1): it is neither rule 1's nor rule 2's."""
    refuse_unless_result(runs, name)
    tool = tool_of(name)
    if tool not in REMEDY_MESSAGES:
        return False, 'no remedy for this entrant'
    if str(verdict).startswith('failed (exit'):
        log = ''
        for f in ('run.log', 'stderr.txt'):
            path = os.path.join(runs, name, f)
            if os.path.exists(path):
                log += open(path, errors='replace').read()
        exc = final_exception(log)
        for rx in REMEDY_MESSAGES[tool]:
            hit = (re.fullmatch(r'[\w.]+: (?:' + rx + ')', exc) if tool in WHOLE_MESSAGE else
                   re.search(rx + r'[^\n]{0,120}', exc))
            if hit:
                return True, f'stopped by its own check ({hit.group(0)[:140]})'
        return False, f'{verdict}, not at the check that names the remedy (rule 2: did not finish)'
    if str(verdict).startswith('finished') and tool == 'palantir' and P is not None:
        missing = [e for j, e in enumerate(ends) if not np.isfinite(P[:, j]).any()]
        if missing:
            return True, f'finished without an estimate for {", ".join(missing)} (rule 3)'
    if str(verdict).startswith('finished'):
        return False, 'finished'
    return False, f'{verdict} (rule 2: did not finish; no remedy follows a cap, the time limit or a run not made)'


def shares_at(inputs, runs, name, rows, ends):
    """An entrant's shares at the truth's rows (file numbering) in one input (rule 1): the run under `name`, or its
    remedied run where it did not finish or gave no estimate for any of the rows the input keeps. Returns dict(P (rows
    x fates, NaN where the input does not keep the row or the run gives no estimate), kept, run, verdict, verdicts)
    with P None where neither run gives an estimate for a kept row."""
    if not os.path.exists(os.path.join(inputs, 'obs.csv')):      # an input not built: no run there
        return dict(P=None, kept=np.zeros(len(rows), bool), run=None, verdict='no input', verdicts={}, inputs=inputs,
                    runs=runs)
    snap = Snapshot(inputs)
    pos = snap.pos(rows)
    kept = pos >= 0
    out = dict(P=None, kept=kept, run=None, verdict=None, verdicts={}, inputs=inputs, runs=runs, remedy=None)

    def usable(P):
        return P is not None and kept.any() and bool(np.all(np.isfinite(P[pos[kept]]), 1).any())

    def take(P, nm, v):
        Q = np.full((len(rows), len(ends)), np.nan)
        Q[kept] = P[pos[kept]]
        out.update(P=Q, run=nm, verdict=v)
        return out
    P, v = run_of(runs, name, ends, snap.n)
    out['verdicts'][name] = v
    rem = remedy_of(name)
    # whether a remedy follows (rules 1 and 3) is asked of the default's rows as stored; whether a run gives an
    # estimate, of its rows under deviation 7 (the coordinating session, 2026-11-28): a default with a terminal state
    # for every end and zero rows on the scored cells gives no estimate for any scored cell, and no remedy follows it
    stands, why = (remedy_stands(runs, name, run_of(runs, name, ends, snap.n, frozen=True)[0], v, ends) if rem
                   else (False, 'no remedy for this entrant'))
    if usable(P) and not stands:
        return take(P, name, v)
    if P is not None and not usable(P):
        out['verdicts'][name] = f'{v}; no estimate for any scored cell'
    if rem:
        P2, v2 = run_of(runs, rem, ends, snap.n)
        out['verdicts'][rem] = v2
        out['remedy'] = dict(run=rem, stands=stands, why=why)
        if stands and v2 == 'no run' and expected_refusal(os.path.join(runs, rem), 'rule 1\'s remedy not made'):
            pass                                    # stage B's layout, the scorer check's expectation by name
        elif stands and v2 == 'no run':             # H2 (the coordinating session, 2026-11-29): until the remedied
            e = NotAResultYet(f'{os.path.join(runs, rem)}: rule 1\'s remedy stands ({why}) and its run is not made '
                              f'(no run): not a result yet (finding F1)')      # run exists there is no result yet
            e.remedy = out['remedy']
            raise e
        if stands and usable(P2):
            return take(P2, rem, v2)
        if P2 is not None and not stands:
            out['verdicts'][rem] = f'{v2}; made and not used (rule 1 does not apply: {why})'
        elif P2 is not None:
            out['verdicts'][rem] = f'{v2}; no estimate for any scored cell'
    out['verdict'] = '; '.join(f'{k}: {x}' for k, x in out['verdicts'].items())
    return out


# ------------------------------------------------------------------------------------------------- accuracy
def reference(t_primary, snap, rows):
    """The reference trained on clones (section 3.3) at the given rows: trained on the scored cells of t_primary (the
    primary minimum) on the snapshot's principal components, cross-fitted by clone in 5 folds (seed 0)."""
    r = snap.pos(t_primary['rows'])
    assert (r >= 0).all(), 'every scored cell is in the snapshot'
    X = snap.array('pca50.npy')[r]
    y = t_primary['counts'] / t_primary['counts'].sum(1, keepdims=True)
    m = T.clone_reference(X, y, t_primary['clone_of_row'])
    at = {int(c): i for i, c in enumerate(t_primary['rows'])}
    missing = [int(x) for x in rows if int(x) not in at]
    assert not missing, f'{len(missing)} rows are not scored at the primary minimum'
    return m[[at[int(x)] for x in rows]]


class Accuracy:
    """Section 5's scores of runs at the defaults on one snapshot, over the truth t's rows. mhat: the reference at
    t's rows (reference()); neu_mono: the names of the neutrophil and monocyte fates, where both are fates."""

    def __init__(self, t, snap, mhat, neu_mono=None):
        self.t, self.snap, self.mhat = t, snap, np.asarray(mhat, float)
        self.r = snap.pos(t['rows'])
        assert (self.r >= 0).all(), 'every scored cell is kept in the snapshot'
        self.ends = list(t['ends'])
        self.counts = np.asarray(t['counts'], float)
        self.y = self.counts / self.counts.sum(1, keepdims=True)
        self.clone = np.asarray(t['clone_of_row'])
        self.floor_row = snap.floor(self.ends)
        self.plug = S.correction_strata_plugin(t['strata_counts'])
        self.raw_f = ((self.floor_row[None, :] - self.y) ** 2).sum(1)
        self.pooled = S.correction_pooled(self.y, self.counts.sum(1))
        self.sf = self.raw_f - self.plug
        self.sf_pool = self.raw_f - self.pooled
        self.sf_res = self.raw_f - RESIDUAL * self.plug
        dpt = snap.array('dpt.npy')[self.r]
        self.early = dpt <= np.quantile(dpt, 1 / 3)
        self.dpt_cut = float(np.quantile(dpt, 1 / 3))
        self.ucl = np.unique(self.clone)
        self.boot = np.random.default_rng(0).integers(0, len(self.ucl), (REPS, len(self.ucl)))
        self.neu_mono = neu_mono

    def header(self):
        t = self.t
        return dict(scored_cells=int(len(t['rows'])), scored_clones=int(len(self.ucl)), ends=self.ends,
                    floor_abundance=self.floor_row.tolist(),
                    floor_score_mean=float(S.by_clone(self.sf, self.clone)[1].mean()),
                    rows_with_a_single_cell_stratum=int(np.isnan(S.correction_strata(t['strata_counts'])).sum()),
                    plugin_overcorrection=SD.plugin_block(t['strata_counts'], self.clone, self.sf),
                    early_third=dict(cells=int(self.early.sum()), clones=int(len(np.unique(self.clone[self.early]))),
                                     dpt_cut=self.dpt_cut),
                    strata=list(t['strata']))

    def _skill(self, sm, sf, cl):
        _, mm = S.by_clone(sm, cl)
        _, mf = S.by_clone(sf, cl)
        return float(1.0 - mm.mean() / mf.mean()) if mf.mean() > 0 else float('nan')

    def score(self, P, sel=None):
        """The scores of shares P (rows: the truth's rows; NaN where no estimate) over all rows, or over the subset
        sel (indices into the rows) with its own bootstrap over that subset's clones. None where P gives no estimate
        for any of the rows used (rule 2: no score)."""
        full = sel is None
        sel = np.arange(len(self.y)) if full else np.asarray(sel)
        P = np.asarray(P, float)[sel]
        yy, cl, pl, sfs, mh, ea = (self.y[sel], self.clone[sel], self.plug[sel], self.sf[sel], self.mhat[sel],
                                   self.early[sel])
        cov = np.all(np.isfinite(P), 1)
        if not cov.any():
            return None
        Pf, _ = T.fill_missing(P, self.floor_row)
        raw = ((Pf - yy) ** 2).sum(1)
        sm = raw - pl
        uc = np.unique(cl)
        bidx = self.boot if full else np.random.default_rng(0).integers(0, len(uc), (REPS, len(uc)))
        out = dict(coverage=float(cov.mean()), cells=int(len(sel)), clones=int(len(uc)))
        out['skill'] = self._skill(sm, sfs, cl)
        _, mm = S.by_clone(sm, cl)
        _, mf = S.by_clone(sfs, cl)
        num, den = mm[bidx].mean(1), mf[bidx].mean(1)
        b = np.where(den > 0, 1 - num / np.where(den > 0, den, 1.0), np.nan)    # section 5.3: undefined draws void
        out['skill_ci95'] = list(S.percentile_interval(b, 0.95, 'void'))
        out['skill_uncorrected'] = self._skill(raw, self.raw_f[sel], cl)
        nc = S.by_clone(self.t['n'][sel].astype(float), cl)[1]
        out['skill_size_weighted'] = float(1 - (nc * mm).sum() / (nc * mf).sum())
        out['skill_pooled_correction'] = self._skill(raw - self.pooled[sel], self.sf_pool[sel], cl)
        out['skill_correction_x_residual'] = self._skill(raw - RESIDUAL * pl, self.sf_res[sel], cl)
        keep = np.isin(cl, np.unique(cl[cov])) & cov
        out['skill_covered'] = self._skill(sm[keep], sfs[keep], cl[keep])
        wc = S.clone_weights(cl[cov])
        out['calibration_slope'] = float(S.calibration_slope(P[cov], yy[cov], wc))
        out['calibration_by_fate'] = SD.calibration_by_fate(P[cov], yy[cov], self.ends, wc)
        if full:
            out['reliability'] = {e: c for e, c in zip(self.ends, S.reliability(P[cov], yy[cov], bins=10, w=wc))}
        out['c_ref'] = float(S.c_ref(P[cov], yy[cov], mh[cov], wc))
        out['S2'] = SD.spearman_macro(P[cov], yy[cov])
        out['coverage_early_third'] = float(cov[ea].mean()) if ea.any() else None
        out['c2_early_third'] = c2_block_text(P, yy, mh, cl, ea)      # the draws of D and E (finding F4)
        out['neutrophil_or_monocyte'] = None                # section 5.5: where both are fates
        if self.neu_mono:
            jn, jm = self.ends.index(self.neu_mono[0]), self.ends.index(self.neu_mono[1])
            named = list(self.ends)
            named[jn], named[jm] = 'Neutrophil', 'Monocyte'
            out['neutrophil_or_monocyte'] = SD.neu_mono_block(P, self.counts[sel], named, ea, clone=cl)
        if 'weighted_counts' in self.t:                    # section 2.5: the reweighted truth, uncorrected
            W = np.asarray(self.t['weighted_counts'], float)[sel]
            yw = W / W.sum(1, keepdims=True)
            out['skill_reweighted_truth_uncorrected'] = self._skill(((Pf - yw) ** 2).sum(1),
                                                                    ((self.floor_row[None, :] - yw) ** 2).sum(1), cl)
        out['_per_clone_score'] = mm
        return out


# section 3.7: the entrants whose shares are the tool's output as returned (CellRank's absorption probabilities,
# Palantir's branch probabilities, STEMNET's posterior probabilities, PBA's fate probabilities, which it computes to sum
# to one), not divided by their sum by the runner: beside their rows, the stored rows deviation 7 reads as no estimate
# and the range of the other rows' sums (the coordinating session's request (g), 2026-11-28)
AS_RETURNED = ('cellrank', 'palantir', 'pba', 'stemnet')
# The note beside an as-returned row whose run took a near-singular solve, one rule for every run (the coordinating
# session, 2026-11-28): its log holds Palantir's own message on falling back to the dense inverse (palantir/core.py)
# and its shares as stored hold a row summing above 1.05 or a value above 1.05. The runs that took the dense inverse
# with no such value carry no note (REPORT_NOTES lists them)
DENSE_FALLBACK = 'Sparse solver failed. Falling back to dense inverse.'
NEAR_SINGULAR_ABOVE = 1.05


def near_singular_note(runs, name, ends, n):
    """The note beside the run `name` in `runs` (cells n), with its own counts, or None (the rule above)."""
    d = os.path.join(runs, name)
    log = ''
    for f in ('run.log', 'stderr.txt'):
        if os.path.exists(os.path.join(d, f)):
            log += open(os.path.join(d, f), errors='replace').read()
    if DENSE_FALLBACK not in log:
        return None
    P, _ = _read_shares_as_stored(d, ends, n)
    if P is None:
        return None
    fin = np.all(np.isfinite(P), 1)
    sums, vals = P[fin].sum(1), P[np.isfinite(P)]
    rows, values = int((sums > NEAR_SINGULAR_ABOVE).sum()), int((vals > NEAR_SINGULAR_ABOVE).sum())
    if not rows and not values:
        return None
    return (f"Palantir's solve here is near-singular: its sparse LU failed and it fell back to the dense inverse (its "
            f"log), and its values are not stable to the thread count (B6's native fallback, reproduced at 8 and at 4 "
            f"threads: REPORT_NOTES). This run, of {len(P)} cells: {rows} rows summing above {NEAR_SINGULAR_ABOVE}"
            + (f" (the largest {float(sums.max()):.4g})" if rows else '') + f", {values} values above "
            f"{NEAR_SINGULAR_ABOVE}" + (f" (the largest {float(vals.max()):.4g})" if values else '') +
            ". Kept as returned at the protocol's threads.")


def stored_rows_note(runs, name, ends, n, r):
    """Among the scored cells (positions r), the run's rows as stored that are finite and zero for every end (deviation
    7: cells without an estimate, which the share covered already counts) and the range of the sums of its other rows
    finite for every end."""
    P, _ = _read_shares_as_stored(os.path.join(runs, name), ends, n)
    X = P[r]
    fin = np.all(np.isfinite(X), 1)
    zero = fin & np.all(X == 0, 1)
    s = X[fin & ~zero].sum(1)
    return dict(stored_zero_rows_scored=int(zero.sum()),
                stored_other_rows_sum_range=[float(s.min()), float(s.max())] if len(s) else None)


def rows_with_verdict(acc, runs, inputs, names, extra=None):
    """Each named run at the defaults scored as its own row (as score_limit.py tables them), with its verdict; beside
    the row of an entrant whose shares are as returned (AS_RETURNED), stored_rows_note."""
    res = {}
    for nm in names:
        P, v = run_of(runs, nm, acc.ends, acc.snap.n)
        if P is None:
            res[nm] = dict(verdict=v)
            continue
        note = stored_rows_note(runs, nm, acc.ends, acc.snap.n, acc.r) if tool_of(nm) in AS_RETURNED else {}
        Q = P[acc.r]
        if extra and nm in extra:
            r = acc.score(Q, extra[nm])
        else:
            r = acc.score(Q)
        if r is None:
            res[nm] = dict(verdict=f'{v}; no estimate for any scored cell', **note)
            continue
        r.pop('_per_clone_score', None)
        res[nm] = dict(verdict=v, **r, **note)
    return res


def entrant_choice(res, choice):
    """The entrant's row in a table of rows, the run being the one rule 1 gives on the snapshot (shares_at's choice:
    its default, or its remedied run where the remedy stands); run None (rule 2) where neither gives an estimate, with
    every run's verdict. A remedied run made where rule 1 does not apply is tabled as made and not used."""
    run = choice['run']
    rec = dict(run=run, verdicts=choice['verdicts'], remedy=choice.get('remedy'))
    if run is None:
        return dict(rec, verdict=choice['verdict'])
    if run in res and 'skill' in res[run]:
        rec['row'] = res[run]
    return rec


# -------------------------------------------------------------------------------------------- perturbations
def parse_tag(tag):
    """A perturbed input's folder name: (kind, end, fraction, seed, space, umap seed). The confirmation data's
    (benchmark/confirm/perturb.py, tag: '<kind>_<parts>@<space>[_<umap seed>]', an end's name URL-quoted) and the
    discovery data's (benchmark/stageb/data/prepare.py: an optional 'limit_<L>_<seed>+' first, no '@' on the principal
    components). Kinds: full, keep, deplete, branch, root, pseudotime_palantir. The mixing ratio's inputs (mix_...)
    are not read here: they are scored apart (mixing_index)."""
    body, _, where = tag.partition('@')
    space, _, useed = (where or 'pca').partition('_')
    if space not in ('pca', 'umap2', 'umap3'):
        raise ValueError(f'{tag}: unknown space')
    if body.startswith('limit_') and '+' in body:
        body = body.split('+', 1)[1]
    elif body.startswith('limit_'):
        body = 'full'
    if body == 'pseudotime_palantir':
        return dict(kind='pseudotime_palantir', end=None, fraction=None, seed=None, space=space,
                    umap_seed=int(useed) if useed else 0)
    parts = body.split('_')
    kind = parts[0]
    rec = dict(kind=kind, end=None, fraction=None, seed=None, space=space, umap_seed=int(useed) if useed else 0)
    if kind == 'full' and len(parts) == 1:
        return rec
    if kind == 'root' and len(parts) == 2:
        return dict(rec, seed=int(parts[1]))
    if kind == 'keep' and len(parts) == 3:
        return dict(rec, fraction=float(parts[1]), seed=int(parts[2]))
    if kind in ('deplete', 'branch') and len(parts) >= 4:
        return dict(rec, end=unquote('_'.join(parts[1:-2])), fraction=float(parts[-2]), seed=int(parts[-1]))
    raise ValueError(f'{tag}: not a perturbation the scorer reads')


def compare(A, B, rows_clone=None, kind=None, end=None, f=None, ends=None):
    """One perturbed run B against the run on all cells A (shares_at's dicts, at the same truth rows): the coverage,
    the change and its scale-free companion (section 6.1) and, for a depletion, the response index (section 6.3)."""
    rec = dict(run_all=A['run'], verdict_all=A['verdict'], run_perturbed=B['run'], verdict_perturbed=B['verdict'],
               scored_cells_kept=int(B['kept'].sum()))
    if A['P'] is None or B['P'] is None:
        rec['note'] = 'no finished run with an estimate on one of the two sides'
        return rec
    a, b, kept = A['P'], B['P'], B['kept']
    ca = np.all(np.isfinite(a), 1)
    both = kept & ca & np.all(np.isfinite(b), 1)
    rec['covered_in_both'] = float(both[kept].mean()) if kept.any() else 0.0
    spread = S.spread(a[ca]) if ca.any() else float('nan')
    change = float(S.tv(a[both], b[both]).mean()) if both.any() else None
    rec.update(mean_tv_change=change, spread_all=spread,
               scale_free_change=change / spread if change is not None and spread > 1e-6 else None)
    if kind in ('deplete', 'branch'):
        j = ends.index(end)
        # deviation 8: a cell whose share of the end before lies outside [-1e-6, 1 + 1e-6] has no abundance reference;
        # it is left out of the index as a cell not covered (section 5.4: the response index over the cells covered in
        # both runs, its share covered with the 50% rule), and counted beside. The one place an index's reference is
        # computed in stage D's code
        _, use, ref = depletion_cells(A, B, j, f)
        rec['kept_fraction_of_end'] = f
        rec['cells_without_a_reference'] = int((both & ~use).sum())
        rec['response_index_covered'] = float(use[kept].mean()) if kept.any() else 0.0
        rec['response_index'] = (S.response_index(a[use, j], b[use, j], ref,
                                                  clone=None if rows_clone is None else rows_clone[use])
                                 if use.any() else None)
        rec['mean_share_before'] = float(a[use, j].mean()) if use.any() else None
        rec['mean_share_after'] = float(b[use, j].mean()) if use.any() else None
        rec['mean_share_abundance_reference'] = float(ref.mean()) if use.any() else None
    return rec


def depletion_cells(A, B, j, f):
    """The one place in stage D's code where an index's reference is computed (deviation 8), for compare and for claim
    3's bootstrap: over the scored cells kept and covered in both runs (both), those whose share of the depleted end j
    before has an abundance reference (use: within [-1e-6, 1 + 1e-6], scores.has_abundance_reference), and their
    reference, f p / (1 - (1 - f) p) (ref, at the use cells). A, B: shares_at's dicts of the run on all cells and the
    perturbed run; f the end's kept fraction."""
    a, b = A['P'], B['P']
    both = B['kept'] & np.all(np.isfinite(a), 1) & np.all(np.isfinite(b), 1)
    use = both.copy()
    use[both] = S.has_abundance_reference(a[both, j])
    ref = S.abundance_reference(a[use, j], f)
    return both, use, ref


ATTEMPT = re.compile(r'^.+_run\d+_superseded$')     # an earlier attempt the drivers keep beside its run
SET_ASIDE = re.compile(r'^.+_superseded_c\d+$')      # a run set aside by a numbered correction (C10's on B6)


def not_a_run(name):
    """A folder among the runs that is no run: hidden (a tool's state), an earlier attempt or a set-aside run by the
    drivers' exact naming (H6), or stage B's folder of perturbed runs."""
    return name.startswith('.') or name in NOT_RUN_FOLDERS or bool(ATTEMPT.match(name)) or bool(SET_ASIDE.match(name))


def run_folders(folder):
    """The run folders in `folder`, sorted: its subfolders but the hidden ones (a tool's state folder such as .omc) and
    an earlier attempt kept beside its run (<tool>_run<k>_superseded, as tools_in leaves them out, or a run set aside by
    a correction, <tool>_superseded_c10): none is a run, and with finding F1 a folder without a result would be refused
    as a run not yet made."""
    if not os.path.isdir(folder):
        return []
    return [x for x in sorted(os.listdir(folder)) if not not_a_run(x) and os.path.isdir(os.path.join(folder, x))]


NOT_RUN_FOLDERS = ('perturbed',)   # stage B's layout: its perturbed runs inside the run folder (score_dryrun skips it)


def tools_in(folder):
    """The entrants with a run folder in `folder` (a remedied run alone names its entrant)."""
    if not os.path.isdir(folder):
        return []
    names = {d for d in os.listdir(folder) if os.path.isdir(os.path.join(folder, d)) and not not_a_run(d)
             and d != 'floors'}
    return sorted({default_of(d) or d for d in names})


# ---------------------------------------------------------------------------------- the runs the matrix names (H1)
# The coordinating session's ruling H1 (2026-11-29): the scorer knows which runs the matrix names for the dataset, arm,
# entrant and tag it is asked for. Its own list, kept equal to the drivers' plan by benchmark/tests/test_matrix_names.py
# as GRID_IDS is (the drivers' modules are not imported here): benchmark/staged/real_plan.py's tier1, tier2 and media,
# benchmark/staged/window_timed.py's runs at the defaults (the matched arm and the native arm), and the mixing unit's
# 84 runs (deviation 6; results/benchmark/staged/mixing_runs_defaults.txt). A run the matrix names with no folder is not
# made (NotAResultYet); a run it does not name is 'not in the matrix', never 'did not finish'. Rule 2 leaves no folder
# absent (a run it leaves out is recorded as not run), and rule 1's remedied runs are not in the list (rule 1 names one
# where it stands: H2). The discovery data have no list here: stage B's expectation is the scorer check's.
NOT_IN_MATRIX = 'not in the matrix'
MATRIX_TIER1 = ('C2', 'C3', 'C5', 'C1', 'C8', 'C4', 'C7')     # real_plan.TIER1 (C7 beside)
MATRIX_TIER1B = ('B1', 'B2', 'B6', 'B9', 'B11')               # window_timed.TIER1B
MATRIX_TIER2 = ('T1', 'T2', 'T4', 'T5')                       # real_plan.TIER2
SNAPSHOT_ENTRANTS = ('cellrank', 'palantir', 'pba', 'fatecompass', 'statot', 'stemnet', 'slingshot', 'scrl')
RERUN = ('cellrank', 'palantir', 'pba', 'fatecompass', 'statot', 'stemnet', 'scrl', 'moscot', 'wot')
SEEDED = ('palantir', 'scrl', 'stemnet', 'fatecompass')       # the method's own seeds 1-4, tier 1's snapshot
ROOTED = ('cellrank', 'palantir', 'fatecompass')              # roots 1-4
TIME_TIER_RERUN = ('moscot', 'wot')          # tier 2's runs on all cells where the record has sampling times (dev. 5)
MIX_DATASET = 'C1'                           # the mixing ratio's one dataset (deviation 6)
MATRIX_SCALE = ('C2', 'C3', 'C5')            # window_scale.py's confirmation datasets at 49,116 cells (scale/<id>/)


def matrix_defaults(tier, sampling_times=False):
    """The runs at the defaults the matrix names on a confirmation dataset's snapshot at L, by its tier: tier 1 and C7
    (beside) the eleven entrants and the native arm's seven '<tool>_native' (window_timed.py), tier 1b the eight
    snapshot entrants and their native pipelines, tier 2 the nine rerun on all cells, moscot and Waddington-OT only
    where the record has sampling times (real_plan.tier2; deviation 5: else recorded as not run, and not in the
    matrix)."""
    tier = str(tier)
    if tier == '2':
        return frozenset(t for t in RERUN if sampling_times or t not in TIME_TIER_RERUN)
    matched = ENTRANTS if tier in ('1', '1 beside') else SNAPSHOT_ENTRANTS
    return frozenset(matched) | frozenset(f'{t}_native' for t in NATIVE if t in matched)


def matrix_perturbed(tier, man):
    """{tag: entrants} of the perturbed inputs the matrix names on a confirmation dataset at L (real_plan.py's tier1
    and tier2; man: the snapshot's manifest, whose three ends with the most cells are depleted): tier 1 and C7 the cells
    kept at 90% (draws 0-9) and 50% (0-4) on the principal components (the nine rerun), the 2-D UMAP on all cells, its
    draws at 90% (0-9) and its UMAP seeds 1-4, the 3-D UMAP on all cells and its draws at 90% (0-2) (claim 1's four),
    the roots 1-4 (CellRank, Palantir, FateCompass), Palantir's pseudotime (CellRank), both forms of depletion (draws
    0-2, claim 3's seven); tier 2 the draws at 90% on the principal components, the 2-D UMAP on all cells and its draws
    at 90% (claim 1's four) and the end cluster's depletion (claim 3's seven); tier 1b none."""
    tier, out = str(tier), {}
    if tier in ('1', '1 beside'):
        out.update({f'keep_0.9_{s}@pca': RERUN for s in range(10)})
        out.update({f'keep_0.5_{s}@pca': RERUN for s in range(5)})
        for space, draws, useeds in (('umap2', 10, 4), ('umap3', 3, 0)):
            out[f'full@{space}'] = CLAIM1
            out.update({f'keep_0.9_{s}@{space}': CLAIM1 for s in range(draws)})
            out.update({f'full@{space}_{k}': CLAIM1 for k in range(1, useeds + 1)})
        out.update({f'root_{s}@pca': ROOTED for s in range(1, 5)})
        out['pseudotime_palantir@pca'] = ('cellrank',)
        forms = ('deplete', 'branch')
    elif tier == '2':
        out.update({f'keep_0.9_{s}@pca': CLAIM1 for s in range(10)})
        out['full@umap2'] = CLAIM1
        out.update({f'keep_0.9_{s}@umap2': CLAIM1 for s in range(10)})
        forms = ('deplete',)
    else:
        forms = ()
    for e in depleted_ends(man) if forms else ():
        out.update({f'{form}_{quote_end(e)}_0.5_{s}@pca': CLAIM23 for form in forms for s in range(3)})
    return {k: frozenset(v) for k, v in out.items()}


def matrix_runs(ds, man):
    """{runs folder: names} of every run the matrix names on one confirmation dataset at L (H1): its runs at the
    defaults (timed/<id>/; tier 2's real/<id>/snapshot/), tier 1's method seeds (real/<id>/snapshot/, '<tool>_seed<k>',
    k 1-4), its perturbed inputs' runs (real/<id>/<tag>/), the media's on C2 (real/C2/medium_<medium>/, claim 3's seven:
    real_plan.media), the mixing ratio's on C1 (real/C1/mix_<fraction>_<draw>@pca/, claim 3's seven) and the runs at
    49,116 cells on C2, C3 and C5 (scale/<id>/, the eleven: window_scale.py). Each folder as os.path.normpath writes
    it. man: the snapshot's manifest (its tier, its ends' cells, its time tier)."""
    tier = str(man['tier'])
    times = str((man.get('time_tier') or {}).get('status', '')).startswith('run')
    runs = os.path.join(PATHS['runs'], ds)
    out = {defaults_folder(ds, tier): matrix_defaults(tier, times)}
    if tier in ('1', '1 beside'):
        out[os.path.join(runs, 'snapshot')] = frozenset(f'{t}_seed{k}' for t in SEEDED for k in range(1, 5))
    out.update({os.path.join(runs, tag): tools for tag, tools in matrix_perturbed(tier, man).items()})
    if ds == CYTOKINE:
        out.update({os.path.join(runs, f"medium_{m.replace(' ', '_')}"): frozenset(CLAIM23) for m in MEDIA})
    if ds == MIX_DATASET:
        out.update({os.path.join(runs, f'mix_{f}_{s}@pca'): frozenset(CLAIM23) for f in MIX_FRACTIONS
                    for s in MIX_DRAWS})
    if ds in MATRIX_SCALE:                       # the eleven at their defaults at 49,116 cells (window_scale.py)
        out[os.path.join(STAGED, 'scale', ds)] = frozenset(ENTRANTS)
    return {os.path.normpath(k): v for k, v in out.items()}


def absent(runs, name, named):
    """H1 for one run asked for: None where its folder exists or no list is given (named None: the discovery data,
    read as before); NotAResultYet where the matrix names it (named: the names it gives `runs`), 'not made'; and
    NOT_IN_MATRIX where it does not name it."""
    if named is None or os.path.isdir(os.path.join(runs, name)):
        return None
    if name in named:
        raise NotAResultYet(f'{os.path.join(runs, name)}: not made: the matrix names this run and it has no folder '
                            f'(H1: an absent folder is never an outcome)')
    return NOT_IN_MATRIX


def shares_named(inputs, runs, name, rows, ends, named):
    """shares_at under the matrix's list (H1; named: the names it gives `runs`, None for no list): a run it names
    with no folder raises NotAResultYet, and one it does not name with no folder is 'not in the matrix' (no shares;
    never rule 2's 'did not finish'). M1 (the coordinating session, 2026-11-30): a run it names whose input is not
    built (no obs.csv there) raises NotAResultYet too, the input named, before shares_at, where it would be 'no input'
    and a draw without a value. Without a list, as before."""
    if absent(runs, name, named) == NOT_IN_MATRIX:
        return dict(P=None, kept=np.zeros(len(rows), bool), run=None, verdict=NOT_IN_MATRIX,
                    verdicts={name: NOT_IN_MATRIX}, inputs=inputs, runs=runs, remedy=None)
    if named is not None and name in named and not os.path.exists(os.path.join(inputs, 'obs.csv')):
        raise NotAResultYet(f'{os.path.join(runs, name)}: its input {inputs} is not built (no obs.csv): the matrix '
                            f'names this run, and a missing input is never an outcome (M1)')
    return shares_at(inputs, runs, name, rows, ends)


def outside_the_matrix(matrix, root):
    """The run folders under a dataset's real/<id>/ that the matrix does not name (H1), by their path there: not read
    (a remedied run counts as its default's, default_of)."""
    out = []
    for tag in run_folders(root):
        names = matrix.get(os.path.normpath(os.path.join(root, tag)))
        if names is None:
            out.append(f'{tag}/')
            continue
        out += [f'{tag}/{nm}' for nm in run_folders(os.path.join(root, tag)) if (default_of(nm) or nm) not in names]
    return out


# --------------------------------------------------------- the simulated members' runs (K4: the third count)
# benchmark/staged/sims.sh's plan, kept equal to it by benchmark/tests/test_matrix_names.py (which runs its own member
# functions): each member's runs by its stages (hidden; calibrated, with the time tier beside on its BESIDE seeds;
# accuracy; claim 1's inputs). Rule 1's remedied runs are rule 1's to name. Folder names only.
SIMS_TOOLS7 = ('cellrank', 'palantir', 'pba', 'fatecompass', 'statot', 'stemnet', 'scrl')     # sims.sh's TOOLS7
SIMS_TIME_TIER = ('moscot', 'wot')                                                             # its TIME_TIER
SIMS_TOOLS_C1 = ('cellrank', 'palantir', 'pba', 'statot')                                      # its TOOLS_C1
SIMS_C1_TAGS = ('@umap2', '@umap3', '+keep_0.9_0@pca', '+keep_0.9_0@umap2', '+keep_0.9_0@umap3')
SIMS_SEEDS = dict(ACC_SEEDS=range(1001, 1031), ACC_REST=range(1011, 1031), C1_WF=range(1001, 1011),
                  C1_LS=range(1001, 1031), WF_SEEDS=range(1001, 1046), WF_HID=range(1001, 1046),
                  DIFF_SEEDS=range(1001, 1046), DIFF_HID=range(1001, 1011), LS_SEEDS=range(1001, 1046),
                  BESIDE=range(1001, 1011))
SIMS_NAMES = dict(wf=lambda s, m, lv: f'wf_M100_K3_r{s}_{m}_s{lv}', diffusion=lambda s, m, lv: f'diff_K2_r{s}_{m}_v{lv}',
                  lineagesim=lambda s, m, lv: f'ls_r{s}_{m}_b{lv}')       # sims.sh's member_name, the level x 100


def sims_plan():
    """{a member's runs folder name (results/benchmark/staged/runs/<name>/): the runs sims.sh names there}: hidden (the
    triplets of Wright-Fisher at s = 0 and the diffusion at v = 0, claim 3's seven); calibrated (Wright-Fisher at 0.39,
    the diffusion at 0.59, LineageSim at 0.4, and on the beside seeds Wright-Fisher at 1, the diffusion at 1, LineageSim
    at 0.5 and 0; claim 3's seven), the time tier on the calibrated triplets of the beside seeds; accuracy (the
    calibrated base members: Slingshot and PRESCIENT on ACC_SEEDS, moscot and Waddington-OT on ACC_REST); claim 1's
    five inputs of each of its base members (its four entrants)."""
    S_, plan = SIMS_SEEDS, {}

    def add(name, tools):
        plan.setdefault(name, set()).update(tools)

    def triplets(g, lv, seeds, tools):
        for s in seeds:
            for m in ('base', 'changed', 'thinned'):
                add(SIMS_NAMES[g](s, m, lv), tools)
    triplets('wf', '000', S_['WF_HID'], SIMS_TOOLS7)
    triplets('diffusion', '000', S_['DIFF_HID'], SIMS_TOOLS7)
    for g, lv, seeds in (('wf', '039', 'WF_SEEDS'), ('diffusion', '059', 'DIFF_SEEDS'), ('lineagesim', '040', 'LS_SEEDS'),
                         ('wf', '100', 'BESIDE'), ('diffusion', '100', 'DIFF_HID'), ('lineagesim', '050', 'BESIDE'),
                         ('lineagesim', '000', 'BESIDE')):
        triplets(g, lv, S_[seeds], SIMS_TOOLS7)
    for g, lv in (('wf', '039'), ('diffusion', '059'), ('lineagesim', '040')):
        triplets(g, lv, S_['BESIDE'], SIMS_TIME_TIER)
        for s in S_['ACC_SEEDS']:
            add(SIMS_NAMES[g](s, 'base', lv), ('slingshot', 'prescient'))
        for s in S_['ACC_REST']:
            add(SIMS_NAMES[g](s, 'base', lv), SIMS_TIME_TIER)
    for g, lv, seeds in (('wf', '039', 'C1_WF'), ('lineagesim', '040', 'C1_LS')):
        for s in S_[seeds]:
            for t in SIMS_C1_TAGS:
                add(SIMS_NAMES[g](s, 'base', lv) + t, SIMS_TOOLS_C1)
    return {k: frozenset(v) for k, v in plan.items()}


def sims_runs_not_made(staged=None):
    """The simulated members' runs sims.sh names without a folder (K4's third count, by folder names): paths under
    results/benchmark/staged/runs/."""
    runs = os.path.join(staged or STAGED, 'runs')
    return sorted(os.path.join(runs, m, t) for m, tools in sims_plan().items() for t in tools
                  if not os.path.isdir(os.path.join(runs, m, t)))


def runs_not_made(ds, man, matrix=None):
    """The runs the matrix names on one confirmation dataset (matrix_runs) without a folder, by path: the other half
    of "the matrix is complete" beside records_not_yet's records that are not yet results. Folder names only."""
    matrix = matrix_runs(ds, man) if matrix is None else matrix
    return sorted(os.path.join(f, n) for f, names in matrix.items() for n in names
                  if not os.path.isdir(os.path.join(f, n)))


class Dataset:
    """One dataset's folders for the perturbed scores: the snapshot (inputs and the runs at the defaults), the perturbed
    inputs' and runs' roots, the truth's rows and clones (clones None in tier 2), the fates."""

    def __init__(self, snapshot, defaults, inputs_root, runs_root, rows, clone, ends, seeds_runs=None,
                 space_refs=None, matrix=None):
        self.snapshot, self.defaults, self.inputs_root, self.runs_root = snapshot, defaults, inputs_root, runs_root
        self.rows, self.clone, self.ends = np.asarray(rows, int), clone, list(ends)
        self.seeds_runs = seeds_runs
        # the run on all cells in each embedding (UMAP seed 0); the discovery data's are named by prepare.py
        self.space_refs = space_refs or {'umap2': 'full@umap2', 'umap3': 'full@umap3'}
        # H1: the runs the matrix names on the dataset ({runs folder: names}, matrix_runs), None for no list
        self.matrix = None if matrix is None else {os.path.normpath(k): frozenset(v) for k, v in matrix.items()}
        self._cache = {}

    def named(self, runs):
        """The names the matrix gives the runs folder `runs` (H1): none where it names no run there; None where the
        dataset has no list."""
        return None if self.matrix is None or runs is None else self.matrix.get(os.path.normpath(runs), frozenset())

    def runs_of(self, tag):
        return self.defaults if tag is None else os.path.join(self.runs_root, tag)

    def not_made(self, tag, tool):
        """absent() for the run of `tool` in the input `tag` (None: the snapshot's runs at the defaults)."""
        runs = self.runs_of(tag)
        return absent(runs, tool, self.named(runs))

    def in_matrix(self, tag, tool):
        """Whether the matrix names the run of `tool` in the input `tag` (always, for a dataset without a list)."""
        named = self.named(self.runs_of(tag))
        return named is None or tool in named

    def at(self, tag, tool):
        """The entrant's shares in an input: tag None for the snapshot (the runs at the defaults); a run the matrix
        names with no folder raises NotAResultYet (H1)."""
        key = (tag, tool)
        if key not in self._cache:
            if tag == 'seed':
                raise ValueError('use seed()')
            inputs = self.snapshot if tag is None else os.path.join(self.inputs_root, tag)
            runs = self.runs_of(tag)
            self._cache[key] = shares_named(inputs, runs, tool, self.rows, self.ends, self.named(runs))
        return self._cache[key]

    def seed(self, tool, k):
        key = ('seed', f'{tool}_seed{k}')
        if key not in self._cache:
            self._cache[key] = shares_named(self.snapshot, self.seeds_runs, f'{tool}_seed{k}', self.rows, self.ends,
                                            self.named(self.seeds_runs))
        return self._cache[key]

    def reference_tag(self, p):
        """The run on all cells that a perturbation is compared with: the defaults on the principal components, the
        run on all cells in an embedding (UMAP seed 0)."""
        return None if p['space'] == 'pca' else self.space_refs[p['space']]

    def kept_fraction(self, tag, end):
        man = read_manifest(os.path.join(self.inputs_root, tag))
        snap_end = int((Snapshot(self.snapshot).end == end).sum())
        return man['end_cells'][end] / float(snap_end), man

    def perturbed(self, tag, tool):
        p = parse_tag(tag)
        if p['kind'] == 'full' and (p['space'] == 'pca' or p['umap_seed'] == 0):
            return None                                    # a run on all cells: the reference of its space
        A = self.at(self.reference_tag(p), tool)
        B = self.at(tag, tool)
        f = man = None
        if p['kind'] in ('deplete', 'branch'):
            if p['end'] not in self.ends:
                raise ValueError(f'{tag}: {p["end"]!r} is not one of the fates {self.ends}')
            f, man = self.kept_fraction(tag, p['end'])
        rec = dict(perturbation=tag, tool=tool, **{k: v for k, v in p.items()},
                   **compare(A, B, self.clone, p['kind'], p['end'], f, self.ends))
        if man is not None and man.get('coincides_with'):
            rec['coincides_with'] = man['coincides_with']
        rec.update(self.beside_notes(tag, self.reference_tag(p), tool, A, B))
        return rec

    def beside_notes(self, tag, ref, tool, A, B):
        """Beside each response and stability value (the coordinating session, 2026-11-28): whether the input's root
        is the root of the input its run is set against (ref: None for the snapshot, or the run on all cells in that
        embedding; where it is not, CellRank's, Palantir's and FateCompass's values hold the root's move), and, for an
        entrant whose shares are as returned, the near-singular note beside each of the two runs compared."""
        out = {}
        r_in = root_cell(os.path.join(self.inputs_root, tag))
        r_ref = root_cell(self.snapshot if ref is None else os.path.join(self.inputs_root, ref))
        out['root_is_base'] = None if r_in is None or r_ref is None else r_in == r_ref
        if tool_of(tool) in AS_RETURNED:
            notes = {}
            for role, side in (('perturbed', B), ('reference', A)):
                if side.get('run') and side.get('runs'):
                    note = near_singular_note(side['runs'], side['run'], self.ends, Snapshot(side['inputs']).n)
                    if note:
                        notes[role] = note
            if notes:
                out['near_singular_notes'] = notes
        return out


def outside_block(what):
    """A block of the scorer's output that reads only runs the matrix does not name on the dataset (K1, the
    coordinating session, 2026-11-30): written as not in the matrix, and decide is not called on it."""
    return dict(not_in_the_matrix=True, note=f'{NOT_IN_MATRIX}: {what}')


def claim1(ds, draws=DRAWS_90, space='umap2', pca_tag='keep_0.9_{s}@pca', umap_tag='keep_0.9_{s}@{space}'):
    """Claim 1's paired ratios on one dataset (section 9.1): per entrant, per draw, the scale-free change on the
    embedding over that on the principal components (the same cells kept), with each entrant's runs on all cells and
    their spreads; a ratio where both changes are defined and positive and the smaller coverage of the two spaces is at
    least half. Returns (ratios, runs, detail) for decide.claim1_dataset."""
    # M2 (the coordinating session, 2026-11-30): under a list, every draw claim 1 is asked for (both tags, each of its
    # entrants) is one the matrix names, before any is read: a draw it does not name stops the scorer, never a draw
    # without a ratio. Without a list (in_matrix: always), as before
    for tool in CLAIM1:
        for s in draws:
            for tag in (pca_tag.format(s=s), umap_tag.format(s=s, space=space)):
                if not ds.in_matrix(tag, tool):
                    raise ScorerError(f'claim 1 on the {space}: the draw {tag} of {tool} is not one the matrix names '
                                      f'(M2): claim 1 reads only the draws the list names')
    ratios, runs, detail = {}, {}, {}
    for tool in CLAIM1:
        Fp, Fu = ds.at(None, tool), ds.at(ds.space_refs[space], tool)
        # section 6.1's floor (decide's FLAT, 0.01) in each space: the spread of the run on all cells, over its covered
        # scored cells
        sp_p = S.spread(Fp['P'][np.all(np.isfinite(Fp['P']), 1)]) if Fp['P'] is not None else None
        sp_u = S.spread(Fu['P'][np.all(np.isfinite(Fu['P']), 1)]) if Fu['P'] is not None else None
        runs[tool] = dict(pca=Fp['P'] is not None, umap=Fu['P'] is not None, spread_pca=sp_p, spread_umap=sp_u)
        r, cov, used = [], [], {}
        for s in draws:
            a = ds.at(pca_tag.format(s=s), tool)
            b = ds.at(umap_tag.format(s=s, space=space), tool)
            if Fp['P'] is None or Fu['P'] is None or a['P'] is None or b['P'] is None:
                r.append(np.nan)
                cov.append(0.0)
                continue
            cp = compare(Fp, a)
            cu = compare(Fu, b)
            c = min(cp['covered_in_both'], cu['covered_in_both'])
            x, y = cp['scale_free_change'], cu['scale_free_change']
            cov.append(c)
            r.append(y / x if x is not None and y is not None and x > 0 and c >= 0.5 else np.nan)
            used[s] = dict(pca=a['run'], umap=b['run'])
        ratios[tool] = r
        detail[tool] = dict(ratio_per_draw=[None if not np.isfinite(v) else float(v) for v in r],
                            coverage_per_draw=[float(c) for c in cov], all_cells=dict(pca=Fp['run'], umap=Fu['run'],
                                                                                      verdict_pca=Fp['verdict'],
                                                                                      verdict_umap=Fu['verdict']),
                            spread=dict(pca=sp_p, umap=sp_u), draws=used)
    return ratios, runs, detail


UMAP_SEEDS = (1, 2, 3, 4)          # benchmark/confirm/perturb.py's full@umap2:<seed> beside seed 0 (section 8.1)


GRAPH = 'knn15_connectivities.npz'      # the shared neighbour graph each input stores, in its own space (perturb.py)


def graph_overlap(ref, draw, rows, clone):
    """The overlap of the neighbour graph between an input on all cells (ref) and one draw (draw) in the same space (R12,
    the coordinating session, 2026-11-29): over the scored cells (rows, the truth's numbering) the draw keeps, of a
    cell's neighbours in ref's shared graph that the draw keeps, the share that are its neighbours in the draw's shared
    graph; each clone once (section 5's weights, as the response index has them: scores.clone_weights over the cells
    used; plain where clone is None, tier 2); a cell with no kept neighbour counted and left out. The graphs as
    stored with each input (GRAPH); where either folder holds none, nothing is built and why is said."""
    for f in (ref, draw):
        if not os.path.exists(os.path.join(f, GRAPH)):
            return dict(share=None, why=f'{f} holds no neighbour graph ({GRAPH}): not built (R12)')
    import scipy.sparse as sp
    A = sp.load_npz(os.path.join(ref, GRAPH)).tocsr()
    B = sp.load_npz(os.path.join(draw, GRAPH)).tocsr()
    sr, sd = Snapshot(ref), Snapshot(draw)
    rows = np.asarray(rows, int)
    pa, pd = sr.pos(rows), sd.pos(rows)
    to_draw = np.full(sr.n, -1)
    at = sr.pos(sd.full_cell)
    to_draw[at[at >= 0]] = np.flatnonzero(at >= 0)
    shares, used, none = [], [], 0
    for i in np.flatnonzero((pa >= 0) & (pd >= 0)):
        a, d = pa[i], pd[i]
        nb = A.indices[A.indptr[a]:A.indptr[a + 1]]
        nb = to_draw[nb[nb != a]]
        nb = nb[nb >= 0]
        if not len(nb):
            none += 1
            continue
        mine = B.indices[B.indptr[d]:B.indptr[d + 1]]
        shares.append(float(np.isin(nb, mine).mean()))
        used.append(i)
    if not used:
        return dict(share=None, cells=0, no_kept_neighbour=none, why='no scored cell kept with a kept neighbour')
    w = np.ones(len(used)) if clone is None else S.clone_weights(np.asarray(clone)[used])
    return dict(share=float(np.average(shares, weights=w)), cells=len(used), no_kept_neighbour=none,
                weights='each clone once' if clone is not None else 'plain (tier 2)')


def graph_overlaps(ds, draws=DRAWS_90, spaces=('pca', 'umap2', 'umap3'), seeds=UMAP_SEEDS):
    """R12 beside claim 1, deciding nothing: per space (the principal components, the 2-D and the 3-D UMAP) and per 90%
    draw (keep_0.9_<s>@<space>), graph_overlap against the input on all cells in that space (the snapshot on the
    principal components; the run on all cells in each embedding, ds.space_refs), with the mean over the draws; beside,
    the same share for the embedding's seed alone (the 2-D UMAP's seeds 1-4 on all cells against seed 0, every cell
    kept). The draws not made are left out; an input that holds no graph is named (inputs_without_a_graph). M4 (the
    coordinating session, 2026-11-30), as K1 has it for the claim's blocks: a space whose runs on all cells the
    dataset's list does not name for any of claim 1's entrants, and the seed alone where it names no seed's run on all
    cells, are written as not in the matrix (outside_block), not as nothing made."""
    out, missing = {}, []
    for space in spaces:
        ref_tag = None if space == 'pca' else ds.space_refs.get(space, f'full@{space}')
        if not any(ds.in_matrix(ref_tag, t) for t in CLAIM1):
            out[space] = outside_block(f'no run on all cells in the {space} is named on this dataset (R12, beside)')
            continue
        ref = ds.snapshot if space == 'pca' else os.path.join(ds.inputs_root, ds.space_refs.get(space, ''))
        per = {}
        for s in draws:
            folder = os.path.join(ds.inputs_root, f'keep_0.9_{s}@{space}')
            if not os.path.exists(os.path.join(folder, 'obs.csv')):
                continue
            per[s] = graph_overlap(ref, folder, ds.rows, ds.clone)
            if per[s].get('why', '').endswith('not built (R12)'):
                missing.append(per[s]['why'])
        vals = [r['share'] for r in per.values() if r.get('share') is not None]
        out[space] = dict(draws=per, mean_over_draws=float(np.mean(vals)) if vals else None, draws_with_a_share=len(vals))
    alone = {}
    if not any(ds.in_matrix(f"{ds.space_refs.get('umap2', 'full@umap2')}_{k}", t) for k in seeds for t in CLAIM1):
        out['umap2_seed_alone'] = outside_block('no run of the 2-D UMAP\'s seeds on all cells is named on this dataset '
                                                '(R12, beside)')
        out['inputs_without_a_graph'] = missing
        return out
    for k in seeds:
        folder = os.path.join(ds.inputs_root, f"{ds.space_refs.get('umap2', 'full@umap2')}_{k}")
        if os.path.exists(os.path.join(folder, 'obs.csv')):
            alone[k] = graph_overlap(os.path.join(ds.inputs_root, ds.space_refs.get('umap2', 'full@umap2')), folder,
                                     ds.rows, ds.clone)
            if alone[k].get('why', '').endswith('not built (R12)'):
                missing.append(alone[k]['why'])
    vals = [r['share'] for r in alone.values() if r.get('share') is not None]
    out['umap2_seed_alone'] = dict(seeds=alone, mean_over_seeds=float(np.mean(vals)) if vals else None)
    out['inputs_without_a_graph'] = missing
    return out


def claim1_beside(ds, seeds=UMAP_SEEDS, draws=DRAWS_90, space='umap2'):
    """Beside claim 1 (section 9.1), for its four entrants: the change from the embedding's seed alone, with all cells
    kept (each UMAP seed's run on all cells, full@<space>_<k>, against seed 0's: compare's scale-free change, the mean
    over the seeds), as a difference from the change at 90% on the same embedding (the mean over the draws of
    keep_0.9_<s>@<space> against seed 0's run on all cells). Section 6.1's rules: a seed or draw is left out, with its
    reason, where a side has no estimate, fewer than half of the scored cells kept are covered in both runs, or the
    change is undefined, and with fewer than half of the seeds (or draws) left there is no value (draws_value); an
    entrant whose run on all cells in the space is flat (a spread below 0.01, the floor of claim 1's value) has no
    value there, its spread recorded. The other quantity beside, the overlap of the neighbour graph between draws,
    waits for the coordinating session's reading of its definition."""
    ref = ds.space_refs[space]
    out = {}
    for tool in CLAIM1:
        A = ds.at(ref, tool)
        ok = np.all(np.isfinite(A['P']), 1) if A['P'] is not None else None
        sp_ = float(S.spread(A['P'][ok])) if ok is not None and ok.any() else None

        outside = dict(seeds=[], draws=[])

        def draws_of(tags, kind):
            # K1: a seed or draw whose run the matrix does not name is not in the matrix: said so, and not counted
            # among those section 6.1 leaves out
            named = [t for t in tags if ds.in_matrix(t, tool)]
            outside[kind] = [t for t in tags if t not in named]
            if not named:
                return None, [], {}
            cs = [compare(A, ds.at(tag, tool)) for tag in named]
            return draws_value([(c.get('scale_free_change'), c.get('covered_in_both'), c.get('note')) for c in cs])
        ms, sc, why_s = draws_of([f'full@{space}_{k}' for k in seeds], 'seeds')
        mk, kc, why_k = draws_of([f'keep_0.9_{d}@{space}' for d in draws], 'draws')
        rec = dict(seed_alone_per_seed=sc, at_90_per_draw=kc, seeds_with_a_value=sum(v is not None for v in sc),
                   draws_with_a_value=sum(v is not None for v in kc), left_out=dict(seeds=why_s, draws=why_k),
                   spread_on_the_embedding=sp_, not_in_the_matrix=outside)
        if sp_ is not None and sp_ < DEC.FLAT:
            ms = mk = None
            rec['why'] = f'flat on the {space} (spread {sp_:.4f}, below {DEC.FLAT}: section 6.1)'
        out[tool] = dict(rec, seed_alone=ms, at_90=mk,
                         difference=ms - mk if ms is not None and mk is not None else None)
    return out


def claim1_simulated(member, rows, defaults, inputs_root, runs_root, space='umap2'):
    """Claim 1 on one simulated seed (section 9.1; section 9's simulations): its base member's scored cells (rows:
    truth.npz's scored, in the member's own numbering), each of claim 1's four entrants' paired ratio from the seed's
    one draw of 90% (seed 0): the scale-free change on the embedding (the input <member>@<space> against
    <member>+keep_0.9_0@<space>) over that on the principal components (the base member's run, in `defaults`, against
    <member>+keep_0.9_0@pca), each input's cells mapped to the member's by its full_cell.npy; every run by rule 1
    (correction C8: shares_at) and read under deviation 7; decide.claim1_seed's L (three entrants with a value).
    Returns dict(seed, L, decision, entrants)."""
    name = os.path.basename(os.path.normpath(member))
    man = read_manifest(member)
    rows = np.asarray(rows, int)
    # K4 (the coordinating session, 2026-11-30): every run claim 1 reads on the member is one sims.sh names, so the
    # claim's own entrants are the names: in the base member's runs and in its three inputs' runs, an absent one is not
    # made (NotAResultYet), never rule 2's
    reads = [defaults] + [os.path.join(runs_root, f'{name}{t}') for t in (f'@{space}', '+keep_0.9_0@pca',
                                                                         f'+keep_0.9_0@{space}')]
    D = Dataset(member, defaults, inputs_root, runs_root, rows, None, list(man['ends']),
                space_refs={space: f'{name}@{space}'}, matrix={f: CLAIM1 for f in reads})
    ratios, runs, detail = claim1(D, (0,), space, f'{name}+keep_0.9_{{s}}@pca', f'{name}+keep_0.9_{{s}}@{{space}}')
    L, res = DEC.claim1_seed(ratios, runs)
    return dict(seed=int(man['seed']), L=L, decision=res, entrants=detail, scored_cells=int(len(rows)))


def _clone_sums(inv, nc, v):
    """Per clone, the sum of v over its cells (v: cells, or cells x K)."""
    v = np.asarray(v, float)
    if v.ndim == 1:
        return np.bincount(inv, weights=v, minlength=nc)
    return np.stack([np.bincount(inv, weights=v[:, k], minlength=nc) for k in range(v.shape[1])], 1)


def _boot_change(counts, inv, nc, A, B):
    """The change of B against A (compare's: the mean total variation over the scored cells kept and covered in
    both) in each bootstrap draw, every cell counted as often as its clone is drawn (counts: draws x clones)."""
    both = B['kept'] & np.all(np.isfinite(A['P']), 1) & np.all(np.isfinite(B['P']), 1)
    v = np.zeros(len(both))
    v[both] = S.tv(A['P'][both], B['P'][both])
    num, den = counts @ _clone_sums(inv, nc, v), counts @ _clone_sums(inv, nc, both.astype(float))
    with np.errstate(invalid='ignore', divide='ignore'):
        return np.where(den > 0, num / np.where(den > 0, den, 1.0), np.nan)


def _boot_spread(counts, inv, nc, A, chunk=64):
    """The spread of A (scores.spread over its covered scored cells: the mean total variation of their shares from
    their mean shares) in each bootstrap draw, the mean shares and the mean both taken over the drawn cells."""
    ca = np.all(np.isfinite(A['P']), 1)
    P, ic = A['P'][ca], inv[ca]
    S_c, N_c = _clone_sums(ic, nc, P), np.bincount(ic, minlength=nc).astype(float)
    onehot = np.zeros((len(P), nc))
    onehot[np.arange(len(P)), ic] = 1.0
    out = np.full(len(counts), np.nan)
    for lo in range(0, len(counts), chunk):
        C = counts[lo:lo + chunk]
        n = C @ N_c
        ok = n > 0
        mu = (C @ S_c) / np.where(ok, n, 1.0)[:, None]
        tv = 0.5 * np.abs(P[None, :, :] - mu[:, None, :]).sum(2)          # draws x covered cells
        out[lo:lo + chunk] = np.where(ok, ((tv @ onehot) * C).sum(1) / np.where(ok, n, 1.0), np.nan)
    return out


def claim1_variance(ds, ratios, decision, draws=DRAWS_90, space='umap2', pca_tag='keep_0.9_{s}@pca',
                    umap_tag='keep_0.9_{s}@{space}', reps=REPS, seed=0):
    """L's variance for the weighted summary beside claim 1's test (sections 7 and 9.1): SE_c^2 + s_d^2 / n, n the
    defined draws, s_d claim1_dataset's; SE_c^2 the variance of L over `reps` bootstrap draws of the scored cells'
    clones (seed 0) with the perturbation draws held fixed (claim1_bootstrap_L). In tier 2, which has no clones, the
    variance is s_d^2 / n. A bootstrap draw in which a per-draw median is undefined is counted and SE_c is not given
    (the protocol has no rule for it)."""
    per = np.asarray(decision['per_draw'], float)
    n, s_d = int(decision['defined']), decision['s_d']
    out = dict(draws_defined=n, s_d=s_d, entrants=list(decision['entrants']))
    if not np.isfinite(per).any() or not decision['entrants']:
        return dict(out, SE_c=None, variance=None, why='no defined draw')
    within = (s_d ** 2 / n) if s_d is not None and n > 0 else None
    if ds.clone is None:                                   # tier 2: no clones
        return dict(out, SE_c=None, variance=within, why='tier 2: s_d^2 / n')
    Lb = claim1_bootstrap_L(ds, ratios, decision, draws, space, pca_tag, umap_tag, reps, seed)
    bad = int(np.isnan(Lb).sum())
    if bad:
        return dict(out, SE_c=None, variance=None, bootstrap_draws=reps, bootstrap_draws_undefined=bad,
                    why='bootstrap draws with an undefined per-draw median')
    var_c = float(np.var(Lb, ddof=1))
    return dict(out, SE_c=float(np.sqrt(var_c)), variance=var_c + within if within is not None else None,
                bootstrap_draws=reps, bootstrap_draws_undefined=0, L_bootstrap_mean=float(Lb.mean()),
                ci95_clones_draws_held_fixed=[float(x) for x in S.percentile_interval(Lb, 0.95)])


def claim1_bootstrap_L(ds, ratios, decision, draws=DRAWS_90, space='umap2', pca_tag='keep_0.9_{s}@pca',
                       umap_tag='keep_0.9_{s}@{space}', reps=REPS, seed=0):
    """L in each of `reps` bootstrap draws of the scored cells' clones (seed 0; section 7: the perturbation draws held
    fixed): each entrant's changes (on both spaces, each against its run on all cells) and spreads, so its scale-free
    changes and paired ratios, and the per-draw medians on the log scale recomputed in each bootstrap draw, every cell
    counted as often as its clone is drawn, over the median's entrants and the draws defined at the point estimate
    (decision: decide.claim1_dataset's; ratios: claim1's). What is fixed from the point estimate stays fixed in a draw:
    the entrants, the draws that enter L, and a draw's coverage (not checked again; section 9's rule for the entrants of
    a median, section 7's draws held fixed). NaN where a per-draw median is undefined in that bootstrap draw (a ratio of
    0 or infinity, or a spread of 0). Checked: each draw keeps the same scored cells in both spaces (section 9.1), and
    at a weight of one per clone the chain gives the point estimate (each ratio, each draw's median, L)."""
    ents, per = decision['entrants'], np.asarray(decision['per_draw'], float)
    draws = list(draws)
    keep = [i for i, s in enumerate(draws) if np.isfinite(per[i])]
    uc, inv = np.unique(np.asarray(ds.clone), return_inverse=True)
    nc = len(uc)
    idx = np.random.default_rng(seed).integers(0, nc, (reps, nc))
    counts = np.zeros((reps + 1, nc))                      # row 0: one weight per clone, the point estimate
    counts[0] = 1.0
    np.add.at(counts, (1 + np.repeat(np.arange(reps), nc), idx.ravel()), 1.0)
    for k in keep:                                         # section 9.1: the same cells kept in both spaces
        s = draws[k]
        kp, ku = ds.at(pca_tag.format(s=s), ents[0])['kept'], ds.at(umap_tag.format(s=s, space=space), ents[0])['kept']
        if not np.array_equal(kp, ku):
            raise ScorerError(f'claim 1: draw {s} keeps {int(kp.sum())} scored cells on the principal components and '
                              f'{int(ku.sum())} on the embedding, not the same cells')
    logr = np.full((reps + 1, len(keep), len(ents)), np.nan)
    for j, e in enumerate(ents):
        Fp, Fu = ds.at(None, e), ds.at(ds.space_refs[space], e)
        sp_p, sp_u = _boot_spread(counts, inv, nc, Fp), _boot_spread(counts, inv, nc, Fu)
        for i, k in enumerate(keep):
            s = draws[k]
            a, b = ds.at(pca_tag.format(s=s), e), ds.at(umap_tag.format(s=s, space=space), e)
            cp, cu = _boot_change(counts, inv, nc, Fp, a), _boot_change(counts, inv, nc, Fu, b)
            with np.errstate(invalid='ignore', divide='ignore'):
                r = (cu / np.where(sp_u > 1e-6, sp_u, np.nan)) / (cp / np.where(sp_p > 1e-6, sp_p, np.nan))
                logr[:, i, j] = np.where((r > 0) & np.isfinite(r), np.log(np.where(r > 0, r, 1.0)), np.nan)
            one = np.exp(logr[0, i, j])
            if not abs(one - ratios[e][k]) <= 1e-9 * max(1.0, abs(ratios[e][k])):
                raise ScorerError(f'claim 1: {e}, draw {s}: the bootstrap at one weight per clone gives {one!r}, '
                                  f'the point estimate {ratios[e][k]!r}')
    srt = np.sort(logr, axis=2)                            # NaN sorts last: a draw with one is undefined below
    m = len(ents)
    med = srt[:, :, m // 2] if m % 2 else 0.5 * (srt[:, :, m // 2 - 1] + srt[:, :, m // 2])
    med[np.isnan(logr).any(2)] = np.nan
    L = med.mean(1)                                        # NaN where one of the draws is undefined
    if not (np.allclose(med[0], per[keep], rtol=1e-9, atol=1e-12) and np.isclose(L[0], decision['L'], rtol=1e-9,
                                                                                  atol=1e-12)):
        raise ScorerError(f'claim 1: at one weight per clone the medians {med[0].tolist()} and L {L[0]!r} are not the '
                          f'point estimate\'s {per[keep].tolist()} and {decision["L"]!r}')
    return L[1:]


MIN_COVERED = 0.5            # section 6.1: a draw covering fewer than half of the scored cells it keeps is left out


def draws_value(draws):
    """Sections 6.1 and 6.3 over one kind's draws, each (its value or None, its coverage in both or None, the reason
    it has no run or None), as the coordinating session read them (DEVIATIONS, reading 5): a draw fails (section 6.1)
    where its run did not finish or it covers fewer than half of the scored cells it keeps, and with fewer than half of
    the kind's draws left by section 6.1 the kind has no value (exactly half keeps one); a draw left whose value is
    undefined (section 6.3: the response index undefined, or the scale-free change not defined) is reported as
    undefined and left out of the mean without counting against the half rule, and with no defined draw left there is
    no value. Returns (the mean over the defined draws or None, each draw's value or None where it is left out or
    undefined, the reasons by draw); the number of draws defined is the values that are not None. It serves claim 3's
    conditions, the stability medians, the mixing index and claim1_beside; claim 1's L does not use it and keeps
    section 9.1's own rule (decide.claim1_dataset: a ratio only where both changes are defined and positive and the
    smaller coverage is at least half; finding F2)."""
    kept, why, failed = [], {}, 0
    for k, (v, c, w) in enumerate(draws):
        if w:
            why[k] = w
            failed += 1
        elif c is None or not c >= MIN_COVERED:
            why[k] = f'covers {c} of the scored cells it keeps, fewer than half (section 6.1)'
            failed += 1
        elif v is None or not np.isfinite(v):
            why[k] = 'undefined (section 6.3)'
        kept.append(None if k in why else float(v))
    defined = [v for v in kept if v is not None]
    value = float(np.mean(defined)) if defined and 2 * (len(draws) - failed) >= len(draws) else None
    return value, kept, why


# section 8.1's draws of each source of instability (section 6.2) on one snapshot, as benchmark/confirm/perturb.py's
# specs builds them (test_stability keeps the two the same); the method's own seeds 4 for each seeded entrant
STABILITY_DRAWS = {'1': {'keep 0.9 @pca': 10, 'keep 0.5 @pca': 5, 'keep 0.9 @umap2': 10, 'keep 0.9 @umap3': 3,
                         'UMAP seeds @umap2': 4, 'root': 4, 'method seeds': 4},
                   '2': {'keep 0.9 @pca': 10, 'keep 0.9 @umap2': 10}}


def stability_kind(rec):
    """A perturbed record's source of instability (section 6.2) as section 8.1 counts its draws, or None for a record
    of section 6.3's response (a depletion: claim 3's) or a run on all cells: each fraction kept in each space, the
    UMAP seeds of a space besides seed 0, the root, the method's own seeds, Palantir's pseudotime for CellRank."""
    tag = rec['perturbation']
    if tag.startswith('method seed'):
        return 'method seeds'
    p = parse_tag(tag)
    if p['kind'] == 'keep':
        return f"keep {p['fraction']} @{p['space']}"
    if p['kind'] == 'full':
        return f"UMAP seeds @{p['space']}" if p['umap_seed'] else None
    if p['kind'] in ('root', 'pseudotime_palantir'):
        return p['kind']
    return None


def stability(pert, tier, named=False):
    """Section 6.1's stability values on one dataset (perturbed: confirmation()'s records), per source of instability
    (stability_kind): per entrant, the mean scale-free change over the kind's draws by draws_value (a draw left out, with
    its reason, where its run did not finish, it covers fewer than half of the scored cells it keeps, or its scale-free
    change is undefined; with fewer than half of the kind's draws left, no value), the draws counted at section 8.1's
    number (STABILITY_DRAWS; a draw without a record is one not made, more than that number refused); per kind, the
    median over the entrants with a value (section 6.1: an entrant enters a median only with at least half of the
    scored cells covered in both runs), each entrant's value tabled. An entrant without any record of a kind is not run
    there (the method's own seeds: the seeded entrants; the root: the entrants that read it) and is not counted.
    named: the records are those of the runs the matrix names (H1; confirmation()), each made, so that a draw without
    a record is refused, never padded as a failed draw."""
    exp = STABILITY_DRAWS['2' if str(tier) == '2' else '1']
    by = {}
    for r in pert:
        k = stability_kind(r)
        if k is not None and r['tool'] in ENTRANTS:      # the floors are no entrants
            by.setdefault(k, {}).setdefault(r['tool'], []).append(r)
    out = {}
    for k in sorted(by):
        n, rows = exp.get(k), {}
        for e, recs in sorted(by[k].items()):
            draws = [(x.get('scale_free_change'), x.get('covered_in_both'), x.get('note')) for x in recs]
            if n is not None and len(draws) > n:
                raise ScorerError(f'stability: {e} has {len(draws)} draws of {k}, more than section 8.1\'s {n}')
            if n is not None and named and len(draws) < n:      # H1: an absent record is never an outcome
                raise NotAResultYet(f'stability: {e} has {len(draws)} records of {k}, section 8.1 names {n}: a draw '
                                    f'of the matrix without its record (H1)')
            if n is not None:
                draws += [(None, None, 'no record: the draw not made')] * (n - len(draws))
            value, kept, why = draws_value(draws)
            rows[e] = dict(value=value, per_draw=kept, left_out=why, draws=len(draws),
                           draws_defined=sum(v is not None for v in kept))
        vals = {e: v['value'] for e, v in rows.items() if v['value'] is not None}
        # R15 (the coordinating session, 2026-11-29), beside the median over every entrant with a value: the same
        # median over the entrants whose spread on all cells (the run each draw is set against) is at least 0.01, the
        # flat ones named with their spreads, an entrant without a recorded spread named apart
        spread = {e: next((x.get('spread_all') for x in by[k][e] if x.get('spread_all') is not None), None)
                  for e in rows}
        for e in rows:
            rows[e]['spread_all'] = spread[e]
        flat = {e: spread[e] for e in vals if spread[e] is not None and spread[e] < DEC.FLAT}
        unknown = sorted(e for e in vals if spread[e] is None)
        firm = {e: v for e, v in vals.items() if e not in flat and e not in unknown}
        out[k] = dict(entrants=rows, median=float(np.median(list(vals.values()))) if vals else None,
                      entrants_in_the_median=list(vals), draws=n,
                      beside_spread_at_least_0_01=dict(
                          median=float(np.median(list(firm.values()))) if firm else None, entrants=list(firm),
                          flat=flat, spread_not_recorded=unknown))
    if 'method seeds' in out:                    # section 6.2: the other entrants rerun are deterministic, stated
        rerun = set().union(*[set(v['entrants']) for v in out.values()])
        out['method seeds']['deterministic'] = sorted(rerun - set(out['method seeds']['entrants']))
    return out


def claim3(ds, conditions, draws=range(3)):
    """Claim 3's real-data quantities (section 6.3): per entrant, the response index per condition (form, end) and
    draw; a condition whose branch coincides with the end cluster's draw counts once (the end cluster's runs stand for
    both); each condition's value by section 6.1's rules (draws_value); R_B, the mean over the conditions, where every
    condition has a value (an entrant with a condition without one has no R_B and is outside that median); s_d, the
    standard deviation over draws of the per-draw mean over the conditions, the draws paired by their index (a draw
    index left out in any condition enters no per-draw mean)."""
    draws = list(draws)
    out = {}
    # whether a branch coincides with its end cluster's draw, read once per condition (branch_coincides)
    coinc = {end: branch_coincides(ds, end, draws) for form, end in conditions if form == 'branch'}
    for tool in CLAIM23:
        per, values, why, coincide, outside = {}, {}, {}, [], []
        for form, end in conditions:
            if form == 'branch' and coinc[end][0]:
                coincide.append((form, end))
                continue
            recs = []
            tags = [f"{form}_{quote_end(end)}_0.5_{s}@pca" for s in draws]
            if getattr(ds, 'matrix', None) is not None:     # H1: a draw it names with no folder raises
                out_of = [t for t in tags if not ds.in_matrix(t, tool)]       # by the list, never by a folder
                for t in tags:
                    if t not in out_of:
                        ds.not_made(t, tool)
                if out_of and len(out_of) < len(tags):
                    raise ScorerError(f'claim 3: {tool} at {form}:{end}: the matrix names some of its draws, not '
                                      f'{out_of}')
                if out_of:                  # a condition the matrix does not name here (tier 1b): no draw, no value
                    outside.append(f'{form}:{end}')
                    continue
            for tag in tags:
                if not os.path.isdir(os.path.join(ds.runs_root, tag)):
                    recs.append((None, None, 'no run'))
                    continue
                rec = ds.perturbed(tag, tool)
                if 'note' in rec:
                    recs.append((None, None, f"{rec['note']} ({rec.get('verdict_perturbed') or rec.get('verdict_all')})"))
                    continue
                # the index's own share covered (deviation 8: a cell without a reference is not covered)
                recs.append((rec.get('response_index'), rec.get('response_index_covered'), None))
            key = f'{form}:{end}'
            values[key], per[key], why[key] = draws_value(recs)
        no_value = sorted(k for k, v in values.items() if v is None)
        R_B = float(np.mean(list(values.values()))) if values and not no_value else None
        per_draw = []
        for k in range(len(draws)):
            xs = [per[c][k] for c in per]
            per_draw.append(float(np.mean(xs)) if per and all(x is not None for x in xs) else None)
        fin = [x for x in per_draw if x is not None]
        # R14 (the coordinating session, 2026-11-29), beside R_B as coded: the mean over the conditions with an index,
        # with their number, and each condition without one and why; the mean |index| over R_B's conditions and draws
        # (each condition's mean |index| over the draws its value is the mean of, then the mean over the conditions)
        has = {c: v for c, v in values.items() if v is not None}
        abs_c = {c: float(np.mean([abs(x) for x in per[c] if x is not None])) for c in has}
        out[tool] = dict(per_condition=per, condition_values=values, left_out=why, conditions_without_a_value=no_value,
                         draws_defined={c: sum(v is not None for v in per[c]) for c in per},
                         R_B=R_B, per_draw_mean=per_draw, s_d=float(np.std(fin, ddof=1)) if len(fin) >= 2 else None,
                         per_draw_means_in_s_d=len(fin),
                         mean_abs_index=float(np.mean(list(abs_c.values()))) if R_B is not None else None,
                         beside_conditions_with_an_index=dict(
                             mean=float(np.mean(list(has.values()))) if has else None, conditions=len(has),
                             of=len(values), mean_abs_index=float(np.mean(list(abs_c.values()))) if abs_c else None,
                             without={c: '; '.join(f'draw {draws[k]}: {w}' for k, w in sorted(why[c].items()))
                                      or 'no draw' for c in no_value}),
                         coincide=coincide, coincidence_read={f'branch:{e}': c[1] for e, c in coinc.items()},
                         not_in_the_matrix=outside)
    return out


def branch_coincides(ds, end, draws):
    """Whether claim 3's branch condition of `end` coincides with the end cluster's draw (section 6.3: "where the two
    forms coincide, the condition counts once"), read once for the condition (the coordinating session's question on
    ef0be37a, 2026-11-29): from the snapshot, where it has its partition (benchmark/confirm/perturb.py's test: no Leiden
    cluster with more than half of its cells in the end), and from every draw's input manifest (coincides_with), which
    perturb.py writes from the same snapshot. Where they disagree the scorer stops (ScorerError, each reading named):
    the condition is counted once for every draw and every entrant, or for none. Returns (coincides, the readings)."""
    says = {}
    snap = getattr(ds, 'snapshot', None)
    if snap and os.path.exists(os.path.join(snap, 'partition.csv')):
        e = read_obs(snap)['end'].astype(str).to_numpy()
        leiden = pd.read_csv(os.path.join(snap, 'partition.csv'), keep_default_na=False)['leiden'].astype(str)
        leiden = leiden.to_numpy()
        if len(leiden) != len(e):
            raise ScorerError(f'{snap}: partition.csv and obs.csv have different numbers of cells')
        says['snapshot'] = not any((e[leiden == c] == end).mean() > 0.5 for c in np.unique(leiden))
    root = getattr(ds, 'inputs_root', None)
    for s in draws:
        man = os.path.join(root, f'branch_{quote_end(end)}_0.5_{s}@pca', 'manifest.json') if root else None
        if man and os.path.exists(man):
            with open(man) as fh:
                says[f'draw {s}'] = bool(json.load(fh).get('coincides_with'))
    if len(set(says.values())) > 1:
        raise ScorerError(f"claim 3, branch:{end}: whether the branch coincides with the end cluster's draw is read "
                          f"differently ({says}); the condition is counted neither once nor twice until this is read")
    return (next(iter(says.values())) if says else False), says


MIX_FRACTIONS = (0.75, 0.5, 0.25, 0.1)   # section 6.3: the thinned population's kept fractions, draws 0-2 (8.1)
MIX_DRAWS = range(3)
# the in vivo experiment's starting populations by cohort (section 14): benchmark/confirm/perturb.py's, which builds
# the mixing inputs (not imported here: it imports the input builders; benchmark/tests/test_mixing_index.py keeps the
# two the same)
MIX_POPULATIONS = {'A': 'Lin-Kit+Sca1hi', 'B': 'Lin-Kit+Sca1hi', 'LK': 'Lin-Kit'}


def mixing_cells(snapshot, rows, thinned, clone=None):
    """The scored cells of the scored population (section 6.3: the population with more scored clones, which the
    mixing inputs keep whole; the thinned population is named in each input's manifest): a mask of the truth's rows,
    each row's population read off the snapshot's cohort. With the rows' clones given, the thinned population is checked
    again from them: the other population has more scored clones (perturb.py's mix_mask decided it so), else the
    scorer stops."""
    obs = read_obs(snapshot)
    pos = Snapshot(snapshot).pos(rows)
    if (pos < 0).any():
        raise ScorerError('a scored cell is not in the snapshot')
    cohort = obs['cohort'].astype(str).to_numpy()[pos]
    unknown = sorted(set(cohort) - set(MIX_POPULATIONS))
    if unknown:
        raise ScorerError(f'cohorts without a starting population of section 14: {unknown}')
    pop = np.array([MIX_POPULATIONS[c] for c in cohort])
    if clone is not None:
        n = {p: len(set(np.asarray(clone)[pop == p].tolist())) for p in sorted(set(MIX_POPULATIONS.values()))}
        if thinned not in n or any(n[thinned] >= v for p, v in n.items() if p != thinned):
            raise ScorerError(f'the mixing inputs thin {thinned!r}, but the scored clones by population are {n}')
    return pop != thinned


def mixing_block(D, inputs, rows, clone):
    """The mixing ratio on the dataset whose runs hold mixing inputs (section 6.3; deviation 6): the thinned population
    named alike by every input's manifest (else the scorer stops) and checked from the scored clones, the scored
    population's cells, and mixing_index's table; None where the dataset has no mixing input."""
    root = D.runs_root
    if getattr(D, 'matrix', None) is not None:      # H1: the mixing inputs the matrix names, made or not
        mix = sorted(os.path.basename(f) for f in D.matrix if os.path.dirname(f) == os.path.normpath(root)
                     and os.path.basename(f).startswith('mix_'))
        for x in mix:                   # every run it names there, before any input is read: not made raises
            for tool in sorted(D.named(os.path.join(root, x))):
                D.not_made(x, tool)
    else:
        mix = [x for x in sorted(os.listdir(root)) if x.startswith('mix_')] if os.path.isdir(root) else []
    if not mix:
        return None
    thinned = {read_manifest(os.path.join(D.inputs_root, x)).get('mix_thinned_population') for x in mix}
    if len(thinned) != 1 or None in thinned:
        raise ScorerError(f'the mixing inputs name {sorted(map(str, thinned))} as the thinned population')
    th = thinned.pop()
    cells = mixing_cells(inputs, rows, th, clone)
    ents = mixing_index(D, cells)
    differ = [(t, f, d['perturbation']) for t, per in ents.items() for f, v in per.items() for d in v['draws']
              if d.get('fate_differs')]
    left = [x for x in differ if any(d['perturbation'] == x[2] and 'note' not in d and
                                     (d.get('covered_in_both') or 0) >= MIN_COVERED
                                     for d in ents[x[0]][x[1]]['draws'])]
    return dict(thinned_population=th, scored_cells=int(cells.sum()), entrants=ents,
                fate_choice_over_cells_with_a_reference_differs=dict(
                    draws=len(differ), which=differ, draws_left_by_section_6_1=len(left),
                    note='none' if not differ else 'the draws named (DEVIATIONS, reading 6: the fate kept as chosen)'),
                note='the raw index alone, reported apart for its one dataset and in no claim\'s verdict (deviation 6; '
                     'REPORT_NOTES: the mixing ratio\'s table on the in vivo experiment)')


def mixing_kept(D, tag):
    """The kept fraction of each end population (D.ends' order) in a mixing input: its manifest's end cells over the
    snapshot's (section 6.3: thinning one population thins every end population by the share of its cells it holds)."""
    man = read_manifest(os.path.join(D.inputs_root, tag))
    snap = Snapshot(D.snapshot)
    return np.array([man['end_cells'][e] / float((snap.end == e).sum()) for e in D.ends])


def mixing_draw(D, tag, tool, cells=None):
    """One draw of the mixing ratio (section 6.3) for an entrant: its run on the mixing input against its run at the
    defaults on the snapshot (rule 1 on each side, shares_at under deviation 7), over the scored cells of the scored
    population (cells: a mask of the truth's rows; every row where None) kept in the input and covered in both runs;
    the signed index of scores.mixing_response_index on the fate with the largest clone-weighted sum of absolute
    reference changes, the reference p'_k = p_k w_k / sum_j p_j w_j with w the end populations' kept fractions
    (mixing_kept), each clone counting once. The shares are read as returned (deviation 8: the mixing index keeps the
    value as returned). Returns the record: the runs, covered_in_both (over the population's scored cells kept),
    kept_fraction_by_end, mixing_index (None where undefined: no covered cell's reference change above 0.01) and its
    fate, or a note where a side has no run with an estimate. Beside (DEVIATIONS, readings 6 and 7, nothing
    conditioned): the fate the choice would take over all the population's scored cells with a reference in the run
    on all cells (fate_over_cells_with_a_reference, fate_differs); and, for an entrant whose rows are returned as is,
    the part of the index's denominator that the row sums alone give (the clone-weighted sum of |p_k / sum_j p_j - p_k|
    over the index's cells over the sum of their |p'_k - p_k|), the row-sum range over those cells, and the index with
    the reference that keeps each row's sum, p'_k = p_k w_k (sum_j p_j) / (sum_j p_j w_j)."""
    A, B = D.at(None, tool), D.at(tag, tool)
    rec = dict(perturbation=tag, tool=tool, run_all=A['run'], verdict_all=A['verdict'], run_perturbed=B['run'],
               verdict_perturbed=B['verdict'], **D.beside_notes(tag, None, tool, A, B))   # the root, near-singular
    if A['P'] is None or B['P'] is None:
        return dict(rec, note='no finished run with an estimate on one of the two sides')
    cells = np.ones(len(D.rows), bool) if cells is None else np.asarray(cells, bool)
    kept = B['kept'] & cells
    both = kept & np.all(np.isfinite(A['P']), 1) & np.all(np.isfinite(B['P']), 1)
    wk = mixing_kept(D, tag)
    rec.update(covered_in_both=float(both[kept].mean()) if kept.any() else 0.0, scored_cells_kept=int(kept.sum()),
               kept_fraction_by_end=dict(zip(D.ends, wk.tolist())), mixing_index=None, fate=None)
    cl = None if D.clone is None else np.asarray(D.clone)
    if both.any():
        idx, j = S.mixing_response_index(A['P'][both], B['P'][both], wk, clone=None if cl is None else cl[both])
        rec.update(mixing_index=float(idx) if np.isfinite(idx) else None, fate=D.ends[j])
        # reading 6, beside: the choice over every scored cell of the population with a reference in the run on all cells
        refd = cells & np.all(np.isfinite(A['P']), 1)
        p0 = A['P'][refd]
        w0 = np.ones(len(p0)) if cl is None else S.clone_weights(cl[refd])
        j0 = int(np.argmax((w0[:, None] * np.abs(S.mixing_reference(p0, wk) - p0)).sum(0)))
        rec.update(fate_over_cells_with_a_reference=D.ends[j0], fate_differs=bool(j0 != j))
        if tool_of(tool) in AS_RETURNED:      # reading 7, beside: rows returned as is, whatever their sums
            p, q = A['P'][both], B['P'][both]
            ref = S.mixing_reference(p, wk)
            rs = p.sum(1)
            use = np.abs(ref[:, j] - p[:, j]) > 0.01
            w = np.ones(int(use.sum())) if cl is None else S.clone_weights(cl[both][use])
            den = float((w * np.abs(ref[use, j] - p[use, j])).sum()) if use.any() else 0.0
            ref2 = p * wk[None, :] * rs[:, None] / (p * wk[None, :]).sum(1, keepdims=True)
            j2 = int(np.argmax(((np.ones(len(p)) if cl is None else S.clone_weights(cl[both]))[:, None]
                                * np.abs(ref2 - p)).sum(0)))
            idx2 = S.response_index(p[:, j2], q[:, j2], ref2[:, j2], 0.01, None if cl is None else cl[both])
            idx2j = S.response_index(p[:, j], q[:, j], ref2[:, j], 0.01, None if cl is None else cl[both])
            rec['rows_as_returned'] = dict(
                row_sum_part_of_the_denominator=(float((w * np.abs(p[use, j] / rs[use] - p[use, j])).sum()) / den
                                                 if den > 0 else None),
                row_sum_range=[float(rs[use].min()), float(rs[use].max())] if use.any() else None,
                index_with_the_row_sum_kept=float(idx2) if np.isfinite(idx2) else None,
                fate_with_the_row_sum_kept=D.ends[j2],
                index_with_the_row_sum_kept_on_the_fate_chosen=float(idx2j) if np.isfinite(idx2j) else None)
    return rec


def mixing_index(D, cells=None, fractions=MIX_FRACTIONS, draws=MIX_DRAWS, entrants=CLAIM23):
    """The mixing ratio's raw index on its one dataset (sections 6.1 and 6.3; deviation 6: the raw index alone, in no
    claim's verdict): per entrant and fraction, each draw's record (mixing_draw) and the fraction's value by section
    6.1's rules (draws_value: a draw left out where its run did not finish, it covers fewer than half of the scored
    cells it keeps, or its index is undefined; fewer than half of the draws left, no value); also each draw's mean of
    |index| beside."""
    out = {}
    for tool in entrants:
        per = {}
        for f in fractions:
            recs, cells_draws = [], []
            for s in draws:
                tag = f'mix_{f}_{s}@pca'
                if getattr(D, 'matrix', None) is not None:      # H1: by the list; a named run not made raises
                    if not D.in_matrix(tag, tool):
                        raise ScorerError(f'{tag}/{tool}: not in the matrix: the mixing index reads only the runs '
                                          f'the matrix names')
                    D.not_made(tag, tool)
                if not os.path.isdir(os.path.join(D.runs_root, tag)):
                    recs.append((None, None, 'no run'))
                    cells_draws.append(dict(perturbation=tag, note='no run'))
                    continue
                r = mixing_draw(D, tag, tool, cells)
                cells_draws.append(r)
                if 'note' in r:
                    recs.append((None, None, f"{r['note']} ({r.get('verdict_perturbed') or r.get('verdict_all')})"))
                else:
                    recs.append((r['mixing_index'], r['covered_in_both'], None))
            value, kept, why = draws_value(recs)
            left = [abs(v) for v in kept if v is not None]
            per[str(f)] = dict(value=value, per_draw=kept, left_out=why, draws=cells_draws,
                               draws_defined=len(left),
                               mean_abs=float(np.mean(left)) if left and value is not None else None)
            rk = [d['rows_as_returned']['index_with_the_row_sum_kept'] for d, v in zip(cells_draws, kept)
                  if v is not None and d.get('rows_as_returned')
                  and d['rows_as_returned']['index_with_the_row_sum_kept'] is not None]
            if any(d.get('rows_as_returned') for d in cells_draws):      # reading 7, beside the fraction's value
                per[str(f)]['row_sum_kept_mean'] = float(np.mean(rk)) if rk and value is not None else None
        out[tool] = per
    return out


# The cytokine experiment's media (section 14; benchmark/staged/real_plan.py's MEDIA, kept the same by
# test_cytokine_slope), each with its snapshot at L (inputs/C2_<medium>_12000) and claim 3's entrants' runs
# (staged/real/C2/medium_<medium>/)
CYTOKINE = 'C2'
MEDIA = ('full cocktail', 'Epo', 'G-csf', 'M-csf', 'SCF')
MIN_CLONES = 50                    # section 2.3, point 3: the minimum number of analysed clones


def _footing(P, idx):
    """A run's rows over the shared fates divided by their sum there (DEVIATIONS, reading 4): every entrant alike,
    rows returned as is included, nothing clipped; a row whose sum there is not positive, or with a value there that
    is not finite, is a cell without an estimate in the pair (NaN)."""
    Q = np.asarray(P, float)[:, idx]
    tot = Q.sum(1)
    ok = np.all(np.isfinite(Q), 1) & (tot > 0)
    out = np.full(Q.shape, np.nan)
    out[ok] = Q[ok] / tot[ok, None]
    return out


def _variance_over(strata, idx):
    """Section 5.2's estimator within strata with the plug-in rule for a one-cell stratum (scores.
    correction_strata_plugin's, the same where idx is every fate), each composition over the medium's own fates and the
    sum over the fates idx alone: the correction of the pooled slope beside the analysis (reading 4), so that it differs
    from the analysis in the footing alone."""
    mats = [np.asarray(c, float) for c in strata.values()]
    n_s = np.stack([m.sum(1) for m in mats], 1)
    n = n_s.sum(1)
    pooled = np.sum(mats, axis=0)
    ybar = np.divide(pooled, n[:, None], out=np.zeros_like(pooled), where=n[:, None] > 0)
    v_pool = np.divide((ybar * (1 - ybar))[:, idx].sum(1) * n, n - 1, out=np.zeros(len(n)), where=n > 1)
    out = np.zeros(len(n))
    for j, m in enumerate(mats):
        ns = n_s[:, j]
        ok, one = ns >= 2, ns == 1
        y = np.divide(m, ns[:, None], out=np.zeros_like(m), where=ns[:, None] > 0)
        term = np.zeros(len(n))
        term[ok] = (ns[ok] / n[ok]) ** 2 * (y[ok] * (1 - y[ok]))[:, idx].sum(1) / (ns[ok] - 1)
        term[one] = (1.0 / n[one]) ** 2 * v_pool[one]
        out += term
    return out


def media_pair(ta, tb, Pa, Pb):
    """R_P for one pair of media a and b (section 9.3; DEVIATIONS, reading 4, the coordinating session's ruling of
    2026-11-29 on section 2.5's "a pair of media is compared over the fates they share"). ta, tb: each medium's truth at
    the primary minimum (score.truth with its medium: rows in the full file's numbering, counts over its own fates,
    clone_key_of_row, strata_counts); Pa, Pb: an entrant's shares at those rows over each medium's ends (shares_at's P).
    Over the fates both media share: each run's rows divided by their sum there (_footing); each clone's later cells
    counted over the shared fates in each medium, the day-2 cells kept whose clones have at least the primary minimum
    there in both media (the rule of 50 stays on each medium alone, with its own count); scores.cytokine_slope over
    those cells (each clone counting once, the correction within each medium's strata over the shared fates). Beside,
    marked so: the slope pooled over the shared fates without renormalising (the shares as stored over each medium's
    ends, the compositions over each medium's own fates), over the cells the analysis uses and with its correction
    within strata (each composition over the medium's own fates, the sum over the shared fates: _variance_over), so
    that it differs from the analysis in the footing alone; and each medium's own count of clones and cells. Returns
    the record."""
    S_ = [e for e in ta['ends'] if e in tb['ends']]
    ia, ib = [ta['ends'].index(e) for e in S_], [tb['ends'].index(e) for e in S_]
    rows = np.intersect1d(ta['rows'], tb['rows'])
    pos_a = {int(r): i for i, r in enumerate(ta['rows'])}
    pos_b = {int(r): i for i, r in enumerate(tb['rows'])}
    xa, xb = np.array([pos_a[int(r)] for r in rows], int), np.array([pos_b[int(r)] for r in rows], int)
    if not np.array_equal(np.asarray(ta['clone_key_of_row'])[xa], np.asarray(tb['clone_key_of_row'])[xb]):
        raise ScorerError('the cytokine pair: a day-2 cell in two media with different clones')
    ca, cb = np.asarray(ta['counts'], float)[xa][:, ia], np.asarray(tb['counts'], float)[xb][:, ib]
    keep = (ca.sum(1) >= PRIMARY) & (cb.sum(1) >= PRIMARY)          # the minimum over the shared fates, in each
    keys = np.asarray(ta['clone_key_of_row'])[xa][keep]
    sa = {k: np.asarray(v, float)[xa][keep][:, ia] for k, v in ta['strata_counts'].items()}
    sb = {k: np.asarray(v, float)[xb][keep][:, ib] for k, v in tb['strata_counts'].items()}
    qa, qb = _footing(np.asarray(Pa, float)[xa][keep], ia), _footing(np.asarray(Pb, float)[xb][keep], ib)
    res = S.cytokine_slope(qa, qb, ca[keep], cb[keep], clone=keys, strata_a=sa, strata_b=sb)
    out = dict(fates=S_, clones=int(len(np.unique(keys))), cells=int(keep.sum()),
               own_count=dict(a=dict(medium=ta.get('medium'), clones=ta['scored_clones'], cells=ta['scored_cells']),
                              b=dict(medium=tb.get('medium'), clones=tb['scored_clones'], cells=tb['scored_cells'])),
               slope=res['slope'] if np.isfinite(res['slope']) else None,
               slope_uncorrected=res['slope_uncorrected'] if np.isfinite(res['slope_uncorrected']) else None,
               cells_used=res['cells'], clones_used=res['clones'])
    if out['slope'] is None:                         # why the pair has no slope (the coordinating session, 2026-11-29)
        out['why'] = ('no day-2 cell with an estimate in both media among the clones that meet the minimum' if
                      not res['cells'] else f"the corrected denominator not above 0 (the uncorrected slope "
                                            f"{out['slope_uncorrected']})")
    # beside (reading 4): pooled over the shared fates without renormalising, on the analysis's cells and correction
    na, nb = np.asarray(ta['counts'], float)[xa][keep], np.asarray(tb['counts'], float)[xb][keep]
    ya, yb = (na / na.sum(1, keepdims=True))[:, ia], (nb / nb.sum(1, keepdims=True))[:, ib]
    pa, pb = np.asarray(Pa, float)[xa][keep][:, ia], np.asarray(Pb, float)[xb][keep][:, ib]
    use = np.all(np.isfinite(qa), 1) & np.all(np.isfinite(qb), 1)      # the cells the analysis uses
    pooled = None
    if use.any():
        w = S.clone_weights(keys[use])
        va = _variance_over({k: np.asarray(v, float)[xa][keep] for k, v in ta['strata_counts'].items()}, ia)
        vb = _variance_over({k: np.asarray(v, float)[xb][keep] for k, v in tb['strata_counts'].items()}, ib)
        dp, dy = (pb - pa)[use], (yb - ya)[use]
        den = (w * (dy * dy).sum(1)).sum() - (w * (va[use] + vb[use])).sum()
        pooled = float((w * (dp * dy).sum(1)).sum() / den) if den > 0 else None
    out['beside'] = dict(pooled_without_renormalising=pooled,
                         note='beside, not the analysis: the shares as stored over each medium\'s ends and the '
                              'compositions over each medium\'s fates, not renormalised over the shared fates')
    return out


def cytokine_block(entrants=CLAIM23, matrix=None):
    """R_P on the cytokine experiment (section 9.3): each medium with at least two fates and MIN_CLONES analysed clones
    at the primary minimum on its own (its truth's count; Epo and SCF enter no estimate, printed with their counts),
    each pair of such media by media_pair for every entrant (its runs on each medium by rule 1, shares_at under
    deviation 7), the entrant's R_P the mean over all of the dataset's pairs, none where a pair lacks a slope (R14's
    form, the coordinating session, 2026-11-29; the mean over the pairs with a slope beside, with each pair without one
    and why; the pairs not independent: no interval of its own), each run's stored-rows note beside (the near-singular
    note of an entrant whose rows are returned as is). matrix: C2's matrix_runs (H1): a medium's run it names with no
    folder, or on a snapshot not built, is not made (NotAResultYet); None for no list."""
    from itertools import combinations
    media, why, named = {}, {}, {}
    for med in MEDIA if matrix is not None else ():  # H1: every medium's run the matrix names, made, before any is
        runs = os.path.join(PATHS['runs'], CYTOKINE, f"medium_{med.replace(' ', '_')}")   # read (those entering no
        nm = matrix.get(os.path.normpath(runs), frozenset())                             # estimate too)
        for tool in sorted(nm):
            absent(runs, tool, nm)
    for med in MEDIA:
        slug = med.replace(' ', '_')
        inputs = os.path.join(PATHS['inputs'], f'{CYTOKINE}_{slug}_{L}')
        runs = os.path.join(PATHS['runs'], CYTOKINE, f'medium_{slug}')
        named[med] = None if matrix is None else matrix.get(os.path.normpath(runs), frozenset())
        if not os.path.exists(os.path.join(inputs, 'manifest.json')):
            if named[med]:
                raise NotAResultYet(f'{runs}: not made: the snapshot of the medium {med} is not built and the matrix '
                                    f'names its runs (H1)')
            why[med] = 'its snapshot is not built'
            continue
        t = truth(CYTOKINE, PRIMARY, medium=med)
        if len(t['ends']) < 2 or t['scored_clones'] < MIN_CLONES:
            why[med] = f"{t['scored_clones']} analysed clones and {len(t['ends'])} fates: no estimate (section 2.5)"
            continue
        media[med] = (t, inputs, runs)
    pairs = list(combinations([m for m in MEDIA if m in media], 2))
    out = dict(media_in=list(media), media_out=why, pairs=[list(p) for p in pairs], entrants={})
    for tool in entrants:
        recs, notes = {}, {}
        shares = {}
        for med, (t, inputs, runs) in media.items():
            ch = shares_named(inputs, runs, tool, t['rows'], t['ends'], named[med])
            shares[med] = ch
            if tool_of(tool) in AS_RETURNED and ch['run']:       # the rows as stored beside the footing (reading 4)
                snap = Snapshot(inputs)
                notes[med] = dict(stored_rows=stored_rows_note(runs, ch['run'], t['ends'], snap.n, snap.pos(t['rows'])),
                                  near_singular=near_singular_note(runs, ch['run'], t['ends'], snap.n))
        for a, b in pairs:
            Pa, Pb = shares[a]['P'], shares[b]['P']
            key = f'{a} | {b}'
            if Pa is None or Pb is None:
                recs[key] = dict(slope=None, why='no run with an estimate in one of the two media (rule 2)')
                continue
            recs[key] = media_pair(media[a][0], media[b][0], Pa, Pb)
        # R_P in R14's form (the coordinating session, 2026-11-29): the mean over all of the dataset's pairs, none
        # where a pair lacks a slope, so that every entrant's R_P is over the same pairs; beside, the mean over the
        # pairs with a slope, their number, and each pair without one with why
        slopes = [r['slope'] for r in recs.values() if r.get('slope') is not None]
        lack = {k: r.get('why') for k, r in recs.items() if r.get('slope') is None}
        out['entrants'][tool] = dict(pairs=recs, R_P=float(np.mean(slopes)) if slopes and not lack else None,
                                     beside_pairs_with_a_slope=dict(mean=float(np.mean(slopes)) if slopes else None,
                                                                    pairs=len(slopes), of=len(recs), without=lack),
                                     pairs_with_a_slope=len(slopes), runs={m: shares[m]['run'] for m in shares},
                                     stored_rows_note=notes or None)
    out['pairs_without_a_slope_for_every_entrant'] = [
        f'{a} | {b}' for a, b in pairs if out['entrants'] and all(
            e['pairs'][f'{a} | {b}'].get('slope') is None for e in out['entrants'].values())]
    if out['pairs_without_a_slope_for_every_entrant']:
        out['note'] = (f"{', '.join(out['pairs_without_a_slope_for_every_entrant'])}: no slope for any entrant, so no "
                       f"entrant has an R_P; the means over the pairs with a slope (beside) are what the table shows")
    return out


# The settings grid (notes/benchmark/SETTINGS_GRID.md): its datasets and each entrant's settings beyond the defaults
# (setting 1), in the grid's order, as benchmark/staged/real_plan.py's GRID and GRID_IDS run them (the drivers' module
# is not imported here; benchmark/tests/test_grid_scores.py keeps the two the same)
GRID_DATASETS = ('celltag', 'larry', 'C2', 'C5', 'C3')
GRID_IDS = dict(
    cellrank=('CR-2', 'CR-3', 'CR-4', 'CR-5'), palantir=('PAL-2', 'PAL-3', 'PAL-4', 'PAL-5'),
    pba=('PBA-A1', 'PBA-A2'), fatecompass=('FC-2',), statot=('STOT-2', 'STOT-3', 'STOT-A1', 'STOT-A2'),
    stemnet=('STEM-2', 'STEM-3'), slingshot=tuple(f'SL-{k}' for k in range(2, 10)),
    scrl=('SCRL-2', 'SCRL-3', 'SCRL-4', 'SCRL-5'), moscot=tuple(f'MOS-{k}' for k in range(2, 9)),
    wot=('WOT-2', 'WOT-3', 'WOT-4', 'WOT-5'), prescient=('PRE-2', 'PRE-3'))
GRID_DEFAULT = {t: f'{c}-1' for t, c in (('cellrank', 'CR'), ('palantir', 'PAL'), ('pba', 'PBA'), ('fatecompass', 'FC'),
                                        ('statot', 'STOT'), ('stemnet', 'STEM'), ('slingshot', 'SL'),
                                        ('scrl', 'SCRL'), ('moscot', 'MOS'), ('wot', 'WOT'), ('prescient', 'PRE'))}


def grid_runs(ds):
    """The settings grid's runs that the drivers' plan names on ds (benchmark/staged/real_plan.py's grid: every entrant
    at each of its settings beyond the defaults, <tool>_<id> in grid/<ds>/; benchmark/tests/test_grid_scores.py keeps the
    two the same), or None for a dataset outside the grid. As H1 holds for the matrix's runs (the coordinating session,
    2026-11-30): a named grid run without a folder is not made, never an outcome."""
    if ds not in GRID_DATASETS:
        return None
    return frozenset(f'{tool}_{sid}' for tool in ENTRANTS for sid in GRID_IDS[tool])


def grid_final(runs, name, ch):
    """Whether a setting's row is its result (SETTINGS_GRID.md: a setting that does not finish has no score; one not
    yet run, whose remedy is not yet made, or over its limit while sharing the machine has no result yet): its own
    run's record is a result and, where rule 1 makes its remedy stand (ch: shares_at's record), the remedy's too.
    Returns (bool, why not)."""
    ok, why = result_yet(runs, name)
    if not ok:
        return False, f'{name}: {why}'
    rem = ch.get('remedy')
    if rem and rem.get('stands'):
        ok, why = result_yet(runs, rem['run'])
        if not ok:
            return False, f"{rem['run']} (its remedy, which rule 1 makes stand): {why}"
    return True, None


def grid_rows(acc, inputs, defaults, grid, sel=None, entrants=ENTRANTS, named=None):
    """Every entrant's settings on one snapshot, in the grid's order (SETTINGS_GRID.md): setting 1 its run at the
    defaults (in `defaults`), each other its run under its own name (<tool>_<id> in `grid`), rule 1 by that name (the
    setting's remedied run, <remedy>_<id>, where its run stopped at the tool's own check or left an end without a
    terminal state; shares_at, read under deviation 7); each scored over the truth's rows of acc, or over sel
    (Accuracy.score, every row given, a cell without an estimate filled with the floor there: a setting whose run did
    not finish, or gives no estimate for any of the rows, has no score, rule 2). Each row keeps rule 1's record (the
    remedy, whether it stands and why, with the tool's own message) and whether it is the setting's result yet
    (grid_final). named: the plan's list of the grid's runs in `grid` (grid_runs; None: no list, as before). With it, a
    named setting's run without a folder raises NotAResultYet ('not made'), and so does rule 1's remedy of a setting
    where it stands and has no folder: never an outcome (the coordinating session, 2026-11-30); a run whose record is
    not yet its result stays a row not yet one (H4: no range). Returns {entrant: [dict(setting, run, verdict, verdicts,
    remedy, result, not_yet, scores or None)]}."""
    out = {}
    for tool in entrants:
        rows = []
        for sid in (GRID_DEFAULT[tool],) + GRID_IDS[tool]:
            folder, name = (defaults, tool) if sid == GRID_DEFAULT[tool] else (grid, f'{tool}_{sid}')
            listed = named is not None and sid != GRID_DEFAULT[tool]
            if listed:
                absent(grid, name, named)           # the plan's list: a named run without a folder is not made
            try:
                ch = shares_at(inputs, folder, name, acc.t['rows'], acc.ends)
            except NotAResultYet as e:              # its run or its remedy not yet a result: no score (finding F1)
                rem = getattr(e, 'remedy', None)
                if listed and rem and rem.get('stands') and not os.path.isdir(os.path.join(folder, rem['run'])):
                    raise                           # rule 1's remedy stands and is not made: not made, as above
                rows.append(dict(setting=sid, run=None, verdict=str(e), verdicts={}, remedy=getattr(e, 'remedy', None),
                                 result=False, not_yet=str(e), scores=None))
                continue
            r = acc.score(ch['P'], sel) if ch['P'] is not None else None
            if r is not None:
                r.pop('_per_clone_score', None)
            final, why = grid_final(folder, name, ch)
            rows.append(dict(setting=sid, run=ch['run'], verdict=ch['verdict'], verdicts=ch['verdicts'],
                             remedy=ch.get('remedy'), result=final, not_yet=why, scores=r,
                             **grid_row_notes(acc, folder, ch['run'], tool)))
        out[tool] = rows
    return out


MARGINAL_STAMP = 'coupling done; marginal errors'


def statot_marginal_errors(runs, name):
    """StaTOT's own marginal errors as its run stamps them (benchmark/stageb/include/statot/run.py: the largest error
    of the coupling's row sums and of its column sums against the marginals), the last stamp in its log, or None."""
    path = os.path.join(runs, name, 'run.log')
    if not os.path.exists(path):
        return None
    hits = [x for x in open(path, errors='replace').read().splitlines() if MARGINAL_STAMP in x]
    if not hits:
        return None
    vals = hits[-1].split(MARGINAL_STAMP, 1)[1].split()
    try:
        return dict(rows=float(vals[0]), columns=float(vals[1]))
    except (IndexError, ValueError):
        return None


def grid_row_notes(acc, runs, run, tool):
    """G7 (the coordinating session, 2026-11-29): a grid row carries the notes every other as-returned row carries (the
    stored rows zero for every end among the scored cells and the range of the other rows' sums, stored_rows_note; the
    near-singular note, near_singular_note), and StaTOT's rows its own marginal errors; beside, deciding nothing."""
    if not run:
        return {}
    out = {}
    if tool_of(tool) in AS_RETURNED:
        out['stored_rows'] = stored_rows_note(runs, run, acc.ends, acc.snap.n, acc.r)
        out['near_singular'] = near_singular_note(runs, run, acc.ends, acc.snap.n)
    if tool_of(tool) == 'statot':
        out['marginal_errors'] = statot_marginal_errors(runs, run)
    return out


def grid_tuned(rows):
    """Each entrant's tuned setting (SETTINGS_GRID.md, 'What the grid is for'): the setting with the highest skill
    among those with a score (a setting that does not finish has no skill there and cannot be the tuned setting);
    where settings tie, the first in the grid's order (the defaults first). rows: grid_rows' result on the culture's
    development half. Returns {entrant: dict(setting, skill, settings_with_a_skill) or dict(setting=None, why)}."""
    out = {}
    for tool, rs in rows.items():
        waiting = [r['setting'] for r in rs if r.get('result') is False]
        if waiting:                                  # H4: no tuned setting, and no margin, while one is not yet a result
            out[tool] = dict(setting=None, runner_up=None, margin_to_the_runner_up=None,
                             why=f"not chosen: {', '.join(waiting)} not yet a result (write_grid_tuned refuses too)")
            continue
        scored = [(r['setting'], r['scores']['skill']) for r in rs
                  if r['scores'] is not None and r['scores'].get('skill') is not None
                  and np.isfinite(r['scores']['skill'])]
        if not scored:
            out[tool] = dict(setting=None, why='no setting with a skill on the culture\'s development half')
            continue
        best = max(v for _, v in scored)
        chosen = next(s for s, v in scored if v == best)
        rest = [(s, v) for s, v in scored if s != chosen]
        second = max(rest, key=lambda x: x[1]) if rest else None   # the first of the runner-ups in the grid's order
        out[tool] = dict(setting=chosen, skill=float(best), settings_with_a_skill=len(scored), of=len(rs),
                         runner_up=None if second is None else second[0],
                         margin_to_the_runner_up=None if second is None else float(best - second[1]),
                         tie=bool(second is not None and second[1] == best))
    return out


def grid_range(rows):
    """Each entrant's sensitivity to its settings on one snapshot (SETTINGS_GRID.md): the range of its skill over the
    settings with a score, with the settings at each end."""
    out = {}
    for tool, rs in rows.items():
        waiting = [r['setting'] for r in rs if r.get('result') is False]
        if waiting:                                  # H4: no range while a setting is not yet its result
            out[tool] = dict(range=None, settings_with_a_skill=None, of=len(rs),
                             why=f"not printed: {', '.join(waiting)} not yet a result")
            continue
        sk = [(r['setting'], r['scores']['skill']) for r in rs if r['scores'] is not None
              and r['scores'].get('skill') is not None and np.isfinite(r['scores']['skill'])]
        out[tool] = (dict(low=min(sk, key=lambda x: x[1]), high=max(sk, key=lambda x: x[1]),
                          range=float(max(v for _, v in sk) - min(v for _, v in sk)), settings_with_a_skill=len(sk),
                          of=len(rs)) if sk else dict(range=None, settings_with_a_skill=0, of=len(rs)))
    return out


GRID_TUNED = os.path.join(CONFIRM, 'grid_tuned.json')     # the culture's tuned settings, frozen for every other data


def development_rows(t):
    """The rows of the discovery truth t of the culture whose clones are in the development half (section 3.5): the
    earlier split of the culture's clones, extended by the same rule to the clones that meet the primary minimum but
    not 5 (score_dryrun.DEV_CLONES_EXTENDED below the minimum of 5, else DEV_CLONES), as the dry runs read it."""
    dev_file = SD.DEV_CLONES_EXTENDED['larry'] if t['rule']['min_later'] < 5 else SD.DEV_CLONES['larry']
    with open(dev_file) as fh:
        dev = set(int(c) for c in json.load(fh)['development'])
    return np.flatnonzero(np.isin(np.asarray(T.read_obs('larry')['clone'])[t['rows']], sorted(dev)))


def grid_dev():
    """The settings grid on the discovery data (SETTINGS_GRID.md; no run of the confirmation data is read): the
    culture's tuned settings, from each setting's skill at the primary minimum over the development half of its clones
    (section 3.5, development_rows) in its snapshot at L (setting 1: the run at the defaults there, stage C's; the
    others the grid's runs in results/benchmark/staged/grid/larry), and CellTag's grid over its scored cells beside;
    each with every setting's scores and each entrant's range. Written to GRID_TUNED, frozen for every other
    dataset."""
    out = dict(rule='the highest skill at the primary minimum on the culture\'s development half at L; ties: the first '
                    'in the grid\'s order (the defaults first); a setting without a skill cannot be tuned')
    for ds in ('larry', 'celltag'):
        t = T.load(ds, PRIMARY)
        folder = os.path.join(ROOT, 'results', 'benchmark', 'stageb', 'perturbed', ds, f'limit_{L}_0@pca')
        snap = Snapshot(folder)
        r = snap.pos(t['rows'])
        y = t['counts'] / t['counts'].sum(1, keepdims=True)
        acc = Accuracy(t, snap, T.clone_reference(snap.array('pca50.npy')[r], y, t['clone_of_row']))
        defaults = os.path.join(ROOT, 'results', 'benchmark', 'stageb', 'dryrun', ds, 'perturbed', f'limit_{L}_0@pca')
        if ds == 'larry':
            out[ds], out['tuned'] = grid_halves(acc, folder, defaults, os.path.join(STAGED, 'grid', ds),
                                                development_rows(t),
                                                named=matrix_listed(f'{ds}: the settings grid', grid_runs(ds)))
        else:                                       # M3 (2026-11-30): the plan's list through the guard, never None
            rows = grid_rows(acc, folder, defaults, os.path.join(STAGED, 'grid', ds),
                             named=matrix_listed(f'{ds}: the settings grid', grid_runs(ds)))
            out[ds] = dict(scored_cells=int(len(t['rows'])), over='every scored cell', range=grid_range(rows),
                           rows=rows)
    return out


def grid_halves(acc, inputs, defaults, grid, dev, named=None):
    """The culture's grid over both halves of its clones, from the same runs (G5, the coordinating session,
    2026-11-29): over the development half (dev: positions into the truth's rows), the half the tuned setting is chosen
    on (grid_tuned), and beside it over the other half, with each entrant's range there and its tuned setting's skill
    there (deciding nothing); named: the plan's list, as grid_rows reads it. Returns (the block, the tuned
    settings)."""
    rows = grid_rows(acc, inputs, defaults, grid, dev, named=named)
    other = np.setdiff1d(np.arange(len(acc.t['rows'])), dev)
    rows_o = grid_rows(acc, inputs, defaults, grid, other, named=named)
    tuned = grid_tuned(rows)
    for tool, tu in tuned.items():
        r = next((x for x in rows_o.get(tool, []) if x['setting'] == tu.get('setting')), None)
        tu['skill_on_the_other_half'] = None if r is None or r['scores'] is None else r['scores'].get('skill')
    block = dict(scored_cells=int(len(dev)), over='the development half of the clones, the half the tuned setting is '
                 'chosen on', range=grid_range(rows), rows=rows,
                 other_half=dict(scored_cells=int(len(other)), over='the other half of the clones (not the half the '
                                 'tuned setting is chosen on)', range=grid_range(rows_o), rows=rows_o))
    return block, tuned


def write_grid_tuned(res, path=None):
    """Freezes the culture's tuned settings (score.py grid; grid_dev's result), with the time they were chosen. Refused
    while a setting's row on the culture is not yet its result (grid_final: a setting not yet run, a remedy that rule 1
    makes stand not yet made, a run over its limit while sharing the machine), and refused where a choice already
    written differs from this one (frozen once made); the same choice is left as written. Returns the record."""
    import time
    path = path or GRID_TUNED
    waiting = [f"{tool} {r['setting']}: {r['not_yet']}" for tool, rs in res['larry']['rows'].items() for r in rs
               if not r['result']]
    if waiting:
        raise ScorerError('the tuned settings are not chosen while a setting on the culture has no result yet: ' +
                          '; '.join(waiting))
    rec = json.loads(json.dumps(jsonable(res)))
    if os.path.exists(path):
        with open(path) as fh:
            old = json.load(fh)
        if old.get('tuned') != rec['tuned']:
            raise ScorerError(f'{path}: the tuned settings were chosen at {old.get("chosen_at")} and differ from '
                              f'these; a frozen choice is not replaced')
        return old
    rec['chosen_at'] = time.strftime('%Y-%m-%d %H:%M:%S %Z')
    tmp = path + '.tmp'
    with open(tmp, 'w') as fh:
        json.dump(rec, fh, indent=1)
    os.replace(tmp, path)
    return rec


def grid_block(acc, inputs, ds):
    """The settings grid on a confirmation dataset at the primary minimum (SETTINGS_GRID.md): every setting's scores
    over the scored cells, each entrant's range, and its tuned setting's row beside its defaults' (the culture's
    tuned settings, GRID_TUNED, frozen; none read where the file is not written)."""
    rows = grid_rows(acc, inputs, os.path.join(PATHS['timed'], ds), os.path.join(STAGED, 'grid', ds),
                     named=matrix_listed(f'{ds}: the settings grid', grid_runs(ds)))   # the plan's list
    out = dict(range=grid_range(rows), rows=rows)
    if os.path.exists(GRID_TUNED):
        with open(GRID_TUNED) as fh:
            tuned = json.load(fh)['tuned']
        out['tuned'] = {tool: dict(setting=tuned[tool]['setting'],
                                   row=next((r for r in rows[tool] if r['setting'] == tuned[tool]['setting']), None))
                        for tool in rows if tool in tuned}
    else:
        out['tuned'] = 'not yet chosen (score.py grid)'
    return out


def claim3_variance(ds, res3, draws=range(3), reps=REPS, seed=0):
    """R_B's variance for the weighted summary beside claim 3's real-data estimates (sections 6.3, 7 and 9.3), per
    entrant: SE_c^2 + s_d^2 / n, s_d claim3's (over the per-draw means over the conditions, n of them defined); SE_c^2
    the variance of R_B over `reps` bootstrap draws of the scored cells' clones (seed 0) with the draws held fixed:
    each condition's response index in each draw left at the point estimate recomputed with every cell counted as often
    as its clone is drawn (each cell keeping its point weight, 1 over its clone's cells among those the index uses, as
    scores.response_index weights them), each condition's value the mean over those draws, R_B the mean over the
    conditions. In tier 2 (no clones) s_d^2 / n. A bootstrap draw with an undefined index gives no SE_c. At one weight
    per clone each index is the point estimate's, which is checked. res3: claim3's result."""
    draws = list(draws)
    out = {}
    clone = None if ds.clone is None else np.asarray(ds.clone)
    if clone is not None:
        uc, inv = np.unique(clone, return_inverse=True)
        nc = len(uc)
        idx = np.random.default_rng(seed).integers(0, nc, (reps, nc))
        counts = np.zeros((reps + 1, nc))              # row 0: one weight per clone, the point estimate
        counts[0] = 1.0
        np.add.at(counts, (1 + np.repeat(np.arange(reps), nc), idx.ravel()), 1.0)
    for tool, r in res3.items():
        fin = [x for x in r['per_draw_mean'] if x is not None]
        within = (r['s_d'] ** 2 / len(fin)) if r['s_d'] is not None and fin else None
        rec = dict(R_B=r['R_B'], s_d=r['s_d'], draws_defined=len(fin))
        if r['R_B'] is None:
            out[tool] = dict(rec, SE_c=None, variance=None, why='no R_B')
            continue
        if clone is None:
            out[tool] = dict(rec, SE_c=None, variance=within, why='tier 2: s_d^2 / n')
            continue
        values = []
        for key, per in r['per_condition'].items():
            form, end = key.split(':', 1)
            idxs = []
            for k, v in enumerate(per):
                if v is None:
                    continue
                tag = f"{form}_{quote_end(end)}_0.5_{draws[k]}@pca"
                A, B = ds.at(None, tool), ds.at(tag, tool)
                j = ds.ends.index(end)
                f = ds.kept_fraction(tag, end)[0]
                a, b = A['P'], B['P']
                _, use, ref = depletion_cells(A, B, j, f)       # deviation 8's one place, as compare reads it
                d_ref = np.zeros(len(a))
                d_ref[use] = ref - a[use, j]
                keep = use & (np.abs(d_ref) > 0.01)
                w = np.zeros(len(a))
                w[keep] = S.clone_weights(clone[keep])
                num = _clone_sums(inv, nc, np.where(keep, w * np.sign(d_ref) * np.nan_to_num(b[:, j] - a[:, j]), 0.0))
                den = _clone_sums(inv, nc, np.where(keep, w * np.abs(d_ref), 0.0))
                with np.errstate(invalid='ignore', divide='ignore'):
                    ib = np.where(counts @ den > 0, (counts @ num) / (counts @ den), np.nan)
                if not abs(ib[0] - v) <= 1e-9 * max(1.0, abs(v)):
                    raise ScorerError(f'claim 3: {tool}, {tag}: the bootstrap at one weight per clone gives {ib[0]!r}, '
                                      f'the point estimate {v!r}')
                idxs.append(ib)
            values.append(np.mean(idxs, axis=0))
        Rb = np.mean(values, axis=0)
        if not abs(Rb[0] - r['R_B']) <= 1e-9 * max(1.0, abs(r['R_B'])):
            raise ScorerError(f'claim 3: {tool}: R_B at one weight per clone {Rb[0]!r}, the point estimate {r["R_B"]!r}')
        Rb = Rb[1:]
        bad = int(np.isnan(Rb).sum())
        if bad:
            out[tool] = dict(rec, SE_c=None, variance=None, bootstrap_draws=reps, bootstrap_draws_undefined=bad,
                             why='bootstrap draws with an undefined index')
            continue
        var_c = float(np.var(Rb, ddof=1))
        out[tool] = dict(rec, SE_c=float(np.sqrt(var_c)), variance=var_c + within if within is not None else None,
                         bootstrap_draws=reps, bootstrap_draws_undefined=0,
                         ci95_clones_draws_held_fixed=[float(x) for x in S.percentile_interval(Rb, 0.95)])
    return out


C2_MIN_COVERAGE = 0.5        # section 9.2: an entrant's coverage of the earliest third, at least one half
C2_TIERS = ('1', '1 beside')  # section 9.2: tier 1 (C7, beside the verdict, is computed beside)


def c2_block_text(P, y, mhat, clone, early, seed=0, reps=REPS):
    """Section 5.7's quantities of one entrant over its covered cells in the earliest third (early: the earliest third
    of the cells scored), as score_dryrun.c2_block computes them (each cell weighted by 1 over its clone's covered cells
    there; the reading of the first four intervals, scores.c2_reading; each quantity's undefined draws at minus and plus
    infinity, section 5.7's rule), but with the text's draws (finding F4, the coordinating session, 2026-11-29): the
    bootstrap draws all of the earliest third's clones (seed 0), the draws claim2_bootstrap gives D and E, an entrant's
    quantities in a draw being those of its covered cells among the drawn clones (a clone drawn several times
    contributing each copy with its own weights), and a draw holding none of them undefined. Stage B's c2_block drew
    the covered clones only; its file is left as it is. The floor of 10 covered cells (fewer: no block) is the fixed
    version's (score_dryrun.c2_block at e3d4be8); neither the protocol nor a deviation names it."""
    P = np.asarray(P, float)
    ea = np.flatnonzero(early)
    sub = ea[np.all(np.isfinite(P[ea]), 1)]
    if len(sub) < 10:
        return None
    uc = np.unique(clone[ea])
    cl = clone[sub]
    w = S.clone_weights(cl)
    at = np.searchsorted(uc, cl)
    members = [np.flatnonzero(at == j) for j in range(len(uc))]
    Ps, ys, ms = P[sub], y[sub], mhat[sub]
    point = SD.c2_quantities(Ps, ys, ms, w)
    vals = np.full((reps, len(SD.C2_NAMES)), np.nan)
    for i, d in enumerate(np.random.default_rng(seed).integers(0, len(uc), (reps, len(uc)))):
        idx = np.concatenate([members[j] for j in d])
        if len(idx):
            vals[i] = SD.c2_quantities(Ps[idx], ys[idx], ms[idx], w[idx])
    lo, hi = S.percentile_interval(vals, 0.95, 'unbounded')
    out = dict(cells=int(len(sub)), clones=int(len(np.unique(cl))), clones_drawn=int(len(uc)),
               draws='all of the earliest third\'s clones, the draws of D and E (finding F4)',
               **{k: float(point[i]) for i, k in enumerate(SD.C2_NAMES)},
               **{f'{k}_ci95': [float(lo[i]), float(hi[i])] for i, k in enumerate(SD.C2_NAMES)})
    out['draws_undefined'] = {k: float((~np.isfinite(vals[:, i])).mean()) for i, k in enumerate(SD.C2_NAMES)}
    out['reading'] = S.c2_reading(*((lo[i], hi[i]) for i in range(4)))
    return out


def claim2_values(rec):
    """An entrant's claim-2 values on one dataset (section 9.2) from its record (entrant_choice: the run rule 1 gives
    it on the snapshot and that run's row): (c_ref, spread ratio, why), each over the earliest third as the row's own
    block gives it (section 5.7, score_dryrun.c2_block over the run's covered cells there). Both None where the entrant
    has no run with an estimate (rule 2), or covers less than one half of the earliest third; one of them None where
    that quantity is undefined (c_ref where Cov(m, y) is not above 0 over its cells, the spread ratio where sd(m) is
    0). why: None where both have a value."""
    row = rec.get('row')
    if rec.get('run') is None or not row:
        return None, None, 'no run with an estimate for a scored cell (rule 2)'
    cov = row.get('coverage_early_third')
    if cov is None or not cov >= C2_MIN_COVERAGE:
        return None, None, f'covers {cov} of the earliest third, less than one half (section 9.2)'
    b = row.get('c2_early_third')
    if not b:
        return None, None, FLOOR_WHY + ' (no block; the fixed version\'s floor, not section 9.2\'s coverage)'
    c, s = (v if v is not None and np.isfinite(v) else None for v in (b['c_ref'], b['sd_ratio']))
    why = (None if c is not None and s is not None else
           'c_ref undefined: Cov(m, y) not above 0 over its cells' if s is not None else
           'the spread ratio undefined: sd(m) is 0' if c is not None else 'c_ref and the spread ratio undefined')
    return c, s, why


def claim2_bootstrap(acc, shares, reps=REPS, seed=0):
    """Each entrant's c_ref and spread ratio in every one of `reps` bootstrap draws of the earliest third's clones (seed
    0), the same draws for every entrant (section 9.2: every entrant's quantities and the medians recomputed in each
    draw; the clones of the earliest third, over which section 5.7's intervals are drawn). In a draw an entrant's
    quantities are those of its covered cells in the earliest third among the drawn clones, a clone drawn several
    times contributing each copy with its own weights (1 over its clone's covered cells there, scores.clone_weights
    over the cells of the point estimate), as score_dryrun.c2_block computes them; a draw holding none of its covered
    cells is undefined (NaN). shares: {entrant: its shares at the truth's rows, NaN where no estimate (shares_at's P,
    read under deviation 7)}. Returns {entrant: (point, c_ref per draw, spread ratio per draw)}, point being
    c2_quantities over all its covered cells of the earliest third, which is the row's own block's."""
    early = np.flatnonzero(acc.early)
    uc = np.unique(acc.clone[early])
    draws = np.random.default_rng(seed).integers(0, len(uc), (reps, len(uc)))
    out = {}
    for e, P in shares.items():
        P = np.asarray(P, float)
        sub = early[np.all(np.isfinite(P[early]), 1)]
        cl = acc.clone[sub]
        w = S.clone_weights(cl) if len(sub) else np.zeros(0)
        at = np.searchsorted(uc, cl)                 # each covered cell's clone, as an index into uc (sorted)
        members = [np.flatnonzero(at == j) for j in range(len(uc))]
        Pe, ye, me = P[sub], acc.y[sub], acc.mhat[sub]
        cr, sr = np.full(reps, np.nan), np.full(reps, np.nan)
        for i, d in enumerate(draws):
            idx = np.concatenate([members[j] for j in d])
            if len(idx):
                q = SD.c2_quantities(Pe[idx], ye[idx], me[idx], w[idx])
                cr[i], sr[i] = q[1], q[2]
        point = SD.c2_quantities(Pe, ye, me, w) if len(sub) else np.full(len(SD.C2_NAMES), np.nan)
        out[e] = (point, cr, sr)
    return out


def inclusion(acc):
    """Section 2.3, point 4, on one dataset with clones (tiers 1 and 1b): the reference trained on clones scored on its
    analysed clones at the primary minimum (acc at the primary minimum; Accuracy.score of the reference itself, as its
    own row: section 5.3's skill and its 95% percentile interval over 2,000 draws of clones, seed 0), and whether that
    interval lies above 0 (an undefined interval does not); beside it, from the same reference, section 9.2's 95%
    interval of Cov(m, y) over the earliest third (claim2_condition), which decides claim 2's condition only. Computed
    at L with the scorer's reference on the snapshot's principal components, from the truth and the reference alone,
    before any entrant's run is read (the coordinating session's ruling R3, 2026-11-29): this is the protocol's script
    for the confirmation data (benchmark/confirm/inclusion.py runs it per dataset for the ledger; score.py truth
    records it too); benchmark/reference_condition.py computes it on the discovery data only. decision.py leaves a
    dataset that fails it outside every verdict and every summary over datasets, its own estimates printed beside."""
    r = acc.score(acc.mhat)
    lo, hi = (None if v is None or not np.isfinite(v) else float(v) for v in r['skill_ci95'])
    c2 = claim2_condition(acc)
    return dict(skill=r['skill'], ci95=[lo, hi], condition_met=bool(lo is not None and lo > 0), cells=r['cells'],
                clones=r['clones'], where=f'the snapshot at L ({acc.snap.n} cells), the primary minimum',
                beside_cov_my=dict(cov_my=c2.get('cov_my'), cov_my_ci95=c2.get('cov_my_ci95'), above_0=c2['holds'],
                                   cells=c2.get('cells'), clones=c2.get('clones'), why=c2.get('why'),
                                   note='section 9.2\'s interval over the earliest third, from the same reference; '
                                        'it decides claim 2\'s condition only'))


def claim2_interval(boot, ents):
    """An effect's 95% percentile interval within its dataset (section 7; D from the c_ref draws, E from the spread
    ratio's): 1 - the median over its entrants in each bootstrap draw (boot: {entrant: values per draw}), the draws in
    which one of them is undefined counted at minus and plus infinity (section 5.7's rule, scores.percentile_interval
    'unbounded'), as decide.claim2_variance takes it; None where an end is not finite."""
    n = len(next(iter(boot[e] for e in ents)))
    per = np.array([DEC.median_over({e: boot[e][i] for e in ents}, ents) for i in range(n)], float)
    lo, hi = S.percentile_interval(1 - per, 0.95, 'unbounded')
    return [float(lo), float(hi)] if np.isfinite(lo) and np.isfinite(hi) else None


def claim2_condition(acc):
    """Claim 2's reference condition on one dataset (sections 2.3, 5.7 and 9.2), from the reference trained on clones
    and the truth alone, before any entrant's run is read: the 95% interval of Cov(m, y) over every scored cell of the
    earliest third (2,000 draws of its clones, seed 0; score_dryrun.c2_block on the reference itself, as the
    reference's own row computes it) above 0. An undefined interval (2.5% or more of the draws undefined) does not
    meet it."""
    blk = c2_block_text(acc.mhat, acc.y, acc.mhat, acc.clone, acc.early)   # every cell covered: c2_block's draws too
    if not blk:
        return dict(holds=False, cov_my=None, cov_my_ci95=None, why='fewer than 10 cells in the earliest third')
    ci = blk['cov_my_ci95']
    holds = bool(ci[0] is not None and np.isfinite(ci[0]) and ci[0] > 0)
    return dict(holds=holds, cov_my=blk['cov_my'], cov_my_ci95=ci, cells=blk['cells'], clones=blk['clones'],
                draws_undefined=blk['draws_undefined']['cov_my'])


FLOOR_WHY = 'fewer than 10 covered cells in the earliest third'


def left_by_the_floor(why):
    """The entrants that the fixed version's floor of 10 covered cells in the earliest third leaves out, and not the
    coverage of section 9.2 (the coordinating session's reading, 2026-11-29: the floor stays, printed beside)."""
    return sorted(e for e, w in why.items() if w and str(w).startswith(FLOOR_WHY))


def spread_all_of(shares):
    """Each entrant's 'spread_all' (scores.spread, section 6.1's measure; decide's FLAT): the spread of the run on all
    cells, over its covered scored cells; None where it has no shares or covers no scored cell. shares: {entrant: its
    shares at the truth's rows, NaN where no estimate, or None}."""
    out = {}
    for e, P in shares.items():
        P = None if P is None else np.asarray(P, float)
        cov = None if P is None else np.all(np.isfinite(P), 1)
        out[e] = float(S.spread(P[cov])) if P is not None and cov.any() else None
    return out


def flat_beside(shares, c_ref, spread, entrants_D, entrants_E):
    """Beside claim 2's D and E, deciding nothing (the coordinating session, 2026-11-29: claim 2 keeps no flatness
    floor; section 9.2 names its entrants by coverage alone, and section 6.1's floor of 0.01 is claim 1's): the entrants
    entering either median whose shares are flat by section 6.1's own measure, 'spread_all' (scores.spread) below 0.01:
    the spread of the run on all cells, over its covered scored cells; named with that spread and their spread ratio in
    the earliest third; and D and E over the remaining entrants of each median, with their number, whatever it is (five
    of seven is not asked of this line). shares: {entrant: its shares at the truth's rows, NaN where no estimate, or
    None}."""
    sp = spread_all_of({e: shares.get(e) for e in sorted(set(entrants_D) | set(entrants_E))})
    flat = {e: dict(spread_all=v, spread_ratio_early_third=spread.get(e)) for e, v in sp.items()
            if v is not None and v < DEC.FLAT}
    rD = [e for e in entrants_D if e not in flat]
    rE = [e for e in entrants_E if e not in flat]
    D = 1 - DEC.median_over(c_ref, rD) if rD else float('nan')
    E = 1 - DEC.median_over(spread, rE) if rE else float('nan')
    return dict(flat=flat, D_without_the_flat=float(D) if np.isfinite(D) else None,
                E_without_the_flat=float(E) if np.isfinite(E) else None, entrants_D=len(rD), entrants_E=len(rE),
                note='beside, deciding nothing: claim 2 keeps no flatness floor')


def claim2(acc, cond, records, shares, native_records=None, reps=REPS, native_shares=None):
    """Claim 2 on one dataset at one minimum (sections 5.7, 7 and 9.2; the primary minimum decides, the other is
    beside), for benchmark/decide.py:
    - the reference condition, computed before (cond: claim2_condition's, from the reference and the truth alone);
    - each of claim 2's entrants' c_ref and spread ratio (claim2_values) from the run rule 1 gives it on the snapshot
      (records: {entrant: entrant_choice record}), and decide.claim2_dataset's medians' entrants, D, E and
      eligibility (the condition, five of the seven with a value for both, D and E defined);
    - the variances of D and E for the summary beside the test (decide.claim2_variance over each median's entrants,
      from claim2_bootstrap's draws, shares: {entrant: shares_at's P}), with the number of draws in which a median's
      entrant is undefined; each computed where its median has entrants;
    - native: the native arm's values (native_records: {entrant: the record of its native run}), decide's input for
      the pipeline label (decide takes the medians' entrants from the matched arm), and the native arm's D and E over
      those entrants beside, under the dataset's condition.
    The comparison at 49,116 cells (decide's 'larger') is not made here. An entrant with fewer than 10 covered cells in
    the earliest third has no value (score_dryrun.c2_block's floor, which section 9.2 does not state; unreachable at
    these datasets' sizes)."""
    condition = bool(cond['holds'])
    vals = {e: claim2_values(records.get(e, {})) for e in CLAIM23}
    c_ref, spread = {e: v[0] for e, v in vals.items()}, {e: v[1] for e, v in vals.items()}
    dec = DEC.claim2_dataset(c_ref, spread, condition)
    out = dict(condition=condition, cov_my_ci95=cond.get('cov_my_ci95'), c_ref=c_ref, spread=spread,
               runs={e: records.get(e, {}).get('run') for e in CLAIM23},
               why_no_value={e: v[2] for e, v in vals.items() if v[2]}, decision=dec)
    out['left_by_the_floor'] = left_by_the_floor(out['why_no_value'])
    eD, eE = dec['entrants_D'], dec['entrants_E']
    out['flat_beside'] = flat_beside(shares, c_ref, spread, eD, eE)
    out['spread_all'] = spread_all_of({e: shares.get(e) for e in CLAIM23})   # point 3: the comparison's flat line
    if eD or eE:
        boot = claim2_bootstrap(acc, {e: shares[e] for e in sorted(set(eD) | set(eE))}, reps)
        for e, (point, _, _) in boot.items():        # the draws are over the cells of the row's own values
            for k, v in ((1, c_ref[e]), (2, spread[e])):
                if v is not None and not abs(point[k] - v) <= 1e-12 * max(1.0, abs(v)):
                    raise ScorerError(f'claim 2: {e}\'s value from its shares ({point[k]!r}) is not its row\'s '
                                      f'({v!r})')
        bc, bs = {e: boot[e][1] for e in boot}, {e: boot[e][2] for e in boot}
        undefined = dict(D=int(sum(any(not np.isfinite(bc[e][i]) for e in eD) for i in range(reps))) if eD else None,
                         E=int(sum(any(not np.isfinite(bs[e][i]) for e in eE) for i in range(reps))) if eE else None)
        v = DEC.claim2_variance(bc, bs, eD or eE, eE or eD)      # each median over its own entrants
        out['variance'] = dict(var_D=v['var_D'] if eD else None, var_E=v['var_E'] if eE else None, draws=reps,
                               draws_undefined=undefined)
        for k, boot, ents in (('D', bc, eD), ('E', bs, eE)):    # section 7: the percentile interval of each effect
            ci = claim2_interval(boot, ents) if ents else None
            if ci is not None and out['variance'][f'var_{k}'] is not None and not np.isclose(
                    ((ci[1] - ci[0]) / 3.92) ** 2, out['variance'][f'var_{k}'], rtol=1e-12, atol=0):
                raise ScorerError(f'claim 2: the interval of {k} is not the one its variance comes from')
            out['variance'][f'ci95_{k}'] = ci
    else:
        out['variance'] = dict(var_D=None, var_E=None, why='no median with entrants')
    if native_records is not None and not any(native_made(native_records.get(e)) for e in CLAIM23):
        out['native'] = DEC.NOT_RUN                 # no native run's record on the dataset (finding F6)
        out['native_why'] = 'no native run\'s record of any of the seven entrants on this dataset'
    elif native_records is not None:
        nv = {e: claim2_values(native_records.get(e, {})) for e in CLAIM23}
        out['native'] = dict(c_ref={e: v[0] for e, v in nv.items()}, spread={e: v[1] for e, v in nv.items()})
        out['native_runs'] = {e: native_records.get(e, {}).get('run') for e in CLAIM23}
        out['native_left_by_the_floor'] = left_by_the_floor({e: v[2] for e, v in nv.items()})
        out['native_beside'] = DEC.claim2_dataset(out['native']['c_ref'], out['native']['spread'], condition,
                                                  entrants_D=eD, entrants_E=eE)
        out['native_flat_beside'] = (flat_beside(native_shares, out['native']['c_ref'], out['native']['spread'], eD, eE)
                                     if native_shares is not None else
                                     dict(flat=None, note='not computed: the native arm\'s shares were not given'))
        # the fixed medians' entrants without a native value: the dataset leaves that effect's pipeline mean (F6)
        out['native_without_a_value'] = {
            'D': [e for e in eD if not DEC._defined(out['native']['c_ref'][e])],
            'E': [e for e in eE if not DEC._defined(out['native']['spread'][e])]}
    return out


def native_made(rec):
    """Whether an entrant's native run was made on the dataset (finding F6): its record (entrant_choice's) names a run,
    or a verdict of a run or its remedy that is neither 'no run' nor 'not in the matrix' (K3)."""
    if not rec:
        return False
    return bool(rec.get('run')) or any(v not in ('no run', NOT_IN_MATRIX) for v in (rec.get('verdicts') or {}).values())


def claim2_simulated(member, rows, counts, clone, runs, truths=None):
    """Claim 2 on one simulated seed (sections 9 and 9.2; DEVIATIONS, readings 2 and 3, fixed by the coordinating
    session on 2026-11-29 before any seed was scored), its base member at the calibrated level. rows, counts, clone:
    the member's scored cells, their clones' later counts over its fates and their clones (truth.npz's scored, counts,
    clone_of_scored); runs: its runs' folder (each entrant by rule 1, shares_at, under deviation 7); truths:
    {'p_true': x at the rows} for the known-answer test. The reference trained on the simulated clones (cross-fitted
    by clone, the member's principal components), the earliest third by its pseudotime over the scored cells, section
    5.7's centring within fates and clone weights there.
    - The seed (reading 2): Cov(m, y) over the earliest third at the point estimate; each entrant's c_ref and spread
      ratio over its covered cells there (coverage at least one half; 10 covered cells, score_dryrun.c2_block's floor);
      decide.claim2_dataset with the condition Cov(m, y) > 0: D and E only where five of the seven entrants have a
      value for both quantities and both medians are defined (eligible), each median over its own entrants; else the
      seed is undefined (D and E None). Beside, the reading without a minimum (each median over the entrants with a
      value, defined where Cov(m, y) > 0 and the median is).
    - The known-answer test (reading 3), with x = p_true: lambda_low = Cov(m, x) / Var(x) <= lambda <= lambda_up =
      Var(m) / Cov(m, x) (Cov(m, x) = Cov(m, E[x | state]); Var(E[x | state]) <= Var(x); Cauchy-Schwarz), lambda_up
      None where Cov(m, x) is not above 0, and the seed's reading: shown (lambda_up <= 1), contradicted (lambda_low >
      1) or not shown by the bracket; lambda_low is a lower bound only where Cov(m, x) > 0 (where it is not, lambda <=
      lambda_low < 0), which the record says (lambda_low_is_a_lower_bound); beside, each entrant's c_ref with x in place of y, Cov(p, x) / Cov(m, x), over
      the same cells and weights as its c_ref. Neither conditions anything."""
    snap = Snapshot(member)
    man = read_manifest(member)
    ends = list(man['ends'])
    rows, counts, clone = np.asarray(rows, int), np.asarray(counts, float), np.asarray(clone)
    y = counts / counts.sum(1, keepdims=True)
    mhat = T.clone_reference(snap.array('pca50.npy')[rows], y, clone)
    dpt = snap.array('dpt.npy')[rows]
    early = dpt <= np.quantile(dpt, 1 / 3)
    we = S.clone_weights(clone[early])
    cov_my = float(SD.c2_quantities(mhat[early], y[early], mhat[early], we)[3])
    x = None if not truths or truths.get('p_true') is None else np.asarray(truths['p_true'], float)
    c_ref, spread, c_ref_x, why, held = {}, {}, {}, {}, {}
    for tool in CLAIM23:
        absent(runs, tool, frozenset(CLAIM23))     # K4: claim 2's own entrants on the member: an absent run is not made
        P = shares_at(member, runs, tool, rows, ends)['P']
        held[tool] = P
        c_ref[tool] = spread[tool] = c_ref_x[tool] = None
        if P is None:
            why[tool] = 'no run with an estimate for a scored cell (rule 2)'
            continue
        cov = np.all(np.isfinite(P), 1)
        if not cov[early].mean() >= C2_MIN_COVERAGE:
            why[tool] = f'covers {float(cov[early].mean())} of the earliest third, less than one half'
            continue
        sub = np.flatnonzero(cov & early)
        if len(sub) < 10:
            why[tool] = 'fewer than 10 covered cells in the earliest third'
            continue
        ws = S.clone_weights(clone[sub])
        q = SD.c2_quantities(P[sub], y[sub], mhat[sub], ws)
        c_ref[tool] = float(q[1]) if np.isfinite(q[1]) else None
        spread[tool] = float(q[2]) if np.isfinite(q[2]) else None
        if c_ref[tool] is None or spread[tool] is None:
            why[tool] = ('c_ref undefined: Cov(m, y) not above 0 over its covered cells' if spread[tool] is not None else
                         'the spread ratio undefined: sd(m) is 0' if c_ref[tool] is not None else
                         'c_ref and the spread ratio undefined')
        if x is not None:
            qx = SD.c2_quantities(P[sub], x[sub], mhat[sub], ws)         # [1]: Cov(p, x) / Cov(m, x)
            c_ref_x[tool] = float(qx[1]) if np.isfinite(qx[1]) else None
    dec = DEC.claim2_dataset(c_ref, spread, bool(cov_my > 0))
    ec = [e for e in CLAIM23 if c_ref[e] is not None]
    es = [e for e in CLAIM23 if spread[e] is not None]
    nm_D = 1 - DEC.median_over(c_ref, ec) if cov_my > 0 and ec else float('nan')
    nm_E = 1 - DEC.median_over(spread, es) if cov_my > 0 and es else float('nan')
    if not (np.isfinite(nm_D) and np.isfinite(nm_E)):    # reading 2: undefined where D or E is, without a minimum too
        nm_D = nm_E = float('nan')
    bracket = None
    if x is not None:
        var_x = float(SD.c2_quantities(x[early], x[early], x[early], we)[0])
        var_m = float(SD.c2_quantities(mhat[early], mhat[early], mhat[early], we)[0])
        cov_mx = float(SD.c2_quantities(mhat[early], x[early], mhat[early], we)[0])
        lo = cov_mx / var_x if var_x > 0 else None
        up = var_m / cov_mx if cov_mx > 0 else None
        # reading 3 as amended (the coordinating session, 2026-11-29): with Cov(m, x) > 0 at the point estimate,
        # lambda_low <= lambda <= lambda_up; below 0 both inequalities turn, lambda_up <= lambda <= lambda_low < 0; at
        # 0, lambda = 0. A seed with Cov(m, x) not above 0 has no bracket for the known-answer test: lambda is not
        # above 0 there, so it shows nothing about lambda <= 1 (section 5.7's premise is 0 < lambda <= 1); its two
        # numbers are recorded with which bound each is
        bracket = dict(lambda_low=lo, lambda_up=up, cov_m_x=cov_mx, var_x=var_x, var_m=var_m,
                       lambda_low_is_a_lower_bound=bool(cov_mx > 0), has_a_bracket=bool(cov_mx > 0),
                       reading=('shown' if up is not None and up <= 1 else
                                'contradicted' if cov_mx > 0 and lo is not None and lo > 1 else
                                'not shown by the bracket' if cov_mx > 0 else NO_BRACKET))
        if cov_mx < 0:
            bracket['bounds'] = dict(lower=dict(value=var_m / cov_mx, is_='lambda_up = Var(m) / Cov(m, x)'),
                                     upper=dict(value=lo, is_='lambda_low = Cov(m, x) / Var(x)'))
        elif cov_mx == 0:
            bracket['bounds'] = dict(lambda_equals=0.0)
    return dict(seed=int(man['seed']), D=dec['D'] if dec['eligible'] else None, E=dec['E'] if dec['eligible'] else None,
                eligible=dec['eligible'], why_not=dec['why_not'], cov_my=cov_my, entrants_D=dec['entrants_D'],
                entrants_E=dec['entrants_E'], entrants_both=dec['entrants_both'], c_ref=c_ref, spread=spread,
                why_no_value=why, earliest_third_cells=int(early.sum()),
                no_minimum=dict(D=float(nm_D) if np.isfinite(nm_D) else None, E=float(nm_E) if np.isfinite(nm_E) else None),
                bracket=bracket, c_ref_x=c_ref_x,
                table1=claim2_table1(mhat, y, x, counts, clone, early, snap.floor(ends)),
                flat_beside=flat_beside(held, c_ref, spread, dec['entrants_D'], dec['entrants_E']),
                left_by_the_floor=left_by_the_floor(why))


# a seed whose Cov(m, x) is not above 0 has no bracket for the known-answer test (reading 3 as amended, 2026-11-29)
NO_BRACKET = 'lambda not above 0 at the point estimate: the reference does not follow x there'


def claim2_table1(mhat, y, x, counts, clone, early, floor):
    """Beside claim 2's condition on a simulated seed, conditioning nothing (the coordinating session, 2026-11-29: claim
    2's simulations stay as frozen; table 1's columns on the confirmation seeds): from the reference trained on clones
    and the truth alone, no entrant's shares: Cov(m, y), Cov(m, x) and sd(x) over the earliest third and over all the
    scored cells (section 5.7's centring within fates, clone weights), the earliest third's clones and their later
    cells, and the reference's skill over all the scored cells and over the earliest third (1 less its mean score over
    the floor's by clone, the floor the snapshot's end cells as the scorer's, section 5.2's correction pooled, a
    simulation having no strata). x None (no p_true): its columns None."""
    def cov(A, B, sel):
        return float(SD.c2_quantities(A[sel], B[sel], A[sel], S.clone_weights(clone[sel]))[0])

    def skill(sel):
        corr = S.correction_pooled(y[sel], counts[sel].sum(1))
        _, mm = S.by_clone(((mhat[sel] - y[sel]) ** 2).sum(1) - corr, clone[sel])
        _, mf = S.by_clone(((floor[None, :] - y[sel]) ** 2).sum(1) - corr, clone[sel])
        return float(1 - mm.mean() / mf.mean()) if mf.mean() != 0 else None
    every = np.ones(len(y), bool)
    cl_e = np.unique(clone[early])
    later = [float(counts[clone == c][0].sum()) for c in cl_e]
    return dict(cov_m_y_early=cov(mhat, y, early), cov_m_y_all=cov(mhat, y, every),
                cov_m_x_early=None if x is None else cov(mhat, x, early),
                cov_m_x_all=None if x is None else cov(mhat, x, every),
                sd_x_early=None if x is None else float(np.sqrt(max(cov(x, x, early), 0.0))),
                sd_x_all=None if x is None else float(np.sqrt(max(cov(x, x, every), 0.0))),
                earliest_third_clones=int(len(cl_e)), their_later_cells=float(sum(later)),
                their_later_cells_mean=float(np.mean(later)) if later else None,
                skill_all=skill(every), skill_early=skill(early))


LARGER = 49116               # section 2.7: the size beside the limit, the culture's full size


def claim2_values_at(t, inputs, runs, at_L=None, named=None):
    """Claim 2's entrants' values on one more snapshot, for the comparison at 49,116 cells (section 9.2: decide's
    'larger'): t its truth at the primary minimum, the reference trained on its own clones and principal components
    (section 3.3), its own earliest third, and each entrant's run there by rule 1 (shares_at; claim2_values). Returns
    (dict(c_ref, spread), the runs, the reasons for no value, its reference condition and its scored cells beside).
    R7 (the coordinating session, 2026-11-29): an entrant has a value at this size only where Cov(m, y) over its
    earliest third is above 0 at the point estimate there; where it is not, no entrant has one and the dataset is not
    compared. The interval condition at this size is printed beside, not required."""
    snap = Snapshot(inputs)
    acc = Accuracy(t, snap, reference(t, snap, t['rows']))
    cond = claim2_condition(acc)
    point = cond.get('cov_my')
    above = point is not None and bool(np.isfinite(point)) and point > 0
    names = run_folders(runs)
    res = rows_with_verdict(acc, runs, inputs, names)
    chs = {tl: shares_named(inputs, runs, tl, t['rows'], t['ends'], named) for tl in CLAIM23}     # H1 (named: the list)
    recs = {tl: entrant_choice(res, chs[tl]) for tl in CLAIM23}
    shared = None
    if at_L is not None:            # R6: each size keeps its own fates; beside, both sizes over the shared fates only
        shared = [f for f in at_L['acc'].ends if f in list(t['ends'])]
        shared = dict(fates_at_L=list(at_L['acc'].ends), fates_here=list(t['ends']), shared=shared,
                      at_L=claim2_over_fates(at_L['acc'], at_L['shares'], shared),
                      here=claim2_over_fates(acc, {tl: chs[tl]['P'] for tl in CLAIM23}, shared),
                      note='beside, deciding nothing (R6): each size\'s D and E are over its own fates')
    if above:
        vals = {e: claim2_values(recs[e]) for e in CLAIM23}
    else:
        why = (f'Cov(m, y) over the earliest third at this size is {point}, not above 0 at the point estimate: no '
               f'entrant has a value here and the dataset is not compared (R7)')
        vals = {e: (None, None, why) for e in CLAIM23}
    # point 3 (the coordinating session, 2026-11-29): the flat line at this size follows the comparison (decide's
    # snapshot size, over the entrants with a value at both sizes); each entrant's spread of its run here is given to
    # it, and no line over the entrants with a value here alone is drawn
    return (dict(c_ref={e: v[0] for e, v in vals.items()}, spread={e: v[1] for e, v in vals.items()}),
            dict(spread_all=spread_all_of({tl: chs[tl]['P'] for tl in CLAIM23}),
                 left_by_the_floor=left_by_the_floor({e: v[2] for e, v in vals.items()}),
                 runs={e: recs[e].get('run') for e in CLAIM23}, why_no_value={e: v[2] for e, v in vals.items() if v[2]},
                 condition=cond, cov_my_point_above_0=above, compared=above,
                 condition_interval_beside=dict(holds=cond['holds'], cov_my_ci95=cond.get('cov_my_ci95'),
                                                note='printed beside, not required (R7)'),
                 scored_cells=int(len(t['rows'])), snapshot_cells=int(snap.n), over_the_shared_fates=shared))


def larger_values(ds, matrix, acc, shares):
    """Claim 2's values at 49,116 cells beside those at the limit (section 9.2), on a dataset the matrix runs at that
    size (MATRIX_SCALE: window_scale.py's eleven entrants, H1's list for scale/<id>/): every run the list names there
    made before any is read (matrix_listed, then absent), then claim2_values_at through the list. On every other dataset
    the matrix runs nothing at that size: no list by design, and nothing there is read (decide's NOT_RUN); NOT_RUN is
    for those datasets only. On a dataset the matrix runs there, the snapshot at 49,116 cells not built stops the
    scorer (M1, the coordinating session, 2026-11-30), never a dataset left out of the comparison in silence. Returns
    (larger, its detail or None)."""
    if ds not in MATRIX_SCALE:
        return DEC.NOT_RUN, None
    big = os.path.join(PATHS['inputs'], f'{ds}_{LARGER}')
    scale = os.path.join(STAGED, 'scale', ds)
    named_s = matrix_listed(f'{ds}: the runs at 49,116 cells', matrix.get(os.path.normpath(scale)))
    for nm in sorted(named_s):                      # H1: the runs at 49,116 cells it names, made, before any is read
        absent(scale, nm, named_s)
    if not os.path.exists(os.path.join(big, 'obs.csv')):        # M1: the runs it names made, their snapshot not built
        raise NotAResultYet(f'{big}: the snapshot at {LARGER:,} cells that the runs the matrix names in {scale} read '
                            f'is not built (no obs.csv): never a dataset left out of the comparison (M1)')
    return claim2_values_at(truth(ds, PRIMARY, big), big, scale, at_L=dict(acc=acc, shares=shares), named=named_s)


def claim2_over_fates(acc, shares, fates):
    """Claim 2's values over a subset of the fates (R6's beside): each entrant's c_ref and spread ratio over its covered
    cells of the earliest third (coverage of at least one half, 10 cells or more, as claim2_values reads its block),
    section 5.7's quantities pooled over those fates only (score_dryrun.c2_quantities on their columns, the clone
    weights over its covered cells), and decide.claim2_dataset's D and E from them (the condition taken as holding: a
    value beside, not an eligibility). shares: {entrant: shares at the truth's rows or None}."""
    js = [list(acc.ends).index(f) for f in fates]
    early = np.flatnonzero(acc.early)
    c_ref, spread = {}, {}
    for e in CLAIM23:
        P = shares.get(e)
        c_ref[e] = spread[e] = None
        if P is None or not js:
            continue
        P = np.asarray(P, float)
        sub = early[np.all(np.isfinite(P[early]), 1)]
        if len(sub) < 10 or not len(sub) >= C2_MIN_COVERAGE * len(early):
            continue
        q = SD.c2_quantities(P[sub][:, js], acc.y[sub][:, js], acc.mhat[sub][:, js], S.clone_weights(acc.clone[sub]))
        c_ref[e], spread[e] = (float(v) if np.isfinite(v) else None for v in (q[1], q[2]))
    d = DEC.claim2_dataset(c_ref, spread, True)
    return dict(c_ref=c_ref, spread=spread, D=d['D'], E=d['E'], entrants_D=d['entrants_D'], entrants_E=d['entrants_E'])


def depleted_ends(man):
    """Section 6.3's depleted ends of a snapshot: the three with the most cells, ties by name (all of them where it has
    fewer), as benchmark/confirm/perturb.py's specs() draws them."""
    return sorted(man['ends'], key=lambda e: (-man['end_cells'][e], e))[:3]


def quote_end(end):
    from urllib.parse import quote
    return quote(end, safe='')


# ------------------------------------------------------------------------------------------- confirmation
def defaults_folder(ds, tier):
    """Where a dataset's runs at the defaults on its snapshot are written: the window's timed part for tier 1, beside
    it and tier 1b (results/benchmark/staged/timed/<id>/); tier 2's runs on all cells by real_plan.py's tier2, outside
    the window (results/benchmark/staged/real/<id>/snapshot/)."""
    return os.path.join(PATHS['runs'], ds, 'snapshot') if str(tier) == '2' else os.path.join(PATHS['timed'], ds)


def confirmation(ds, cleared=False):
    """The runs of one confirmation dataset scored (the module's notes). Refused unless cleared: no run of the
    confirmation data is read before the coordinating session has seen the tests and the check on the discovery
    data."""
    confirmation_guard('confirmation')
    if not cleared:
        raise ScorerError('the confirmation runs are not read before the coordinating session has seen the scorer\'s '
                          'tests and its agreement on the discovery data (pass --cleared once it has)')
    name = NAME_OF[ds]
    inputs = os.path.join(PATHS['inputs'], f'{ds}_{L}')
    man = read_manifest(inputs)
    matrix = matrix_listed(f'{ds}: the matrix', matrix_runs(ds, man))       # H1: the runs the matrix names on it
    dflt = defaults_folder(ds, man['tier'])
    named_d = matrix_listed(f'{ds}: the runs at the defaults and the native arm', matrix.get(os.path.normpath(dflt)))
    for nm in sorted(named_d):                     # every run at the defaults it names has its folder before any is read
        absent(dflt, nm, named_d)
    snap = Snapshot(inputs)
    out = dict(dataset=ds, name=name, tier=man['tier'], ends=man['ends'])
    if man['tier'] != '2':
        tp = truth(ds, PRIMARY, inputs)
        out['truth'] = {k: tp[k] for k in ('scored_cells', 'scored_clones', 'not_fates', 'strata', 'checks')}
        for ml in (PRIMARY, SENSITIVITY):
            t = tp if ml == PRIMARY else truth(ds, ml, inputs)
            if not len(t['rows']):
                out[f'min{ml}'] = dict(note='no scored cell at this minimum')
                continue
            acc = Accuracy(t, snap, reference(tp, snap, t['rows']), NEU_MONO.get(name)
                           if all(x in t['ends'] for x in NEU_MONO.get(name, ('-', '-'))) else None)
            # claim 2's reference condition, from the reference and the truth alone, before any entrant's run is read
            # (section 9.2; also in score.py truth, for the ledger before the runs are scored)
            cond = claim2_condition(acc) if man['tier'] in C2_TIERS else None
            if ml == PRIMARY:                   # section 2.3, point 4, likewise (decision.py reads it)
                out['inclusion'] = inclusion(acc)
            names = run_folders(os.path.join(PATHS['timed'], ds))
            extra = {}
            dev = development_half(man['short'], t['clone_key_of_row'])
            held = np.flatnonzero(~np.isin(t['clone_key_of_row'], sorted(dev)))
            for nm in names:
                if split_seed(nm)[0] in HELD_OUT_SCORED:
                    extra[nm] = held
            res = rows_with_verdict(acc, os.path.join(PATHS['timed'], ds), inputs, names, extra)
            for nm in res:                                 # the near-singular note, beside an as-returned row
                if tool_of(nm) in AS_RETURNED and os.path.isdir(os.path.join(PATHS['timed'], ds, nm)):
                    note = near_singular_note(os.path.join(PATHS['timed'], ds), nm, acc.ends, acc.snap.n)
                    if note:
                        res[nm]['table_note'] = note
            # rule 1 as the perturbed runs follow it (shares_at: the remedied run only where it stands)
            choice = {tl: shares_named(inputs, os.path.join(PATHS['timed'], ds), tl, t['rows'], t['ends'], named_d)
                      for tl in list(ENTRANTS) + [x + '_native' for x in NATIVE]}
            ref = acc.score(acc.mhat)
            ref.pop('_per_clone_score', None)
            res['reference trained on clones'] = dict(verdict='computed', **ref)
            if held.size:
                r2 = acc.score(acc.mhat, held)
                r2.pop('_per_clone_score', None)
                res['reference trained on clones (held-out clones)'] = dict(verdict='computed', **r2)
            out[f'min{ml}'] = dict(**acc.header(), rows=res,
                                   entrants={tl: entrant_choice(res, choice[tl]) for tl in ENTRANTS},
                                   native={tl: entrant_choice(res, choice[tl + '_native']) for tl in NATIVE})
            if ml == PRIMARY and ds in GRID_DATASETS:      # the settings grid, beside the primary arm
                out['grid'] = grid_block(acc, inputs, ds)
            if man['tier'] in C2_TIERS:                    # claim 2 (section 9.2): the primary minimum decides, the
                key = 'claim2' if ml == PRIMARY else f'claim2_min{ml}'   # other is printed beside (section 9)
                out[key] = dict(beside=man['tier'] != '1' or ml != PRIMARY, minimum=ml, **claim2(
                    acc, cond, out[f'min{ml}']['entrants'], {tl: choice[tl]['P'] for tl in CLAIM23},
                    out[f'min{ml}']['native'], native_shares={tl: choice[tl + '_native']['P'] for tl in NATIVE}))
                if ml == PRIMARY:                          # at the larger size, where the matrix runs the dataset
                    larger, detail = larger_values(ds, matrix, acc, {tl: choice[tl]['P'] for tl in CLAIM23})
                    out[key]['larger'] = larger
                    if detail is not None:
                        out[key]['larger_detail'] = detail
            if name in REPLICATE_STRATA:                  # C7: the strata as written, and beside, not the protocol's
                ta = truth(ds, ml, inputs, strata='replicate')
                acc_a = Accuracy(ta, snap, reference(tp, snap, ta['rows']))
                ra = rows_with_verdict(acc_a, os.path.join(PATHS['timed'], ds), inputs, names, extra)
                keys = ('coverage', 'skill', 'skill_ci95', 'skill_covered', 'skill_uncorrected')
                out[f'min{ml}']['strata_as_written'] = dict(
                    note="section 14's strata, the day-14 samples, are the reporter gates, which are its end states: "
                         "every stratum of two or more cells is pure and its correction 0, and a one-cell stratum "
                         "takes the plug-in's pooled term", **strata_purity(t))
                out[f'min{ml}']['beside_not_the_protocols_strata'] = dict(    # C18: the entrants' table is
                    strata=list(ta['strata']), **strata_purity(ta),             # 'entrants'; strata_purity's
                    entrants={k: {x: v.get(x) for x in keys} if 'skill' in v    # 'rows' is its count of rows
                              else dict(verdict=v.get('verdict')) for k, v in ra.items()})
        rows, clone = tp['rows'], tp['clone_of_row']
    else:
        rows, clone = tier2_rows(ds, inputs), None
    D = Dataset(inputs, defaults_folder(ds, man['tier']), os.path.join(PATHS['perturbed'], f'{ds}_{L}'),
                os.path.join(PATHS['runs'], ds), rows, clone, man['ends'],
                seeds_runs=os.path.join(PATHS['runs'], ds, 'snapshot'), matrix=matrix)
    matrix_listed(f'{ds}: D, the perturbed runs and the claims read through it', D.matrix)
    pert = []
    root = os.path.join(PATHS['runs'], ds)
    # H1: the perturbed runs the matrix names, each read or, with no folder, refused as not made (the folders that
    # exist were read before: a run never made was then a draw that did not finish, and C2's media's folders, under
    # real/C2/ beside its perturbed inputs, would have stopped the scorer as a perturbation it does not read)
    for tag, tools in sorted(matrix_perturbed(man['tier'], man).items()):
        for tool in sorted(tools):
            rec = D.perturbed(tag, tool)
            if rec is not None:
                pert.append(rec)
    seeds = os.path.normpath(os.path.join(root, 'snapshot'))
    for nm in sorted(matrix.get(seeds, ())) if man['tier'] != '2' else []:     # tier 2's 'snapshot': its runs on all
        base, seed = split_seed(nm)                                            # cells, its defaults
        A, B = D.at(None, base), D.seed(base, int(seed[len('_seed'):]))
        pert.append(dict(perturbation=f'method seed {seed[len("_seed"):]}', tool=base, root_is_base=True,
                         **compare(A, B)))                         # the snapshot's own root
    out['perturbed'] = pert
    out['not_in_the_matrix'] = outside_the_matrix(matrix, root)      # beside, not read
    out['stability'] = stability(pert, man['tier'], named=True)  # section 6.1's medians per source (section 6.2)
    mb = mixing_block(D, inputs, rows, clone)      # the mixing ratio's one dataset (section 6.3; deviation 6)
    if mb is not None:
        out['mixing'] = mb
    if ds == CYTOKINE:                              # R_P on its media (section 9.3; DEVIATIONS, reading 4)
        out['cytokine'] = cytokine_block(matrix=matrix_listed(f'{ds}: the cytokine block', matrix))
    # K1 (the coordinating session, 2026-11-30): claim 1 in a space only where the matrix names its runs on all cells
    # there for the dataset (tier 1b: neither UMAP; tier 2: not the 3-D one); else the block is not in the matrix and
    # decide.claim1_dataset is not called on it
    space_named = {sp: any(D.in_matrix(D.space_refs[sp], t) for t in CLAIM1) for sp in ('umap2', 'umap3')}
    if space_named['umap2']:
        ratios, runs, detail = claim1(D)
        out['claim1'] = dict(entrants=detail, decision=DEC.claim1_dataset(ratios, runs),
                             inputs=dict(ratios=ratios, runs=runs))    # decide.claim1_dataset's, for the decision
        out['claim1']['variance'] = claim1_variance(D, ratios, out['claim1']['decision'])   # section 7, beside it
        out['claim1']['beside'] = claim1_beside(D)                                         # section 9.1, beside it
        out['claim1']['graph_overlap'] = graph_overlaps(D)          # R12, beside it: the inputs alone, deciding nothing
    else:
        out['claim1'] = outside_block(f"no run on all cells in the 2-D UMAP is named on this dataset (tier {man['tier']})")
    if space_named['umap3']:
        r3, ru3, d3 = claim1(D, DRAWS_UMAP3, 'umap3')
        out['claim1_umap3_beside'] = dict(entrants=d3, inputs=dict(ratios=r3, runs=ru3),   # section 9.1: beside,
                                          decision=DEC.claim1_dataset(r3, ru3))          # decide's reading of 3 draws
    else:
        out['claim1_umap3_beside'] = outside_block(f"no run on all cells in the 3-D UMAP is named on this dataset "
                                                   f"(tier {man['tier']})")
    ends_by_size = depleted_ends(man)
    conds = [('deplete', e) for e in ends_by_size] + ([('branch', e) for e in ends_by_size] if man['tier'] != '2'
                                                       else [])
    out['claim3'] = claim3(D, conds)
    out['claim3_variance'] = claim3_variance(D, out['claim3'])        # section 7, beside the real-data estimates
    if man['tier'] != '2':          # section 9: the estimates at the minimum of 5 beside (claim 2's in claim2_min5)
        t5 = truth(ds, SENSITIVITY, inputs)
        if len(t5['rows']):
            D5 = Dataset(inputs, defaults_folder(ds, man['tier']), os.path.join(PATHS['perturbed'], f'{ds}_{L}'),
                         os.path.join(PATHS['runs'], ds), t5['rows'], t5['clone_of_row'], man['ends'],
                         seeds_runs=os.path.join(PATHS['runs'], ds, 'snapshot'), matrix=matrix)      # K2: the list
            matrix_listed(f'{ds}: D5, the minimum of 5', D5.matrix)
            if space_named['umap2']:
                r5, ru5, d5 = claim1(D5)
                c1_5 = dict(entrants=d5, decision=DEC.claim1_dataset(r5, ru5))
            else:
                c1_5 = out['claim1']
            c35 = claim3(D5, conds)
            out[f'beside_min{SENSITIVITY}'] = dict(       # section 2.3, point 3: its clones at 5 printed beside
                scored_cells=int(len(t5['rows'])), scored_clones=int(len(np.unique(t5['clone_of_row']))),
                claim1=c1_5,
                claim3={e: {k: r.get(k) for k in ('R_B', 's_d', 'per_condition', 'why')} for e, r in c35.items()})
        else:
            out[f'beside_min{SENSITIVITY}'] = dict(note='no scored cell at this minimum')
    return out


def jsonable(x):
    if isinstance(x, dict):
        return {str(k): jsonable(v) for k, v in x.items() if not str(k).startswith('_')}
    if isinstance(x, (list, tuple)):
        return [jsonable(v) for v in x]
    if isinstance(x, np.ndarray):
        return jsonable(x.tolist())
    if isinstance(x, (np.floating, float)):
        return None if not np.isfinite(x) else float(x)
    if isinstance(x, (np.integer,)):
        return int(x)
    if isinstance(x, np.bool_):
        return bool(x)
    return x


def truth_report(ds, medium=None):
    out = {}
    for ml in (PRIMARY, SENSITIVITY):
        t = truth(ds, ml, medium=medium)
        _, first = np.unique(t['clone_of_row'], return_index=True)
        out[f'min{ml}'] = dict(scored_cells=t['scored_cells'], scored_clones=t['scored_clones'], ends=t['ends'],
                               later_cells_of_the_scored_clones=int(t['n'][first].sum()), strata=list(t['strata']),
                               strata_values=sorted(t['strata_counts']),
                               rows_with_a_single_cell_stratum=int(np.isnan(S.correction_strata(
                                   t['strata_counts'])).sum()),
                               not_fates=t['not_fates'], checks=t['checks'], strata_purity=strata_purity(t))
        if ml == PRIMARY and medium is None:            # section 2.3's point 4 and claim 2's reference condition,
            inputs = os.path.join(PATHS['inputs'], f'{ds}_{L}')     # before any run is read
            man = read_manifest(inputs)
            snap = Snapshot(inputs)
            acc = Accuracy(t, snap, reference(t, snap, t['rows']))
            out['inclusion'] = inclusion(acc)
            if man['tier'] in C2_TIERS:
                out['claim2_condition'] = claim2_condition(acc)
        if t['name'] in REPLICATE_STRATA:
            ta = truth(ds, ml, medium=medium, strata='replicate')
            out[f'min{ml}']['beside_not_the_protocols_strata'] = dict(strata=list(ta['strata']),
                                                                       strata_values=sorted(ta['strata_counts']),
                                                                       strata_purity=strata_purity(ta))
    return out


if __name__ == '__main__':
    a = sys.argv[1:]
    if not a:
        sys.exit(__doc__)
    os.makedirs(PATHS['out'], exist_ok=True)
    if a[0] == 'truth':
        med = a[a.index('--medium') + 1] if '--medium' in a else None
        res = truth_report(a[1], med)
        with open(os.path.join(PATHS['out'], f"truth_{a[1]}{'_' + med.replace(' ', '_') if med else ''}.json"),
                  'w') as fh:
            json.dump(jsonable(res), fh, indent=1)
        print(json.dumps(jsonable(res), indent=1))
    elif a[0] == 'check':
        import score_check
        score_check.main()
    elif a[0] == 'grid':
        res = grid_dev()
        rec = write_grid_tuned(res)
        print(f"{GRID_TUNED}: chosen at {rec.get('chosen_at')}")
        print(json.dumps(jsonable(dict(tuned=res['tuned'], larry=res['larry']['range'],
                                       celltag=res['celltag']['range'])), indent=1))
    elif a[0] == 'confirmation':
        res = confirmation(a[1], cleared='--cleared' in a)
        with open(os.path.join(PATHS['out'], f'{a[1]}.json'), 'w') as fh:
            json.dump(jsonable(res), fh, indent=1)
    else:
        sys.exit(__doc__)
