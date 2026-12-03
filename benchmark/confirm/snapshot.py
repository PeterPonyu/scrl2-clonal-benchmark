"""The rules that build a confirmation dataset's snapshot from its per-cell metadata (benchmark/confirm/meta.py), as
notes/benchmark/PROTOCOL.md fixes them: the analysed clones (section 2.3, point 3; tier 1b: clone-mates anywhere in the
file), the set-aside of a quarter of the clones (section 2.6), the scored cells (section 2.5), the snapshot limited to L
cells (section 2.7: every scored cell kept, the others drawn at random with seed 0, the draw of
benchmark/stageb/data/prepare.py's limit) and the fates (plan, section 26: an end state is a fate only if its end
population holds at least 30 cells in the limited snapshot as drawn, before any perturbation). The confirmation
loaders build their snapshots with these functions, so the counts printed before the protocol is fixed are the
loaders' own.

The draw uses the scored cells before the fate rule (every end state counts towards the minimum of later end-state
cells); the fates are then read off the drawn snapshot, and the clones are counted again over the fates. Cells of an
end population that is not a fate stay in the snapshot, in neither the start nor an end population.
"""
import hashlib

import numpy as np

MIN_FATE_CELLS = 30         # plan, sections 25 and 26 (CellRank's default terminal-state size is also 30)
MIN_CLONES_FOR_SET_ASIDE = 50
# Section 2.5 in two of the cytokine experiment's media (the coordinating session's ruling of 2026-11-27): the scored
# clones, chosen at the primary minimum with every end state counting, that fall below it once only the fates count are
# not scored; their day-2 cells stay in the snapshot as drawn, unscored ("the fates are then read off the drawn snapshot,
# and nothing is drawn again"), which gives the 47 and 33 analysed clones that the protocol prints. The loaders' stop
# (the coordinating session's safeguard of 2026-11-26) stays for every other snapshot and every other clone.
UNSCORED_OVER_FATES = {('cytokine', 'Epo'): ('|2640',), ('cytokine', 'SCF'): ('|1269', '|997')}


class BelowOverFates(ValueError):
    """Scored clones fall below the minimum once only the fates count, and they are not the named media's."""


def clone_key(m):
    """A clone is a clone label within a cohort (section 2.5): labels shared across cohorts are split."""
    return np.where(m['clone'] != '', m['cohort'].astype(str) + '|' + m['clone'].astype(str), '').astype(object)


def masks(m, fates=None):
    """The early progenitor cells and the later end-state cells (over `fates`, else every end state)."""
    end = m['end_of'](m['label'])
    is_end = (end != '') if fates is None else np.isin(end, list(fates))
    start = np.isin(m['label'], m['start_states'])
    if m['early_days'] is None:                         # tier 1b: one sample
        return start, is_end
    return start & np.isin(m['day'], m['early_days']), is_end & np.isin(m['day'], m['later_days'])


def analysed_clones(m, minimum, fates=None, among=None):
    """The clone keys with at least one early progenitor cell and at least `minimum` later end-state cells (section
    2.3, point 3), counting only the cells in `among` (a mask; default every cell of the file)."""
    key = clone_key(m)
    early, late = masks(m, fates)
    if among is not None:
        early, late = early & among, late & among
    has = key != ''
    n_late = {}
    for k in key[late & has]:
        n_late[k] = n_late.get(k, 0) + 1
    return {k for k in set(key[early & has]) if n_late.get(k, 0) >= minimum}


def set_aside(m, clones):
    """Section 2.6: the clones set aside (first eight hexadecimal digits of SHA-256('<short>|<cohort>|<label>'), read as
    an integer, divisible by 4); none if fewer than 50 analysed clones would be left."""
    out = set()
    for k in clones:
        cohort, label = k.split('|', 1)
        h = int(hashlib.sha256(f"{m['short']}|{cohort}|{label}".encode('utf-8')).hexdigest()[:8], 16)
        if h % 4 == 0:
            out.add(k)
    return out if len(clones) - len(out) >= MIN_CLONES_FOR_SET_ASIDE else set()


def dataset_set_aside(m):
    """The dataset's set-aside, decided once: at the primary minimum of 2 later end-state cells, every end state
    counting (before the fate rule, as for the draw). The same clones are set aside in every analysis of the dataset,
    the sensitivity at 5 later cells included, and in every part of it (a medium of the cytokine experiment), so that
    no analysis scores a clone held for the later test."""
    return set_aside(m, analysed_clones(m, 2))


def scored_mask(m, minimum=2, fates=None, held=None):
    """The scored cells: the early progenitor cells of the analysed clones that are not set aside. `held` is the
    dataset's set-aside (dataset_set_aside), given for a part of a dataset; it is never a part's or a minimum's own."""
    clones = analysed_clones(m, minimum, fates)
    held = dataset_set_aside(m) if held is None else held
    early, _ = masks(m, fates)
    key = clone_key(m)
    return early & np.isin(key, list(clones - held)), clones, held


def below_over_fates(m, scored, fates, minimum=2):
    """The scored clones (keys) whose later cells, counted over the fates only, fall below the minimum (section 2.5)."""
    over = analysed_clones(m, minimum, list(fates))
    return sorted((set(clone_key(m)[scored]) - {''}) - over)


def unscore_below_over_fates(m, scored, fates, minimum=2):
    """(the scored cells, the clones left unscored): in the named media (UNSCORED_OVER_FATES) exactly the named clones
    fall below the minimum over the fates, and their cells are left unscored; anywhere else none may. Any other set of
    clones (one not named, or a named one that does not fall below) raises BelowOverFates, and the loader stops."""
    short = below_over_fates(m, scored, fates, minimum)
    named = sorted(UNSCORED_OVER_FATES.get((m['short'], m.get('medium')), ()))
    if short != named:
        raise BelowOverFates(f"{len(short)} scored clones fall below the minimum of {minimum} later cells when only the "
                             f"fates are counted (section 2.5): {short[:5]}" +
                             (f'; the allowance of this medium names {named}' if named else ''))
    if not short:
        return scored, []
    return scored & ~np.isin(clone_key(m), short), short


def cap_scored_per_clone(m, scored, L, seed=0):
    """Plan, section 28: where the scored cells exceed half of L, each clone keeps at most m of its scored cells, drawn
    at random with seed 0 (the clones in sorted order, one generator), m the largest number that brings them to at
    most L/2; every clone stays. Returns the reduced mask and m (None where nothing is capped)."""
    if scored.sum() <= L // 2:
        return scored, None
    key = clone_key(m)
    clones = sorted(set(key[scored]))
    cells = {c: np.flatnonzero(scored & (key == c)) for c in clones}
    sizes = np.array([len(cells[c]) for c in clones])
    cap = 0
    while np.minimum(sizes, cap + 1).sum() <= L // 2 and cap + 1 <= sizes.max():
        cap += 1
    rng = np.random.default_rng(seed)
    out = np.zeros_like(scored)
    for c in clones:
        idx = cells[c]
        out[idx if len(idx) <= cap else rng.choice(idx, cap, replace=False)] = True
    return out, cap


def limit_keep(scored, L, seed=0):
    """Section 2.7, as benchmark/stageb/data/prepare.py's limit: every scored cell kept, the others drawn at random."""
    n = len(scored)
    keep = scored.copy()
    if L >= n:
        keep[:] = True
        return keep
    assert scored.sum() <= L, (int(scored.sum()), L)
    rest = np.flatnonzero(~scored)
    keep[np.random.default_rng(seed).choice(rest, L - int(scored.sum()), replace=False)] = True
    return keep


def fates(m, keep):
    """Plan, section 26: the end states whose end population holds at least 30 cells in the snapshot as drawn."""
    end = m['end_of'](m['label'])
    counts = {e: int(((end == e) & keep).sum()) for e in m['end_states']}
    return [e for e in m['end_states'] if counts[e] >= MIN_FATE_CELLS], counts
