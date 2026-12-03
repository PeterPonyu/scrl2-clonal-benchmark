"""Section 5.2's sampling check and the divergence of sister cells on the confirmation data (piece 17), under ruling
R13 as the coordinating session fixed it (2026-11-29; DEVIATIONS, reading 22). Written after the first reading of the
confirmation results (2026-11-30 20:20:07). It changes no rule and no verdict (section 5.2: the ratio "is reported
without changing any rule"), and scales nothing on the confirmation data (5.2's sensitivity analysis is the culture's).

- B1 (Rodriguez-Fraticelli et al. 2020, GSE134242), the sampling check. A group is (mouse, HSC or Kit), as the library
  names give it (<mouse>_HSC<k>, <mouse>_Kit<k>, HSC_<mouse>_<k>, Kit_<mouse>_<k>). Its replicate libraries are the
  numbered ones within it, never across mice or across HSC and Kit, and a name of neither form stops the check. Each
  group's libraries are printed as the metadata has them (DEVIATIONS A4: the note on recipient 1992's Kit libraries is
  dropped; GEO and the metadata agree on five). B1 does not meet section 2.3's point 4 (its inclusion record), so it is
  outside every verdict and its check is printed as such.
- C3 (Jindal et al. 2023, CellTag-multi LSK), the divergence of sister cells between its two day-5 cultures, d5r1 and
  d5r2 (one population split and replated at 60 hours), as section 5.2 has it for the culture's wells. No sampling
  check: the lanes within each culture are not in the metadata on disk.
- No check, one line each: NOT_QUALIFYING. Not decided and not computed: UNDECIDED (C1, C2).

The statistics are benchmark/checks/sampling_check.py's (instances, stat, summarise). An instance is one clone's
end-state cells in one group (B1) or at day 5 (C3), with at least two units (libraries, cultures) holding at least 2
of them. B is the between-unit sum of squares of the composition; E[B] is its exact expectation under a random split
of the instance's cells into units of the observed sizes; R = sum B / sum E[B]. R comes with the percentile interval
over bootstrap draws of clones and the permutation p-value (2,000 draws, seed 0). The clones set aside (section 2.6)
enter no instance: their cells are unlabelled, as everywhere. The script reads each dataset's cell metadata through
benchmark/confirm/meta.py's reader (cell types, clone labels, cohorts, libraries): no expression and no run.
Usage  env/matrix/bin/python -I -W ignore benchmark/confirm/sampling.py
Writes results/benchmark/confirm/sampling_check.json and prints its lines.
"""
import json
import os
import re
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(ROOT, 'benchmark', 'checks'))
import score as SC  # noqa: E402
import snapshot as SNAP  # noqa: E402
import sampling_check as CHK  # noqa: E402

OUT = os.path.join(ROOT, 'results', 'benchmark', 'confirm', 'sampling_check.json')
INCLUSION = os.path.join(ROOT, 'results', 'benchmark', 'confirm', 'inclusion')
GROUP_FORMS = (re.compile(r'^(?P<mouse>\d+)_(?P<gate>HSC|Kit)(?P<rep>\d+)$'),
               re.compile(r'^(?P<gate>HSC|Kit)_(?P<mouse>\d+)_(?P<rep>\d+)$'))
SISTER_CULTURES = ('d5r1', 'd5r2')
NOT_QUALIFYING = {
    'B9': "each 10x run is one region of one brain (GEO's region field): no libraries made from one cell suspension",
    'C7': 'the reps are two experiments, and high, med and low are sort gates: no libraries made from one cell '
          'suspension, and no divergence of sister cells is computed',
    'C4': 'one stratum per group', 'C5': 'one stratum per group', 'B6': 'one stratum per group',
    'B11': 'one stratum per group', 'C8': 'its strata are sort gates', 'B2': 'its strata are tissues'}
UNDECIDED = {
    'C1': "not decided: the source's statement on how a sample became its numbered libraries was not available to us; "
          "moot, since C1 is outside every verdict (section 2.3, point 4)",
    'C2': "not decided: the source's statement on how a sample became its numbered libraries was not available to us"}


def group_of(library):
    """(mouse, HSC or Kit, replicate) of one of B1's libraries, from its name; a name of neither form is refused."""
    for form in GROUP_FORMS:
        g = form.match(library)
        if g:
            return g.group('mouse'), g.group('gate'), int(g.group('rep'))
    raise ValueError(f'B1: the library name {library!r} is of neither form; its group is not guessed')


def end_state_cells(m):
    """The later end-state cells of the clones not set aside (section 2.6; snapshot.py's own key, set-aside and
    masks), with every cell's clone key and end state, and the number of clones set aside."""
    key = SNAP.clone_key(m)
    held = SNAP.dataset_set_aside(m)
    _, late = SNAP.masks(m)
    keep = late & (key != '') & ~np.isin(key, sorted(held))
    return keep, key, m['end_of'](m['label']), len(held)


def summary(inst, rng):
    return CHK.summarise(inst, [CHK.stat(u, lab, rng) for _, u, lab in inst], rng)


def b1(m, rng):
    """B1's sampling check: overall and per group, with each group's libraries as the metadata has them."""
    keep, key, end, n_held = end_state_cells(m)
    lib = np.asarray(m['stratum']).astype(str)
    parsed = {x: group_of(x) for x in sorted(set(lib))}             # every library, the cells outside included
    group = np.array([f'{parsed[x][0]} {parsed[x][1]}' for x in lib])
    groups = {}
    for g in sorted(set(group), key=lambda s: (int(s.split()[0]), s.split()[1])):
        names = sorted(set(lib[group == g]), key=lambda x: parsed[x][2])
        groups[g] = dict(libraries=len(names), names=names)
    df = pd.DataFrame(dict(exp=group[keep], clone=key[keep], lib=lib[keep], label=end[keep]))
    inst = CHK.instances(df, 'lib', [])
    out = dict(all=summary(inst, rng), groups=groups, end_state_cells=int(keep.sum()), clones_set_aside=n_held)
    for g in groups:
        groups[g]['check'] = summary([x for x in inst if x[0][0] == g], rng)
    return out


def c3(m, rng):
    """C3's divergence of sister cells between its two day-5 cultures."""
    keep, key, end, n_held = end_state_cells(m)
    culture = np.asarray(m['stratum']).astype(str)
    sel = keep & np.isin(culture, SISTER_CULTURES)
    df = pd.DataFrame(dict(exp='C3', clone=key[sel], well=culture[sel], label=end[sel]))
    inst = CHK.instances(df, 'well', [])
    return dict(all=summary(inst, rng), cultures=list(SISTER_CULTURES), end_state_cells=int(sel.sum()),
                clones_set_aside=n_held)


def inclusion_met(ds, folder=None):
    """Section 2.3's point 4 as ledgered (results/benchmark/confirm/inclusion/<id>.json)."""
    with open(os.path.join(folder or INCLUSION, f'{ds}.json')) as fh:
        return bool(json.load(fh)['condition_met'])


def interval(s):
    if not s.get('instances'):
        return 'no instance (no clone with at least 2 end-state cells in each of two units)'
    lo, hi = s['R_ci95']
    return (f"R {s['R']:.3f} (95% interval {lo:.3f} to {hi:.3f}), permutation p {s['p_permutation']:.4f}, over "
            f"{s['instances']} instances, {s['clones']} clones and {s['cells']} cells")


def lines(res):
    b, c = res['B1'], res['C3']
    out = [f"B1 (tier 1b), section 5.2's sampling check (R13): {'outside every verdict (section 2.3, point 4 not met)' if not b['inclusion_met'] else 'in the verdicts'}"
           f"; printed beside, deciding nothing. {interval(b['all'])}; {len(b['groups'])} groups (mouse, HSC or Kit), "
           f"{sum(g['libraries'] for g in b['groups'].values())} libraries; {b['end_state_cells']} end-state cells of "
           f"the clones not set aside ({b['clones_set_aside']} clones set aside)"]
    for g, r in b['groups'].items():
        out.append(f"  {g}: {r['libraries']} libraries ({', '.join(r['names'])}); {interval(r['check'])}")
    out.append(f"C3 (tier 1), the divergence of sister cells between its day-5 cultures {' and '.join(c['cultures'])} "
               f"(section 5.2; R13): {interval(c['all'])}; {c['end_state_cells']} end-state cells of the clones not "
               f"set aside ({c['clones_set_aside']} clones set aside); no sampling check (the lanes within each "
               f"culture are not in the metadata on disk)")
    for ds, why in NOT_QUALIFYING.items():
        out.append(f'{ds}: no sampling check: {why}')
    for ds, why in UNDECIDED.items():
        out.append(f'{ds}: {why}')
    return out


def main():
    SC.confirmation_guard('sampling.main')          # guard 1: not in a process that imported the scorer check
    rng = np.random.default_rng(0)
    res = dict(B1=dict(b1(SC.reading(SC.NAME_OF['B1']), rng), inclusion_met=inclusion_met('B1')),
               C3=dict(c3(SC.reading(SC.NAME_OF['C3']), rng), inclusion_met=inclusion_met('C3')),
               not_qualifying=NOT_QUALIFYING, undecided=UNDECIDED,
               note='written after the first reading (2026-11-30 20:20:07); changes no rule and no verdict; '
                    'scales nothing on the confirmation data')
    tmp = OUT + '.tmp'
    with open(tmp, 'w') as fh:
        json.dump(SC.jsonable(res), fh, indent=1)
    os.replace(tmp, OUT)
    print('\n'.join(lines(res)))
    return 0


if __name__ == '__main__':
    sys.exit(main())
