"""Claim 3's state-only references beside its entrants (round 2, item 3; notes/benchmark/BESIDE_ROUND2_2026-12-01.md).

Each triplet's frozen score file (results/benchmark/staged/scores/calibrated/<base>.json, written by
benchmark/stagec/score_triplet.py) holds three references beside the entrants, each with its R_P and R_B:
- **The reader of the truth** (section 9.3). A ridge regression of the base member's progenitors' true probability of
  the fate on their expression, applied to every member's progenitors. Its R_B is 0 by construction, and its R_P "marks
  what the progenitors' states carry of the change". This is the positive control.
- **The state-only transfer reference** (section 6.4). k-nearest neighbours (k = 15) trained on the base member's
  clones. Section 9.3 says it understates what state carries in the simulations' noisy dimensions.
- **The reference trained on each member's own clones.** Section 9.3 reports it and does not check it.

**What is written.** Per family of claim 3 at the calibrated level (Wright-Fisher and LineageSim, the protocol's seeds
1001-1045, as the decision's), each reference's R_P and R_B per seed with its file and place, and
decide.claim3_entrant's record over them. That record gives the reference's evaluability and the means F4 draws (mean
|R_B| and mean R_P over the evaluated seeds).

**When a reference counts on a seed.** The references predict every progenitor, so the entrants' coverage rule (their
coverage of the progenitors in all three members at least half) has nothing to read. A reference is evaluated on a seed
where its R_P and R_B are both defined.

**The check.** Before anything is written, the entrants are read from the same files by simulations.claim3 and
simulations.claim3_inputs, as simulations.main reads them, and put through decide.claim3_entrant. Each entrant's
evaluability, counts and two means in each family are then checked against the frozen decision
(results/benchmark/confirm/decision.json). A difference stops it.

Writes results/benchmark/beside/round2/state_only/{state_only.json, summary.md, record.md}. No verdict rests on these.

  env/matrix/bin/python -I benchmark/beside/state_only.py [--out DIR]
"""
import argparse
import glob
import hashlib
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import common as C  # noqa: E402
import simulations as SIM  # noqa: E402  (benchmark/confirm, on common's path)

DEC = SIM.DEC
ROOT = C.ROOT
FOLDERS = tuple(os.path.join(SIM.STAGED, 'scores', x) for x in ('calibrated', 'hidden'))    # as simulations.main reads
CALIBRATED = FOLDERS[0]
DECISION = os.path.join(ROOT, 'results', 'benchmark', 'confirm', 'decision.json')
CLAIM3 = ('without_watermelon', 'claim3')          # where the decision holds claim 3: plots.dplace(decision, None, ...)
OUT = os.path.join(C.OUT, 'round2', 'state_only')
READER = 'reader of the truth (ridge on the base progenitors)'
TRANSFER = 'state-only transfer reference'
OWN = "reference trained on each member's own clones"
REFS = (READER, TRANSFER, OWN)
NOTE = {READER: 'the positive control (section 9.3): R_B is 0 by construction, and R_P marks what the progenitors\' '
                'states carry of the change',
        TRANSFER: 'section 6.4\'s reference: it understates what state carries in the simulations\' noisy dimensions '
                  '(section 9.3)',
        OWN: 'reported, not checked (section 9.3)'}
CHECKED = ('seeds', 'evaluated', 'evaluable', 'mean_abs_R_B', 'mean_R_P')
TOL = 1e-12


class Mismatch(RuntimeError):
    pass


def rel(path):
    return os.path.relpath(path, ROOT)


def sha256(path):
    h = hashlib.sha256()
    with open(path, 'rb') as fh:
        for block in iter(lambda: fh.read(1 << 20), b''):
            h.update(block)
    return h.hexdigest()


def number(v):
    """A defined value as a float; None for None or NaN."""
    return None if v is None or not np.isfinite(v) else float(v)


def read_references(folder=CALIBRATED):
    """{family: {reference: {seed: dict(R_P, R_B, file, place)}}} for claim 3's families at the calibrated level, from
    every triplet score file in the folder. A seed scored twice for a reference is refused, as simulations.claim3
    refuses it for an entrant."""
    out = {f: {r: {} for r in REFS} for f in DEC.FAMILIES}
    for path in sorted(glob.glob(os.path.join(folder, '*.json'))):
        with open(path) as fh:
            d = json.load(fh)
        fam, lv = SIM.level_of(d['base'])
        if fam not in out or lv != 'calibrated':
            continue
        seed = int(d['seed'])
        for k, r in enumerate(d['entrants']):
            if r['tool'] not in REFS:
                continue
            if seed in out[fam][r['tool']]:
                raise ValueError(f'{path}: seed {seed} of {fam} is scored twice for {r["tool"]}')
            out[fam][r['tool']][seed] = dict(R_P=r.get('R_P'), R_B=r.get('R_B'), file=rel(path),
                                             place=['entrants', k])
    return out


def over_seeds(by_seed, seeds, what):
    """One reference over the protocol's seeds, in order: its R_P, R_B, file and place per seed (None where it has no
    score), and evaluated where both values are defined. A seed outside the protocol's is refused."""
    extra = sorted(set(by_seed) - set(seeds))
    if extra:
        raise ValueError(f'{what}: seeds {extra} outside the protocol\'s')
    rows = [by_seed.get(s) or {} for s in seeds]
    R_P, R_B = [number(r.get('R_P')) for r in rows], [number(r.get('R_B')) for r in rows]
    evaluated = [p is not None and b is not None for p, b in zip(R_P, R_B)]
    return dict(seed=list(seeds), R_P=R_P, R_B=R_B, evaluated=evaluated, file=[r.get('file') for r in rows],
                place=[r.get('place') for r in rows])


def check_entrants(decision):
    """The entrants read from the same folders as simulations.main reads them, through decide.claim3_entrant, against
    the frozen decision's per-family records: {family: {entrant: dict(rebuilt, frozen)}}; a difference raises."""
    inp = SIM.claim3_inputs(SIM.claim3(list(FOLDERS)))
    frozen = decision
    for k in CLAIM3 + ('verdict', 'per_family'):
        frozen = frozen[k]
    out = {}
    for f in DEC.FAMILIES:
        out[f] = {}
        for e in DEC.CLAIM23:
            r = inp['families'][f][e]
            got = DEC.claim3_entrant(r['R_B'], r['R_P'], r['evaluated'], inp['seeds'][f])
            want = frozen[f][e]
            for key in CHECKED:
                a, b = got.get(key), want.get(key)
                same = (a is None and b is None) if (a is None or b is None) else (
                    abs(a - b) <= TOL if isinstance(a, float) else a == b)
                if not same:
                    raise Mismatch(f'{f}, {e}: {key} rebuilt {a!r}, frozen {b!r}')
            out[f][e] = dict(rebuilt={k: got.get(k) for k in CHECKED}, frozen={k: want.get(k) for k in CHECKED})
    return out


def build(decision):
    refs = read_references()
    entrants = check_entrants(decision)
    fams = {}
    for f in DEC.FAMILIES:
        seeds = [int(s) for s in SIM.CLAIM3_SEEDS[f]]
        per = {}
        for r in REFS:
            ps = over_seeds(refs[f][r], seeds, f'{f}, {r}')
            rec = DEC.claim3_entrant(ps['R_B'], ps['R_P'], ps['evaluated'], len(seeds))
            ev = [i for i, e in enumerate(ps['evaluated']) if e]
            extent = dict(R_P_min=min(ps['R_P'][i] for i in ev), R_P_max=max(ps['R_P'][i] for i in ev),
                          abs_R_B_max=max(abs(ps['R_B'][i]) for i in ev)) if ev else {}
            per[r] = dict(note=NOTE[r], **rec, **extent, per_seed=ps)
        fams[f] = dict(seeds=len(seeds), references=per, entrants_checked=entrants[f])
    return fams


def fmt(x, nd=3):
    return '—' if x is None else f'{x:.{nd}f}'


def summary(fams):
    md = ['# Claim 3\'s state-only references beside its entrants', '',
          'Round 2, item 3 (notes/benchmark/BESIDE_ROUND2_2026-12-01.md). Read from the triplets\' frozen score files '
          '(results/benchmark/staged/scores/calibrated/); no verdict rests on these. F4b draws the means beside F4\'s '
          'entrants (results/benchmark/beside/report/).', '',
          'Each reference\'s means are decide.claim3_entrant\'s over the seeds where it is evaluated (its R_P and R_B '
          'both defined; the references predict every progenitor, so the entrants\' coverage rule has nothing to '
          'read). Claim 3\'s region is |R_B| <= 0.2 and R_P >= 0.5 (section 9.3).', '']
    for f in DEC.FAMILIES:
        rec = fams[f]
        md += [f'## {"Wright-Fisher" if f == "wf" else "LineageSim"}, the calibrated level ({rec["seeds"]} seeds)', '',
               '| Reference | Evaluated seeds | Mean \\|R_B\\| | Mean R_P | R_P over seeds | Largest \\|R_B\\| '
               '| Note |',
               '|---|---|---|---|---|---|---|']
        for r in REFS:
            x = rec['references'][r]
            md.append(f"| {r} | {x['evaluated']} of {x['seeds']} | {fmt(x.get('mean_abs_R_B'))} | "
                      f"{fmt(x.get('mean_R_P'))} | {fmt(x.get('R_P_min'))} to {fmt(x.get('R_P_max'))} | "
                      f"{fmt(x.get('abs_R_B_max'))} | {x['note']} |")
        md += ['', 'The entrants, as the frozen decision holds them (F4\'s points), rebuilt from the same files and '
               'checked:', '', '| Entrant | Evaluated seeds | Mean \\|R_B\\| | Mean R_P |', '|---|---|---|---|']
        for e, v in rec['entrants_checked'].items():
            z = v['frozen']
            md.append(f"| {e} | {z['evaluated']} of {z['seeds']} | {fmt(z.get('mean_abs_R_B'))} | "
                      f"{fmt(z.get('mean_R_P'))} |")
        md.append('')
    return md


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument('--out', default=OUT)
    a = ap.parse_args(argv)
    with open(DECISION) as fh:
        decision = json.load(fh)
    fams = build(decision)
    files = {f: sum(1 for r in fams[f]['references'][READER]['per_seed']['file'] if r) for f in DEC.FAMILIES}
    res = dict(what='claim 3\'s state-only references beside its entrants, per family at the calibrated level '
                    '(round 2, item 3)',
               code=f'benchmark/beside/state_only.py at {C.commit()}',
               read=dict(folder=rel(CALIBRATED), files=files, decision=rel(DECISION), decision_sha256=sha256(DECISION)),
               rule='each reference evaluated on a seed where its R_P and R_B are both defined; its record is '
                    'decide.claim3_entrant\'s over the protocol\'s seeds (simulations.CLAIM3_SEEDS)',
               families=fams)
    C.write_json(os.path.join(a.out, 'state_only.json'), res)
    with open(os.path.join(a.out, 'summary.md'), 'w') as fh:
        fh.write('\n'.join(summary(fams)) + '\n')
    n = sum(len(fams[f]['entrants_checked']) for f in DEC.FAMILIES)
    with open(os.path.join(a.out, 'record.md'), 'w') as fh:
        fh.write('# Record: claim 3\'s state-only references beside its entrants\n\n'
                 f'- Code: benchmark/beside/state_only.py at {C.commit()}.\n'
                 f"- Read: {rel(CALIBRATED)}/ (the calibrated triplets' score files: "
                 f"{', '.join(f'{v} of {k}' for k, v in files.items())}), and, for the entrants' check, "
                 f"{rel(FOLDERS[1])}/ as simulations.main reads it; {rel(DECISION)} (sha256 {sha256(DECISION)}). "
                 'All read only.\n'
                 f'- Checked: {n} entrant records (seven entrants in two families), each one\'s evaluability, counts '
                 'and two means rebuilt from the files and equal to the frozen decision\'s.\n'
                 '- Written: state_only.json, summary.md, record.md.\n')
    return res


if __name__ == '__main__':
    main()
