"""Item 5 beside the frozen verdicts, round 2 (notes/benchmark/BESIDE_ROUND2_2026-12-01.md): claim 1 on identical
entrant-draw pairs.

**The ratios.** For each dataset that carries claim 1 (C2, C3, C4, C8, T1, T4, T5), each claim-1 entrant's paired ratio
per draw of 90% of the cells (section 9.1): in the 2-D UMAP from the frozen scores (results/benchmark/confirm/scores/
<id>.json, claim1.entrants.<e>.ratio_per_draw) and in the 2-D PCA from round 1's results/benchmark/beside/claim1/scores/
pca2_<id>.json (pca2.entrants.<e>.ratio_per_draw), each against the same draws on the 50 principal components.

**The pairs.** An entrant qualifies where it has a value in both spaces by section 9.1's rule (decide.claim1_dataset's
entrants in each space: its runs on all cells finished, its shares not flat, at least half of its draws with a ratio);
an entrant flat in a space "has no ratio" there, whatever number its draws carry. An (entrant, draw) pair is kept where
both spaces' ratios are defined (finite and above 0).

**L over the pairs** (strict_L), by decide.claim1_dataset itself with the median's entrants fixed to those that
qualify. Each entrant's ratio is kept in a draw only where it is defined in both spaces (NaN in both otherwise), so a
draw in which one of them has no value in either space is undefined in both (decide.median_over, section 9.1). The two
L's are over the same draws and the same entrants, and each is the mean over the defined draws of the log of the median
ratio (decide.median_log: for an even number, the mean of the two middle logarithms). The 2-D UMAP's L minus the
2-D PCA's is reported with both, with eligibility as the claim's rule gives it (three entrants, half of the draws
defined), beside the unmatched L's (the frozen 2-D UMAP's and pca2's).

**Beside** (matched_L), two looser readings:
- every draw with at least one pair, the median over the qualifying entrants whose pair is defined in that draw (the
  plan's wording);
- the same over every pair whose two ratios are numbers, section 9.1's entrant rule not applied.

**The check.** decide.claim1_dataset, given each file's own inputs (claim1.inputs, pca2.inputs), rebuilds its stored L,
per-draw values and entrants; each entrant's ratio_per_draw equals the inputs' ratios.

  env/matrix/bin/python -I benchmark/beside/pairs.py [ids...]    (default: C2 C3 C4 C8 T1 T4 T5)

Writes results/benchmark/beside/round2/pairs/: <id>.json, summary.md and record.md.
"""
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common as C  # noqa: E402

SC = C.SC
DEC = SC.DEC
OUT = os.path.join(C.OUT, 'round2', 'pairs')
PCA2 = os.path.join(C.OUT, 'claim1', 'scores')
IDS = ('C2', 'C3', 'C4', 'C8', 'T1', 'T4', 'T5')
TOL = 1e-12


def defined(v):
    """A ratio with a value: finite and above 0 (section 9.1: a ratio of 0 or infinite is no value)."""
    return v is not None and bool(np.isfinite(v)) and v > 0


def strict_L(umap, pca2, entrants):
    """L in each space by decide.claim1_dataset with the median's entrants fixed (entrants: those that qualify), each
    ratio kept only where it is defined in both spaces (NaN in both otherwise): a draw in which one of them has no
    value in either space is undefined in both. Returns each space's per-draw values and L, their difference (UMAP
    minus PCA), the defined draws (the same in both), eligibility and the reason where not eligible."""
    n = len(next(iter(umap.values()))) if umap else 0
    keep = {e: [defined(umap[e][d]) and defined(pca2[e][d]) for d in range(n)] for e in entrants}
    du = DEC.claim1_dataset({e: [umap[e][d] if keep[e][d] else np.nan for d in range(n)] for e in entrants},
                            entrants=list(entrants))
    dp = DEC.claim1_dataset({e: [pca2[e][d] if keep[e][d] else np.nan for d in range(n)] for e in entrants},
                            entrants=list(entrants))
    if not np.array_equal(np.isfinite(np.array(du['per_draw'], float)), np.isfinite(np.array(dp['per_draw'], float))):
        raise C.Mismatch('the two spaces\' defined draws differ over identical pairs')
    lu, lp = du['L'], dp['L']
    return dict(entrants=list(entrants), draws=n, defined=du['defined'],
                per_draw=dict(umap2=du['per_draw'], pca2=dp['per_draw']), L_umap2=lu, L_pca2=lp,
                L_umap2_minus_L_pca2=None if lu is None or lp is None else lu - lp, eligible=du['eligible'],
                why_not=du['why_not'], fewer_than_three_entrants=len(entrants) < 3)


def matched_L(umap, pca2, entrants):
    """Beside strict_L: L in each space over the (entrant, draw) pairs whose ratio is defined in both, every draw with
    at least one pair kept and its median taken over the pairs it has. umap, pca2: {entrant: ratio per draw}; entrants:
    the entrants that qualify. Returns per draw the entrants kept and each space's log median ratio (None for a draw
    without a pair), each space's L (the mean over the draws with a pair), their difference (UMAP minus PCA), and the
    counts."""
    n = len(next(iter(umap.values()))) if umap else 0
    per = []
    for d in range(n):
        ents = [e for e in entrants if defined(umap[e][d]) and defined(pca2[e][d])]
        if not ents:
            per.append(dict(entrants=[], umap2=None, pca2=None))
            continue
        per.append(dict(entrants=ents, umap2=DEC.median_log([umap[e][d] for e in ents]),
                        pca2=DEC.median_log([pca2[e][d] for e in ents])))
    ok = [p for p in per if p['entrants']]
    lu = float(np.mean([p['umap2'] for p in ok])) if ok else None
    lp = float(np.mean([p['pca2'] for p in ok])) if ok else None
    with_pair = sorted({e for p in ok for e in p['entrants']})
    return dict(per_draw=per, draws=n, draws_with_a_pair=len(ok), pairs=sum(len(p['entrants']) for p in ok),
                entrants=[e for e in entrants if e in with_pair], L_umap2=lu, L_pca2=lp,
                L_umap2_minus_L_pca2=(lu - lp) if ok else None,
                fewer_than_three_entrants=len(with_pair) < 3)


def rebuild(block, where):
    """decide.claim1_dataset on a file's own inputs: its stored decision again (Mismatch otherwise), and each
    entrant's ratio_per_draw equal to the inputs' ratios. Returns the number of values checked."""
    inp = block['inputs']
    got = DEC.claim1_dataset({e: [np.nan if v is None else v for v in r] for e, r in inp['ratios'].items()},
                             inp['runs'])
    want = block['decision']
    n = 0
    for k in ('L', 'per_draw', 'defined', 'entrants', 'eligible'):
        a, b = got.get(k), want.get(k)
        if k in ('L', 'per_draw'):
            a = np.array(a if isinstance(a, list) else [a], float)
            b = np.array(b if isinstance(b, list) else [b], float)
            same = a.shape == b.shape and np.allclose(a, b, rtol=0, atol=TOL, equal_nan=True)
        else:
            same = a == b
        if not same:
            raise C.Mismatch(f'{where}: decide.claim1_dataset rebuilds {k} {got.get(k)!r}, the file holds {b!r}')
        n += 1
    for e, r in inp['ratios'].items():
        a = np.array([np.nan if v is None else v for v in r], float)
        b = np.array([np.nan if v is None else v for v in block['entrants'][e]['ratio_per_draw']], float)
        if a.shape != b.shape or not np.allclose(a, b, rtol=0, atol=0, equal_nan=True):
            raise C.Mismatch(f'{where}: {e}\'s ratio_per_draw differs from the inputs\' ratios')
        n += 1
    return n


def ratios_of(block):
    return {e: [np.nan if v is None else float(v) for v in block['entrants'][e]['ratio_per_draw']] for e in DEC.CLAIM1}


def dataset(ds):
    fz = C.frozen(ds)['claim1']
    path = os.path.join(PCA2, f'pca2_{ds}.json')
    with open(path) as fh:
        p2 = json.load(fh)['pca2']
    checks = rebuild(fz, f'{ds} (frozen, 2-D UMAP)') + rebuild(p2, f'{ds} (pca2)')
    umap, pca2 = ratios_of(fz), ratios_of(p2)
    if len(next(iter(umap.values()))) != len(next(iter(pca2.values()))):
        raise C.Mismatch(f'{ds}: the two spaces have different numbers of draws')
    du, dp = fz['decision'], p2['decision']
    qualify = [e for e in DEC.CLAIM1 if e in du['entrants'] and e in dp['entrants']]
    res = strict_L(umap, pca2, qualify)
    loose = matched_L(umap, pca2, qualify)
    beside = matched_L(umap, pca2, list(DEC.CLAIM1))
    why = {e: dict(umap2=du['no_value'].get(e), pca2=dp['no_value'].get(e)) for e in DEC.CLAIM1 if e not in qualify}
    return dict(dataset=ds, entrants_with_a_value=dict(umap2=du['entrants'], pca2=dp['entrants']),
                qualify=qualify, not_qualifying=why, matched=res,
                beside_every_draw_with_a_pair=dict(
                    note='every draw with at least one pair, its median over the qualifying entrants whose pair is '
                         'defined there (the plan\'s wording); section 9.1 makes such a draw undefined',
                    **{k: loose[k] for k in ('pairs', 'entrants', 'draws_with_a_pair', 'L_umap2', 'L_pca2',
                                             'L_umap2_minus_L_pca2', 'per_draw')}),
                unmatched=dict(umap2=dict(L=du['L'], defined=du['defined'], draws=du['draws'], eligible=du['eligible'],
                                          why_not=du['why_not'], file=f'results/benchmark/confirm/scores/{ds}.json'),
                               pca2=dict(L=dp['L'], defined=dp['defined'], draws=dp['draws'], eligible=dp['eligible'],
                                         why_not=dp['why_not'], file=C.relative(path))),
                beside_every_numeric_pair=dict(
                    note='every (entrant, draw) pair whose two ratios are numbers above 0, section 9.1\'s entrant '
                         'rule (a flat entrant has no ratio) not applied',
                    **{k: beside[k] for k in ('pairs', 'entrants', 'draws_with_a_pair', 'L_umap2', 'L_pca2',
                                              'L_umap2_minus_L_pca2', 'fewer_than_three_entrants')}),
                checks=checks)


def summary(recs):
    md = ['# Claim 1 on identical entrant-draw pairs beside the frozen verdict (round 2, item 5)', '',
          '- **The pairs.** An entrant qualifies with a value in both spaces by section 9.1\'s rule (the entrants of '
          'decide.claim1_dataset in the 2-D UMAP, frozen, and in the 2-D PCA, round 1). Its ratio in a draw is kept '
          'where it is defined in both spaces (finite, above 0).',
          '- **L.** decide.claim1_dataset with the median\'s entrants fixed to those that qualify: a draw in which one '
          'of them has no value in either space is undefined in both (section 9.1), so both L\'s are over the same '
          'draws and entrants; L is the mean over the defined draws of the log of the median ratio. Each ratio is a '
          'space\'s scale-free change over that on the 50 principal components.',
          '- **The rule of three.** The claim needs three entrants and half of the draws defined; a dataset short of '
          'either is marked.',
          '- **Beside.** Two looser readings: every draw with at least one pair, its median over the pairs it has (the '
          'plan\'s wording); and the same over every pair of numeric ratios, the entrant rule not applied.', '',
          '| dataset | entrants qualifying | defined draws (the same in both) | L, 2-D UMAP | L, 2-D PCA | '
          'UMAP − PCA | unmatched L, 2-D UMAP (frozen) | unmatched L, 2-D PCA |', '|---|---|---|---|---|---|---|---|']
    for r in recs:
        m, u = r['matched'], r['unmatched']
        short = ' (fewer than three)' if m['fewer_than_three_entrants'] else ''
        md.append(f"| {r['dataset']} | {len(m['entrants'])}: {', '.join(m['entrants'])}{short} | {m['defined']} of "
                  f"{m['draws']}{'' if m['eligible'] else '; not eligible'} | {C.fmt(m['L_umap2'])} | "
                  f"{C.fmt(m['L_pca2'])} | {C.fmt(m['L_umap2_minus_L_pca2'])} | {C.fmt(u['umap2']['L'])} "
                  f"({u['umap2']['defined']} draws{'' if u['umap2']['eligible'] else '; not eligible'}) | "
                  f"{C.fmt(u['pca2']['L'])} ({u['pca2']['defined']} draws"
                  f"{'' if u['pca2']['eligible'] else '; not eligible'}) |")
    md += ['', '## Beside: the two looser readings', '',
           '| dataset | every draw with a pair: pairs (draws), UMAP − PCA | every numeric pair: pairs (entrants), '
           'UMAP − PCA |', '|---|---|---|']
    for r in recs:
        lo, b = r['beside_every_draw_with_a_pair'], r['beside_every_numeric_pair']
        md.append(f"| {r['dataset']} | {lo['pairs']} ({lo['draws_with_a_pair']}), "
                  f"{C.fmt(lo['L_umap2_minus_L_pca2'])} | {b['pairs']} ({len(b['entrants'])}), "
                  f"{C.fmt(b['L_umap2_minus_L_pca2'])} |")
    md += ['', '## Entrants that do not qualify, and why', '',
           'The reasons are decide.claim1_value\'s, copied: it names the space beside the 50 principal components '
           '"the UMAP", which in the 2-D PCA\'s file is the 2-D PCA.', '']
    for r in recs:
        for e, w in r['not_qualifying'].items():
            parts = [f'2-D UMAP: {w["umap2"]}' if w['umap2'] else '', f'2-D PCA: {w["pca2"]}' if w['pca2'] else '']
            md.append(f"- {r['dataset']} {e}: " + '; '.join(p for p in parts if p))
    md += ['', 'Where fewer than three entrants qualify, or fewer than half of the draws are defined, the claim\'s '
           'rule (section 9.1) gives the dataset no L; the matched values there are shown for reading only.', '']
    return '\n'.join(md) + '\n'


def main(ids):
    started = C.stamp()
    recs = []
    for ds in ids:
        rec = dataset(ds)
        recs.append(rec)
        C.write_json(os.path.join(OUT, f'{ds}.json'), rec)
        print(f'{C.stamp()} {ds}: written', flush=True)
    with open(os.path.join(OUT, 'summary.md'), 'w') as fh:
        fh.write(summary(recs))
    checks = sum(r['checks'] for r in recs)
    with open(os.path.join(OUT, 'record.md'), 'w') as fh:
        fh.write('# Record: claim 1 on identical entrant-draw pairs beside the frozen verdict (round 2, item 5)\n\n'
                 f'- Code: benchmark/beside/pairs.py at {C.commit()}.\n'
                 f'- Run: {started} to {C.stamp()}, `env/matrix/bin/python -I benchmark/beside/pairs.py '
                 f"{' '.join(ids)}`.\n"
                 '- Read: the frozen scores (results/benchmark/confirm/scores/<id>.json, claim1) and round 1\'s '
                 'results/benchmark/beside/claim1/scores/pca2_<id>.json, read only.\n'
                 f'- Checks: {checks} values, all equal: each file\'s decision rebuilt by decide.claim1_dataset from '
                 'its own inputs (L, per-draw values, defined draws, entrants, eligibility) and each entrant\'s '
                 'ratio_per_draw against the inputs\' ratios.\n'
                 f"- Written: {len(recs)} files <id>.json, summary.md and this record.\n")
    return recs


if __name__ == '__main__':
    main(sys.argv[1:] or list(IDS))
