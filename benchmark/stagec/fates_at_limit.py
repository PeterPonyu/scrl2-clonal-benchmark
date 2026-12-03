"""The fates of every confirmation dataset with clones in its snapshot limited to L cells (plan, section 26), and the
clone counts of PROTOCOL.md's section 2.4 recomputed over them, from cell metadata only (benchmark/confirm/meta.py,
benchmark/confirm/snapshot.py: the confirmation loaders' own rules and draw).

For each dataset (and each medium of the cytokine experiment): the scored cells at the primary minimum (2 later
end-state cells, every end state counting), less the set-aside clones; the snapshot at L (seed 0); each end
population's cells in it; the fates (at least 30 cells); and the analysed clones at 2 and at 5 later end-state cells
over all end states (the inclusion check's count, with clones split by cohort) and over the fates only, before the
set-aside (section 2.4's columns) and after it.
Writes results/benchmark/stagec/fates_at_limit_L<L>.{json,md}.
Usage  env/matrix/bin/python -I benchmark/stagec/fates_at_limit.py [--limit L]     (default: limit_decision.json's)
"""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'benchmark', 'confirm'))
import meta as MT  # noqa: E402
import snapshot as SN  # noqa: E402

MEDIA = ('Epo', 'G-csf', 'M-csf', 'SCF', 'full cocktail')


def one(m, L, held_of_dataset=None):
    held = SN.dataset_set_aside(m) if held_of_dataset is None else held_of_dataset   # once per dataset (section 2.6)
    scored, clones, held = SN.scored_mask(m, 2, held=held)
    scored, per_clone = SN.cap_scored_per_clone(m, scored, L)
    keep = SN.limit_keep(scored, L)
    fates, counts = SN.fates(m, keep)
    # Section 2.7: the scored cells' share of the cells of their time point, before and after the limit
    share = {}
    for d in sorted(set(m['day'][scored].tolist())):
        at = m['day'] == d
        share[str(d)] = dict(scored=int((scored & at).sum()), cells_before=int(at.sum()), cells_after=int((keep & at).sum()),
                             share_before=float((scored & at).sum() / at.sum()),
                             share_after=float((scored & at).sum() / (keep & at).sum()))
    out = dict(dataset=m['short'] + (f", {m['medium']}" if m.get('medium') else ''), tier=m['tier'], cells=m['cells'],
               scored=int(scored.sum()), scored_per_clone_at_most=per_clone, set_aside_clones=len(held), snapshot=int(keep.sum()), order=m['order'],
               end_counts=counts, fates=fates, left_out=[e for e in m['end_states'] if e not in fates],
               scored_share_by_time_point=share)
    for n in (2, 5):
        a_all = SN.analysed_clones(m, n)
        a_fat = SN.analysed_clones(m, n, fates)
        out[f'clones_{n}'] = dict(all_end_states=len(a_all), fates=len(a_fat), fates_after_set_aside=len(a_fat - held))
    rec = MT.SC_record(MT.RECORD[m['short']]) if not m.get('medium') else None
    if rec is not None:
        el = rec.get('eligible_without_recurrent_strings') if m['short'] == 'crest' else \
            (rec.get('eligible') or rec.get('eligible_without_erythroid'))
        out['inclusion_check'] = {f'clones_{n}': el[f'n>={n}']['clones'] for n in (2, 5)}
    return out


def main(L=None):
    if L is None:
        with open(os.path.join(ROOT, 'results', 'benchmark', 'stagec', 'limit_decision.json')) as fh:
            L = json.load(fh)['limit']
        if not L:
            sys.exit('L is not fixed (limit_decision.json): give --limit')
    L = int(L)
    rows = []
    for name, reader in MT.READERS.items():
        if name == 'cytokine':
            whole = reader()
            held = SN.set_aside(whole, SN.analysed_clones(whole, 2))     # the dataset's set-aside, for every medium
            rows.append(one(whole, L))
            rows += [one(reader(md), L, held) for md in MEDIA]
        else:
            rows.append(one(reader(), L))
        print(f"{rows[-1]['dataset']}: done", file=sys.stderr, flush=True)
    md = [f'Snapshot limit L = {L:,} (seed 0). Clones at 2 / 5 later end-state cells: over every end state (the '
          'inclusion check\'s count, clones split by cohort; the check\'s own count in brackets where it differs), over '
          'the fates, and over the fates after the set-aside.', '',
          '| Dataset (tier) | Cells; scored; in the snapshot | End states left out (cells in the snapshot) | Clones, '
          'every end state | Clones, fates | Clones, fates, after the set-aside |', '|---|---|---|---|---|---|']
    for r in rows:
        left = '; '.join(f"{e} ({r['end_counts'][e]})" for e in r['left_out']) or 'none'
        ic = r.get('inclusion_check', {})
        ae = ' / '.join(str(r[f'clones_{n}']['all_end_states']) + (f" [{ic[f'clones_{n}']}]" if ic and
                        ic[f'clones_{n}'] != r[f'clones_{n}']['all_end_states'] else '') for n in (2, 5))
        below = ' (below the minimum after the set-aside)' if r['clones_2']['fates_after_set_aside'] < 50 else ''
        md.append(f"| {r['dataset']} ({r['tier']}) | {r['cells']:,}; {r['scored']:,}; {r['snapshot']:,} | {left} | {ae} | "
                  f"{r['clones_2']['fates']} / {r['clones_5']['fates']} | "
                  f"{r['clones_2']['fates_after_set_aside']} / {r['clones_5']['fates_after_set_aside']}{below} |")
    md += ['', "The scored cells' share of the cells of their time point, before and after the limit (section 2.7; "
               'tier 1b: of all the cells):', '']
    for r in rows:
        parts = [f"{'day ' + d if r['tier'] != '1b' else 'all'}: {v['share_before']:.1%} before, {v['share_after']:.1%} after"
                 for d, v in r['scored_share_by_time_point'].items()]
        md.append(f"- {r['dataset']}: " + '; '.join(parts))
    base = os.path.join(ROOT, 'results', 'benchmark', 'stagec', f'fates_at_limit_L{L}')
    with open(base + '.json', 'w') as fh:
        json.dump(dict(limit=L, min_fate_cells=SN.MIN_FATE_CELLS, rows=rows), fh, indent=1)
    with open(base + '.md', 'w') as fh:
        fh.write('\n'.join(md) + '\n')
    print('\n'.join(md))


if __name__ == '__main__':
    a = sys.argv[1:]
    main(a[a.index('--limit') + 1] if '--limit' in a else None)
