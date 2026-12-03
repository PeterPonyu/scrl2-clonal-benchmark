"""Cell counts of end populations that the inclusion check did not record (plan, section 26), from cell metadata only:
- the cytokine experiment (C2), by medium: each medium's snapshot is the day-2 cells (labelled with the full cocktail,
  which held them) and that medium's later cells; its start population, its end populations (every end-state cell
  of the snapshot, at any time point) and its scored cells (the day-2 cells whose clone has at least 2 later end-state
  cells in that medium);
- scGESTALT (B6): each neuron class (Type N) and the oligodendrocytes and ependymal cells, the end states of the
  inclusion check, with the progenitor types (Type P) as the start population.
For each, the expected count in a snapshot limited to 49,116, 18,803 and 15,000 cells (every scored cell kept, the
others drawn at random; benchmark/stagec/limit_table.py), with the counts below 30 flagged. The realised counts are the
loader's, on the drawn snapshot (plan, section 26). No expression is read and no method is run.
Writes results/benchmark/stagec/fate_counts.{json,md}.
Usage  env/matrix/bin/python -I benchmark/stagec/fate_counts.py
"""
import gzip
import json
import os
import sys

import numpy as np
import pandas as pd
import scipy.io

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'benchmark', 'gate1b'))
import structure_check as SC  # noqa: E402

LIMITS = (49116, 18803, 15000)
FLAG = 30


def expected(c, s, N, S, L):
    return c if N <= L else s + (c - s) * (L - S) / (N - S)


def cytokine():
    d = os.path.join(SC.DATA, 'weinreb2020_cytokine_geo')
    stem = 'GSM4185644_stateFate_cytokinePerturbation'
    m = pd.read_csv(os.path.join(d, f'{stem}_metadata.txt.gz'), sep='\t')
    with gzip.open(os.path.join(d, f'{stem}_clone_matrix.mtx.gz'), 'rb') as fh:
        C = scipy.io.mmread(fh)
    clone, _, _ = SC.clone_vector(C, len(m))
    day = m['Time point'].to_numpy().astype(float).astype(int)
    lab = m['Cell type annotation'].astype(str).to_numpy()
    cond = m['Cytokine condition'].astype(str).to_numpy()
    start = ['Undifferentiated']
    ends = sorted(set(lab) - set(start))
    out = []
    for medium in sorted(set(cond[day != 2])):
        snap = (day == 2) | (cond == medium)
        late = snap & (day != 2) & np.isin(lab, ends) & (clone >= 0)
        n_late = np.bincount(clone[late], minlength=clone.max() + 2)
        early = snap & (day == 2) & np.isin(lab, start) & (clone >= 0)
        scored = early & (n_late[np.clip(clone, 0, None)] >= 2)
        N, S = int(snap.sum()), int(scored.sum())
        rows = dict(start=(int((snap & np.isin(lab, start)).sum()), S))
        rows.update({e: (int((snap & (lab == e)).sum()), 0) for e in ends})
        out.append(dict(dataset=f'cytokine, {medium}', cells=N, scored=S,
                        day2_cells=int((day == 2).sum()), later_cells=int((snap & (day != 2)).sum()), rows=rows))
    return out


def scgestalt():
    df, _, _ = SC.h5ad_obs(os.path.join(SC.DATA, 'raj2018_scgestalt_scltdb', 'Raj_2018_NatureBiotechnology.h5ad'))
    lab = df['celltype'].astype(str).to_numpy()
    typ = df['Type'].astype(str).to_numpy()
    rec = json.load(open(os.path.join(ROOT, 'results', 'benchmark', 'gate1b', 'structure', 'B6.json')))
    terminal = rec['end_states']
    rows = dict(start=(int((typ == 'P').sum()), rec['eligible']['n>=2']['early_cells']))
    for e in terminal:
        kind = 'neuron class' if ((lab == e) & (typ == 'N')).any() else 'other'
        rows[f'{e} ({kind})'] = (int((lab == e).sum()), 0)
    return [dict(dataset='scgestalt', cells=int(len(df)), scored=rec['eligible']['n>=2']['early_cells'], rows=rows)]


def main():
    items = cytokine() + scgestalt()
    md = ['| Snapshot (cells; scored) | Population | Cells | At 49,116 | At 18,803 | At 15,000 |', '|---|---|---|---|---|---|']
    flags = []
    for it in items:
        N, S = it['cells'], it['scored']
        md.append(f"| {it['dataset']} ({N:,}; {S:,}) | | | | | |")
        it['expected'] = {}
        for name, (c, s) in it['rows'].items():
            e = [expected(c, min(s, c), N, S, L) for L in LIMITS]
            it['expected'][name] = e
            mark = ['**' if (x < FLAG and name != 'start') else '' for x in e]
            md.append(f"| | {name} | {c:,} | " + ' | '.join(f'{m}{x:,.0f}{m}' for m, x in zip(mark, e)) + ' |')
            if name != 'start':
                flags += [dict(snapshot=it['dataset'], population=name, cells=c, limit=L, expected=round(x, 1))
                          for L, x in zip(LIMITS, e) if x < FLAG]
    base = os.path.join(ROOT, 'results', 'benchmark', 'stagec', 'fate_counts')
    with open(base + '.json', 'w') as fh:
        json.dump(dict(limits=list(LIMITS), flag_below=FLAG, items=items, flags=flags), fh, indent=1)
    with open(base + '.md', 'w') as fh:
        fh.write('\n'.join(md) + '\n')
    print('\n'.join(md))
    print(f'\n{len(flags)} expected counts below {FLAG}')


if __name__ == '__main__':
    main()
