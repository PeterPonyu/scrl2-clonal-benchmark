"""The expected numbers of cells of each start and end population in a snapshot limited to L cells (plan, section 25),
for L = 49,116, 18,803 and 15,000, from the counts already read: the inclusion check's records
(results/benchmark/gate1b/structure/), the tier-2 workstation copies' state counts
(benchmark/box/tier2_laptop_fingerprints.json) and the discovery inputs (their manifests and the scored set).

The limit keeps every scored cell and draws the others at random (PROTOCOL.md, section 2.7), so a population X with
c_X cells, s_X of them scored, is expected to keep s_X + (c_X - s_X) (L - S)/(N - S) cells, S being the dataset's scored
cells and N its cells; nothing is drawn where N <= L. Scored cells are progenitors, so no end population holds one. S is
every scored cell at the primary minimum of 2 later end-state cells, before the set-aside of a quarter of the clones
(the set-aside clones' cells are drawn like any other, which raises the expected counts by about 1%). An end population
expected below 30 cells is flagged. No method is run and no expression is read.
Writes results/benchmark/stagec/limit_table.{json,md}.
Usage  env/matrix/bin/python -I benchmark/stagec/limit_table.py
"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'benchmark'))
LIMITS = (49116, 18803, 15000)
FLAG = 30
REC = os.path.join(ROOT, 'results', 'benchmark', 'gate1b', 'structure')


def rec(i):
    with open(os.path.join(REC, f'{i}.json')) as fh:
        return json.load(fh)


def flat(ann):
    """Annotation counts summed over time points, if the record keeps them by time point."""
    out = {}
    for k, v in ann.items():
        if isinstance(v, dict) and all(isinstance(x, int) for x in v.values()) and 'cells' not in v:
            for kk, vv in v.items():
                out[kk] = out.get(kk, 0) + vv
        elif isinstance(v, dict) and 'cells' in v:
            out[k] = v['cells']
        else:
            out[k] = v
    return out


def confirmation():
    rows = []

    def add(name, tier, i, start, ends, scored=None, note='', groups=None):
        d = rec(i)
        el = d.get('eligible') or d.get('eligible_without_erythroid')
        S = scored if scored is not None else el['n>=2']['early_cells']
        rows.append(dict(dataset=name, tier=tier, cells=d['cells'], scored=S, start=start, ends=ends, note=note,
                         groups=groups))

    a = flat(rec('C1')['annotations'])
    add('invivo', '1', 'C1', a['Undifferentiated'] + a['Prog'],
        {e: a[e] for e in ('B', 'Baso', 'DC', 'Ery', 'Mono', 'NK', 'Neu', 'T')})
    a = flat(rec('C2')['annotations'])
    add('cytokine', '1', 'C2', a['Undifferentiated'],
        {e: a[e] for e in ('Ba', 'Eos', 'Er', 'Ma', 'Mk', 'Mo', 'Neu', 'cDC', 'pDC1', 'pDC2')},
        note='the whole file; each medium\'s snapshot (the day-2 cells and that medium\'s later cells) is limited too, '
             'and its end populations were not counted by medium')
    a = flat(rec('C3')['annotations'])
    add('ctm_lsk', '1', 'C3', a['MPP'] + a['MPP/GMP'] + a['MEP'],
        {e: a[e] for e in ('Baso/Eos', 'Ccr7_DC', 'Ery/Meg', 'Lym', 'Mast', 'Mono', 'Neutro', 'pDC')})
    a = flat(rec('C4')['annotations'])
    add('ctm_iep', '1', 'C4', a['early'], {e: a[e] for e in ('reprogramming', 'dead-end')})
    d = rec('C5')
    a7, a0 = d['annotations']['7'], d['annotations']['0']
    add('crest', '1', 'C5', a0['NPBL'] + a0['NPBM'] + a0['Rgl1'],
        {e: a7[e] for e in ('DA', 'GABABI', 'GABABL1', 'GABABL2', 'GABABL4', 'GABAUnk', 'GLUAL1', 'GLUBM1', 'GLUBM2',
                            'GLUFP', 'GLUMHB1')},
        scored=d['eligible_without_recurrent_strings']['n>=2']['early_cells'],
        note='scored cells of the primary clone (recurrent allele strings removed)')
    a = flat(rec('C8')['annotations'])
    add('cordblood', '1', 'C8', sum(a[e] for e in ('DC precursor', 'Early Erythroid', 'HSC/MPP 1', 'HSC/MPP 2', 'MEMP',
                                                   'Mid Erythroid', 'Mono precur', 'NMP')),
        {e: a[e] for e in ('Mast cell', 'Monocyte', 'DC')})
    a = flat(rec('C7')['annotations'])
    add('watermelon', '1, beside', 'C7', a['0'], {e: a[e] for e in ('14_high', '14_med', '14_low')})
    lib = rec('B1')['celltype_by_library']
    a = {k: sum(v.get(k, 0) for v in lib.values()) for k in set().union(*lib.values())}
    add('rodriguez', '1b', 'B1', a['HSC'], {e: a[e] for e in ('Mk', 'Ery', 'GM', 'Ba', 'preB', 'preDC')})
    a = flat(rec('B2')['annotations'])
    add('darlin', '1b', 'B2', a['HSC'], {e: a[e] for e in ('Meg', 'Ery', 'Neu', 'Mon', 'Baso', 'Dc')})
    d = rec('B6')
    t = {k: v['cells'] for k, v in d['cells_by_type'].items()}
    add('scgestalt', '1b', 'B6', t['P'], {'neurons (Type N, all classes together)': t['N'],
                                          'oligodendrocytes (Type O)': t['O'], 'ependymal cells (Type E)': t['E']},
        note='the inclusion check took each neuron class as its own end state; the record counts neurons only as one '
             'Type, so the classes\' own counts were not read')
    d = rec('B9')
    a = flat(d['annotations'])
    groups = dict(neurons=[e for e in d['end_states'] if e.startswith(('TEGLU', 'TEINH')) or
                           e in ('CR', 'DGGRC2', 'MSN1', 'OBDOP', 'OBNBL5')],
                  astrocytes=['ACTE1', 'ACTE2'], oligodendrocytes=['MFOL2', 'MOL1'], ependymal=['EPEN'])
    add('trex', '1b', 'B9', sum(a[e] for e in d['early_states']), {e: a[e] for e in d['end_states']},
        note='end states as the inclusion check took them (each annotation its own end state); section 14 names them '
             'by class, given below the fine rows', groups=groups)
    a = flat(rec('B11')['annotations'])
    add('itracer', '1b', 'B11', a['dien_NPC'] + a['hind_NPC'] + a['tel_NPC'],
        {e: a[e] for e in ('choroid_plexus', 'dien_neuron', 'hind_neuron', 'tel_neuron')})
    with open(os.path.join(ROOT, 'benchmark', 'box', 'tier2_laptop_fingerprints.json')) as fh:
        fp = json.load(fh)
    t2 = dict(setty=(('HSC_1', 'HSC_2'), ('Ery_2', 'Mono_2', 'DCs', 'CLP', 'Mega')),
              pancreas=(('Ngn3 low EP',), ('Alpha', 'Beta', 'Delta', 'Epsilon')),
              dentate=(('RadialGlia', 'RadialGlia2', 'nIPC'), ('Granule', 'ImmAstro', 'OPC')),
              lung=(('AT2', 'Club'), ('AT1', 'Ciliated', 'Goblet')),
              hemato=(('HSC',), ('Ery D', 'GFP+ MkP', 'Tom+ MkP', 'GMP/Neut progenitor B', 'Lymphoid C', 'DC progenitor')))
    for name, (st, en) in t2.items():
        sc = fp[name]['state_cells']
        start = sum(sc[e] for e in st)
        rows.append(dict(dataset=name, tier='2', cells=fp[name]['n_cells'], scored=start, start=start,
                         ends={e: sc[e] for e in en}, note='the workstation copy\'s counts; the matrix builds tier 2 '
                         'from the public records, whose counts may differ; in tier 2 the scored cells are the start '
                         'population', groups=None))
    return rows


def discovery():
    import numpy as np
    import truth as T
    out = []
    for ds, name in (('larry', 'the culture'), ('celltag', 'CellTag')):
        t = T.load(ds, T.PRIMARY_MIN_LATER)
        man = T.manifest(ds)
        obs = T.read_obs(ds)
        is_start = np.asarray(obs['is_start']).astype(str) == 'True'
        end = np.asarray(obs['end']).astype(str)
        rows = np.asarray(t['rows'])
        start = int(is_start.sum())
        start_scored = int(is_start[rows].sum())
        ends = {e: int((end == e).sum()) for e in man['ends']}
        ends_scored = {e: int((end[rows] == e).sum()) for e in man['ends']}
        out.append(dict(dataset=name, tier='discovery', cells=int(man['cells']), scored=int(len(rows)), start=start,
                        start_scored=start_scored, ends=ends, ends_scored=ends_scored, groups=None,
                        note='counts from the shared inputs; scored cells at the primary minimum'))
    return out


def expected(c, s, N, S, L):
    return c if N <= L else s + (c - s) * (L - S) / (N - S)


def main():
    rows = discovery() + confirmation()
    md = ['| Dataset (tier; cells; scored) | Population | Cells | At 49,116 | At 18,803 | At 15,000 |',
          '|---|---|---|---|---|---|']
    flags = []
    for r in rows:
        N, S = r['cells'], r['scored']
        ss = r.get('start_scored', S if r['tier'] != 'discovery' else None)
        ss = min(ss, r['start']) if ss is not None else min(S, r['start'])
        head = f"{r['dataset']} ({r['tier']}; {N:,}; {S:,})"
        e = [expected(r['start'], ss, N, S, L) for L in LIMITS]
        r['expected'] = {'start': e}
        md.append(f"| {head} | start | {r['start']:,} | " + ' | '.join(f'{x:,.0f}' for x in e) + ' |')
        for end, c in r['ends'].items():
            s_end = r.get('ends_scored', {}).get(end, 0)
            e = [expected(c, s_end, N, S, L) for L in LIMITS]
            r['expected'][end] = e
            mark = ['**' if x < FLAG else '' for x in e]
            md.append(f"| | {end} | {c:,} | " + ' | '.join(f'{m}{x:,.0f}{m}' for m, x in zip(mark, e)) + ' |')
            for L, x in zip(LIMITS, e):
                if x < FLAG:
                    flags.append(dict(dataset=r['dataset'], population=end, cells=c, limit=L, expected=round(x, 1)))
        for g, members in (r.get('groups') or {}).items():
            c = sum(r['ends'][m] for m in members)
            e = [expected(c, 0, N, S, L) for L in LIMITS]
            md.append(f"| | *class: {g}* | {c:,} | " + ' | '.join(f'{x:,.0f}' for x in e) + ' |')
        if r.get('note'):
            md.append(f"| | *{r['note']}* | | | | |")
    out = dict(limits=list(LIMITS), flag_below=FLAG, rows=rows, flags=flags)
    base = os.path.join(ROOT, 'results', 'benchmark', 'stagec', 'limit_table')
    with open(base + '.json', 'w') as fh:
        json.dump(out, fh, indent=1)
    with open(base + '.md', 'w') as fh:
        fh.write('\n'.join(md) + '\n')
    print('\n'.join(md))
    print(f'\n{len(flags)} expected counts below {FLAG}:')
    for f in flags:
        print(f"  {f['dataset']}: {f['population']} ({f['cells']} cells) at {f['limit']:,}: {f['expected']}")


if __name__ == '__main__':
    main()
