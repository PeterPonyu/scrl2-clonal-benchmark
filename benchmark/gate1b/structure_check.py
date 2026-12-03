"""Gate 1b, check 2: the structure-only inclusion check of the downloaded confirmation datasets (notes/benchmark/
GATE1B.md). Reads metadata only (cell annotations, time or stage labels, clone labels, sampling-design fields); never
an expression matrix; runs no method and computes no score.

For each dataset it writes results/benchmark/gate1b/structure/<ID>.json:
  cells; time points; end states; cells with a clone label by time point; for tier 1, the clones holding at least one
  early non-terminal cell and at least n later end-state cells (n = 2 and 5), and those numbers at three quarters (the
  set-aside of plan section 13); every per-cell field that records a sorted population, a library, a well, a mouse or
  a condition, with its categories and counts.

Usage  env/matrix/bin/python -I benchmark/gate1b/structure_check.py <ID> [<ID> ...]
       (IDs as in benchmark/data/manifest_stageA.tsv; paths are read from there)
"""
import gzip
import json
import os
import sys

import numpy as np
import pandas as pd
import scipy.io
import scipy.sparse as sp

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
DATA = '/home/zeyufu/Desktop/data/datasets/LineageTraced'
OUT = os.path.join(ROOT, 'results', 'benchmark', 'gate1b', 'structure')
DESIGN_WORDS = ('population', 'library', 'well', 'mouse', 'recipient', 'condition', 'sample', 'batch', 'gate', 'sort',
                'replicate', 'tissue', 'donor', 'sorted', 'fraction')


def design_fields(df):
    out = {}
    for c in df.columns:
        if any(w in c.lower() for w in DESIGN_WORDS):
            vc = df[c].astype(str).value_counts()
            out[c] = dict(categories=int(len(vc)), counts={k: int(v) for k, v in vc.head(80).items()})
    return out


def clone_vector(C, n_cells):
    """One clone index per cell (-1 if none) from a cells x clones or clones x cells matrix; and the number of
    cells with more than one clone."""
    C = sp.csr_matrix(C)
    if C.shape[0] != n_cells and C.shape[1] == n_cells:
        C = C.T.tocsr()
    assert C.shape[0] == n_cells, (C.shape, n_cells)
    per = np.diff(C.indptr)
    clone = np.full(n_cells, -1)
    clone[per > 0] = np.asarray(C.argmax(1)).ravel()[per > 0]
    return clone, int((per > 1).sum()), int(C.shape[1])


def eligibility(clone, day, label, early_day, early_states, terminal, later_days, group=None):
    """Clones with >= 1 early non-terminal cell and >= n later end-state cells (per group if given)."""
    has = clone >= 0
    early = has & np.isin(day, early_day) & np.isin(label, early_states)
    late = has & np.isin(day, later_days) & np.isin(label, terminal)
    res = {}
    groups = [None] if group is None else sorted(set(group[late]))
    for g in groups:
        lm = late if g is None else (late & (group == g))
        n_late = np.bincount(clone[lm], minlength=clone.max() + 2)
        ec = np.unique(clone[early])
        for n in (2, 5):
            ok = ec[n_late[ec] >= n]
            cells = int(np.isin(clone[early], ok).sum())
            key = f'n>={n}' if g is None else f'{g}: n>={n}'
            res[key] = dict(clones=int(len(ok)), early_cells=cells, clones_at_three_quarters=int(len(ok) * 3 // 4))
    return res


def weinreb(folder, stem, early_states, cond_col=None):
    d = os.path.join(DATA, folder)
    m = pd.read_csv(os.path.join(d, f'{stem}_metadata.txt.gz'), sep='\t')
    with gzip.open(os.path.join(d, f'{stem}_clone_matrix.mtx.gz'), 'rb') as fh:
        C = scipy.io.mmread(fh)
    clone, multi, n_clones = clone_vector(C, len(m))
    day = m['Time point'].to_numpy().astype(float).astype(int)
    lab = m['Cell type annotation'].astype(str).to_numpy()
    terminal = sorted(set(lab) - set(early_states))
    later = sorted(set(day) - {2})
    out = dict(cells=int(len(m)), columns=list(m.columns), time_points={int(k): int(v) for k, v in
                                                                         zip(*np.unique(day, return_counts=True))},
               annotations={k: int(v) for k, v in pd.Series(lab).value_counts().items()},
               early_states=list(early_states), end_states=terminal, clones=n_clones, cells_in_two_or_more_clones=multi,
               cells_with_clone_by_time={int(t): int(((clone >= 0) & (day == t)).sum()) for t in np.unique(day)},
               design_fields=design_fields(m))
    out['eligible'] = eligibility(clone, day, lab, [2], early_states, terminal, later)
    if cond_col:
        cond = m[cond_col].astype(str).to_numpy()
        out['eligible_by_condition'] = eligibility(clone, day, lab, [2], early_states, terminal, later, group=cond)
        late = (clone >= 0) & np.isin(day, later) & np.isin(lab, terminal)
        early_clones = np.unique(clone[(clone >= 0) & (day == 2) & np.isin(lab, early_states)])
        k = pd.Series(cond[late]).groupby(clone[late]).nunique()
        out['clones_with_early_cell_and_end_cells_in_two_or_more_conditions'] = int(
            (k.reindex(early_clones).fillna(0) >= 2).sum())
    if 'Starting population' in m.columns:
        sp_ = m['Starting population'].astype(str).to_numpy()
        per_clone = pd.Series(sp_[clone >= 0]).groupby(clone[clone >= 0]).nunique()
        out['clones_spanning_two_starting_populations'] = int((per_clone > 1).sum())
    return out


def h5ad_obs(path):
    """The obs table of an .h5ad, read with h5py (no expression matrix), for anndata's old and new encodings."""
    import h5py
    with h5py.File(path, 'r') as f:
        o = f['obs']
        cols = {}
        if isinstance(o, h5py.Dataset):                       # very old compound encoding
            arr = o[:]
            return pd.DataFrame({n: arr[n] for n in arr.dtype.names}), list(f.keys()), {}
        cats_old = o['__categories'] if '__categories' in o else None
        for k in o.keys():
            if k == '__categories':
                continue
            v = o[k]
            if isinstance(v, h5py.Group) and 'codes' in v:
                cats = v['categories'][:]
                cats = np.array([c.decode() if isinstance(c, bytes) else c for c in cats])
                codes = v['codes'][:]
                cols[k] = np.where(codes >= 0, cats[np.clip(codes, 0, None)], 'NA')
            elif isinstance(v, h5py.Dataset):
                x = v[:]
                if cats_old is not None and k in cats_old:
                    cats = np.array([c.decode() if isinstance(c, bytes) else c for c in cats_old[k][:]])
                    x = np.where(x >= 0, cats[np.clip(x, 0, None)], 'NA')
                elif x.dtype.kind in ('S', 'O'):
                    x = np.array([c.decode() if isinstance(c, bytes) else c for c in x])
                cols[k] = x
        index_key = o.attrs.get('_index', '_index')
        df = pd.DataFrame({k: v for k, v in cols.items() if k != index_key})
        top = list(f.keys())
        obsm = list(f['obsm'].keys()) if 'obsm' in f else []
        shape = None
        if 'X' in f:
            X = f['X']
            shape = list(X.attrs['shape']) if 'shape' in X.attrs else list(X.shape)
    return df, top, dict(obsm=obsm, X_shape=shape)


def scltdb(folder, files):
    out = {}
    for fn in files:
        df, top, extra = h5ad_obs(os.path.join(DATA, folder, fn))
        info = dict(cells=int(len(df)), top_level=top, **extra, columns=list(df.columns), design_fields=design_fields(df))
        small = {}
        for c in df.columns:
            vc = df[c].astype(str).value_counts()
            small[c] = ({k: int(v) for k, v in vc.items()} if len(vc) <= 60 else f'{len(vc)} distinct values')
        info['column_values'] = small
        out[fn] = info
    return out


def cordblood(folder):
    """C8: the extracted AnnData of CLADES's cord-blood set (the pickle in the archive is never loaded)."""
    p = os.path.join(DATA, folder, 'extracted', 'CordBlood_Refine', 'adata_update.h5ad')
    df, top, extra = h5ad_obs(p)
    day = df['Timepoint'].astype(str).str.extract(r'(\d+)')[0].astype(int).to_numpy()
    lab = df['def_lab'].astype(str).to_numpy()
    cl = df['clones'].astype(str).to_numpy()
    codes, uniq = pd.factorize(cl)
    clone = np.where(cl == 'Clone_', -1, codes)
    terminal_all = ['Mast cell', 'Monocyte', 'DC', 'Late Erythroid']          # CLADES's terminal populations
    terminal_no_ery = ['Mast cell', 'Monocyte', 'DC']                        # erythroid excluded (plan, section 15)
    early_states = sorted(set(lab) - set(terminal_all))
    out = dict(cells=int(len(df)), top_level=top, **extra, columns=list(df.columns),
               time_points={int(k): int(v) for k, v in zip(*np.unique(day, return_counts=True))},
               annotations={k: int(v) for k, v in pd.Series(lab).value_counts().items()},
               cells_with_clone_by_time={int(t): int(((clone >= 0) & (day == t)).sum()) for t in np.unique(day)},
               clones=int(len(np.unique(clone[clone >= 0]))),
               type_by_batch=pd.crosstab(df['def_lab'], df['Batch']).to_dict(),
               design_fields=design_fields(df.assign(GFP_level=df['gfp_late'])),
               early_states=early_states)
    later = [10, 17]
    out['eligible_with_late_erythroid'] = eligibility(clone, day, lab, [3], early_states, terminal_all, later)
    out['eligible_without_erythroid'] = eligibility(clone, day, lab, [3], early_states, terminal_no_ery, later)
    return out


# ------------------------------------------------------------------- the scLTdb files of tier 1 (C3-C7), one rule each
MISSING = ('NA', 'nan', 'None', '', 'NaN')


def clone_codes(labels):
    """Integer clone per cell from a label column; -1 where the label is missing."""
    labels = pd.Series(np.asarray(labels).astype(str))
    codes, _ = pd.factorize(labels)
    return np.where(labels.isin(MISSING).to_numpy(), -1, codes)


def end_mix(clone, day, label, early_day, early_states, terminal, later_days, n=5):
    """The later end-state cells of the clones that meet the rule at n, counted by end state: shows that at least two
    end states are present among the clones that count."""
    has = clone >= 0
    early = has & np.isin(day, early_day) & np.isin(label, early_states)
    late = has & np.isin(day, later_days) & np.isin(label, terminal)
    n_late = np.bincount(clone[late], minlength=clone.max() + 2)
    ok = np.unique(clone[early])
    ok = ok[n_late[ok] >= n]
    sel = late & np.isin(clone, ok)
    return {k: int(v) for k, v in pd.Series(label[sel]).value_counts().items()}


def tier1_summary(df, clone, day, lab, early_day, early_states, terminal, later_days):
    return dict(cells=int(len(df)), columns=list(df.columns),
                time_points={str(k): int(v) for k, v in zip(*np.unique(day, return_counts=True))},
                annotations={str(k): {str(a): int(b) for a, b in pd.Series(lab[day == k]).value_counts().items()}
                             for k in np.unique(day)},
                cells_with_clone_by_time={str(t): int(((clone >= 0) & (day == t)).sum()) for t in np.unique(day)},
                clones=int(len(np.unique(clone[clone >= 0]))),
                early_states=list(early_states), end_states=list(terminal),
                design_fields=design_fields(df),
                eligible=eligibility(clone, day, lab, early_day, early_states, terminal, later_days),
                end_state_cells_in_clones_at_n5=end_mix(clone, day, lab, early_day, early_states, terminal, later_days))


def celltag_multi_lsk(folder):
    """C3. The state sample (day 2.5, `d2_5`) and two fate samples (day 5, `d5r1`, `d5r2`). The day-5 samples share
    clones with each other (one culture), so a clone is a CellTag-multi clone id (`barcodes`) across all three.
    Annotation: scLTdb's `celltype`. Early: day-2.5 cells in a progenitor state (MPP, MPP/GMP, MEP). End states: the
    mature types. Unk_1-3 are neither; the count with them as early cells is given beside."""
    df, top, extra = h5ad_obs(os.path.join(DATA, folder, 'Jindal_2023_NatureBiotechnology_LSK_RNA.h5ad'))
    day = np.where(df['sample'].astype(str) == 'd2_5', 2.5, 5.0)
    lab = df['celltype'].astype(str).to_numpy()
    clone = clone_codes(df['barcodes'])
    early_states = ['MPP', 'MPP/GMP', 'MEP']
    terminal = ['Baso/Eos', 'Ccr7_DC', 'Ery/Meg', 'Lym', 'Mast', 'Mono', 'Neutro', 'pDC']
    out = dict(top_level=top, **extra, **tier1_summary(df, clone, day, lab, [2.5], early_states, terminal, [5.0]))
    out['eligible_unknown_as_early'] = eligibility(clone, day, lab, [2.5], early_states + ['Unk_1', 'Unk_2', 'Unk_3'],
                                                   terminal, [5.0])
    s = df['sample'].astype(str).to_numpy()
    sets = {k: set(clone[(s == k) & (clone >= 0)]) for k in ('d2_5', 'd5r1', 'd5r2')}
    out['clones_shared'] = {'d2_5 & d5r1': len(sets['d2_5'] & sets['d5r1']), 'd2_5 & d5r2': len(sets['d2_5'] & sets['d5r2']),
                            'd5r1 & d5r2': len(sets['d5r1'] & sets['d5r2'])}
    return out


def celltag_multi_iep(folder):
    """C4. Two cultures (replicates r1 and r2; the clone ids carry the replicate, and no clone is shared between them).
    State sample day 3; fate samples days 12 and 21. scLTdb's `celltype` annotates every barcoded cell: day 3 'early';
    days 12 and 21 'reprogramming', 'dead-end' or 'transition'. End states: reprogramming and dead-end; with
    'transition' as a third, and with day 21 alone, beside."""
    df, top, extra = h5ad_obs(os.path.join(DATA, folder, 'Jindal_2023_NatureBiotechnology_iEP_RNA.h5ad'))
    day = df['sample'].astype(str).map({'D0': 0, 'B4D3': 3, 'B4D12': 12, 'B4D21': 21}).to_numpy().astype(int)
    lab = df['celltype'].astype(str).to_numpy()
    clone = clone_codes(df['barcodes'])
    terminal = ['reprogramming', 'dead-end']
    out = dict(top_level=top, **extra, **tier1_summary(df, clone, day, lab, [3], ['early'], terminal, [12, 21]))
    out['eligible_with_transition'] = eligibility(clone, day, lab, [3], ['early'], terminal + ['transition'], [12, 21])
    out['eligible_day21_only'] = eligibility(clone, day, lab, [3], ['early'], terminal, [21])
    rep = df['replicate'].astype(str).to_numpy()
    out['eligible_by_replicate'] = eligibility(clone, day, lab, [3], ['early'], terminal, [12, 21], group=rep)
    return out


def crest(folder):
    """C5. pandaCREST: ventral midbrains at E11.5 (three embryos), each split: part profiled at once, part grown as
    organoids for 7 days and profiled. scLTdb prefixes each allele string with its sample (`pandaE11_repN`,
    `OGN_repN`); the prefix is removed to link the two files, and a clone is an exact allele string (both arrays)
    within an embryo. Strings found in more than one embryo are recurrent edits, not clones; the counts are given as
    the rule reads the file, without those strings, and without them and with both arrays read.
    Early: E11.5 cells in a progenitor state (NPBL, NPBM, Rgl1); with neuroblasts beside. End states: the organoids'
    neuron classes (dopaminergic, GABAergic, glutamatergic)."""
    parts = []
    for fn, t, pre in (('Xie_2023_NatureMethods_E11_pandaCREST.h5ad', 0, 'pandaE11.5-rep'),
                       ('Xie_2023_NatureMethods_Organoid.h5ad', 7, 'pandaOGN-rep')):
        df, top, extra = h5ad_obs(os.path.join(DATA, folder, fn))
        df = df.assign(day=t, embryo=df['orig.ident'].astype(str).str.replace(pre, '', regex=False), file=fn)
        parts.append(df)
    df = pd.concat(parts, ignore_index=True)
    allele = df['barcodes'].astype(str).str.split('-', n=1).str[1]
    allele = allele.where(df['barcodes'].astype(str) != 'NA', 'NA')
    key = np.where(allele == 'NA', 'NA', df['embryo'] + '|' + allele)
    day = df['day'].to_numpy()
    lab = df['celltype'].astype(str).to_numpy()
    emb_per_allele = pd.Series(df['embryo'].to_numpy()[allele != 'NA']).groupby(allele[allele != 'NA'].to_numpy()).nunique()
    recurrent = set(emb_per_allele.index[emb_per_allele > 1])
    both = allele.str.split('-').apply(lambda p: isinstance(p, list) and len(p) == 2 and 'NA' not in p)
    early_states = ['NPBL', 'NPBM', 'Rgl1']
    neuroblasts = sorted({x for x in set(lab[day == 0]) if x.startswith('Nb')})
    terminal = sorted({x for x in set(lab[day == 7]) if x.startswith(('DA', 'GABA', 'GLU'))})
    clone = clone_codes(key)
    out = dict(**tier1_summary(df.drop(columns=['day', 'embryo', 'file']), clone, day, lab, [0], early_states, terminal,
                               [7]))
    out['embryos_linked'] = {f'E11.5 embryo {a} x organoid {b}': int(len(
        set(allele[(day == 0) & (df['embryo'] == a) & (allele != 'NA')]) &
        set(allele[(day == 7) & (df['embryo'] == b) & (allele != 'NA')]))) for a in '123' for b in '123'}
    out['allele_strings_in_more_than_one_embryo'] = int(len(recurrent))
    out['cells_carrying_them'] = int(allele.isin(recurrent).sum())
    clone_r = clone_codes(np.where(allele.isin(recurrent), 'NA', key))
    clone_rb = clone_codes(np.where(allele.isin(recurrent) | ~both, 'NA', key))
    out['eligible_without_recurrent_strings'] = eligibility(clone_r, day, lab, [0], early_states, terminal, [7])
    out['eligible_without_recurrent_strings_both_arrays'] = eligibility(clone_rb, day, lab, [0], early_states, terminal,
                                                                        [7])
    out['end_state_cells_without_recurrent_at_n5'] = end_mix(clone_r, day, lab, [0], early_states, terminal, [7])
    out['eligible_with_neuroblasts_as_early'] = eligibility(clone, day, lab, [0], early_states + neuroblasts, terminal,
                                                            [7])
    out['eligible_with_neuroblasts_without_recurrent'] = eligibility(clone_r, day, lab, [0], early_states + neuroblasts,
                                                                     terminal, [7])
    out['eligible_by_embryo_without_recurrent'] = eligibility(clone_r, day, lab, [0], early_states, terminal, [7],
                                                              group=df['embryo'].to_numpy())
    return out


def watermelon(folder):
    """C7. PC9 cells barcoded, then treated with osimertinib; days 0, 3, 7 and 14, two replicate flasks from day 3 that
    share clones (one barcoded population). The day-14 cells were sorted into three gates of a cycling reporter
    (mCherry high, medium, low), each sequenced as its own sample. The file's only annotation is the sample
    (`celltype` = `sample_type`). Early: day-0 cells; end states: the three day-14 gates.
    Clone: scLTdb's `barcodes`, as for every scLTdb file; here it is the cell's first lentiviral barcode. Cells can
    carry several (`lineage_barcode` lists them all); the count with the full set as the clone is given beside."""
    df, top, extra = h5ad_obs(os.path.join(DATA, folder, 'Oren_2021_Nature.h5ad'))
    day = df['time_point'].astype(str).astype(int).to_numpy()
    lab = df['sample_type'].astype(str).to_numpy()
    clone = clone_codes(df['barcodes'])
    terminal = ['14_high', '14_med', '14_low']
    out = dict(top_level=top, **extra, **tier1_summary(df, clone, day, lab, [0], ['0'], terminal, [14]))
    out['barcoded_end_state_cells_by_gate'] = {g: int(((clone >= 0) & (lab == g)).sum()) for g in terminal}
    full = df['lineage_barcode'].astype(str)
    out['cells_with_two_or_more_barcodes'] = int(full.str.contains(',').sum())
    out['barcode_sets'] = int(full[~full.isin(MISSING)].nunique())
    out['eligible_full_barcode_set'] = eligibility(clone_codes(full), day, lab, [0], ['0'], terminal, [14])
    return out


def eligibility_overlapping(cell, clone, early, late, group=None):
    """As `eligibility`, for clones that overlap: one (cell, clone) pair per barcode a cell carries, so a cell with
    several barcodes belongs to several clones. `early` and `late` are per-cell masks; early cells are counted once."""
    p = pd.DataFrame(dict(cell=cell, clone=clone))
    p['early'], p['late'] = early[p['cell']], late[p['cell']]
    p['group'] = 'all' if group is None else group[p['cell']]
    g = p.groupby('clone').agg(early=('early', 'sum'), late=('late', 'sum'), group=('group', 'first'))
    res = {}
    for grp in (['all'] if group is None else sorted(g['group'].unique())):
        gg = g[g['group'] == grp]
        for n in (2, 5):
            ok = gg.index[(gg['early'] >= 1) & (gg['late'] >= n)]
            cells = int(p.loc[p['clone'].isin(ok) & p['early'], 'cell'].nunique())
            key = f'n>={n}' if group is None else f'{grp}: n>={n}'
            res[key] = dict(clones=int(len(ok)), early_cells=cells, clones_at_three_quarters=int(len(ok) * 3 // 4))
    return res


def sisbar(folder):
    """C6. SISBAR (You et al. 2023; GEO GSE207921): progenitors are labelled with lentiviral barcodes, divide a little,
    and are split at random: half profiled at once, half grown to the next stage and profiled. Three independent
    labelling experiments: Exp 1 spans stages I and II, Exp 2 stages II and III, Exp 3 stages III and IV. Only the
    files of stages I and II are on disk, so only Exp 1 can be counted; Exp 2's stage-II cells are its early half.
    Days 13 and 21 (A2). Three replicates; scLTdb tags each barcode with its replicate and experiment (`-<rep>-<exp>`),
    and replicates share few barcodes, so a clone lies within one replicate.
    A cell's `barcodes` lists every viral barcode recovered from it; half the barcoded cells have two or more.
    - As the file reads: a clone is the exact list.
    - As the source labels progenitors (one barcode each): a clone is one barcode with every cell that carries it, so a
      cell with several barcodes belongs to several clones. Beside: without barcodes found in more than one replicate
      or experiment; with cells carrying at most one or two barcodes.
    - Linking cells through shared barcodes is not used: it chains most cells into a few components (reported).
    Early: stage-I cells in a progenitor state (I-NP*); with the neuroblasts (I-NbpHB) beside. End states: the
    differentiated types of stage II (motor, glutamatergic, GABAergic and serotonergic neurons; VLMCs); neurons only
    beside."""
    from scipy.sparse.csgraph import connected_components
    parts = []
    for d, fn in ((13, 'You_2023_CellStemCell_Stage_I.h5ad'), (21, 'You_2023_CellStemCell_Stage_II.h5ad')):
        df, top, extra = h5ad_obs(os.path.join(DATA, folder, fn))
        parts.append(df.assign(day=d))
    df = pd.concat(parts, ignore_index=True)
    s = df['sample'].astype(str)
    ex = s.str.extract(r'Exp_(\d)_Rep_(\d)')
    arm = ('Exp ' + ex[0] + ' rep ' + ex[1]).to_numpy()
    stage_arm = np.where(df['day'] == 13, 'I, ', 'II, ') + arm
    day = df['day'].to_numpy()
    lab = df['celltype'].astype(str).to_numpy()
    b = df['barcodes'].astype(str)
    has = ~b.isin(MISSING).to_numpy()
    early_states = ['I-NPMHB', 'I-NPaHB', 'I-NPpHB', 'I-NPvMB']
    neuroblasts = ['I-NbpHB']
    terminal = ['II-GABAs', 'II-Gluts', 'II-Motors', 'II-Seros', 'II-VLMCs']
    neurons = ['II-GABAs', 'II-Gluts', 'II-Motors', 'II-Seros']
    clone = clone_codes(b)                                                    # as the file reads: the exact list
    out = dict(**tier1_summary(df.drop(columns=['day']), clone, day, lab, [13], early_states, terminal, [21]))
    out['clones'] = f"{out['clones']} distinct barcode lists (as the file reads)"
    # one row per barcode a cell carries
    long = pd.DataFrame([(i, x) for i in np.where(has)[0] for x in b.iat[i].split(';') if x], columns=['cell', 'bc'])
    sfx = long['bc'].str.extract(r'^([ACGTN]+)-(\d+)-(\d+)$')
    out['barcode_suffix_matches_sample'] = float(((sfx[1] == ex[1].to_numpy()[long['cell']]) &
                                                  (sfx[2] == ex[0].to_numpy()[long['cell']])).mean())
    long['core'], long['arm'] = sfx[0], arm[long['cell']]
    nbc = np.bincount(long['cell'], minlength=len(df))
    out['barcoded_cells_by_number_of_barcodes'] = {str(k): int(v) for k, v in
                                                    pd.Series(nbc[has]).value_counts().sort_index().items()}
    out['distinct_barcodes'] = int(long['bc'].nunique())
    sets = pd.Series(long['core'].to_numpy()).groupby(stage_arm[long['cell']]).apply(set)
    out['core_barcodes_shared'] = {f'{a} x {c}': int(len(sets[a] & sets[c])) for i, a in enumerate(sets.index)
                                   for c in sets.index[i + 1:]}
    arms_per_core = long.groupby('core')['arm'].nunique()
    recurrent = set(arms_per_core.index[arms_per_core > 1])
    out['barcodes_in_more_than_one_replicate_or_experiment'] = int(len(recurrent))
    out['cells_carrying_them'] = int(long.loc[long['core'].isin(recurrent), 'cell'].nunique())
    # linking cells through shared barcodes, to show why it is not used
    bi, bu = pd.factorize(long['bc'])
    A = sp.csr_matrix((np.ones(len(long)), (long['cell'].to_numpy(), bi)), shape=(len(df), len(bu)))
    ncomp, comp = connected_components(A @ A.T, directed=False)
    sizes = pd.Series(comp[has]).value_counts()
    out['linked_through_shared_barcodes'] = dict(components=int(len(sizes)), largest=[int(x) for x in sizes.head(5)],
                                                 cells_in_the_three_largest=int(sizes.head(3).sum()))
    # as the source labels progenitors: each barcode a clone
    def per_barcode(keep, early_s=early_states, term=terminal, group=None):
        L = long[keep]
        e = np.isin(day, [13]) & np.isin(lab, early_s)
        t = np.isin(day, [21]) & np.isin(lab, term)
        return eligibility_overlapping(L['cell'].to_numpy(), L['bc'].to_numpy(), e, t, group)
    every = np.ones(len(long), bool)
    no_rec = ~long['core'].isin(recurrent).to_numpy()
    out['eligible_each_barcode_a_clone'] = per_barcode(every)
    out['eligible_each_barcode_a_clone_without_recurrent'] = per_barcode(no_rec)
    out['eligible_each_barcode_a_clone_cells_with_one_barcode'] = per_barcode(nbc[long['cell']] == 1)
    out['eligible_each_barcode_a_clone_cells_with_at_most_two'] = per_barcode(nbc[long['cell']] <= 2)
    out['eligible_each_barcode_a_clone_neurons_only'] = per_barcode(every, term=neurons)
    out['eligible_each_barcode_a_clone_with_neuroblasts_as_early'] = per_barcode(every, early_s=early_states + neuroblasts)
    out['eligible_each_barcode_a_clone_by_replicate'] = per_barcode(every, group=arm)
    e = np.isin(day, [13]) & np.isin(lab, early_states)
    t = np.isin(day, [21]) & np.isin(lab, terminal)
    g = long.assign(e=e[long['cell']], t=t[long['cell']]).groupby('bc').agg(e=('e', 'sum'), t=('t', 'sum'))
    ok = g.index[(g['e'] >= 1) & (g['t'] >= 5)]
    sel = long.loc[long['bc'].isin(ok) & t[long['cell']], 'cell'].unique()
    out['end_state_cells_each_barcode_a_clone_at_n5'] = {k: int(v) for k, v in pd.Series(lab[sel]).value_counts().items()}
    out['exp2_stage_II_barcoded_cells'] = int((has & (day == 21) & (ex[0].to_numpy() == '2')).sum())
    out['not_on_disk'] = 'stages III and IV (Exp 2 later half, Exp 3); Zenodo 12176634, 1,665,760,556 and 851,701,946 bytes'
    return out


# ------------------------------------------------------------------------- tier 1b: clone-mates in the same sample
def rodriguez_fraticelli(folder):
    """B1. Barcoded LT-HSCs transplanted, one harvest per recipient (16-24 weeks); five mice in three batch files. Each
    mouse has an HSC library and a Kit library (Kit+ progenitors). Clone: scLTdb's `barcodes` within a mouse (a blank
    string where a cell has none). Progenitor state: HSC. End states: the progenitor classes Mk, Ery, GM, Ba, preB,
    preDC; MPPs are neither."""
    parts = []
    for b in range(3):
        df, top, extra = h5ad_obs(os.path.join(DATA, folder, f'Rodriguez-Fraticelli_2020_Nature_batch{b}.h5ad'))
        samp = (df['samples'] if 'samples' in df.columns else df['X0']).astype(str)
        parts.append(pd.DataFrame(dict(batch=b, sample=samp, mouse=samp.str.extract(r'(\d+)')[0],
                                       library=np.where(samp.str.contains('HSC'), 'HSC', 'Kit'),
                                       celltype=df['celltype'].astype(str),
                                       barcode=df['barcodes'].astype(str).str.strip())))
    df = pd.concat(parts, ignore_index=True)
    key = np.where(df['barcode'].isin(MISSING), 'NA', df['mouse'] + '|' + df['barcode'])
    clone = clone_codes(key)
    lab = df['celltype'].to_numpy()
    day = np.zeros(len(df), int)
    terminal = ['Mk', 'Ery', 'GM', 'Ba', 'preB', 'preDC']
    out = dict(cells=int(len(df)), mice={k: int(v) for k, v in df['mouse'].value_counts().items()},
               celltype_by_library=pd.crosstab(df['celltype'], df['library']).to_dict(),
               cells_with_clone_by_library={k: int(((clone >= 0) & (df['library'] == k)).sum()) for k in ('HSC', 'Kit')},
               clones=int(len(np.unique(clone[clone >= 0]))), early_states=['HSC'], end_states=terminal,
               design_fields=dict(library='HSC or Kit, per mouse and replicate; the Kit library pools sorted progenitor '
                                          'populations (A2_DATASETS.md); the sorted population is not a per-cell field'))
    bc = df.loc[~df['barcode'].isin(MISSING)]
    out['barcodes_in_more_than_one_mouse'] = int((bc.groupby('barcode')['mouse'].nunique() > 1).sum())
    out['eligible'] = eligibility(clone, day, lab, [0], ['HSC'], terminal, [0])
    out['eligible_by_mouse'] = eligibility(clone, day, lab, [0], ['HSC'], terminal, [0], group=df['mouse'].to_numpy())
    out['end_state_cells_in_clones_at_n5'] = end_mix(clone, day, lab, [0], ['HSC'], terminal, [0])
    return out


def tier1b(clone, lab, early_states, terminal, group=None):
    """Clone-mates in the same sample: clones with >= 1 progenitor-state cell and >= n end-state cells."""
    day = np.zeros(len(lab), int)
    out = dict(eligible=eligibility(clone, day, lab, [0], early_states, terminal, [0]),
               end_state_cells_in_clones_at_n5=end_mix(clone, day, lab, [0], early_states, terminal, [0]))
    if group is not None:
        out['eligible_by_cohort'] = eligibility(clone, day, lab, [0], early_states, terminal, [0], group=group)
    return out


def label_counts(lab, clone):
    return {k: dict(cells=int(v), with_clone=int(((lab == k) & (clone >= 0)).sum()))
            for k, v in pd.Series(lab).value_counts().items()}


def darlin(folder):
    """B2. DARLIN (Li et al. 2023): one mouse (LL837), barcodes induced at E17 and read 10 weeks later in three
    tissues (skull, long bone `LF`, spleen), each a library. Clone: scLTdb's `barcodes` (-2147483648 = none), within the
    mouse; clones span tissues. Progenitor state: HSC. End states: Meg, Ery, Neu, Mon, Baso, Dc; LMPP and Intermediate
    are neither (LMPP as a progenitor beside)."""
    df, top, extra = h5ad_obs(os.path.join(DATA, folder, 'Li_2023_Cell.h5ad'))
    b = df['barcodes'].astype(str).replace('-2147483648', 'NA')
    clone = clone_codes(b)
    lab = df['celltype'].astype(str).to_numpy()
    terminal = ['Baso', 'Dc', 'Ery', 'Meg', 'Mon', 'Neu']
    tissue = df['tissue'].astype(str).to_numpy()
    out = dict(cells=int(len(df)), top_level=top, **extra, columns=list(df.columns), annotations=label_counts(lab, clone),
               clones=int(len(np.unique(clone[clone >= 0]))), early_states=['HSC'], end_states=terminal,
               design_fields=design_fields(df),
               clones_in_more_than_one_tissue=int(pd.Series(tissue[clone >= 0]).groupby(clone[clone >= 0]).nunique()
                                                  .gt(1).sum()),
               **tier1b(clone, lab, ['HSC'], terminal, group=tissue))
    out['eligible_with_LMPP_as_progenitor'] = tier1b(clone, lab, ['HSC', 'LMPP'], terminal)['eligible']
    return out


def carlin(folder):
    """B3. CARLIN (Bowling et al. 2020). The embryonic-barcoding file (`EB`: induced at E9.5, read in the adult) holds one
    mouse's bone marrow from four bones (`sample`). The five `5FU` files are four other mice (FO892 twice), two of them
    treated with 5-fluorouracil; they are counted beside. Clone: scLTdb's `barcodes`, within a mouse. Progenitor state:
    HSC. End states: Mono, Mk, Neu, Ery, Ly, Ba, DC, Eos; MPP, MyP and Other are neither."""
    terminal = ['Ba', 'DC', 'Eos', 'Ery', 'Ly', 'Mk', 'Mono', 'Neu']
    d = os.path.join(DATA, folder, 'extracted')
    df, top, extra = h5ad_obs(os.path.join(d, 'Bowling_2020_Cell_EB.h5ad'))
    clone = clone_codes(df['barcodes'])
    lab = df['celltype'].astype(str).to_numpy()
    out = dict(file='Bowling_2020_Cell_EB.h5ad', cells=int(len(df)), top_level=top, **extra, columns=list(df.columns),
               annotations=label_counts(lab, clone), clones=int(len(np.unique(clone[clone >= 0]))),
               early_states=['HSC'], end_states=terminal, design_fields=design_fields(df),
               **tier1b(clone, lab, ['HSC'], terminal, group=df['sample'].astype(str).to_numpy()))
    parts = []
    for fn in sorted(os.listdir(d)):
        if '_5FU_' not in fn:
            continue
        x, _, _ = h5ad_obs(os.path.join(d, fn))
        mouse = fn.rsplit('_', 1)[1].split('-')[0]
        parts.append(pd.DataFrame(dict(file=fn, mouse=mouse, treated='Control' not in fn, barcode=x['barcodes'].astype(str),
                                       celltype=x['celltype'].astype(str))))
    f = pd.concat(parts, ignore_index=True)
    key = np.where(f['barcode'].isin(MISSING), 'NA', f['mouse'] + '|' + f['barcode'])
    c5 = clone_codes(key)
    l5 = f['celltype'].to_numpy()
    fo = f[(f['mouse'] == 'FO892') & ~f['barcode'].isin(MISSING)]
    out['5FU_files'] = dict(cells_by_file={k: int(v) for k, v in f['file'].value_counts().items()},
                            barcoded_by_mouse={k: int(v) for k, v in f.loc[c5 >= 0, 'mouse'].value_counts().items()},
                            barcodes_shared_by_FO892s_two_files=int(len(set(fo.loc[fo['file'].str.contains('SC-1'), 'barcode'])
                                                                       & set(fo.loc[fo['file'].str.contains('SC-2'), 'barcode']))),
                            **tier1b(c5, l5, ['HSC'], terminal, group=f['mouse'].to_numpy()))
    return out


def polylox(folder):
    """B4. PolyloxExpress (Pei et al. 2020): one file per mouse; each sorted progenitor gate (HSC, MPP, CMP, CLP) was
    profiled as its own sample. Clone: the Polylox barcode (`barcodes`, the most-read one); `rarePBC` keeps the barcodes
    rare enough to mark one clone. The files hold no end state."""
    d = os.path.join(DATA, folder, 'extracted')
    out = {}
    for fn in sorted(os.listdir(d)):
        df, top, extra = h5ad_obs(os.path.join(d, fn))
        clone = clone_codes(df['barcodes'])
        rare = clone_codes(df['rarePBC'])
        lab = df['celltype'].astype(str).to_numpy()
        out[fn] = dict(cells=int(len(df)), **extra, columns=list(df.columns), annotations=label_counts(lab, clone),
                       clones=int(len(np.unique(clone[clone >= 0]))), cells_with_a_rare_barcode=int((rare >= 0).sum()),
                       rare_barcodes=int(len(np.unique(rare[rare >= 0]))), design_fields=design_fields(df))
    return dict(files=out, end_states=[], note='every cell is in a sorted progenitor gate; no end state is in the files')


def scgestalt(folder):
    """B6. scGESTALT (Raj et al. 2018): zebrafish brains at 23-25 dpf, edited at the one-cell stage and at 30 hpf. Three
    fish carry read barcodes (prefixes ZF1-3 = fish f3, f5, f6). Clone: an exact allele string within a fish. Progenitor
    state: the source's progenitor type (`Type` P: radial glia and progenitors). End states: the neuron classes (`Type`
    N), oligodendrocytes and ependymal cells; OPCs and differentiating oligodendrocytes are neither. Beside: every
    non-progenitor class (microglia, blood and vascular cells too)."""
    df, top, extra = h5ad_obs(os.path.join(DATA, folder, 'Raj_2018_NatureBiotechnology.h5ad'))
    b = df['barcodes'].astype(str)
    clone = clone_codes(b)
    lab = df['celltype'].astype(str).to_numpy()
    typ = df['Type'].astype(str).to_numpy()
    early_states = sorted(set(lab[typ == 'P']))
    terminal = sorted(set(lab[typ == 'N']) | {'Oligodendrocyte', 'Ependymal cells'})
    every = sorted(set(lab[typ != 'P']) - {'OPC', 'Differentiating Oligodendrocyte'})
    has = ~b.isin(MISSING)
    allele = b[has].str.split('__', n=1).str[1]
    fish = df.loc[has, 'orig.ident'].astype(str)
    shared = (pd.Series(fish.to_numpy()).groupby(allele.to_numpy()).nunique() > 1)
    out = dict(cells=int(len(df)), top_level=top, **extra, columns=list(df.columns),
               cells_by_type={k: dict(cells=int(v), with_clone=int(((typ == k) & (clone >= 0)).sum()))
                              for k, v in pd.Series(typ).value_counts().items()},
               clones=int(len(np.unique(clone[clone >= 0]))), early_states=early_states, end_states=terminal,
               design_fields=design_fields(df), alleles_in_more_than_one_fish=int(shared.sum()),
               **tier1b(clone, lab, early_states, terminal, group=df['orig.ident'].astype(str).to_numpy()))
    out['eligible_every_non_progenitor_class'] = tier1b(clone, lab, early_states, every)['eligible']
    return out


def trex(folder):
    """B9. TREX (Ratz et al. 2022): forebrains labelled at E9.5 and read at P11-P14, five brains (four labelled; one
    control without lentivirus), each dissected into cortex, hippocampus and striatum. Clone: scLTdb's `barcodes`; no
    clone spans two brains. Progenitor states: radial glia-like cells (RGDG, RGSZ) and neuronal intermediate progenitors
    (SZNBL). End states: neurons, astrocytes, mature and myelin-forming oligodendrocytes, ependymal cells. Neither: OPCs,
    committed and newly formed oligodendrocytes, neuroblasts, microglia and macrophages. Beside: OPCs and neuroblasts as
    progenitors too."""
    df, top, extra = h5ad_obs(os.path.join(DATA, folder, 'extracted', 'Ratz_2022_NatureNeuroscience_RNA.h5ad'))
    clone = clone_codes(df['barcodes'])
    lab = df['celltype'].astype(str).to_numpy()
    desc = df.groupby('celltype')['description'].first().astype(str).to_dict()
    early_states = ['RGDG', 'RGSZ', 'SZNBL']
    intermediate = ['OPC', 'COP1', 'NFOL1', 'DGNBL1', 'DGGRC1', 'OBNBL3']
    not_neural = ['MGL1', 'MGL3', 'PVM1']
    terminal = sorted(set(lab) - set(early_states) - set(intermediate) - set(not_neural))
    out = dict(cells=int(len(df)), top_level=top, **extra, columns=list(df.columns), annotations=label_counts(lab, clone),
               descriptions=desc, clones=int(len(np.unique(clone[clone >= 0]))), early_states=early_states,
               end_states=terminal, neither=intermediate + not_neural, design_fields=design_fields(df),
               **tier1b(clone, lab, early_states, terminal, group=df['brain'].astype(str).to_numpy()))
    out['eligible_with_OPCs_and_neuroblasts_as_progenitors'] = tier1b(clone, lab, early_states + intermediate,
                                                                      terminal)['eligible']
    out['clone_sizes'] = pd.Series(clone[clone >= 0]).value_counts().describe().round(1).to_dict()
    return out


def itracer(folder):
    """B11. iTracer (He et al. 2022): stem cells carry integrated barcodes (often several), organoids are grown from
    them and scars are induced later; each organoid is one sample (`orig.ident`; 12 organoids, days 15 to 46), read
    once. The whole-organoid file is used; the day-15 file holds progenitor classes only, and the perturbation file is
    labelled by FACS gate. Clone, within an organoid:
    - as the file reads, scLTdb's `barcodes` (the cell's barcode list with its scars);
    - the barcode list without scars (`GeneBarcodeMerge`, the stem-cell clone);
    - each barcode a clone, holding every cell that carries it.
    Progenitor states: the NPC classes (dien, hind, tel). End states: the neuron classes and choroid plexus; neither:
    mesen, nc, pns, retina, epi, mg. Neurons only beside."""
    d = os.path.join(DATA, folder, 'extracted')
    df, top, extra = h5ad_obs(os.path.join(d, 'He_2022_NatureMethods_WholeOrgan.h5ad'))
    org = df['orig.ident'].astype(str).to_numpy()
    lab = df['celltype'].astype(str).to_numpy()
    early_states = ['dien_NPC', 'hind_NPC', 'tel_NPC']
    terminal = ['choroid_plexus', 'dien_neuron', 'hind_neuron', 'tel_neuron']
    neurons = ['dien_neuron', 'hind_neuron', 'tel_neuron']
    b = df['barcodes'].astype(str)
    g = df['GeneBarcodeMerge'].astype(str)
    clone = clone_codes(np.where(b.isin(MISSING), 'NA', org + '|' + b))
    clone_g = clone_codes(np.where(g.isin(MISSING), 'NA', org + '|' + g))
    is_bc = lambda x: len(x) >= 6 and set(x) <= set('ACGTN')
    long = pd.DataFrame([(i, f'{org[i]}|{x}') for i in np.where(~g.isin(MISSING))[0] for x in g.iat[i].split('_')
                         if is_bc(x)], columns=['cell', 'bc'])
    nbc = np.bincount(long['cell'], minlength=len(df))
    e = np.isin(lab, early_states)
    out = dict(cells=int(len(df)), top_level=top, **extra, columns=list(df.columns), annotations=label_counts(lab, clone),
               organoids={k: int(v) for k, v in pd.Series(org).value_counts().items()},
               clones=f"{len(np.unique(clone[clone >= 0]))} barcode-and-scar lists within an organoid (as the file reads)",
               barcode_lists_without_scars=int(len(np.unique(clone_g[clone_g >= 0]))),
               barcoded_cells_by_number_of_barcodes={str(k): int(v) for k, v in
                                                     pd.Series(nbc[~g.isin(MISSING).to_numpy()]).value_counts()
                                                     .sort_index().items()},
               early_states=early_states, end_states=terminal, design_fields=design_fields(df),
               **tier1b(clone, lab, early_states, terminal, group=org))
    out['eligible_barcode_list_without_scars'] = tier1b(clone_g, lab, early_states, terminal)['eligible']
    out['eligible_each_barcode_a_clone'] = eligibility_overlapping(long['cell'].to_numpy(), long['bc'].to_numpy(), e,
                                                                   np.isin(lab, terminal))
    out['eligible_each_barcode_a_clone_cells_with_one_barcode'] = eligibility_overlapping(
        long['cell'].to_numpy()[nbc[long['cell']] == 1], long['bc'].to_numpy()[nbc[long['cell']] == 1], e,
        np.isin(lab, terminal))
    out['eligible_neurons_only'] = tier1b(clone, lab, early_states, neurons)['eligible']
    day15, _, _ = h5ad_obs(os.path.join(d, 'He_2022_NatureMethods_Day15.h5ad'))
    out['day15_file'] = dict(cells=int(len(day15)), annotations={k: int(v) for k, v in
                                                                 day15['celltype'].astype(str).value_counts().items()},
                             note='progenitor classes only; no end state')
    return out


def trackerseq_ge(folder):
    """B8. TrackerSeq in the ganglionic eminence (GEO GSE255455): the processed Seurat object of samples 15-18, read with
    benchmark/gate1b/rdata_safe.py (pure Python: nothing in the file is evaluated, and the expression matrices are
    stepped over). Only the object's cell metadata are reported."""
    sys.path.insert(0, HERE)
    import rdata_safe as R
    sys.setrecursionlimit(100000)
    objs = R.read_rdata(os.path.join(DATA, folder, 'GSE255455_Sample15_16_17_18.Rdata.gz'))
    out = {}
    for name, obj in objs.items():
        cls = R.attr(obj, 'class')
        info: dict = dict(r_class=list(cls) if cls is not None else None)
        md = obj.attrs.get('meta.data') if isinstance(obj, R.RVector) else None
        if md is not None:
            cols = dict(zip(R.names(md), md.values))
            info['cells'] = int(next(iter(cols.values())).length)
            info['metadata_columns'] = list(cols)
            info['column_values'] = {
                k: ({str(a): int(b) for a, b in pd.Series(v.values).astype(str).value_counts().items()}
                    if v.type == R.STRSXP and len(set(v.values)) <= 40 else f'{v.length} values')
                for k, v in cols.items()}
            info['assays'] = R.names(obj.attrs['assays'])
            info['clone_like_columns'] = [k for k in cols if any(w in k.lower() for w in
                                                                 ('clone', 'barcode', 'lineage', 'tracker', 'lbc'))]
        out[name] = info
    return dict(objects=out, note='no clone label in the object; GEO also lists GSE255455_RAW.tar (2.1 GB, per-sample '
                                  'RData), not downloaded')


def lung_cospar(folder):
    """B5. Lung differentiation (Hurley et al. 2020), CoSpar's preprocessed file, on disk since 2026-11-19 and first
    opened for this check (plan, section 17). Cells sorted at day 17 (`pos_17`) and day 21 (`pos_21`), and day-27 cells.
    The clone matrix (`obsm/X_clone`) labels day-27 cells only. Annotation (`state_info`): at day 27, Endoderm, Gut, NLE,
    PNEC and iAEC2; the day-17 and day-21 cells are all 'Others'. Progenitor state at day 27: Endoderm, the only
    non-terminal class. End states: iAEC2, PNEC, Gut, NLE."""
    import h5py
    p = os.path.join(DATA, folder, 'Lung_pos17_21_D27_adata_preprocessed.h5ad')
    df, top, extra = h5ad_obs(p)
    with h5py.File(p, 'r') as f:
        g = f['obsm']['X_clone']
        C = sp.csr_matrix((g['data'][:], g['indices'][:], g['indptr'][:]), shape=tuple(g.attrs['shape']))
    clone, multi, n = clone_vector(C, len(df))
    t = df['time_info'].astype(str).to_numpy()
    lab = df['state_info'].astype(str).to_numpy()
    terminal = ['Gut', 'NLE', 'PNEC', 'iAEC2']
    d27 = t == 'D27'
    out = dict(cells=int(len(df)), top_level=top, **extra, columns=list(df.columns),
               annotations_by_time={k: {a: int(b) for a, b in pd.Series(lab[t == k]).value_counts().items()}
                                    for k in np.unique(t)},
               cells_with_clone_by_time={k: int(((clone >= 0) & (t == k)).sum()) for k in np.unique(t)},
               clones=n, cells_in_two_or_more_clones=multi, early_states=['Endoderm'], end_states=terminal,
               design_fields=design_fields(df),
               cells_with_clone_by_state_at_day27={k: int(((clone >= 0) & d27 & (lab == k)).sum())
                                                   for k in np.unique(lab[d27])},
               **tier1b(np.where(d27, clone, -1), lab, ['Endoderm'], terminal))
    return out


TIER1 = {'C3': celltag_multi_lsk, 'C4': celltag_multi_iep, 'C5': crest, 'C6': sisbar, 'C7': watermelon,
         'B1': rodriguez_fraticelli, 'B2': darlin, 'B3': carlin, 'B4': polylox, 'B5': lung_cospar, 'B6': scgestalt,
         'B8': trackerseq_ge, 'B9': trex, 'B11': itracer}
ON_DISK = {'B5': 'lung_clones_cospar'}        # datasets on disk before stage A, not in its manifest


def main(ids):
    os.makedirs(OUT, exist_ok=True)
    man = pd.read_csv(os.path.join(ROOT, 'benchmark', 'data', 'manifest_stageA.tsv'), sep='\t')
    for i in ids:
        rows = man[man['id'] == i]
        folder = ON_DISK[i] if i in ON_DISK else rows['folder'].iloc[0]
        if i == 'C1':
            res = weinreb(folder, 'GSM4185643_stateFate_inVivo', ['Undifferentiated', 'Prog'])
        elif i == 'C2':
            res = weinreb(folder, 'GSM4185644_stateFate_cytokinePerturbation', ['Undifferentiated'],
                          cond_col='Cytokine condition')
        elif i == 'C8':
            res = cordblood(folder)
        elif i in TIER1:
            res = TIER1[i](folder)
        elif i == 'D1':
            res = dict(note='metadata only; the clone matrix is the original in vitro one',
                       **weinreb(folder, 'GSM4185642_stateFate_inVitro', ['Undifferentiated']))
        else:
            files = [f for f in rows['file'] if f.endswith('.h5ad')]
            res = scltdb(folder, files) if files else dict(note='archive: extract into a new folder first')
        res = dict(id=i, folder=folder, read='metadata only (no expression matrix)', **res)
        with open(os.path.join(OUT, f'{i}.json'), 'w') as fh:
            json.dump(res, fh, indent=1, default=str)
        print(json.dumps(res, indent=1, default=str)[:6000])


if __name__ == '__main__':
    main(sys.argv[1:])
