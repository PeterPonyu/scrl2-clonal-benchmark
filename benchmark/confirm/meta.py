"""Per-cell metadata of each confirmation dataset with clones, as the protocol defines it (notes/benchmark/PROTOCOL.md,
sections 2.5 and 14): for every cell in the file's order, its time point, its annotation, its clone label as stored
(empty where it has none) and its cohort, with the dataset's early time points and progenitor states, later time points
and end states (and, where section 14 groups annotations into end states, the grouping). Cell metadata only: no
expression is read. The file readers follow benchmark/gate1b/structure_check.py, the inclusion check, which read the
same files; where the protocol splits clones by cohort and the check did not, the split is made here.

Each reader returns a dict: short (section 2.4's short name), tier ('1', '1 beside', '1b', '2'), cells, day (float array),
label (str array), clone (str array, '' for none), cohort (str array), early_days, later_days (None in tier 1b: clone-mates
anywhere in the file), start_states, end_states (the end-state names), end_of (a function from annotation to end-state
name, '' for none), and order (how the file's cells are ordered, for the snapshot's draw); and, for the truth's noise
correction (section 5.2), stratum (str array: the sample named in section 14's column "Strata", as stored; '' where
there is none) with stratum_column (the file's column it is read from). The strata of a later cell are its time point and
its stratum. The loaders never read the stratum (benchmark/confirm/score.py does).
"""
import gzip
import os
import sys

import numpy as np
import pandas as pd
import scipy.io

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'benchmark', 'gate1b'))
import structure_check as SC  # noqa: E402

DATA = SC.DATA
MISSING = SC.MISSING


def _labels(x):
    s = pd.Series(np.asarray(x).astype(str)).str.strip()
    return np.where(s.isin(MISSING), '', s).astype(object)


def _plain(short, tier, day, label, clone, cohort, early_days, later_days, start_states, end_states, order,
           groups=None, stratum=None, stratum_column=None):
    label = np.asarray(label).astype(str)
    stratum = np.full(len(label), '', dtype=object) if stratum is None else np.asarray(stratum).astype(str).astype(object)
    assert len(stratum) == len(label)
    if groups:
        of = {a: g for g, members in groups.items() for a in members}
        end_of = lambda lab: np.array([of.get(x, '') for x in lab], dtype=object)
        ends = list(groups)
    else:
        es = set(end_states)
        end_of = lambda lab: np.array([x if x in es else '' for x in lab], dtype=object)
        ends = list(end_states)
    return dict(short=short, tier=tier, cells=len(label), day=np.asarray(day, float), label=label,
                clone=np.asarray(clone, dtype=object), cohort=np.asarray(cohort, dtype=object),
                early_days=early_days, later_days=later_days, start_states=list(start_states), end_states=ends,
                end_of=end_of, order=order, stratum=stratum, stratum_column=stratum_column)


def _weinreb(stem, folder):
    d = os.path.join(DATA, folder)
    m = pd.read_csv(os.path.join(d, f'{stem}_metadata.txt.gz'), sep='\t')
    with gzip.open(os.path.join(d, f'{stem}_clone_matrix.mtx.gz'), 'rb') as fh:
        C = scipy.io.mmread(fh)
    clone, _, _ = SC.clone_vector(C, len(m))
    return m, np.where(clone >= 0, clone.astype(str), '').astype(object)


def invivo():
    m, clone = _weinreb('GSM4185643_stateFate_inVivo', 'weinreb2020_invivo_geo')
    day = m['Time point'].to_numpy().astype(float)
    lib = m['Library'].astype(str)
    mouse = m['Recipient mouse'].astype(str)
    # The cohorts (section 14): the two Lin-Kit+Sca1hi cultures A and B, and the Lin-Kit culture. Day 2: the library
    # (d2A_*, d2B_*; d2_1-5 the Lin-Kit culture); later: the recipient (A1-A5, B1-B5; IV4, IV5 the Lin-Kit culture).
    cohort = np.where(day == 2, np.where(lib.str.startswith('d2A'), 'A', np.where(lib.str.startswith('d2B'), 'B', 'LK')),
                      np.where(mouse.str.startswith('A'), 'A', np.where(mouse.str.startswith('B'), 'B', 'LK')))
    lk = m['Starting population'].astype(str).to_numpy() == 'Lin-Kit'
    assert ((cohort == 'LK') == lk).all(), 'the Lin-Kit cells are the LK cohort'
    return _plain('invivo', '1', day, m['Cell type annotation'], clone, cohort, [2], [9, 16], ['Undifferentiated', 'Prog'],
                  ['B', 'Baso', 'DC', 'Ery', 'Mono', 'NK', 'Neu', 'T'], 'GEO metadata order',
                  stratum=m['Library'].to_numpy(), stratum_column='Library')


def cytokine(medium=None):
    """The whole file, or one medium's snapshot (the day-2 cells, labelled with the full cocktail that held them, and
    that medium's later cells)."""
    m, clone = _weinreb('GSM4185644_stateFate_cytokinePerturbation', 'weinreb2020_cytokine_geo')
    day = m['Time point'].to_numpy().astype(float)
    cond = m['Cytokine condition'].astype(str).to_numpy()
    keep = np.ones(len(m), bool) if medium is None else ((day == 2) | (cond == medium))
    r = _plain('cytokine', '1', day[keep], m['Cell type annotation'].to_numpy()[keep], clone[keep],
               np.full(int(keep.sum()), '', dtype=object), [2], [4, 6], ['Undifferentiated'],
               ['Ba', 'Eos', 'Er', 'Ma', 'Mk', 'Mo', 'Neu', 'cDC', 'pDC1', 'pDC2'], 'GEO metadata order',
               stratum=m['Library'].to_numpy()[keep], stratum_column='Library')
    r['medium'] = medium
    r['file_row'] = np.flatnonzero(keep)                # each of the reading's cells' row in the file
    return r


def ctm_lsk():
    df, _, _ = SC.h5ad_obs(os.path.join(DATA, 'jindal2023_celltagmulti_lsk_scltdb',
                                        'Jindal_2023_NatureBiotechnology_LSK_RNA.h5ad'))
    day = np.where(df['sample'].astype(str) == 'd2_5', 2.5, 5.0)
    return _plain('ctm_lsk', '1', day, df['celltype'], _labels(df['barcodes']), np.full(len(df), '', dtype=object),
                  [2.5], [5.0], ['MPP', 'MPP/GMP', 'MEP'],
                  ['Baso/Eos', 'Ccr7_DC', 'Ery/Meg', 'Lym', 'Mast', 'Mono', 'Neutro', 'pDC'], 'h5ad obs order',
                  stratum=df['sample'].astype(str).to_numpy(), stratum_column='sample (the replicates d5r1, d5r2)')


def ctm_iep():
    df, _, _ = SC.h5ad_obs(os.path.join(DATA, 'jindal2023_celltagmulti_iep_scltdb',
                                        'Jindal_2023_NatureBiotechnology_iEP_RNA.h5ad'))
    day = df['sample'].astype(str).map({'D0': 0, 'B4D3': 3, 'B4D12': 12, 'B4D21': 21}).to_numpy().astype(float)
    return _plain('ctm_iep', '1', day, df['celltype'], _labels(df['barcodes']), df['replicate'].astype(str).to_numpy(),
                  [3], [12, 21], ['early'], ['reprogramming', 'dead-end'], 'h5ad obs order',
                  stratum=df['sample'].astype(str).to_numpy(), stratum_column='sample')


def crest():
    parts = []
    for fn, t, pre in (('Xie_2023_NatureMethods_E11_pandaCREST.h5ad', 0, 'pandaE11.5-rep'),
                       ('Xie_2023_NatureMethods_Organoid.h5ad', 7, 'pandaOGN-rep')):
        df, _, _ = SC.h5ad_obs(os.path.join(DATA, 'xie2023_crest_scltdb', fn))
        parts.append(df.assign(day=t, embryo=df['orig.ident'].astype(str).str.replace(pre, '', regex=False)))
    df = pd.concat(parts, ignore_index=True)
    allele = df['barcodes'].astype(str).str.split('-', n=1).str[1]
    allele = allele.where(df['barcodes'].astype(str) != 'NA', 'NA')
    emb = pd.Series(df['embryo'].to_numpy()[allele != 'NA']).groupby(allele[allele != 'NA'].to_numpy()).nunique()
    recurrent = set(emb.index[emb > 1])
    clone = np.where(allele.isin(recurrent) | allele.isin(MISSING) | allele.isna(), '', allele).astype(object)
    ends = ['DA', 'GABABI', 'GABABL1', 'GABABL2', 'GABABL4', 'GABAUnk', 'GLUAL1', 'GLUBM1', 'GLUBM2', 'GLUFP', 'GLUMHB1']
    return _plain('crest', '1', df['day'].to_numpy(), df['celltype'], clone, df['embryo'].to_numpy(), [0], [7],
                  ['NPBL', 'NPBM', 'Rgl1'], ends, 'the E11.5 file, then the organoid file',
                  stratum=df['orig.ident'].astype(str).to_numpy(), stratum_column="orig.ident (the organoid's sample)")


def cordblood():
    df, _, _ = SC.h5ad_obs(os.path.join(DATA, 'cordblood2025_clades_figshare', 'extracted', 'CordBlood_Refine',
                                        'adata_update.h5ad'))
    day = df['Timepoint'].astype(str).str.extract(r'(\d+)')[0].astype(int).to_numpy()
    lab = df['def_lab'].astype(str).to_numpy()
    cl = df['clones'].astype(str)
    clone = np.where(cl.isin(MISSING) | (cl == 'Clone_'), '', cl).astype(object)
    start = sorted(set(lab) - {'Mast cell', 'Monocyte', 'DC', 'Late Erythroid'})
    return _plain('cordblood', '1', day, lab, clone, np.full(len(df), '', dtype=object), [3], [10, 17], start,
                  ['Mast cell', 'Monocyte', 'DC'], 'h5ad obs order',
                  stratum=df['Batch'].astype(str).to_numpy(), stratum_column='Batch (the GFP gate)')


def watermelon():
    df, _, _ = SC.h5ad_obs(os.path.join(DATA, 'oren2021_watermelon_scltdb', 'Oren_2021_Nature.h5ad'))
    return _plain('watermelon', '1 beside', df['time_point'].astype(str).astype(int).to_numpy(), df['sample_type'],
                  _labels(df['barcodes']), np.full(len(df), '', dtype=object), [0], [14], ['0'],
                  ['14_high', '14_med', '14_low'], 'h5ad obs order',
                  stratum=df['sample_name'].astype(str).to_numpy(), stratum_column='sample_name')


def rodriguez():
    parts = []
    for b in range(3):
        df, _, _ = SC.h5ad_obs(os.path.join(DATA, 'rodriguezfraticelli2020_scltdb',
                                            f'Rodriguez-Fraticelli_2020_Nature_batch{b}.h5ad'))
        samp = (df['samples'] if 'samples' in df.columns else df['X0']).astype(str)
        parts.append(pd.DataFrame(dict(mouse=samp.str.extract(r'(\d+)')[0], celltype=df['celltype'].astype(str),
                                       barcode=df['barcodes'].astype(str).str.strip(), sample=samp)))
    df = pd.concat(parts, ignore_index=True)
    return _plain('rodriguez', '1b', np.zeros(len(df)), df['celltype'], _labels(df['barcode']),
                  df['mouse'].astype(str).to_numpy(), None, None, ['HSC'], ['Mk', 'Ery', 'GM', 'Ba', 'preB', 'preDC'],
                  'batch files 0, 1, 2 in order', stratum=df['sample'].astype(str).to_numpy(),
                  stratum_column='samples, or X0 where a batch file names it so (the library: HSC or Kit, mouse, replicate)')


def darlin():
    df, _, _ = SC.h5ad_obs(os.path.join(DATA, 'li2023_darlin_scltdb', 'Li_2023_Cell.h5ad'))
    b = df['barcodes'].astype(str).replace('-2147483648', 'NA')
    return _plain('darlin', '1b', np.zeros(len(df)), df['celltype'], _labels(b), np.full(len(df), '', dtype=object),
                  None, None, ['HSC'], ['Baso', 'Dc', 'Ery', 'Meg', 'Mon', 'Neu'], 'h5ad obs order',
                  stratum=df['tissue'].astype(str).to_numpy(), stratum_column='tissue')


def scgestalt():
    df, _, _ = SC.h5ad_obs(os.path.join(DATA, 'raj2018_scgestalt_scltdb', 'Raj_2018_NatureBiotechnology.h5ad'))
    lab = df['celltype'].astype(str).to_numpy()
    typ = df['Type'].astype(str).to_numpy()
    start = sorted(set(lab[typ == 'P']))
    # Section 14: each neuron class an end state, with the oligodendrocytes and ependymal cells. 'Unknown' and 'Nascent
    # neurons' name no mature type, so they are neither (ruled with plan, section 26, 2026-11-25), as TREX's neuroblasts are. The three
    # spellings of granule cells are three clusters of the source's own table ('Cluster': 1, 6 and 26), so they stay
    # three end states.
    ends = sorted((set(lab[typ == 'N']) - {'Unknown', 'Nascent neurons'}) | {'Oligodendrocyte', 'Ependymal cells'})
    return _plain('scgestalt', '1b', np.zeros(len(df)), lab, _labels(df['barcodes']),
                  df['orig.ident'].astype(str).to_numpy(), None, None, start, ends, 'h5ad obs order',
                  stratum=df['orig.ident'].astype(str).to_numpy(), stratum_column='orig.ident')


def trex():
    df, _, _ = SC.h5ad_obs(os.path.join(DATA, 'ratz2022_trex_scltdb', 'extracted', 'Ratz_2022_NatureNeuroscience_RNA.h5ad'))
    lab = df['celltype'].astype(str).to_numpy()
    rec = SC_record('B9')
    fine = rec['end_states']
    neurons = [e for e in fine if e.startswith(('TEGLU', 'TEINH')) or e in ('CR', 'DGGRC2', 'MSN1', 'OBDOP', 'OBNBL5')]
    groups = dict(neurons=neurons, astrocytes=['ACTE1', 'ACTE2'], oligodendrocytes=['MFOL2', 'MOL1'], ependymal=['EPEN'])
    assert sorted(sum(groups.values(), [])) == sorted(fine), 'the four classes are exactly the 28 annotations'
    return _plain('trex', '1b', np.zeros(len(df)), lab, _labels(df['barcodes']), df['brain'].astype(str).to_numpy(),
                  None, None, ['RGDG', 'RGSZ', 'SZNBL'], None, 'h5ad obs order', groups=groups,
                  stratum=df['orig.ident'].astype(str).to_numpy(), stratum_column='orig.ident')


def itracer():
    df, _, _ = SC.h5ad_obs(os.path.join(DATA, 'he2022_itracer_scltdb', 'extracted', 'He_2022_NatureMethods_WholeOrgan.h5ad'))
    return _plain('itracer', '1b', np.zeros(len(df)), df['celltype'], _labels(df['barcodes']),
                  df['orig.ident'].astype(str).to_numpy(), None, None, ['dien_NPC', 'hind_NPC', 'tel_NPC'],
                  ['choroid_plexus', 'dien_neuron', 'hind_neuron', 'tel_neuron'], 'h5ad obs order',
                  stratum=df['orig.ident'].astype(str).to_numpy(), stratum_column='orig.ident')


# ---------------------------------------------------------------------------------------------- tier 2
# Section 14's tier 2 (no clones): the public records (the ledger's downloads of 2026-11-26), the annotation column
# named there, its start and end populations. sampling_times: whether the record has sampling times for the time tier
# (notes/benchmark/DEVIATIONS.md, deviation 5: lung's days as recorded; setty, pancreas and hemato have none, and their
# day is a single value: pancreas its one recorded day, setty and hemato 0, hemato's ages and samples never a day).
PUB = '/home/zeyufu/Desktop/data/datasets/DevelopmentDatasets/public'


def _tier2(short, day, label, start_states, end_states, order, sampling_times):
    n = len(label)
    r = _plain(short, '2', day, _labels(label), np.full(n, '', dtype=object), np.full(n, '', dtype=object), None, None,
               start_states, end_states, order)
    r['sampling_times'] = sampling_times
    return r


def setty():
    df, _, _ = SC.h5ad_obs(os.path.join(PUB, 'T1_setty', 'setty_bone_marrow.h5ad'))
    return _tier2('setty', np.zeros(len(df)), df['clusters'], ['HSC_1', 'HSC_2'], ['Ery_2', 'Mono_2', 'DCs', 'CLP', 'Mega'],
                  'h5ad obs order', False)


def pancreas():
    df, _, _ = SC.h5ad_obs(os.path.join(PUB, 'T2_pancreas', 'endocrinogenesis_day15.5.h5ad'))
    return _tier2('pancreas', pd.Series(df['day']).astype(str).astype(float).to_numpy(), df['clusters'], ['Ngn3 low EP'],
                  ['Alpha', 'Beta', 'Delta', 'Epsilon'], 'h5ad obs order', False)


def lung():
    df, _, _ = SC.h5ad_obs(os.path.join(PUB, 'T4_lung', 'lung_regeneration_after_bleo.h5ad'))
    return _tier2('lung', pd.Series(df['day']).astype(str).astype(float).to_numpy(), df['clusters'], ['AT2', 'Club'],
                  ['AT1', 'Ciliated', 'Goblet'], 'h5ad obs order', True)


def hemato():
    meta = pd.read_csv(os.path.join(PUB, 'T5_hemato', 'GSE255019_meta_aging_final_annotation.csv.gz'))
    return _tier2('hemato', np.zeros(len(meta)), meta['Cell type'], ['HSC'],
                  ['Ery D', 'GFP+ MkP', 'Tom+ MkP', 'GMP/Neut progenitor B', 'Lymphoid C', 'DC progenitor'],
                  "the metadata table's order (GSE255019_meta_aging_final_annotation.csv.gz)", False)


def SC_record(i):
    import json
    with open(os.path.join(ROOT, 'results', 'benchmark', 'gate1b', 'structure', f'{i}.json')) as fh:
        return json.load(fh)


READERS = dict(invivo=invivo, cytokine=cytokine, ctm_lsk=ctm_lsk, ctm_iep=ctm_iep, crest=crest, cordblood=cordblood,
               watermelon=watermelon, rodriguez=rodriguez, darlin=darlin, scgestalt=scgestalt, trex=trex,
               itracer=itracer, setty=setty, pancreas=pancreas, lung=lung, hemato=hemato)
RECORD = dict(invivo='C1', cytokine='C2', ctm_lsk='C3', ctm_iep='C4', crest='C5', cordblood='C8', watermelon='C7',
              rodriguez='B1', darlin='B2', scgestalt='B6', trex='B9', itracer='B11', setty='T1', pancreas='T2',
              lung='T4', hemato='T5')
