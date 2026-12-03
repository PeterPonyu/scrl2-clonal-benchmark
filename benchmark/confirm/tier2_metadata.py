"""Tier 2's public records, their cell metadata only (notes/benchmark/LEDGER.md, the line of 2026-11-27 before this
script's first run): for each file, the number of cells, the obs columns (name, kind, number of distinct values), the
categories of the annotation column that notes/benchmark/PROTOCOL.md's section 14 names with their numbers of cells,
the start and end populations section 14 lists (each found or not, with its cells), and every column whose name or
values suggest a time point, a sample or a batch, with its values and their cells. For the young and old mouse
haematopoiesis (hemato, GEO GSE255019) the metadata table's columns and how its rows match the barcodes of the counts.
No expression is read.
Usage  env/matrix/bin/python -I benchmark/confirm/tier2_metadata.py
Writes results/benchmark/confirm/tier2_metadata.{json,md}.
"""
import gzip
import json
import os
import re

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
PUB = '/home/zeyufu/Desktop/data/datasets/DevelopmentDatasets/public'
SECTION14 = {   # PROTOCOL.md, section 14, tier 2: the annotation column, the start population, the end populations
    'setty': ('clusters', ['HSC_1', 'HSC_2'], ['Ery_2', 'Mono_2', 'DCs', 'CLP', 'Mega']),
    'pancreas': ('clusters', ['Ngn3 low EP'], ['Alpha', 'Beta', 'Delta', 'Epsilon']),
    'lung': ('clusters', ['AT2', 'Club'], ['AT1', 'Ciliated', 'Goblet']),
    'hemato': ('Cell type', ['HSC'], ['Ery D', 'GFP+ MkP', 'Tom+ MkP', 'GMP/Neut progenitor B', 'Lymphoid C',
                                      'DC progenitor']),
}
FILES = {'setty': 'T1_setty/setty_bone_marrow.h5ad', 'pancreas': 'T2_pancreas/endocrinogenesis_day15.5.h5ad',
         'lung': 'T4_lung/lung_regeneration_after_bleo.h5ad'}
TIMEISH = re.compile(r'(day|time|age|sample|batch|stage|tp|timepoint|week|month|condition|library|orig)', re.I)


def describe(obs, name):
    col, start, ends = SECTION14[name]
    out = dict(cells=int(len(obs)), columns=[])
    for c in obs.columns:
        v = obs[c]
        out['columns'].append(dict(name=str(c), dtype=str(v.dtype), distinct=int(v.nunique(dropna=False))))
    if col not in obs.columns:
        out['annotation'] = dict(column=col, found=False)
        return out
    lab = obs[col].astype(str)
    counts = lab.value_counts()
    out['annotation'] = dict(column=col, found=True, categories={str(k): int(v) for k, v in counts.items()},
                             start={s: int(counts.get(s, 0)) for s in start}, ends={e: int(counts.get(e, 0)) for e in ends},
                             start_missing=[s for s in start if s not in counts.index],
                             ends_missing=[e for e in ends if e not in counts.index])
    times = {}
    for c in obs.columns:
        v = obs[c]
        if c == col:
            continue
        if TIMEISH.search(str(c)) and v.nunique(dropna=False) <= 60:
            times[str(c)] = {str(k): int(n) for k, n in v.astype(str).value_counts().sort_index().items()}
    out['time_or_sample_columns'] = times
    return out


def main():
    import anndata as ad
    res = {}
    for name, rel in FILES.items():
        a = ad.read_h5ad(os.path.join(PUB, rel), backed='r')
        r = describe(a.obs.copy(), name)
        r['file'] = rel
        r['genes'] = int(a.n_vars)
        r['layers'] = list(a.layers.keys()) if hasattr(a, 'layers') else []
        r['raw'] = a.raw is not None
        a.file.close()
        res[name] = r
    d = os.path.join(PUB, 'T5_hemato')
    meta = pd.read_csv(os.path.join(d, 'GSE255019_meta_aging_final_annotation.csv.gz'))
    with gzip.open(os.path.join(d, 'GSE255019_barcodes.tsv.gz'), 'rt') as fh:
        bc = [line.rstrip('\n').split('\t')[0] for line in fh]
    with gzip.open(os.path.join(d, 'GSE255019_features.tsv.gz'), 'rt') as fh:
        n_genes = sum(1 for _ in fh)
    r = describe(meta, 'hemato')
    first = meta.columns[0]
    keys = meta[first].astype(str).to_numpy()
    r.update(file='T5_hemato (GSE255019: matrix.mtx.gz, barcodes.tsv.gz, features.tsv.gz, meta_aging_final_annotation.csv.gz)',
             genes=n_genes, barcodes=len(bc), meta_rows=int(len(meta)), meta_key_column=str(first),
             barcodes_in_meta=int(np.isin(np.array(bc), keys).sum()), meta_keys_in_barcodes=int(np.isin(keys, np.array(bc)).sum()),
             same_order=bool(len(keys) == len(bc) and np.array_equal(keys, np.array(bc))),
             barcode_examples=bc[:3], meta_key_examples=list(keys[:3]))
    res['hemato'] = r
    os.makedirs(os.path.join(ROOT, 'results', 'benchmark', 'confirm'), exist_ok=True)
    with open(os.path.join(ROOT, 'results', 'benchmark', 'confirm', 'tier2_metadata.json'), 'w') as fh:
        json.dump(res, fh, indent=1)
    md = ['# Tier 2\'s public records: their cell metadata', '',
          'From `benchmark/confirm/tier2_metadata.py` (no expression read). Section 14\'s annotation column, start and end '
          'populations against each file; the columns that may hold a time point or a sample.', '']
    for name, r in res.items():
        an = r['annotation']
        md += [f'## {name} ({r["file"]})', '', f'- cells {r["cells"]}, genes {r["genes"]}',
               f'- columns: {", ".join(c["name"] + " (" + c["dtype"] + ", " + str(c["distinct"]) + ")" for c in r["columns"])}']
        if not an['found']:
            md.append(f'- **the annotation column {an["column"]!r} is not in the file**')
        else:
            md += [f'- `{an["column"]}`: start {an["start"]}, ends {an["ends"]}',
                   f'- missing: start {an["start_missing"]}, ends {an["ends_missing"]}',
                   f'- every category: {an["categories"]}']
            for c, v in r.get('time_or_sample_columns', {}).items():
                md.append(f'- time or sample? `{c}`: {v}')
        if name == 'hemato':
            md.append(f'- metadata rows {r["meta_rows"]} (key column {r["meta_key_column"]!r}), barcodes {r["barcodes"]}; '
                      f'barcodes in the metadata {r["barcodes_in_meta"]}, metadata keys among the barcodes '
                      f'{r["meta_keys_in_barcodes"]}; same order: {r["same_order"]}; examples {r["barcode_examples"]} / '
                      f'{r["meta_key_examples"]}')
        md.append('')
    with open(os.path.join(ROOT, 'results', 'benchmark', 'confirm', 'tier2_metadata.md'), 'w') as fh:
        fh.write('\n'.join(md) + '\n')
    print('\n'.join(md))


if __name__ == '__main__':
    main()
