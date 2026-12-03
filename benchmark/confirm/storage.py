"""How each confirmation dataset's files store their expression, by section 2.5's rule with its extensions
(benchmark/confirm/inputs.py: the slot, the case over all cells of the file, the totals; notes/benchmark/DEVIATIONS.md,
deviation 2): every matrix of every file, the slot chosen, its case, constant and maximum, and the genes. Reads stored
values only, over all cells; no method runs. Writes results/benchmark/confirm/storage/<dataset>.json and prints a line
per file. A file that fits none of the cases is printed as such (the loader would stop on it).
Usage  env/matrix/bin/python -I benchmark/confirm/storage.py <dataset> [<dataset> ...]   (run it in an 8-core slot)
"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, HERE)
import inputs as I  # noqa: E402


def measure(dataset):
    out = []
    for kind, rel in I.FILES[dataset]:
        if kind == 'geo':
            X, genes = I._geo(rel)
            cands = [('normed_counts', genes, I.stats_of(X[i:i + I.CHUNK] for i in range(0, X.shape[0], I.CHUNK)))]
            del X
        elif kind == 'mtx10x':                        # a 10x-style GEO record (tier 2's hemato)
            X, genes = I._mtx10x(rel)
            cands = [('matrix.mtx', genes, I.stats_of(X[i:i + I.CHUNK] for i in range(0, X.shape[0], I.CHUNK)))]
            del X
        else:
            cands = I._h5ad_candidates(os.path.join(I.DATA, rel))
        try:
            slot, case, const, rec = I.choose_slot(cands)
            stop = None
        except I.StorageError as e:
            slot, case, const, rec, stop = None, None, None, None, str(e)
        if rec is None:                               # every candidate's own record, for the report
            rec = []
            for s, g, st in cands:
                c, k = I.case_of(st)
                rec.append(dict(slot=s, genes=len(g), cells=st['cells'], case=c, constant=k, max=st['max'],
                                negatives=st['negatives']))
        for (s, g, st), r in zip(cands, rec):          # the spread of each candidate's per-cell totals
            for name, x in (('sums', st['sums']), ('expm1_sums', st['expm1_sums'])):
                if x is not None and len(x[x > 0]):
                    y = x[x > 0]
                    med = float(I.np.median(y))
                    r[name] = dict(min=float(y.min()), median=med, max=float(y.max()),
                                   max_relative_deviation=float(I.np.abs(y / med - 1).max()))
        out.append(dict(file=rel, slot=slot, case=case, constant=const, candidates=rec, stops_the_loader=stop))
    return out


def main(argv):
    os.makedirs(os.path.join(ROOT, 'results', 'benchmark', 'confirm', 'storage'), exist_ok=True)
    for ds in argv:
        res = dict(dataset=ds, id=I.ID.get(ds), tolerance=I.TOL, files=measure(ds))
        with open(os.path.join(ROOT, 'results', 'benchmark', 'confirm', 'storage', f'{ds}.json'), 'w') as fh:
            json.dump(res, fh, indent=1, default=float)
        for f in res['files']:
            slots = '; '.join(f"{c['slot']} {c['genes']} genes {c['case']}" + (' (derived)' if c.get('derived') else '')
                              for c in f['candidates'])
            print(f"{res['id']} {ds} {f['file'].split('/')[-1]}: slot {f['slot']}, {f['case']}, constant "
                  f"{f['constant']}; matrices: {slots}" + (f"; STOPS: {f['stops_the_loader']}" if f['stops_the_loader']
                                                           else ''), flush=True)
    return 0


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))
