"""The window's timed part (notes/benchmark/PROTOCOL.md, sections 8.2 and 8.3; plan, section 36): its run list,
results/benchmark/matrix/window_timed.tsv, which benchmark/stagec/window.sh reads (BENCH_WINDOW=1 bash
benchmark/stagec/window.sh timed, on the evening the author named).

The runs whose time is a result, each alone on 8 cores under its scheduling cap (benchmark/stageb/cap_for.py at the
input's number of cells; a run stopped at a cap below 32 GiB is repeated by the window under the next): the accuracy
runs at the defaults in the matched-input arm (the eleven entrants on the tier-1 datasets C1, C2, C3, C4, C5 and C8,
on C7 beside, and on the discovery data, CellTag and the culture, at L); in the native arm (the seven tools whose
native pipeline differs from the matched one, on the same seven confirmation datasets); and tier 1b's (the eight
snapshot entrants and their seven native pipelines, one run each, on B1, B2, B6, B9 and B11): 99 + 49 + 75 = 223 runs,
as benchmark/stagec/hours.py counts them. Rule 1's remedied runs follow their defaults and are made only where the
default stopped (benchmark/staged/run_real.sh). Per dataset, the matched-input runs, then the native ones.

Inputs at L = 12,000 cells: the confirmation datasets' from their loader (benchmark/confirm/inputs.py),
results/benchmark/confirm/inputs/<id>_12000/; the discovery datasets' builds by benchmark/stageb/data/prepare.py,
results/benchmark/stageb/perturbed/<celltag|larry>/limit_12000_0@pca/. Runs: results/benchmark/staged/timed/<id>/<tool>/.
Usage  env/matrix/bin/python -I benchmark/staged/window_timed.py [--check]
       --check: every inputs folder exists with the expected number of cells, and on the datasets with native
       pipelines their matrix and exported inputs (check()); nothing is written.
"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'benchmark', 'stageb'))
import cap_for as CF  # noqa: E402
import matrix_size as M  # noqa: E402

L = 12000
REMEDIES = {'cellrank': 'cellrank_remedy_direct', 'palantir': 'palantir_fallback',
            'cellrank_native': 'cellrank_native_remedy_direct', 'palantir_native': 'palantir_native_fallback'}
NATIVE = tuple(t for t in M.ENTRANTS if t not in ('slingshot', 'moscot', 'wot', 'prescient'))   # hours.NATIVE_DIFFERS
CONFIRM = ('C1', 'C2', 'C3', 'C4', 'C5', 'C8', 'C7')
DISCOVERY = {'celltag': 18803, 'larry': 49116}
TIER1B = ('B1', 'B2', 'B6', 'B9', 'B11')
FULL = {**M.TIER1, **M.BESIDE, **M.TIER1B}
OUT = os.path.join('results', 'benchmark', 'matrix', 'window_timed.tsv')
RUNS = os.path.join('results', 'benchmark', 'staged', 'timed')


def datasets():
    """(id, inputs folder, cells expected, matched entrants, native tools), in the part's order."""
    out = [(d, f'results/benchmark/confirm/inputs/{d}_{L}', min(FULL[d], L), M.ENTRANTS, NATIVE) for d in CONFIRM]
    out += [(d, f'results/benchmark/stageb/perturbed/{d}/limit_{L}_0@pca', min(n, L), M.ENTRANTS, ())
            for d, n in DISCOVERY.items()]
    out += [(d, f'results/benchmark/confirm/inputs/{d}_{L}', min(FULL[d], L), M.SNAPSHOT,
             tuple(t for t in M.SNAPSHOT if t in NATIVE)) for d in TIER1B]
    return out


def rows():
    out = []
    for ds, inp, cells, matched, native in datasets():
        for t in list(matched) + [f'{x}_native' for x in native]:
            for name in (t, REMEDIES.get(t)):
                if name:
                    out.append((f'{ds}/{name}', CF.cap(name, cells),
                                f'bash benchmark/staged/run_real.sh {ds} {inp} {RUNS}/{ds} {name}'))
    return out


def check():
    """Every inputs folder with its number of cells; on a dataset with native pipelines, the matrix the native arm reads
    (X_expressed_stored.npz, benchmark/stageb/include/shared.py's full_expression) and PBA's and STEMNET's exported
    inputs (benchmark/stagec/native/export_genes.py) made from that folder: benchmark/staged/run_real.sh would refuse
    them otherwise, and a refused run stops the window's part."""
    bad = []
    for ds, inp, cells, _, native in datasets():
        man = os.path.join(ROOT, inp, 'manifest.json')
        if not os.path.exists(man) or not os.path.exists(os.path.join(ROOT, inp, 'partition.csv')):
            bad.append(f'{ds}: no inputs at {inp}')
            continue
        with open(man) as fh:
            n = json.load(fh)['cells']
        if n != cells:
            bad.append(f'{ds}: {n} cells at {inp}, {cells} expected')
        if not native:
            continue
        if not os.path.exists(os.path.join(ROOT, inp, 'X_expressed_stored.npz')):
            bad.append(f'{ds}: no X_expressed_stored.npz at {inp} (the native arm\'s matrix)')
        if {'pba', 'stemnet'} & set(native):
            got = os.path.join(ROOT, 'results', 'benchmark', 'stagec', 'native_inputs', ds, 'inputs.txt')
            frm = open(got).read().strip() if os.path.exists(got) else None
            if frm != inp:
                bad.append(f'{ds}: the native inputs were exported from {frm}, not {inp}')
    return bad


def main(argv):
    r = rows()
    n_runs = sum(1 for x in r if x[0].split('/')[1] not in REMEDIES.values())
    assert n_runs == 99 + 49 + 75, n_runs            # hours.py's count of the timed runs
    bad = check()
    for b in bad:
        print(b, file=sys.stderr)
    if '--check' in argv:
        print(f'{len(r)} rows, {n_runs} runs at the defaults; {len(bad)} inputs missing')
        return 1 if bad else 0
    if bad:
        print('the run list is not written while an input is missing', file=sys.stderr)
        return 1
    os.makedirs(os.path.dirname(os.path.join(ROOT, OUT)), exist_ok=True)
    with open(os.path.join(ROOT, OUT), 'w') as fh:
        fh.write('# The window\'s timed part (PROTOCOL.md, sections 8.2 and 8.3), written by '
                 'benchmark/staged/window_timed.py: the accuracy runs at the defaults in both arms and tier 1b\'s, each '
                 'alone on 8 cores under its scheduling cap; a remedied row runs only where its default stopped (rule 1).\n')
        fh.write('run_id\tcap_gib\tcommand\n')
        for run_id, cap, cmd in r:
            fh.write(f'{run_id}\t{cap}\t{cmd}\n')
    print(f'{OUT}: {len(r)} rows, {n_runs} runs at the defaults and {len(r) - n_runs} remedied rows (made only where '
          'the default stopped)')
    return 0


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))
