"""The window's part at 49,116 cells (notes/benchmark/PROTOCOL.md, sections 2.7 and 8.3; plan, section 36): its run
list, results/benchmark/matrix/window_scale.tsv, which benchmark/stagec/window.sh reads (BENCH_WINDOW=1 bash
benchmark/stagec/window.sh scale, in the evening the author named).

Every entrant once at its defaults, in the matched-input arm, at 49,116 cells on four datasets: the culture, the
cytokine experiment (C2), CellTag-multi LSK (C3) and CREST (C5) at its full 47,893 cells. Each run is alone under the
32 GiB cap. Rule 1's remedied run follows its default run and is made only where the default stopped
(benchmark/staged/run_real.sh, benchmark/staged/remedy_real.py); otherwise its row runs nothing and the window's log says
why. The datasets in that order, the entrants in the protocol's order (benchmark/stageb/matrix_size.ENTRANTS).

Inputs: the culture's build of all its cells in an 8-core slot (results/benchmark/stageb/perturbed/larry/full@pca, which
the loader's pipeline reproduces exactly: results/benchmark/confirm/check_larry.json); each confirmation dataset's from
its loader (benchmark/confirm/inputs.py) at 49,116 cells, results/benchmark/confirm/inputs/<id>_49116/. Runs:
results/benchmark/staged/scale/<id>/<tool>/.
Usage  env/matrix/bin/python -I benchmark/staged/window_scale.py [--check]
       --check: every inputs folder exists and holds the expected number of cells; nothing is written.
"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'benchmark', 'stageb'))
import matrix_size as M  # noqa: E402

SCALE = 49116
REMEDIES = {'cellrank': 'cellrank_remedy_direct', 'palantir': 'palantir_fallback'}   # score_perturbed.REMEDIED
DATASETS = (   # id, inputs folder, cells expected
    ('larry', 'results/benchmark/stageb/perturbed/larry/full@pca', 49116),
    ('C2', 'results/benchmark/confirm/inputs/C2_49116', min(M.TIER1['C2'], SCALE)),
    ('C3', 'results/benchmark/confirm/inputs/C3_49116', min(M.TIER1['C3'], SCALE)),
    ('C5', 'results/benchmark/confirm/inputs/C5_49116', min(M.TIER1['C5'], SCALE)),
)
OUT = os.path.join('results', 'benchmark', 'matrix', 'window_scale.tsv')
RUNS = os.path.join('results', 'benchmark', 'staged', 'scale')


def rows():
    out = []
    for ds, inp, _ in DATASETS:
        for t in M.ENTRANTS:
            for name in (t, REMEDIES.get(t)):
                if name:
                    out.append((f'{ds}/{name}', 32,
                                f'bash benchmark/staged/run_real.sh {ds} {inp} {RUNS}/{ds} {name}'))
    return out


def check():
    bad = []
    for ds, inp, cells in DATASETS:
        man = os.path.join(ROOT, inp, 'manifest.json')
        if not os.path.exists(man) or not os.path.exists(os.path.join(ROOT, inp, 'partition.csv')):
            bad.append(f'{ds}: no inputs at {inp}')
            continue
        with open(man) as fh:
            n = json.load(fh)['cells']
        if n != cells:
            bad.append(f'{ds}: {n} cells at {inp}, {cells} expected')
    return bad


def main(argv):
    bad = check()
    for b in bad:
        print(b, file=sys.stderr)
    if '--check' in argv:
        return 1 if bad else 0
    if bad:
        print('the run list is not written while an input is missing', file=sys.stderr)
        return 1
    r = rows()
    os.makedirs(os.path.dirname(os.path.join(ROOT, OUT)), exist_ok=True)
    with open(os.path.join(ROOT, OUT), 'w') as fh:
        fh.write('# The window\'s part at 49,116 cells (PROTOCOL.md, sections 2.7 and 8.3), written by '
                 'benchmark/staged/window_scale.py: every entrant once at its defaults, matched-input arm, alone under '
                 'the 32 GiB cap; a remedied row runs only where its default stopped (rule 1).\n')
        fh.write('run_id\tcap_gib\tcommand\n')
        for run_id, cap, cmd in r:
            fh.write(f'{run_id}\t{cap}\t{cmd}\n')
    n_runs = sum(1 for x in r if not x[0].endswith(tuple(REMEDIES.values())))
    print(f'{OUT}: {len(r)} rows, {n_runs} runs at the defaults and {len(r) - n_runs} remedied rows (made only where '
          'the default stopped)')
    return 0


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))
