"""Plan, section 20: is a run heavy? A peak above 8 GB seen or expected; for a tool never run at that size, unknown
counts as heavy. Prints 1 (heavy) or 0 for one entrant on one dataset, from the dry run's full-data run of that entrant
(the full data bounds every perturbation of it, which has fewer cells): its peak is the larger of the largest process's
resident memory and the run's scope peak, in decimal gigabytes; a run stopped by the memory cap is heavy; no record is
unknown, hence heavy. The drivers pass the answer to run_capped.sh as BENCH_HEAVY.
Usage  env/matrix/bin/python -I benchmark/stageb/heavy.py <dataset> <tool> [--why]
"""
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, HERE)
from score_dryrun import read_status  # noqa: E402

LIMIT_BYTES = 8e9
# A remedy never run at a size takes the measured peak of a run that bounds it: Palantir's fallback only runs Palantir
# again, one end at a time (LARRY: 2.2 GB against the default's 2.1). CellRank's direct remedy is not mapped: its dense
# solve grows with the square of the transient cells.
SAME_PEAK_AS = {'palantir_fallback': 'palantir', 'palantir_native_fallback': 'palantir_native',
                'wot_native': 'wot'}         # the same run with growth_iters 3 instead of 1: the same maps' sizes
# Runs never made at a size, expected to stay under 8 GB, each with its reason. Such a run starts under a scheduling cap
# of 8 GiB (PROTOCOL.md, section 8.3), so an expectation that proves wrong stops it there, which is not a result, and
# it is repeated under the next cap. (Before the scheduling caps, the wrapper's single "light cap" of 8 GB played that
# part; verdicts recorded then name it.)
EXPECTED_LIGHT = {
    ('celltag', 'palantir_native'): "Palantir's matched-input run peaked at 2.1 GB on CellTag; its own pipeline adds the "
                                    "sparse matrix of every gene (about 0.3 GB) and a dense 1,500-gene matrix (0.1 GB)",
    ('larry', 'palantir_native'): "Palantir's matched-input run peaked at 2.2 GB on LARRY; its own pipeline adds the "
                                  "sparse matrix of every gene (about 1.5 GB) and a dense 1,500-gene matrix (0.3 GB)",
    ('celltag', 'cellrank_native'): "CellRank's matched-input run peaked at 0.5 GB on CellTag; its own pipeline adds "
                                    "the sparse matrix of every gene and scanpy's preprocessing (Palantir's native run, "
                                    "the same steps on the same matrix, peaked at 3.4 GB)",
    ('larry', 'cellrank_native'): "CellRank's matched-input default peaked at 0.7 GB on LARRY; its own preprocessing "
                                  "on the sparse matrix of every gene (Palantir's native run on LARRY: 4.5 GB)",
    ('celltag', 'fatecompass_native'): "FateCompass's matched-input run peaked at 1.5 GB on CellTag; its own "
                                       "preprocessing keeps 10,000 genes (0.8 GB dense) on the sparse all-gene matrix",
    ('celltag', 'scrl_native'): "scale() makes the 19,282-gene matrix dense (1.5 GB as float32) for the PCA; "
                                "scRL's matched-input run peaked at 1.0 GB, the 3-D grid at 30 points per axis is small",
    ('larry', 'fatecompass_native'): "FateCompass's matched-input run with the shared graph peaked at 2.9 GB on LARRY; "
                                     "its own preprocessing works on the sparse all-gene matrix (Palantir's native "
                                     "run on the same matrix: 4.3 GB)",
    ('celltag', 'cellrank_remedy_direct'): "the direct solve on CellTag's 2-D UMAP input peaked at 4.1 GB in 28 s "
                                           "(stage C's diagnosis, 8 threads); CellTag's transient cells are fewer than "
                                           "the culture's, whose remedied run peaked at 7.8 GB",
    ('celltag', 'stemnet_native'): "a probe: STEMNET holds all 19,282 genes dense (2.9 GB) and glmnet copies them, "
                                   "so the peak may approach 8 GB; under an 8 GiB cap it cannot pass it",
}
UNITS = {'K': 2 ** 10, 'M': 2 ** 20, 'G': 2 ** 30, 'T': 2 ** 40}


def peak_bytes(st):
    rss = (st.get('max_rss_kb') or 0) * 1024
    p = st.get('scope_memory_peak') or ''
    scope = float(p[:-1]) * UNITS[p[-1]] if p and p[-1] in UNITS else 0
    return max(rss, scope)


def classify(ds, tool):
    if ds == 'sim':                 # a simulated dataset of about 6,000 cells: bounded by the tool's CellTag run (18,803)
        heavy, why = classify('celltag', tool)
        return heavy, f'a simulated dataset, bounded by CellTag: {why}'
    m = re.fullmatch(r'(.+)_seed\d+', tool)      # another seed of the same run: the same sizes
    if m:
        heavy, why = classify(ds, m.group(1))
        return heavy, f'as {m.group(1)} (another seed): {why}'
    heavy, why = classify_one(ds, tool)
    if why.startswith('never run') and (ds, tool) in EXPECTED_LIGHT:
        return 0, f'expected light: {EXPECTED_LIGHT[(ds, tool)]}'
    if why.startswith('never run') and tool in SAME_PEAK_AS:
        heavy, why = classify(ds, SAME_PEAK_AS[tool])
        why = f'as {SAME_PEAK_AS[tool]}: {why}'
    return heavy, why


def classify_one(ds, tool):
    folder = 'floors' if tool.startswith('floor') else tool
    bases = [os.path.join(ROOT, 'results', 'benchmark', 'stagec', 'native', ds),
             os.path.join(ROOT, 'results', 'benchmark', 'stageb', 'dryrun', ds)]
    if ds == 'celltag':
        bases += [os.path.join(ROOT, 'results', 'benchmark', 'stageb', d) for d in ('include', 'port_check')]
    for base in bases:
        path = os.path.join(base, folder, 'run_status.json')
        if not os.path.exists(path) or 'not started' in read_status(path)['verdict']:
            # an earlier finished run of the same tool and dataset (kept as <tool>_run<k>_<reason>) measured this size
            earlier = sorted(d for d in (os.listdir(base) if os.path.isdir(base) else [])
                             if d.startswith(folder + '_run') and 'not_started' not in d and
                             os.path.exists(os.path.join(base, d, 'run_status.json')) and
                             read_status(os.path.join(base, d, 'run_status.json'))['verdict'] == 'finished')
            if not earlier:
                continue
            path = os.path.join(base, earlier[-1], 'run_status.json')
        if os.path.exists(path):
            st = read_status(path)
            if 'memory' in st['verdict'] or 'light cap' in st['verdict']:     # stopped by memory, or by the earlier light cap
                return 1, f'{path}: stopped by memory ({st["verdict"]})'
            b = peak_bytes(st)
            if b == 0:
                return 1, f'{path}: no memory recorded (unknown)'
            return int(b > LIMIT_BYTES), f'{path}: peak {b / 1e9:.1f} GB'
    return 1, 'never run at this size (unknown)'


if __name__ == '__main__':
    heavy, why = classify(sys.argv[1], sys.argv[2])
    print(f'{heavy} {why}' if '--why' in sys.argv else heavy)
