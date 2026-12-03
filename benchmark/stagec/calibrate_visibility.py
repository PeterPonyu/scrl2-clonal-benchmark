"""The calibrated visibility level of the simulations (plan, section 12: "Simulated triplets are crossed with how visible
propensity is in a cell's state: hidden, and at least two visible levels, one calibrated to the skill a clone-trained
state reader reaches on the discovery data").

For each generator (benchmark/sims/wf_clones.py: s, the weight of commitment in expression; branching_diffusion.py: v,
the weight of the latent lateral position against an inherited nuisance coordinate), base members are generated at the
development seeds over a grid of visibility values, with as many founders as give about the culture's number of scored
clones (985): the reference's skill grows with the clones it is trained on (diffusion at v = 1: 0.32 with 143 scored
clones, 0.49 with 945), so the comparison with the culture is made at the culture's scale, and the level found is then a
setting of the generator at any size. On each, the reference trained on clones (truth.clone_reference:
k-nearest neighbours, k = 15, on the dataset's 50 principal components, cross-fitted by clone in five folds, seed 0) is
scored as on real data: the Brier score against the clone readout (truth.npz, counts), less the pooled correction for
sampling noise, averaged over clones, against the abundance floor (the end populations' sizes). The calibrated level is
the visibility at which the mean skill over seeds reaches the reference's skill on the culture, 0.373 (benchmark
reference_condition.py), by linear interpolation between the grid's neighbouring values. No entrant is run.
The datasets are written to a temporary folder and removed once scored. Each generation takes one of the machine's run
slots (benchmark/stageb/slot.sh) under the steps' cap of 4 GiB, like a light run.
Writes results/benchmark/stagec/visibility_calibration.json and prints a table.
Usage  env/matrix/bin/python -I benchmark/stagec/calibrate_visibility.py
"""
import glob
import json
import os
import shutil
import subprocess
import sys
import tempfile

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'benchmark'))
import scores as S  # noqa: E402
import truth as T  # noqa: E402

TARGET = 0.373                       # the reference trained on clones on the culture (2 or more later cells)
SEEDS = {'wf': (0, 1), 'diffusion': (0, 1), 'lineagesim': (0, 3)}     # development seeds (the generators' reports)
GRID = {'wf': (0.1, 0.2, 0.3, 0.4, 0.5), 'diffusion': (0.4, 0.6, 0.8, 1.0), 'lineagesim': (0.3, 0.35, 0.4, 0.45)}
# About 1,000 scored clones (probes: wf 5,300 founders -> 1,108; diffusion 11,200 -> 945). LineageSim's early clones do
# not grow with its size (about 100), so it is calibrated at its own size, which the report states.
FOUNDERS = {'wf': 5000, 'diffusion': 12000, 'lineagesim': None}
SLOT = os.path.join(ROOT, 'benchmark', 'stageb', 'slot.sh')       # one of the machine's run slots (plan, section 23)
SCRIPT = {'wf': 'benchmark/sims/wf_clones.py', 'diffusion': 'benchmark/sims/branching_diffusion.py',
          'lineagesim': 'benchmark/sims/lineagesim_clones.py'}
PY = os.path.join(ROOT, 'env', 'matrix', 'bin', 'python')


def reference_skill(folder):
    z = np.load(os.path.join(folder, 'truth.npz'), allow_pickle=False)
    with open(os.path.join(folder, 'manifest.json')) as fh:
        man = json.load(fh)
    rows, counts, clone = z['scored'], z['counts'].astype(float), z['clone_of_scored']
    keep = counts.sum(1) >= 2
    rows, counts, clone = rows[keep], counts[keep], clone[keep]
    y = counts / counts.sum(1, keepdims=True)
    X = np.load(os.path.join(folder, 'pca50.npy')).astype(float)[rows]
    m = T.clone_reference(X, y, clone)
    end_cells = np.array([man['end_cells'][e] for e in man['ends']], float)
    floor = end_cells / end_cells.sum()
    corr = S.correction_pooled(y, counts.sum(1))
    sm = ((m - y) ** 2).sum(1) - corr
    sf = ((floor[None, :] - y) ** 2).sum(1) - corr
    _, mm = S.by_clone(sm, clone)
    _, mf = S.by_clone(sf, clone)
    return float(1 - mm.mean() / mf.mean()), int(len(mf))


def main():
    out = dict(target=TARGET, generators={})
    for gen in ('wf', 'lineagesim', 'diffusion'):
        rows = []
        for v in GRID[gen]:
            skills, clones = [], []
            for seed in SEEDS[gen]:
                tmp = tempfile.mkdtemp(prefix=f'vis_{gen}_')
                try:
                    if gen == 'lineagesim':
                        args = ['--seed', str(seed), '--beta', str(v), '--members', 'base', '--no-umap', '--out', tmp]
                    else:
                        args = ['--seed', str(seed), '--visibility', str(v), '--members', 'base', '--no-umap',
                                '--founders', str(FOUNDERS[gen]), '--out', tmp]
                    subprocess.run(['bash', SLOT, '--cap', '4', '--', PY, '-I', SCRIPT[gen]] + args,
                                   check=True, cwd=ROOT, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
                    folder = glob.glob(os.path.join(tmp, '*'))[0]
                    sk, n = reference_skill(folder)
                    skills.append(sk)
                    clones.append(n)
                finally:
                    shutil.rmtree(tmp, ignore_errors=True)
            rows.append(dict(visibility=v, skills=skills, scored_clones=clones, mean=float(np.mean(skills))))
            print(f'{gen} visibility {v}: reference skill {np.mean(skills):.3f} (seeds {skills}; clones {clones})',
                  flush=True)
        means = np.array([r['mean'] for r in rows])
        vis = np.array([r['visibility'] for r in rows])
        cal = None
        for i in range(len(vis) - 1):
            a, b = means[i], means[i + 1]
            if (a - TARGET) * (b - TARGET) <= 0 and a != b:
                cal = float(vis[i] + (TARGET - a) * (vis[i + 1] - vis[i]) / (b - a))
                break
        out['generators'][gen] = dict(grid=rows, seeds=list(SEEDS[gen]), founders=FOUNDERS[gen],
                                      calibrated_visibility=cal)
        print(f'{gen}: calibrated visibility {cal}')
    path = os.path.join(ROOT, 'results', 'benchmark', 'stagec', 'visibility_calibration.json')
    with open(path, 'w') as fh:
        json.dump(out, fh, indent=1)


if __name__ == '__main__':
    main()
