"""Stage B, include-tool check: moscot 0.5.2, its temporal problem over the days, with the fates pulled from the
day-28 end cells (notes/benchmark/B0_SOFTWARE.md). Feasibility only: no truth is read and no score is computed.

The documented path (moscot's temporal-problem tutorial), every parameter at its default:
  tp = TemporalProblem(adata).prepare(time_key='day')     # sequential day pairs; joint_attr None: PCA on X per pair;
                                                          # squared Euclidean cost; uniform marginals (no growth score)
  tp = tp.solve()                                         # epsilon 1e-3, tau_a = tau_b = 1, scale_cost 'mean'
  for each end population f:
      tp.pull(source=6, target=28, data='end', subset=f, return_all=True)   # through every intermediate day
X is the shared log1p expression of the 2,000 variable genes. Each earlier cell's shares are its pulled masses
renormalised over the two ends. The day-28 cells are the target populations themselves and get no estimate.
Output: results/benchmark/stageb/include/moscot/.
Usage  bash benchmark/stageb/run_capped.sh moscot -- env/bench-moscot/bin/python -I \
           benchmark/stageb/include/moscot/run.py
"""
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
import shared as S  # noqa: E402

import anndata as ad  # noqa: E402
import moscot  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from moscot.problems.time import TemporalProblem  # noqa: E402

# The settings grid (notes/benchmark/SETTINGS_GRID.md, moscot 0.5.2), copied from that file: setting 1, the defaults,
# then one argument of solve() changed at a time. BENCH_SETTING=<id> writes to moscot_<id>.
SETTINGS = {
    'MOS-1': {},
    'MOS-2': {'solve': {'epsilon': 1e-2}},
    'MOS-3': {'solve': {'tau_a': 0.95}},
    'MOS-4': {'solve': {'tau_a': 0.9}},
    'MOS-5': {'solve': {'tau_b': 0.95}},
    'MOS-6': {'solve': {'tau_b': 0.99}},
    'MOS-7': {'solve': {'scale_cost': 'max_cost'}},
    'MOS-8': {'solve': {'scale_cost': 'median'}},
}


def main():
    S.setting(SETTINGS)
    calls = dict(prepare=S.call('prepare', {'time_key': 'day'}), solve=S.call('solve'))
    S.plan()
    o = S.obs()
    day = S.time_tier_days(o)                  # the time tier's days (correction C3): obs.csv's 'day' but in LineageSim
    n = len(o['cell'])
    names = np.array([str(i) for i in range(n)])
    end = pd.Categorical(np.where(np.isin(o['end'], S.FATES), o['end'], np.nan), categories=list(S.FATES))
    a = ad.AnnData(X=S.x_log1p().astype(np.float32), obs=pd.DataFrame({'day': day, 'end': end}, index=names))
    days = sorted(set(day))
    S.stamp('cells', n, '; days', days, '; moscot', moscot.__version__)
    tp = TemporalProblem(a).prepare(**calls['prepare'])
    tp = tp.solve(**calls['solve'])
    S.stamp('solved', len(tp.problems), 'day pairs')
    pulled = {}
    for f in S.FATES:
        res = tp.pull(source=days[0], target=days[-1], data='end', subset=f, return_all=True, key_added=None)
        pulled[f] = res
        S.stamp('pulled', f, {k: np.shape(v) for k, v in res.items()})
    M = np.full((n, len(S.FATES)), np.nan)
    for t in days[:-1]:
        idx = np.flatnonzero(day == t)
        for j, f in enumerate(S.FATES):
            v = np.asarray(pulled[f][t], dtype=float).ravel()
            assert len(v) == len(idx), (t, len(v), len(idx))
            M[idx, j] = v
    S.save_shares('moscot', S.renorm(M), note='moscot pulls from the last day\'s end cells, renormalised over the given ends; '
                                              'cells of the last day have no estimate',
                  versions=dict(moscot=moscot.__version__, anndata=ad.__version__, numpy=np.__version__),
                  settings=dict(prepare="time_key 'day', defaults", solve=calls['solve'] or 'defaults', pull='source: each earlier day, target: the last day, '
                                'return_all', days=days), raw=dict(pulled=M))


if __name__ == '__main__':
    main()
