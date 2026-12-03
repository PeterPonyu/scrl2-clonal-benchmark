"""Stage B, include-tool check, reference: LineageOT, step 2 of 2 (env/bench-wot, Waddington-OT 1.0.8 as patched in
gate 1b): the fates from the couplings that step 1 saved, by the route LineageOT documents for its couplings
(wot.tmap.TransportMapModel.from_directory), the same calls as gate 1b's WOT run:
  tmap_model = wot.tmap.TransportMapModel.from_directory(prefix)
  populations = tmap_model.population_from_cell_sets({end population: its day-28 cells}, at_time=28)
  fate_ds = tmap_model.fates(populations)
The shares are the two ends renormalised; the day-28 cells are the populations themselves and get no estimate. The
saved couplings are deleted afterwards.
"""
import os
import shutil
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
import shared as S  # noqa: E402

import numpy as np  # noqa: E402
import wot  # noqa: E402


def main():
    o = S.obs()
    n = len(o['cell'])
    work = os.path.join(S.out_dir('lineageot'), 'tmaps')
    prefix = os.path.join(work, 'celltag')
    tm = wot.tmap.TransportMapModel.from_directory(prefix)
    last = max(set(o['day']))
    cell_sets = {f: ['c%d' % i for i in np.flatnonzero((o['day'] == last) & (o['end'] == f))] for f in S.FATES}
    S.stamp('populations at day', last, {f: len(v) for f, v in cell_sets.items()})
    fate_ds = tm.fates(tm.population_from_cell_sets(cell_sets, at_time=last))
    raw = np.asarray(fate_ds.X, dtype=float)
    cols = [str(c) for c in fate_ds.var_names]
    rows = np.array([int(s[1:]) for s in fate_ds.obs_names])
    M = np.full((n, len(S.FATES)), np.nan)
    M[rows] = raw[:, [cols.index(f) for f in S.FATES]]
    M[o['day'] == last] = np.nan
    tm_bytes = sum(os.path.getsize(os.path.join(work, f)) for f in os.listdir(work))
    shutil.rmtree(work)
    S.save_shares('lineageot', S.renorm(M), note='LineageOT couplings, fates by Waddington-OT from the end '
                                                 'cells, renormalised over the given ends; cells of the last day have no estimate',
                  versions=dict(wot=wot.__version__ if hasattr(wot, '__version__') else '1.0.8.post2',
                                numpy=np.__version__),
                  settings=dict(tree="fit_tree, method 'non-nested clones', development clones only",
                                coupling='fit_lineage_coupling defaults (epsilon 0.05, normalised cost, sinkhorn)',
                                fates='wot TransportMapModel.fates', transport_map_bytes=int(tm_bytes)),
                  raw=dict(raw=M))


if __name__ == '__main__':
    main()
