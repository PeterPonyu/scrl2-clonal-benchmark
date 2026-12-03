"""Stage B: one more rule for the shared partition (the clusters given to Slingshot and scRL's project_cluster).

Slingshot's default distance between clusters needs each cluster's covariance; it switches to the diagonal of the
covariance for clusters with fewer cells than dimensions (TrajectoryUtils, createClusterMST, dist.method "slingshot"),
but a group of one cell has no spread at all, and the solve fails. On LARRY the rule of prepare_partition.py (Leiden
labels for the cells that are neither start nor end) leaves groups of 1 to 48 cells, because only 373 cells are
neither. Slingshot's documentation allows a group "-1" meaning "unclustered" (getLineages, argument clusterLabels).
So the cells of a group of other cells with fewer cells than the shared PCs' dimension (50) are labelled "-1". The
start and end groups are never changed: they are the populations given to every entrant alike. CellTag's partition is
unchanged by the rule (its smallest group holds 257 cells).
Rebuilds <inputs>/partition.csv from its Leiden labels and obs.csv (start and end cells), then applies the rule;
records what it marked in partition_merge.json.
Usage  env/matrix/bin/python -I benchmark/stageb/data/merge_small_groups.py <inputs folder>
"""
import json
import os
import re
import sys

import numpy as np
import pandas as pd

MIN_CELLS = 50


LEIDEN = re.compile(r'c\d+')          # an other cells' group: 'c' and its Leiden label


def mark_small(group, min_cells=MIN_CELLS, other=None):
    """The groups of the other cells (other: a mask of the cells in neither the start nor an end population; without
    it, the groups named 'c' and a Leiden label) with fewer than min_cells cells, labelled '-1'. A start or end group is
    never marked, whatever its name (correction C7: the rule had marked every small group whose name begins with 'c',
    so that the end population cDC of the cytokine experiment's G-csf medium, 38 cells, lost its group)."""
    group = np.asarray(group, dtype=object).copy()
    if other is None:
        other = np.array([bool(LEIDEN.fullmatch(str(g))) for g in group])
    other = np.asarray(other, bool)
    names, counts = np.unique(group[other].astype(str), return_counts=True)
    small = {str(g): int(c) for g, c in zip(names, counts) if c < min_cells}
    group[other & np.isin(group.astype(str), list(small))] = '-1'
    return group, small


def main(folder):
    p = pd.read_csv(os.path.join(folder, 'partition.csv'))
    o = pd.read_csv(os.path.join(folder, 'obs.csv'), usecols=['cell', 'is_start', 'end'], keep_default_na=False)
    assert (p['cell'].to_numpy() == o['cell'].to_numpy()).all()
    start = o['is_start'].astype(str).isin(['True', 'true', '1']).to_numpy()
    end = o['end'].astype(str).to_numpy()
    base = np.where(start, 'start', np.where(end != '', end, np.char.add('c', p['leiden'].astype(str).to_numpy())))
    new, small = mark_small(base, other=~start & (end == ''))
    p['group'] = new
    p.to_csv(os.path.join(folder, 'partition.csv'), index=False)
    rec = dict(rule=f'groups of the other cells with fewer than {MIN_CELLS} cells labelled "-1" (unclustered, as '
                    "Slingshot's clusterLabels allow); start and end groups unchanged", marked=small,
               cells_marked=int((new == '-1').sum()),
               groups={str(k): int(v) for k, v in pd.Series(new).value_counts().items()})
    with open(os.path.join(folder, 'partition_merge.json'), 'w') as fh:
        json.dump(rec, fh, indent=1)
    print(json.dumps(rec, indent=1))


if __name__ == '__main__':
    main(sys.argv[1])
