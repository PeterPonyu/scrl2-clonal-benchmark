"""Checks of tier 1b's truth, clone-mates in the same sample (benchmark/truth.py, load_same_sample), on the discovery
data: recomputed independently from obs.csv with pandas.

Usage  env/matrix/bin/python -I benchmark/tests/test_tier1b.py      (prints each check; exits 1 on a failure)
       env/matrix/bin/python -I -m pytest -q benchmark/tests
"""
import os
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..'))
import truth as T  # noqa: E402

FAIL = []


def check(name, ok, detail=''):
    print(f"{'ok  ' if ok else 'FAIL'} {name} {detail}")
    if not ok:
        FAIL.append(name)


def independent(ds, day, min_end):
    o = pd.DataFrame(T.read_obs(ds))
    ends = list(T.manifest(ds)['ends'])
    cohort = o['cohort'].to_numpy() if T.DATASETS[ds]['cohort'] else None
    o['cl'] = T.cohort_clones(o['clone'].to_numpy(), cohort)[0]
    d = o[(o['day'] == day) & (o['cl'] >= 0)]
    comp = pd.crosstab(d.loc[d['end'].isin(ends), 'cl'], d.loc[d['end'].isin(ends), 'end']).reindex(columns=ends,
                                                                                                  fill_value=0)
    ok = comp.index[comp.sum(1) >= min_end]
    scored = d[~d['end'].isin(ends) & d['cl'].isin(ok)]
    return scored['cell'].to_numpy(), comp.loc[scored['cl']].to_numpy(float), (o['end'].isin(ends) & (o['day'] == day))


def test_same_sample_truth():
    for ds, day in (('larry', 4), ('celltag', 21)):
        for m in (2, 5):
            t = T.load_same_sample(ds, day, m)
            cells, counts, _ = independent(ds, day, m)
            check(f'{ds} day {day}, minimum {m}: the scored cells', np.array_equal(t['rows'], cells),
                  f"{t['scored_cells']} cells in {t['scored_clones']} clones")
            check(f'{ds} day {day}, minimum {m}: the truth is the clone-mates\' end cells of that day',
                  np.array_equal(t['counts'], counts))
            check(f'{ds} day {day}, minimum {m}: every clone has the minimum', bool((t['n'] >= m).all()))
            tot = sum(t['strata_counts'].values())
            check(f'{ds} day {day}, minimum {m}: the strata add up to the truth', np.array_equal(tot, t['counts']),
                  f"strata {list(t['strata'])}, {len(t['strata_counts'])} of them")
            o = T.read_obs(ds)
            check(f'{ds} day {day}, minimum {m}: no scored cell has an end annotation (none counts towards its own '
                  'truth)', not np.isin(o['end'][t['rows']], t['ends']).any())
            ec = np.array([((o['end'] == e) & (o['day'] == day)).sum() for e in t['ends']], float)
            check(f'{ds} day {day}, minimum {m}: the floor reads that day\'s end populations',
                  np.array_equal(ec, t['end_cells']))


if __name__ == '__main__':
    test_same_sample_truth()
    print(f'{len(FAIL)} failed' if FAIL else 'all checks pass')
    sys.exit(1 if FAIL else 0)
