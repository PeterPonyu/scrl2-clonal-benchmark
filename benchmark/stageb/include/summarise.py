"""Stage B, include-tool check: one table of every capped run (results/benchmark/stageb/include/<tool>/run_status.json
and summary.json), including the first runs that stopped (<tool>_run1_failed/). Reads no shares' values beyond their
summaries; computes no score.

Output: results/benchmark/stageb/include/summary.json, and the table printed as Markdown.
Usage  env/matrix/bin/python -I benchmark/stageb/include/summarise.py
"""
import json
import os
import re

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..', '..'))
RES = os.path.join(ROOT, 'results', 'benchmark', 'stageb', 'include')
ORDER = ['cellrank', 'palantir', 'scrl', 'via', 'via_outside', 'statot', 'moscot', 'fateid', 'slingshot', 'cospar',
         'lineageot']


def read(path):
    try:
        with open(path) as fh:
            return json.load(fh)
    except (OSError, ValueError):
        return None


def main():
    rows = []
    for d in sorted(os.listdir(RES)):
        p = os.path.join(RES, d)
        if not os.path.isdir(p) or d == 'inputs':
            continue
        st, sm = read(os.path.join(p, 'run_status.json')), read(os.path.join(p, 'summary.json'))
        if st is None:
            continue
        m = re.search(r'_run(\d+)_failed$', d)
        tool = d[:m.start()] if m else d
        rows.append(dict(run=d, tool=tool, earlier_run=int(m.group(1)) if m else 99, verdict=st['verdict'],
                         elapsed=st['elapsed'], peak_gib=round(st['max_rss_kb'] / 1048576, 2) if st['max_rss_kb'] else None,
                         shape=sm['shape'] if sm else None,
                         with_estimate=sm['cells_with_estimate'] if sm else None,
                         without_estimate=sm['cells_without_estimate'] if sm else None,
                         row_sums=[sm['row_sum_min'], sm['row_sum_max']] if sm else None))
    rows.sort(key=lambda r: (ORDER.index(r['tool']) if r['tool'] in ORDER else 99, r['earlier_run']))
    with open(os.path.join(RES, 'summary.json'), 'w') as fh:
        json.dump(rows, fh, indent=1)
    print('| Run | Verdict | Elapsed | Peak memory (GiB) | Shares | Cells without an estimate |')
    print('|---|---|---|---|---|---|')
    for r in rows:
        shp = ' x '.join(str(x) for x in r['shape']) if r['shape'] else '-'
        print(f"| {r['run']} | {r['verdict']} | {r['elapsed']} | {r['peak_gib']} | {shp} | "
              f"{r['without_estimate'] if r['without_estimate'] is not None else '-'} |")


if __name__ == '__main__':
    main()
