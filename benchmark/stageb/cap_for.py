"""The scheduling cap a run starts under (notes/benchmark/PROTOCOL.md, section 8.3): the smallest of 4, 8, 12 or 32 GiB
that holds 1.2 times the peak memory the size model expects for the tool at the run's number of cells
(benchmark/stageb/matrix_size.py). A remedy, a fallback, a seeded run or a tool's native pipeline takes its tool's
model; where the model has no estimate, 8 GiB, so that a run that proves larger climbs the caps (benchmark/stageb/
caps.sh). Prints the cap.
Usage  env/matrix/bin/python -I benchmark/stageb/cap_for.py <tool> <cells>
"""
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import matrix_size as M  # noqa: E402

CAPS = (4, 8, 12, 32)


def base_tool(tool):
    t = re.sub(r'_seed\d+$', '', tool)
    t = re.sub(r'_(CR|PAL|SCRL|STOT|MOS|PBA|FC|WOT|PRE|SL|STEM)-A?\d+$', '', t)       # a setting of the grid: its tool's model
    t = re.sub(r'(_native)?(_fallback|_remedy_direct)?$', '', t)
    return {'floors': 'cellrank'}.get(t, t)


def cap(tool, cells):
    try:
        gib = M.predict_full(M.model(base_tool(tool)), int(cells))[2]
    except Exception:
        return 8
    return next((c for c in CAPS if c >= 1.2 * gib), 32)


if __name__ == '__main__':
    print(cap(sys.argv[1], sys.argv[2]))
