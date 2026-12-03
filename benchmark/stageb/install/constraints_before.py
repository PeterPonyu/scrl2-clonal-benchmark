"""Pip constraints that hold every package at or below the newest final release uploaded to PyPI on or before a date.

Used for a tool that declares no requirements, so that its whole dependency tree is "the versions current at the tool's
release" (B0_SOFTWARE.md's allowed fix), not only the packages named by hand. Packages with no release by that date get
no constraint. pip, setuptools and wheel are left out (build tools).

Usage  python -I benchmark/stageb/install/constraints_before.py <YYYY-MM-DD> <file with one package name per line, or a
       pip freeze> > constraints.txt
"""
import json
import re
import sys
import time
import urllib.request

FINAL = re.compile(r'^\d+(\.\d+)*$')
SKIP = {'pip', 'setuptools', 'wheel'}


def newest_before(name, cutoff):
    for attempt in range(3):
        try:
            with urllib.request.urlopen(f'https://pypi.org/pypi/{name}/json', timeout=30) as r:
                d = json.load(r)
            break
        except Exception:
            if attempt == 2:
                raise
            time.sleep(2)
    best = None
    for v, files in d['releases'].items():
        if not FINAL.match(v) or not files or all(f.get('yanked') for f in files):
            continue
        up = min(f['upload_time'] for f in files)
        if up[:10] <= cutoff:
            key = tuple(int(x) for x in v.split('.'))
            if best is None or key > best[0]:
                best = (key, v, up[:10])
    return best


def main(cutoff, path):
    names = []
    for line in open(path):
        line = line.strip()
        if not line or line.startswith('#'):
            continue
        n = re.split(r'[=<>@ ]', line, maxsplit=1)[0].strip()
        if n and n.lower() not in SKIP:
            names.append(n)
    print(f'# newest final release on or before {cutoff}, from PyPI, {time.strftime("%Y-%m-%d")}')
    for n in sorted(set(names), key=str.lower):
        b = newest_before(n, cutoff)
        print(f"{n}<={b[1]}  # {b[2]}" if b else f"# {n}: no release on or before {cutoff}")


if __name__ == '__main__':
    main(sys.argv[1], sys.argv[2])
