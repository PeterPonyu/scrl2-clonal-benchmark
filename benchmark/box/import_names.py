"""Box: every pinned package of a venv imported by name, run by setup_box.sh in env/matrix after it is built.

For each distribution in the pin file (name==version lines), each of its top-level import names as its installed
files give them (importlib.metadata; private names, with a leading underscore, left out) is imported in a fresh
isolated interpreter. A pin without an importable name, or an import that fails, fails the check. On the laptop the
matrix venv sees the dl base's packages, so a package missing from the pin imports there anyway; on the box the venv
holds the pin alone, and this check finds it there (zarr without crc32c, the coordinating session's rehearsal of
2026-12-01), where the import of the tools alone might not.

  env/matrix/bin/python -I benchmark/box/import_names.py benchmark/box/pins/matrix/requirements.txt
"""
import importlib.metadata as md
import re
import subprocess
import sys


def norm(name):
    return re.sub(r'[-_.]+', '-', name).lower()


def main(pin_file):
    pins = [ln.split('==')[0].strip() for ln in open(pin_file) if ln.strip() and not ln.startswith('#')]
    names = {}
    for mod, dists in md.packages_distributions().items():
        for d in dists:
            names.setdefault(norm(d), set()).add(mod)
    bad = 0
    for p in pins:
        mods = sorted(m for m in names.get(norm(p), ()) if m.isidentifier() and not m.startswith('_'))
        if not mods:
            print(f'FAIL {p}: no importable name')
            bad += 1
            continue
        for m in mods:
            r = subprocess.run([sys.executable, '-I', '-W', 'ignore', '-c', f'import {m}'], capture_output=True,
                               text=True)
            last = (r.stderr.strip().splitlines() or ['?'])[-1][:160]
            print(f"{'ok  ' if r.returncode == 0 else 'FAIL'} {p}: import {m}" +
                  ('' if r.returncode == 0 else f' ({last})'))
            bad += r.returncode != 0
    print(f"imports by name: {len(pins)} pins, {'all import' if not bad else f'{bad} FAILED'}")
    return 1 if bad else 0


if __name__ == '__main__':
    sys.exit(main(sys.argv[1]))
