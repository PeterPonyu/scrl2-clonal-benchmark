"""The return manifest: every file the laptop brings back from the box, with its sha256.

    python3 -I manifest.py --box /root/bench [--max-mb 50]
Writes BOX/out/RETURN-SHA256.txt (sha256sum format, paths relative to BOX; the first line a comment with the number of
files, of bytes and of run records) and BOX/out/RETURN-EXCLUDED.tsv (path, bytes, kind, reason). Brought back (rules,
item 13: results, receipts and logs only):
- every file under out/ (setup, fetch, cross-check and job records, logs, receipts, the machine record);
- every file under capsule/results/ that the box wrote or changed: absent from capsule/CAPSULE-SHA256.txt, or with
  another sha256.
Left on the box, each with its kind; finish_and_destroy.sh accepts only the first five (NEVER_RESULTS) before a destroy:
- "perturbed input": results/benchmark/stageb/perturbed/ (rebuilt by prepare.py from the data);
- "work intermediate", "tmaps intermediate": a tool's work/ or tmaps/ folder (e.g. WOT's transport maps);
- "h5ad input": .h5ad files (data and built inputs, never a result);
- "true-size input": a file over --max-mb under results/benchmark/beside/truesize/inputs/ (option B's true-size
  snapshots, beside the verdicts: rebuilt by benchmark/confirm/inputs.py from the data); their small files come back;
- "over 50 MB": any other file over --max-mb (rules, item 20): a result that is too large to bring back unasked;
- "contains a secret": a file holding the instance's own key (read from the container's environment) or a key-like
  header; such a file is never brought back, and its count is in out/RETURN-SECRETS.txt.
Data, environments and caches are outside these folders and never listed. Hashes are cached by size and mtime
(out/.manifest-cache.json), since the watchdog asks for a manifest every 30 minutes.
"""
import argparse
import hashlib
import json
import os
import re
import sys
import time

SKIP_PARTS = (('/work/', 'work intermediate'), ('/tmaps/', 'tmaps intermediate'))
TRUE_SIZE_INPUTS = 'results/benchmark/beside/truesize/inputs/'   # option B's snapshots, rebuilt from the data
NEVER_RESULTS = ('perturbed input', 'work intermediate', 'tmaps intermediate', 'h5ad input', 'true-size input')
KEYLIKE = re.compile(rb'instance_api_key|Authorization: Bearer [A-Za-z0-9]')
CACHE = {}
KEY = {'value': None}            # the instance key, set once in main() before any file is read


def sha256(p):
    h = hashlib.sha256()
    with open(p, 'rb') as fh:
        for b in iter(lambda: fh.read(1 << 20), b''):
            h.update(b)
    return h.hexdigest()


def digest(p):
    """(sha256, holds a secret), reused while the file's size and mtime are unchanged."""
    st = os.stat(p)
    k = [st.st_size, st.st_mtime_ns]
    c = CACHE.get(p)
    if c and c[:2] == k and len(c) == 5 and c[4] == bool(KEY['value']):
        return c[2], c[3]
    with open(p, 'rb') as fh:
        data = fh.read()
    h = hashlib.sha256(data).hexdigest()
    key = KEY['value']
    sec = bool((key and key in data) or KEYLIKE.search(data))
    CACHE[p] = k + [h, sec, bool(key)]
    return h, sec


def cached_sha256(p):
    return digest(p)[0]


def instance_key():
    k = os.environ.get('CONTAINER_API_KEY')
    if not k:
        try:
            for item in open('/proc/1/environ', 'rb').read().split(b'\0'):
                if item.startswith(b'CONTAINER_API_KEY='):
                    k = item.split(b'=', 1)[1].decode()
        except OSError:
            pass
    return k.encode() if k else None


def holds_secret(p):
    return digest(p)[1]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--box', default='/root/bench')
    ap.add_argument('--max-mb', type=float, default=50)
    a = ap.parse_args()
    box = os.path.abspath(a.box)
    cap = os.path.join(box, 'capsule')
    cache_p = os.path.join(box, 'out', '.manifest-cache.json')
    try:
        CACHE.update(json.load(open(cache_p)))
    except (OSError, ValueError):
        pass
    limit = a.max_mb * 2 ** 20
    KEY['value'] = instance_key()  # a flag cached without the key is never reused once the key is known
    known = {}
    cm = os.path.join(cap, 'CAPSULE-SHA256.txt')
    if os.path.exists(cm):
        for line in open(cm):
            if not line.startswith('#') and len(line) > 67:
                known[line[66:].rstrip('\n').removeprefix('./')] = line[:64]
    keep, excl = [], []
    skip_names = ('out/RETURN-SHA256.txt', 'out/RETURN-EXCLUDED.tsv', 'out/RETURN-SECRETS.txt', 'out/.manifest-cache.json')
    for top in ('out', 'capsule/results'):
        for d, _, fs in os.walk(os.path.join(box, top)):
            for f in fs:
                p = os.path.join(d, f)
                rel = os.path.relpath(p, box)
                if os.path.islink(p) or rel in skip_names or f.endswith(('.part', '.tmp')):
                    continue
                size = os.path.getsize(p)
                if top == 'capsule/results':
                    crel = os.path.relpath(p, cap)
                    kind = 'perturbed input' if crel.startswith('results/benchmark/stageb/perturbed/') else \
                        next((k for s, k in SKIP_PARTS if s in '/' + crel), None) or ('h5ad input' if f.endswith('.h5ad') else None)
                    if kind is None and size > limit and crel.startswith(TRUE_SIZE_INPUTS):
                        kind = 'true-size input'         # beside the verdicts (A15): a built snapshot's large arrays
                    if kind:
                        excl.append((rel, size, kind, 'rebuilt from the data or the run; never a result'))
                        continue
                    if size <= limit and known.get(crel) == cached_sha256(p):
                        continue                         # came with the capsule, unchanged
                if size > limit:
                    excl.append((rel, size, 'over 50 MB', f'over {a.max_mb:g} MB: not brought back unasked'))
                    continue
                if holds_secret(p):
                    excl.append((rel, size, 'contains a secret', 'holds the instance key or a key-like header'))
                    continue
                keep.append(rel)
    keep.sort()
    lines = [f'{cached_sha256(os.path.join(box, r))}  {r}' for r in keep]
    n_rec = sum(1 for r in keep if r.endswith('/run_status.json'))
    out = os.path.join(box, 'out', 'RETURN-SHA256.txt')
    with open(out + '.tmp', 'w') as fh:
        fh.write(f'# box return manifest {time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())}: {len(keep)} files, '
                 f'{sum(os.path.getsize(os.path.join(box, r)) for r in keep)} bytes, {n_rec} run records; '
                 f'paths relative to {box}\n')
        fh.write('\n'.join(lines) + ('\n' if lines else ''))
    os.replace(out + '.tmp', out)
    with open(cache_p + '.tmp', 'w') as fh:
        json.dump(CACHE, fh)
    os.replace(cache_p + '.tmp', cache_p)
    with open(os.path.join(box, 'out', 'RETURN-EXCLUDED.tsv'), 'w') as fh:
        fh.write('path\tbytes\tkind\treason\n')
        for r in sorted(excl):
            fh.write('%s\t%d\t%s\t%s\n' % r)
    secrets = sum(1 for r in excl if r[2] == 'contains a secret')
    with open(os.path.join(box, 'out', 'RETURN-SECRETS.txt'), 'w') as fh:
        fh.write(f'{secrets} file(s) held the instance key or a key-like header and stay on the box\n')
    print(f'manifest: {len(keep)} files to bring back ({n_rec} run records); {len(excl)} left on the box; '
          f'{secrets} held a secret')
    return 0


if __name__ == '__main__':
    sys.exit(main())
