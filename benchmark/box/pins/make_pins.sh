#!/usr/bin/env bash
# Laptop only. Writes benchmark/box/pins/ from the laptop's environments and the stored lock files, and stops if the
# two disagree (an environment changed after its lock was written). Reads environments and files; installs nothing;
# no network.
#   bash benchmark/box/pins/make_pins.sh            write pins/<env>/ and pins/src/
#   bash benchmark/box/pins/make_pins.sh --dry-run  build the same files in a temporary folder and compare them with
#                                                   pins/ (writes nothing under benchmark/)
# Per environment it writes: ENV.txt (what the environment is and how the box checks it), conda-explicit.txt (conda list
# --explicit --md5: exact conda-forge URLs with checksums), pip.txt (the pip layer, exact versions, for uv --no-deps;
# lines that conda itself installed are left to the explicit file), and for R r-lock.tsv (package, version, source).
# env/matrix, which has no stored lock, gets requirements.txt: the harness's imports and the venv's own packages, with
# their installed dependency closure (the extras each dependent asks for included), each at its laptop version.
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT="$(cd "$HERE/../../.." && pwd)"
CONDA="${CONDA:-/home/zeyufu/miniconda3/bin/conda}"
DRY=0; [ "${1:-}" = "--dry-run" ] && DRY=1
if [ "$DRY" = 1 ]; then OUT="$(mktemp -d)"; DIFF="$(mktemp)"; trap 'rm -rf "$OUT" "$DIFF"' EXIT; else OUT="$HERE"; fi
B="$ROOT/benchmark"
fail() { echo "make_pins: $*" >&2; exit 1; }
urls() { grep '^http' "$1" | sed 's/#.*//' | sort; }

# name | prefix | stored conda lock | stored pip lock | import check | tools that run in it | patches applied in it
TABLE="main|env/bench-main|$B/stageb/install/main/conda-explicit.txt|$B/stageb/install/main/pip-freeze.txt|cellrank palantir scRL ot scanpy torch lineagesim|cellrank palantir scrl floors|
pba|env/bench-pba|$B/gate1b/pba/conda-explicit.txt|$B/gate1b/pba/pip-freeze.txt|numpy|pba|
fatecompass|env/bench-fatecompass|$B/gate1b/fatecompass/conda-explicit.txt|$B/gate1b/fatecompass/pip-freeze.txt|anndata scanpy scvelo|fatecompass|
statot|env/bench-statot|$B/stageb/install/statot/conda-explicit.txt|$B/stageb/install/statot/pip-freeze.txt|statot|statot|
moscot|env/bench-moscot|$B/stageb/install/moscot/conda-explicit.txt|$B/stageb/install/moscot/pip-freeze.txt|moscot cellrank|moscot|
wot|env/bench-wot|$B/gate1b/wot/conda-explicit.txt|$B/gate1b/wot/pip-freeze.txt|wot|wot lineageot(fates)|benchmark/gate1b/wot/anndata_read_h5ad.patch
lineageot|env/bench-lineageot|$B/stageb/install/lineageot/conda-explicit.txt|$B/stageb/install/lineageot/pip-freeze.txt|lineageot|lineageot|
prescient|env/bench-prescient|$B/gate1b/prescient/conda-explicit.txt|$B/gate1b/prescient/pip-freeze.txt|prescient torch|prescient (GPU; laptop)|benchmark/gate1b/prescient/patches/01-torch-load-weights-only.patch"

while IFS='|' read -r name prefix clock plock imports tools patch; do
  P="$ROOT/$prefix"; D="$OUT/$name"; mkdir -p "$D"
  [ -x "$P/bin/python" ] || fail "$P/bin/python missing"
  "$CONDA" list -p "$P" --explicit --md5 > "$D/conda-explicit.txt.new"
  diff -q <(urls "$D/conda-explicit.txt.new") <(urls "$clock") > /dev/null ||
    fail "$name: conda packages differ from the stored lock $clock"
  { echo "# $name ($prefix): conda list --explicit --md5 on the laptop, $(date -u +%F); equals ${clock#$ROOT/}"
    cat "$D/conda-explicit.txt.new"; } > "$D/conda-explicit.txt"; rm "$D/conda-explicit.txt.new"
  "$P/bin/python" -I -m pip freeze > "$D/freeze.now"
  diff -q <(sort "$D/freeze.now") <(sort "$plock") > /dev/null || fail "$name: pip freeze differs from the stored lock $plock"
  { echo "# $name: pip layer from ${plock#$ROOT/} (= pip freeze now). Lines conda installed (@ file:///home/conda/...) are"
    echo "# left to conda-explicit.txt; a +cpu build is in pip-torch-cpu.txt (PyTorch's CPU index)."
    grep -v '@ file:///home/conda/feedstock_root' "$D/freeze.now" | grep -v '+cpu$' || true; } > "$D/pip.txt"
  if grep -q '+cpu$' "$D/freeze.now"; then
    { echo "# installed with --index-url https://download.pytorch.org/whl/cpu --no-deps"; grep '+cpu$' "$D/freeze.now"; } \
      > "$D/pip-torch-cpu.txt"
  fi
  conda_pip=$(grep '@ file:///home/conda/feedstock_root' "$D/freeze.now" | sed 's/ @.*//' | tr '\n' ' ' || true)
  rm "$D/freeze.now"
  py=$(grep -oE '/python-[0-9]+\.[0-9]+\.[0-9]+-' "$D/conda-explicit.txt" | head -1 | tr -d '/-' | sed 's/python//')
  cat > "$D/ENV.txt" <<EOF
name=$name
kind=conda+pip
prefix=$prefix
python=$py
conda_lock=${clock#$ROOT/}
pip_lock=${plock#$ROOT/}
conda_provided_pip_names=$conda_pip
imports=$imports
tools=$tools
patch=$patch
conda_packages=$(grep -c '^http' "$D/conda-explicit.txt")
pip_packages=$(grep -vc '^#' "$D/pip.txt")
EOF
done <<< "$TABLE"

# R: conda-forge R with compilers, then a project-local library from CRAN and Bioconductor at the locked versions.
for spec in "r-include|env/bench-r-conda/include|$B/stageb/install/r_include/conda-explicit.txt|$B/stageb/install/r_include/library_lock.tsv|env/bench-r/library/include|slingshot DelayedMatrixStats FateID|slingshot" \
            "r-stemnet|env/bench-r-conda/stemnet|$B/gate1b/stemnet/conda_explicit.txt|$B/gate1b/stemnet/library_lock.tsv|env/bench-r/library/stemnet|STEMNET|stemnet"; do
  IFS='|' read -r name prefix clock rlock lib libs tools <<< "$spec"
  P="$ROOT/$prefix"; D="$OUT/$name"; mkdir -p "$D"
  "$CONDA" list -p "$P" --explicit --md5 > "$D/conda-explicit.txt.new"
  diff -q <(urls "$D/conda-explicit.txt.new") <(urls "$clock") > /dev/null || fail "$name: conda packages differ from $clock"
  { echo "# $name ($prefix): conda list --explicit --md5 on the laptop, $(date -u +%F); equals ${clock#$ROOT/}"
    cat "$D/conda-explicit.txt.new"; } > "$D/conda-explicit.txt"; rm "$D/conda-explicit.txt.new"
  # package, version, source: CRAN, Bioconductor 3.23 or git URL@commit; base packages shipped with R are left out
  awk -F'\t' 'NR == 1 {next} $3 == "shipped with R" {next} {print $1 "\t" $2 "\t" $3}' "$rlock" | sort > "$D/r-lock.body"
  # the library on disk must hold exactly these versions
  "$P/bin/Rscript" --vanilla -e "ip <- installed.packages('$ROOT/$lib'); cat(paste(ip[, 'Package'], ip[, 'Version'], sep = '\t'), sep = '\n')" \
    2>/dev/null | sort > "$D/r-installed.now"
  diff -q <(cut -f1,2 "$D/r-lock.body") "$D/r-installed.now" > /dev/null || fail "$name: $lib differs from $rlock"
  { printf 'package\tversion\tsource\n'; cat "$D/r-lock.body"; } > "$D/r-lock.tsv"; rm "$D/r-lock.body" "$D/r-installed.now"
  rver=$(grep -oE '/r-base-[0-9.]+-' "$D/conda-explicit.txt" | head -1 | sed 's#/r-base-##; s/-$//')
  cat > "$D/ENV.txt" <<EOF
name=$name
kind=conda+R
prefix=$prefix
r=$rver
library=$lib
conda_lock=${clock#$ROOT/}
r_lock=${rlock#$ROOT/}
library_check=$libs
tools=$tools
conda_packages=$(grep -c '^http' "$D/conda-explicit.txt")
r_packages=$(($(wc -l < "$D/r-lock.tsv") - 1))
EOF
done

# env/matrix: a venv over the laptop's dl conda env (system site packages). Its pin is the harness's third-party imports
# (every benchmark/ Python file that runs in env/matrix), leidenalg (scanpy's Leiden at its default flavour), and the
# venv's own packages, with the installed dependency closure, each at the laptop version (all were installed by pip).
D="$OUT/matrix"; mkdir -p "$D"
"$ROOT/env/matrix/bin/python" -I - "$ROOT" "$D" <<'PY'
import ast, json, os, re, sys, platform
import importlib.metadata as md
from packaging.requirements import Requirement
root, out = sys.argv[1], sys.argv[2]
skip = re.compile(r'benchmark/(stageb/include/(cellrank|cospar|fateid|lineageot|moscot|palantir|scrl|slingshot|statot|via)/|'
                  r'stageb/entrants/|stagec/native/|stageb/floors\.py|sims/lineagesim_clones\.py|box/|'
                  r'gate1b/(fatecompass|margaret|multistageot|pba|prescient|scdiffeq|stemnet|urd|wot)/)')
mods, local = {}, set()
for d, _, fs in os.walk(os.path.join(root, 'benchmark')):
    if '__pycache__' in d:
        continue
    for f in fs:
        if f.endswith('.py'):
            local.add(f[:-3])
            rel = os.path.relpath(os.path.join(d, f), root)
            if skip.search(rel):
                continue
            for n in ast.walk(ast.parse(open(os.path.join(d, f)).read())):
                if isinstance(n, ast.Import):
                    names = [a.name for a in n.names]
                elif isinstance(n, ast.ImportFrom) and n.module and n.level == 0:
                    names = [n.module]
                else:
                    continue
                for m in names:
                    mods.setdefault(m.split('.')[0], set()).add(rel)
p2d = md.packages_distributions()
tops = sorted({d for m in mods if m not in sys.stdlib_module_names and m not in local for d in p2d.get(m, [])})
tops += ['leidenalg', 'pip', 'cellrank', 'pygpcca']          # leidenalg: sc.tl.leiden's default flavour; the venv's own
seen, done = {}, set()
def add(name, extras=()):
    # the closure follows the extras a dependent asks for (zarr asks numcodecs[crc32c]: without them crc32c, which the
    # laptop's dl base supplies, was missing from the pin, and a venv from the pins alone could not import zarr)
    dist = md.distribution(name)
    key = dist.metadata['Name'].lower().replace('_', '-')
    if (key, extras) in done:
        return
    done.add((key, extras))
    seen.setdefault(key, (dist.metadata['Name'], dist.version, (dist.read_text('INSTALLER') or '?').strip()))
    for r in dist.requires or []:
        req = Requirement(r)
        if req.marker and not any(req.marker.evaluate({'extra': e}) for e in ('',) + extras):
            continue
        add(req.name, tuple(sorted(req.extras)))
for t in tops:
    add(t)
bad = {k: v for k, v in seen.items() if v[2] not in ('pip', 'uv')}
with open(os.path.join(out, 'requirements.txt'), 'w') as fh:
    fh.write('# env/matrix (harness), exact laptop versions, all installed by pip from PyPI. Built on the box with\n'
             '# uv venv --python 3.13.7 and uv pip install --no-deps -r requirements.txt. Left out: the venv\'s scRL copy\n'
             '# (a git-archive export without metadata, imported by no harness file that runs on the box).\n')
    for k in sorted(seen):
        fh.write(f'{seen[k][0]}=={seen[k][1]}\n')
with open(os.path.join(out, 'imports.json'), 'w') as fh:
    json.dump({m: sorted(v) for m, v in sorted(mods.items()) if m not in sys.stdlib_module_names and m not in local},
              fh, indent=1)
print('matrix:', len(seen), 'pins; not from pip:', bad or 'none', file=sys.stderr)
with open(os.path.join(out, 'python.txt'), 'w') as fh:
    fh.write(platform.python_version() + '\n')
PY
cat > "$D/ENV.txt" <<EOF
name=matrix
kind=uv
prefix=env/matrix
python=$(cat "$D/python.txt")
laptop_base=/home/zeyufu/miniconda3/envs/dl (Python $(cat "$D/python.txt") packaged by Anaconda; venv with system site packages)
imports=numpy scipy pandas anndata scanpy sklearn h5py leidenalg igraph umap pynndescent palantir cellrank pytest
tools=harness (prepare.py, truth.py, scores.py, stats.py, heavy.py, drivers' helpers)
pip_packages=$(grep -vc '^#' "$D/requirements.txt")
EOF
rm -f "$D/python.txt"

# Code from GitHub and EMBL at fixed commits (env/bench-src). The manifest is every file of `git archive <commit>`,
# after the repository's patch where one applies, with its sha256: the box checks its fetched tree against it.
mkdir -p "$OUT/src"
printf 'name\turl\tcommit\tdest\tfetch\tpatch\n' > "$OUT/src/sources.tsv"
for spec in "pba|env/bench-src/pba|github:AllonKleinLab/PBA|benchmark/gate1b/pba/py3_print.patch" \
            "fatecompass|env/bench-src/fatecompass|github:sarajimenez/fatecompass|" \
            "stemnet|env/bench-src/stemnet/src|git:https://archive.git.embl.org/velten/STEMNET.git|"; do
  IFS='|' read -r name dest fetch patch <<< "$spec"
  G="$ROOT/$dest"; c=$(git -C "$G" rev-parse HEAD); url=$(git -C "$G" remote get-url origin)
  T=$(mktemp -d); git -C "$G" archive "$c" | tar -x -C "$T"
  [ -n "$patch" ] && (cd "$T" && patch -p1 -s < "$ROOT/$patch")
  (cd "$T" && find . -type f -print0 | sort -z | xargs -0 sha256sum) > "$OUT/src/$name.sha256"
  # the laptop's working tree must equal the patched archive (no other local change)
  (cd "$G" && sha256sum --quiet -c "$OUT/src/$name.sha256") || fail "$dest differs from its commit (+ patch)"
  rm -rf "$T"
  printf '%s\t%s\t%s\t%s\t%s\t%s\n' "$name" "$url" "$c" "$dest" "$fetch" "$patch" >> "$OUT/src/sources.tsv"
done

if [ "$DRY" = 1 ]; then
  if diff -r -x make_pins.sh -x install_r_locked.R -x NOT_PUBLIC.tsv -I '^# .*on the laptop, 20' "$OUT" "$HERE" > "$DIFF" 2>&1; then
    echo "make_pins --dry-run: pins/ is up to date with the laptop's environments and locks"
  else
    echo "make_pins --dry-run: pins/ differs from what the laptop would write:"; head -40 "$DIFF"; exit 1
  fi
else
  echo "make_pins: wrote $OUT"
fi
