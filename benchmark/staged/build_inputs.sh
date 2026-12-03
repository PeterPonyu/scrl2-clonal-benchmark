#!/usr/bin/env bash
# Stage D, the confirmation datasets' inputs (plan, section 36): each built by its loader (benchmark/confirm/inputs.py,
# section 2.5's rule with deviation 2) in an 8-core slot (benchmark/stageb/slot.sh, under the step's cap; a step killed
# at its own limit is repeated under the next cap), into results/benchmark/confirm/inputs/<id>_<limit>/, one at a time.
#   bash benchmark/staged/build_inputs.sh <limit> <dataset>:<cap> [<dataset>:<cap> ...]
#   (dataset: meta.py's name, e.g. ctm_iep, or cytokine@<medium> for one medium's snapshot (section 2.5), into
#   <id>_<medium>_<limit>/ with the medium's spaces written '_'; cap: the step's first cap in GiB, 4, 8 or 12)
# An input already built (its manifest.json written, the last file) is skipped. The stop file
# (results/benchmark/staged/STOP, written by benchmark/staged/evening.sh) is looked for before each build: nothing more
# starts once it is there. A loader that stops on a file fitting none of section 2.5's cases (StorageError) is logged and
# the next dataset is built; nothing is guessed (the coordinating session is asked). One line per step in
# results/benchmark/confirm/inputs/build.log. Never edit this file while it runs: replace it by an atomic rename.
set -uo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
cd "$ROOT"
L="${1:-}"; shift || true
case "$L" in 12000|49116) ;; *) echo "usage: bash benchmark/staged/build_inputs.sh <12000|49116> <dataset>:<cap> ..." >&2; exit 2 ;; esac
OUT=results/benchmark/confirm/inputs
STOP=results/benchmark/staged/STOP
LOG="$OUT/build.log"
mkdir -p "$OUT"
log() { echo "$(date '+%F %T')  $*" >> "$LOG"; }
for arg in "$@"; do
  ds="${arg%%:*}"; cap="${arg#*:}"
  base="${ds%%@*}"; medium=""; [ "$base" != "$ds" ] && medium="${ds#*@}"
  id=$(env/matrix/bin/python -I -c "import sys; sys.path.insert(0, 'benchmark/confirm'); import meta; print(meta.RECORD[sys.argv[1]])" "$base") \
    || { log "$ds: not a dataset of meta.py"; continue; }
  dest="$OUT/${id}_$L"
  [ -n "$medium" ] && dest="$OUT/${id}_${medium// /_}_$L"
  [ -f "$dest/manifest.json" ] && { log "$id ($ds) at $L: built already"; continue; }
  [ -e "$STOP" ] && { log "the stop file: $id ($ds) and the rest not started"; exit 0; }
  log "$id ($ds) at $L: build (cap $cap GiB)"
  bash benchmark/stageb/slot.sh --cap "$cap" -- env/matrix/bin/python -I -W ignore benchmark/confirm/inputs.py \
    "$ds" "$L" "$dest" > "$dest.log" 2>&1
  rc=$?
  if grep -q "StorageError" "$dest.log"; then log "$id ($ds): the loader stopped: $(grep StorageError "$dest.log" | tail -1 | cut -c1-300)"
  elif [ "$rc" -ne 0 ] || [ ! -f "$dest/manifest.json" ]; then log "$id ($ds): failed (exit $rc; $dest.log)"
  else log "$id ($ds) at $L: built ($(env/matrix/bin/python -I -c "import json, sys; m = json.load(open(sys.argv[1])); print(m['cells'], 'cells;', m['storage']['case'] + ';', m['storage']['genes'], 'genes')" "$dest/manifest.json"))"
  fi
done
log "done: $*"
