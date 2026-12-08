#!/usr/bin/env bash
# Stage D, the perturbed snapshots of the tier-1 confirmation datasets and of the one beside them (C1 to C5 and C8; C7),
# at L (PROTOCOL.md, sections 6.2, 6.3 and 8.1; plan, section 36): the inputs of the perturbed runs outside the window,
# built before those runs, with no method run. Tier 1b has no perturbed runs (section 8.2: one run in each arm). For each
# dataset given, in the order given, one step in an 8-core slot (benchmark/stageb/slot.sh, under the step's cap; a step
# killed at its own limit is repeated under the next cap): benchmark/confirm/perturb.py on its snapshot
# (results/benchmark/confirm/inputs/<id>_<L>/), into results/benchmark/confirm/perturbed/<id>_<L>/<tag>/.
#   bash benchmark/staged/build_perturbed.sh <L> <id>:<cap> [<id>:<cap> ...]
# The specs per dataset, at the counts the matrix makes (section 8.1):
#   the cells kept: keep:0.9 with seeds 0-9 and keep:0.5 with seeds 0-4, on the principal components;
#   claim 1: the 2-D UMAP on all cells with UMAP seeds 0-4, and keep:0.9 with seeds 0-9 on it (paired by seed with the
#     draws on the principal components); the 3-D UMAP on all cells and keep:0.9 with seeds 0-2 on it;
#   the root cell: root:1 to root:4 (the snapshot's own root is the start cell nearest the start cells' centroid);
#   depletion at 50%: the end cluster only and the whole committed branch, seeds 0-2, of the three ends with the most
#     cells in the snapshot, ties by name (all of them where it has fewer).
# The list is benchmark/confirm/perturb.py's specs() (perturb.py --specs <snapshot>), which stops on a fate whose name holds
# ':' or '@' (it would break a spec); the dataset is then logged and not built.
# Not here: Palantir's pseudotime (the pseudotime used, a run of Palantir's code: made with the runs), the mixing ratio
# (the in vivo experiment), the cytokine experiment's media, tier 2.
# A dataset whose snapshot, rebuilt from the same reading, differs from its input as built is not built (perturb.py's
# exit 3, logged). The stop file (results/benchmark/staged/STOP) is looked for before each dataset and, inside
# perturb.py, before each spec. A dataset being built by another copy of this driver is skipped (a lock per dataset).
# One line per step in results/benchmark/confirm/perturbed/build.log; perturb.py's own lines in <id>_<L>.log.
# Never edit this file while it runs: replace it by an atomic rename.
set -uo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
cd "$ROOT"
L="${1:-}"; shift || true
case "$L" in 12000) ;; *) echo "usage: bash benchmark/staged/build_perturbed.sh 12000 <id>:<cap> ..." >&2; exit 2 ;; esac
IN=results/benchmark/confirm/inputs
OUT=results/benchmark/confirm/perturbed
STOP=results/benchmark/staged/STOP
LOG="$OUT/build.log"
mkdir -p "$OUT"
log() { echo "$(date '+%F %T')  $*" >> "$LOG"; }
specs_for() {   # the specs of one snapshot (benchmark/confirm/perturb.py's specs(); it stops on a fate named with ':' or '@')
  env/matrix/bin/python -I -W ignore benchmark/confirm/perturb.py --specs "$1"
}
for arg in "$@"; do
  id="${arg%%:*}"; cap="${arg#*:}"
  base="$IN/${id}_$L"; dest="$OUT/${id}_$L"
  [ -e "$STOP" ] && { log "the stop file: $id and the rest not started"; exit 0; }
  [ -f "$base/manifest.json" ] || { log "$id: no snapshot at $base"; continue; }
  exec 9>"$OUT/.${id}_$L.lock"
  flock -n 9 || { log "$id: being built by another copy of this driver, skipped"; continue; }
  list=$(specs_for "$base" 2>> "$dest.log") || { log "$id: no spec list (benchmark/confirm/perturb.py --specs; $dest.log)"; flock -u 9; continue; }
  mapfile -t specs <<< "$list"
  log "$id at $L: ${#specs[@]} perturbed snapshots (cap $cap GiB)"
  bash benchmark/stageb/slot.sh --cap "$cap" -- env/matrix/bin/python -I -W ignore benchmark/confirm/perturb.py \
    "$base" "$dest" "${specs[@]}" >> "$dest.log" 2>&1
  rc=$?
  built=$(find "$dest" -mindepth 2 -maxdepth 2 -name manifest.json 2>/dev/null | wc -l)
  if [ "$rc" -eq 3 ]; then log "$id: the snapshot rebuilt differs from its input as built; nothing built ($dest.log)"
  elif [ "$rc" -ne 0 ]; then log "$id: failed (exit $rc; $built built; $dest.log)"
  else log "$id at $L: $built of ${#specs[@]} built"
  fi
  flock -u 9
done
log "done: $*"
