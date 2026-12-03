#!/usr/bin/env bash
# Item 4 beside the frozen verdicts (notes/benchmark/BESIDE_2026-12-01.md): claim 1's paired draws again, as analyses
# beside the verdict, in folders of their own (results/benchmark/beside/claim1/).
#   pca2   The 2-D PCA control: full@pca2 and keep:0.9:0-9@pca2 (benchmark/confirm/perturb.py's space pca2) on the
#          seven datasets that carry claim 1 (C2 C3 C4 C8 T1 T4 T5), paired by seed with the matrix's draws on the
#          principal components.
#   more   Ten more draws, keep:0.9:10-19 (seeds the matrix never used) on the principal components and on the 2-D
#          UMAP, where few draws have a value (C4 5 of 10, T4 7, T5 8).
# build: benchmark/confirm/perturb.py <snapshot> results/benchmark/beside/claim1/perturbed/<id>_12000 <specs>, one step
#        per dataset in an 8-core slot (benchmark/stageb/slot.sh --cap 8, repeated under 12 if killed at its limit).
# run:   claim 1's four entrants on each input built (benchmark/staged/run_real.sh <id> <input>
#        results/benchmark/beside/claim1/runs/<id>/<tag> <tool>), then rule 1's remedies (cellrank_remedy_direct,
#        palantir_fallback: run_real.sh makes one only where its default stopped). Three runs at a time, each in its own
#        slot. A run stopped at its scheduling cap is made again under the next (benchmark/stageb/caps.sh); one that needs
#        32 GiB is not started outside a window, and its record says so.
#   bash benchmark/beside/claim1_more.sh build|run|specs [ids...]
# The stop file (results/benchmark/staged/STOP) is looked for before each step. One line per step in
# results/benchmark/beside/claim1/driver.log. Made again with the same command, a step skips what is made.
set -uo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
cd "$ROOT"
OUT=results/benchmark/beside/claim1
IN=results/benchmark/confirm/inputs
STOP=results/benchmark/staged/STOP
PY=env/matrix/bin/python
PCA2_IDS="C2 C3 C4 C8 T1 T4 T5"
MORE_IDS="C4 T4 T5"
TOOLS="cellrank palantir pba statot"
REMEDIES="cellrank_remedy_direct palantir_fallback"
mkdir -p "$OUT"
log() { echo "$(date '+%F %T')  $*" >> "$OUT/driver.log"; }
specs_of() {   # the specs of one dataset, one per line
  local id="$1" s
  case " $PCA2_IDS " in *" $id "*) echo "full@pca2"; for s in $(seq 0 9); do echo "keep:0.9:$s@pca2"; done ;; esac
  case " $MORE_IDS " in *" $id "*) for s in $(seq 10 19); do echo "keep:0.9:$s@pca"; echo "keep:0.9:$s@umap2"; done ;; esac
}
tag_of() { echo "$1" | sed 's/:/_/g'; }   # perturb.py's tag for these specs (no end names in them)
mode="${1:-}"; shift || true
ids="${*:-$PCA2_IDS}"
case "$mode" in
  specs)
    for id in $ids; do specs_of "$id" | sed "s/^/$id /"; done ;;
  build)
    for id in $ids; do
      [ -e "$STOP" ] && { log "build: the stop file; $id and the rest not built"; exit 0; }
      mapfile -t sp < <(specs_of "$id")
      [ ${#sp[@]} -gt 0 ] || continue
      for cap in 8 12; do
        bash benchmark/stageb/slot.sh --cap "$cap" -- "$PY" -I -W ignore benchmark/confirm/perturb.py \
          "$IN/${id}_12000" "$OUT/perturbed/${id}_12000" "${sp[@]}" >> "$OUT/build_${id}.out" 2>&1
        rc=$?
        log "build $id (cap $cap): exit $rc"
        [ "$rc" = 0 ] && break
      done
    done ;;
  run)
    jobs_file="$OUT/.run_jobs"
    : > "$jobs_file"
    for id in $ids; do
      for spec in $(specs_of "$id"); do
        tg=$(tag_of "$spec"); inp="$OUT/perturbed/${id}_12000/$tg"
        [ -f "$inp/manifest.json" ] || { log "run $id $tg: no input built"; continue; }
        for t in $TOOLS; do echo "$id $inp $OUT/runs/$id/$tg $t" >> "$jobs_file"; done
      done
    done
    one() {   # one run; run_real.sh's caps.sh makes it again under the next cap where it stopped at one (to 12 GiB)
      local id="$1" inp="$2" runs="$3" t="$4" rec v
      [ -e "$STOP" ] && return 0
      rec=$(bash benchmark/staged/run_real.sh "$id" "$inp" "$runs" "$t" 2>> "$OUT/run.err")
      v=$(echo "$rec" | grep -o '"verdict": "[^"]*"' | tail -1 | cut -d'"' -f4)
      log "run $id $(basename "$runs") $t: ${v:-no verdict}"
    }
    export -f one log; export OUT STOP
    xargs -P 3 -L 1 bash -c 'one "$@"' _ < "$jobs_file"
    # rule 1's remedies, after every default has its record (run_real.sh decides whether each is made)
    sed 's/ [a-z]*$//' "$jobs_file" | sort -u | while read -r id inp runs; do
      for t in $REMEDIES; do echo "$id $inp $runs $t"; done
    done | xargs -P 3 -L 1 bash -c 'one "$@"' _
    log "run: done" ;;
  *) echo "usage: bash benchmark/beside/claim1_more.sh build|run|specs [ids...]" >&2; exit 2 ;;
esac
