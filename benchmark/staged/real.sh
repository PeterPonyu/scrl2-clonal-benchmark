#!/usr/bin/env bash
# Stage D, the perturbed runs on real data, outside the window (notes/benchmark/PROTOCOL.md, sections 6, 8.1 and 8.3;
# plan, section 36).
#   bash benchmark/staged/real.sh tier1    tier 1 and C7 on their perturbed snapshots at L (benchmark/staged/
#                                          build_perturbed.sh) and the method's own seeds on the snapshot; the kinds,
#                                          entrants and rules 1 and 2 are benchmark/staged/real_plan.py's, with
#                                          notes/benchmark/DEVIATIONS.md's deviation 4 (the perturbed runs made before
#                                          the defaults at L of the window's timed part; until every default has its
#                                          verdict no output of a perturbed run is read)
# First, Palantir's pseudotime on each snapshot (the pseudotime used, section 6.2; benchmark/stagec/pseudotime_palantir.py,
# an input built in an 8-core slot under 4 GiB). Then passes: real_plan.py lists the runs to make, given the runs made;
# three at a time, each through benchmark/staged/run_real.sh (its scheduling cap and its width; a run stopped at a cap
# below 12 GiB is repeated under the next; one that needs 32 GiB is refused outside a window and left for the window's
# further part, notes/benchmark/DEVIATIONS.md, deviation 1). The method's own seeds are listed once run_real.sh runs
# seeded names (<tool>_seed<k>). A pass that changes nothing while runs remain (not started for want of memory) is
# followed by a wait of 5 minutes; after 6 hours of such waits the stage stops and says so. When nothing is left to
# make but runs wait for an input not yet built or for the defaults at L (rule 2 and rule 1 in full, deviation 4), the
# stage looks again every 10 minutes, for up to 48 hours.
# The stop file (results/benchmark/staged/STOP, written by benchmark/staged/evening.sh before a window) is looked for
# before each run: once it is there nothing more starts, and what is going finishes. Started again with the same
# command (the evening's resume list does so), the stage skips what is made. A stage runs in one process at a time.
# Runs: results/benchmark/staged/real/<id>/<tag>/<tool>/ (the seeded runs in <id>/snapshot/); runs that rule 2 leaves
# out after they were made: results/benchmark/staged/real_superseded/ (unread). One line per run in
# results/benchmark/staged/real.log; the runs left for the window in results/benchmark/staged/real_further.txt.
#   bash benchmark/staged/real.sh tier2    tier 2 (benchmark/staged/real_plan.py's tier2; notes/benchmark/DEVIATIONS.md,
#                                          deviation 5): the runs on all cells of its snapshots first, then claim 1's
#                                          draws and the depletion of the end cluster; no pseudotime source, no seeds
#   bash benchmark/staged/real.sh media    the cytokine experiment's five media (real_plan.py's media; section 9.3):
#                                          claim 3's seven entrants on each medium's snapshot at L, into
#                                          results/benchmark/staged/real/C2/medium_<medium>/<tool>/
#   bash benchmark/staged/real.sh grid     the settings grid (real_plan.py's grid; notes/benchmark/SETTINGS_GRID.md):
#                                          every setting beyond the defaults on its five datasets at L, into
#                                          results/benchmark/staged/grid/<dataset>/<tool>_<id>/
# Never edit this file while it runs: replace it by an atomic rename.
set -uo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
cd "$ROOT"
if [ -z "${STAGED_INHIBITED:-}" ]; then
  exec env STAGED_INHIBITED=1 systemd-inhibit --what=idle --who=scrl2-benchmark \
    --why="the benchmark's stage D, real data (${1:-})" --mode=block bash "$0" "$@"
fi
unset BENCH_WINDOW
OUT=results/benchmark/staged
PY=env/matrix/bin/python
LOG="$OUT/real.log"
log() { echo "$(date '+%F %T')  $*" >> "$LOG"; }
stopped() { [ -e "$OUT/STOP" ]; }
stop_here() { log "$1: stopped at the stop file; started again with the same command, it skips what is made"; exit 0; }
case "${1:-}" in
  one)                          # internal: one run (bash real.sh one <id> <inputs folder> <runs folder> <tool>)
    shift
    stopped && exit 0
    rec=$(bash benchmark/staged/run_real.sh "$@" 2>> "$OUT/real.err")
    v=$(echo "$rec" | grep -o '"verdict": "[^"]*"' | tail -1 | cut -d'"' -f4)
    log "$1 $(basename "$3") $4: ${v:-no verdict (driver error)}; $(echo "$rec" | grep -o '"elapsed": "[^"]*"' | tail -1 | cut -d'"' -f4); cap $(echo "$rec" | grep -o '"scheduling_cap_gib": [0-9]*' | tail -1 | grep -o '[0-9]*$')"
    exit 0 ;;
  tier1|tier2|grid|media)
    stage="$1"
    exec 9>"$OUT/.real_$stage.lock"
    flock -n 9 || { log "$stage: already running in another process; not started twice"; exit 0; }
    log "$stage: start"
    ids=""; [ "$stage" = tier1 ] && ids="C2 C3 C5 C1 C8 C4 C7"   # tier 2 has no pseudotime source (section 6)
    for id in $ids; do         # the pseudotime used (deviation 4: on every snapshot)
      stopped && stop_here "$stage"
      snap="results/benchmark/confirm/inputs/${id}_12000"; dest="results/benchmark/confirm/perturbed/${id}_12000/pseudotime_palantir@pca"
      [ -f "$dest/manifest.json" ] && continue
      mkdir -p "$(dirname "$dest")"
      bash benchmark/stageb/slot.sh --cap 4 -- env/bench-main/bin/python -I -W ignore benchmark/stagec/pseudotime_palantir.py \
        "$snap" "$dest" >> "$OUT/real_inputs.log" 2>&1 < /dev/null \
        && log "$id: Palantir's pseudotime on the snapshot built" || log "$id: Palantir's pseudotime failed (exit $?)"
    done
    idle=0; last=""; waited=0
    while :; do
      stopped && stop_here "$stage"
      seeds=""; [ "$stage" = tier1 ] && grep -q 'BENCH_SEED' benchmark/staged/run_real.sh && seeds="--seeds"
      err="$OUT/real_plan_$stage.err"
      list=$("$PY" -I benchmark/staged/real_plan.py "$stage" $seeds 2> "$err"); cat "$err" >> "$OUT/real_plan.log"
      if [ -z "$list" ]; then
        grep -q '^waiting:' "$err" || break
        [ "$waited" -ge 288 ] && { log "$stage: nothing to make for 48 hours while runs wait ($(grep -c '^waiting:' "$err") lines); stopped"; exit 1; }
        [ $((waited % 6)) -eq 0 ] && log "$stage: nothing to make now; $(grep -c '^waiting:' "$err") kinds wait (an input not yet built, or the defaults the perturbed runs follow); looked at again every 10 minutes"
        waited=$((waited + 1))
        for _ in $(seq 20); do stopped && stop_here "$stage"; sleep 30; done
        continue
      fi
      waited=0
      if [ "$list" = "$last" ]; then
        idle=$((idle + 1))
        [ "$idle" -ge 72 ] && { log "$stage: $(echo "$list" | wc -l) runs not started after 6 hours of waiting; stopped"; exit 1; }
        log "$stage: $(echo "$list" | wc -l) runs not started (memory short); the next pass in 5 minutes"
        for _ in 1 2 3 4 5 6 7 8 9 10; do stopped && stop_here "$stage"; sleep 30; done
      else
        idle=0
      fi
      last="$list"
      log "$stage: a pass of $(echo "$list" | wc -l) runs ($(head -1 "$err" | cut -c8-))"
      echo "$list" | xargs -P 3 -L 1 bash "$0" one
    done
    further="$OUT/real_further.txt"; [ "$stage" != tier1 ] && further="$OUT/real_further_$stage.txt"
    "$PY" -I benchmark/staged/real_plan.py "$stage" --further > "$further" 2>> "$OUT/real_plan.log"
    log "$stage: done ($(wc -l < "$further") runs left for the window's further part, $further)" ;;
  *) echo "usage: bash benchmark/staged/real.sh tier1|tier2|grid|media" >&2; exit 2 ;;
esac
