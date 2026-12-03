#!/usr/bin/env bash
# Item 3 beside the frozen verdicts, option B on the rented box (notes/benchmark/BESIDE_2026-12-01.md; DEVIATIONS A15):
# one run of an entrant at a dataset's true size, through the matrix's own driver (benchmark/staged/run_real.sh, with
# rule 1's remedies by name) and capped wrapper.
# - The run's memory cap is its own (BENCH_CAP_GIB): above 32 GiB, the wrapper accepts it on the rented box alone.
# - Its time limit is 8 times the job's: the box's job sets BENCH_TIME_LIMIT = round(1800 x r), so these runs get
#   4 h x r. Section 2.7's 30 minutes binds the protocol's runs; a run here is meant to finish at true size.
# - The dataset's true-size snapshot (benchmark/confirm/inputs.py <name> <cells>, every cell kept) is built first where
#   it is not yet built, under a lock, outside the wrapper: the box's job runs each of these runs alone, in its run
#   list's order. A folder left by a build that did not finish is removed before the next build.
#   bash benchmark/beside/box_run.sh [--dry-run] [--local-l20] <id> <name> <cells> <tool> <cap GiB>
# --dry-run prints the build and the run it would make, and makes neither. --local-l20 keeps the same
# true-size inputs and per-row cap, but uses an explicit shared-host reservation instead of the rental
# lifecycle. BENCH_LOCAL_L20_MAX_GIB (default 250) must be at least the row's cap, and BENCH_CPU_BASE
# (default 16) selects the first booked core.
set -uo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
cd "$ROOT"
DRY=0
LOCAL_L20=0
[ "${1:-}" = --dry-run ] && { DRY=1; shift; }
[ "${1:-}" = --local-l20 ] && { LOCAL_L20=1; shift; }
[ $# -eq 5 ] || { echo "usage: bash benchmark/beside/box_run.sh [--dry-run] [--local-l20] <id> <name> <cells> <tool> <cap GiB>" >&2; exit 2; }
id="$1"; name="$2"; cells="$3"; tool="$4"; cap="$5"
[[ "$cells" =~ ^[1-9][0-9]*$ ]] && [[ "$cap" =~ ^[1-9][0-9]*$ ]] || { echo "box_run: cells and cap must be whole numbers" >&2; exit 2; }
T="${BENCH_TRUESIZE_ROOT:-results/benchmark/beside/truesize}"
if [ "$LOCAL_L20" = 1 ]; then
  L20_ROOT="${BENCH_LOCAL_L20_ROOT:-$ROOT/results/benchmark/l20-local/return/capsule}"
  T="$L20_ROOT/results/benchmark/beside/truesize"
fi
IN="$T/inputs/${id}_$cells"
RUNS="$T/runs/$id"
lim=$(( ${BENCH_TIME_LIMIT:-1800} * 8 ))
build=(env/matrix/bin/python -I -W ignore benchmark/confirm/inputs.py "$name" "$cells" "$IN")
run_env=(BENCH_CAP_GIB="$cap" BENCH_TIME_LIMIT="$lim")
if [ "$LOCAL_L20" = 1 ]; then
  l20_max="${BENCH_LOCAL_L20_MAX_GIB:-250}"
  [[ "$l20_max" =~ ^[1-9][0-9]*$ ]] || { echo "box_run: BENCH_LOCAL_L20_MAX_GIB must be a whole number" >&2; exit 2; }
  [ "$cap" -le "$l20_max" ] || { echo "box_run: cap $cap GiB exceeds local L20 reservation $l20_max GiB" >&2; exit 2; }
  run_env+=(BENCH_LOCAL_L20=1 BENCH_LOCAL_L20_MAX_GIB="$l20_max"
            BENCH_WINDOW=1 BENCH_ALONE=1 BENCH_CPU_BASE="${BENCH_CPU_BASE:-16}")
fi
run=(env "${run_env[@]}" bash benchmark/staged/run_real.sh "$id" "$IN" "$RUNS" "$tool")
if [ "$DRY" = 1 ]; then
  [ -f "$IN/manifest.json" ] && echo "build: none ($IN built)" || echo "build: ${build[*]} > $IN.log"
  echo "run: ${run[*]}"
  exit 0
fi
mkdir -p "$T/inputs" "$RUNS"
exec 9> "$T/inputs/.${id}_$cells.lock"
flock 9
if [ ! -f "$IN/manifest.json" ]; then
  rm -rf "$IN"                                  # a build that did not finish leaves no manifest: built again whole
  "${build[@]}" > "$IN.log" 2>&1; rc=$?
  if [ "$rc" -ne 0 ] || [ ! -f "$IN/manifest.json" ]; then
    echo "box_run: the snapshot $IN was not built (exit $rc; $IN.log)" >&2
    exit 3
  fi
fi
flock -u 9
exec "${run[@]}"
