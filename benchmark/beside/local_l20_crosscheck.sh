#!/usr/bin/env bash
# Local-mode CellTag cross-check for the shared L20 booking. No rental lifecycle is used.
#   bash benchmark/beside/local_l20_crosscheck.sh [--dry-run] [--cpu-base 16] [--max-gib 250]
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
CPU_BASE=16
MAX_GIB=250
DRY=0
TOOLS="cellrank palantir scrl moscot slingshot stemnet wot fatecompass lineageot statot pba"
OUT="$ROOT/results/benchmark/l20-local/crosscheck"
while [ $# -gt 0 ]; do
  case "$1" in
    --dry-run) DRY=1; shift ;;
    --cpu-base) CPU_BASE="$2"; shift 2 ;;
    --max-gib) MAX_GIB="$2"; shift 2 ;;
    *) echo "unknown option $1" >&2; exit 2 ;;
  esac
done
[[ "$CPU_BASE" =~ ^(0|[1-9][0-9]*)$ ]] || { echo "cpu base must be a whole number" >&2; exit 2; }
[[ "$MAX_GIB" =~ ^[1-9][0-9]*$ ]] || { echo "max memory must be a positive whole number of GiB" >&2; exit 2; }
if [ "$DRY" = 1 ]; then
  echo "local L20 cross-check: CPU base $CPU_BASE, memory reservation $MAX_GIB GiB"
  echo "would snapshot laptop references from results/benchmark/stageb/dryrun/celltag"
  for tool in $TOOLS; do
    echo "would run BENCH_TIME_LIMIT=7200 BENCH_WINDOW=1 BENCH_ALONE=1 BENCH_LOCAL_L20=1 BENCH_LOCAL_L20_MAX_GIB=$MAX_GIB BENCH_CPU_BASE=$CPU_BASE BENCH_DRYRUN_OUT=$OUT/runs benchmark/stageb/dryrun.sh celltag $tool"
  done
  echo "would compare $OUT/runs with $OUT/ref using benchmark/box/crosscheck_compare.py"
  exit 0
fi

mem_gib=$(( $(awk '/^MemTotal:/ {print $2}' /proc/meminfo) / 1048576 ))
[ "$mem_gib" -ge "$MAX_GIB" ] || {
  echo "local L20 cross-check refused: MemTotal ${mem_gib} GiB is below the ${MAX_GIB} GiB booking" >&2
  exit 2
}
python3 -I - "$CPU_BASE" <<'PY'
import os
import sys

first = int(sys.argv[1])
if not set(range(first, first + 8)).issubset(os.sched_getaffinity(0)):
    sys.exit(f"local L20 cross-check refused: cores {first}–{first + 7} are outside this process's allocation")
PY
taskset -pc "$CPU_BASE-$((CPU_BASE + 7))" "$$" >/dev/null

REF="$OUT/ref"
RUN="$OUT/runs"
mkdir -p "$REF" "$RUN"
for tool in $TOOLS; do
  source_dir="$ROOT/results/benchmark/stageb/dryrun/celltag/$tool"
  [ -d "$source_dir" ] || { echo "missing laptop cross-check reference for $tool" >&2; exit 2; }
  if [ ! -e "$REF/$tool" ]; then
    cp -a "$source_dir" "$REF/$tool"
  fi
done
if [ -n "$(find "$RUN" -mindepth 1 -maxdepth 1 -print -quit 2>/dev/null)" ]; then
  echo "local L20 output is not empty: $RUN" >&2
  echo "Move or archive it before a new cross-check; repeated runs must keep distinct receipts." >&2
  exit 2
fi

for tool in $TOOLS; do
  BENCH_TIME_LIMIT=7200 BENCH_WINDOW=1 BENCH_ALONE=1 BENCH_LOCAL_L20=1 \
    BENCH_LOCAL_L20_MAX_GIB="$MAX_GIB" BENCH_CPU_BASE="$CPU_BASE" \
    BENCH_DRYRUN_OUT="$RUN" \
    bash "$ROOT/benchmark/stageb/dryrun.sh" celltag "$tool"
done

"$ROOT/env/matrix/bin/python" -I -B "$ROOT/benchmark/box/crosscheck_compare.py" compare \
  --ref "$REF" --box "$RUN" --out "$OUT/crosscheck.json" --tools "${TOOLS// /,}"
"$ROOT/env/matrix/bin/python" - "$OUT/crosscheck.json" <<'PY'
import json
import sys

record = json.load(open(sys.argv[1]))
if not record["r_ok"]:
    raise SystemExit(f"cross-check r gate failed: {record['r']} (missing {record['r_missing']})")
if not record["pba_memory_ok"]:
    raise SystemExit(f"cross-check PBA memory gate failed: ratio {record['pba_memory_ratio']}")
PY
