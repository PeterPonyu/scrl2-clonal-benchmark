#!/usr/bin/env bash
# Run Option B on the booked shared L20 without the Vast.ai create/destroy lifecycle.
#   bash benchmark/beside/local_l20_runlist.sh [--dry-run] [--cpu-base 16] [--max-gib 250]
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
DRY=0
CPU_BASE=16
MAX_GIB=250
while [ $# -gt 0 ]; do
  case "$1" in
    --dry-run) DRY=1; shift ;;
    --cpu-base) CPU_BASE="$2"; shift 2 ;;
    --max-gib) MAX_GIB="$2"; shift 2 ;;
    *) echo "unknown option $1" >&2; exit 2 ;;
  esac
done
[[ "$CPU_BASE" =~ ^(0|[1-9][0-9]*)$ && "$MAX_GIB" =~ ^[1-9][0-9]*$ ]] || {
  echo "local L20 run needs a nonnegative CPU base and a positive GiB reservation" >&2
  exit 2
}
RL="$ROOT/results/benchmark/box/beside-optionB/RUNLIST.tsv"
L20_ROOT="$ROOT/results/benchmark/l20-local/return/capsule"
crosscheck="$ROOT/results/benchmark/l20-local/crosscheck/crosscheck.json"
flags=(--local-l20)
if [ "$DRY" = 1 ]; then
  flags=(--dry-run --local-l20)
  echo "Preview uses r=1. A real run reads the CellTag speed ratio from $crosscheck."
  base_limit=1800
else
  [ -s "$crosscheck" ] || { echo "local L20 run needs the completed CellTag cross-check at $crosscheck" >&2; exit 2; }
  base_limit=$(python3 -I - "$crosscheck" "$CPU_BASE" <<'PY'
import json
import os
import sys

with open(sys.argv[1]) as source:
    check = json.load(source)
if not all(check.get(key) is True for key in ("ok", "r_ok", "pba_memory_ok")):
    sys.exit("local L20 run refused: CellTag shares, timing or PBA memory failed the cross-check")
r = check.get("r")
if type(r) not in (int, float) or not 0 < r <= 4:
    sys.exit("local L20 run refused: missing or invalid CellTag speed ratio")
first = int(sys.argv[2])
if not set(range(first, first + 8)).issubset(os.sched_getaffinity(0)):
    sys.exit(f"local L20 run refused: cores {first}–{first + 7} are outside this process's allocation")
print(round(1800 * r))
PY
  )
  mem_gib=$(( $(awk '/^MemTotal:/ {print $2}' /proc/meminfo) / 1048576 ))
  [ "$mem_gib" -ge "$MAX_GIB" ] || {
    echo "local L20 run refused: MemTotal ${mem_gib} GiB is below the ${MAX_GIB} GiB reservation" >&2
    exit 2
  }
  taskset -pc "$CPU_BASE-$((CPU_BASE + 7))" "$$" >/dev/null
fi
pending=0
while IFS=$'\t' read -r run_id dataset tool heavy alone needs lock record command; do
  case "$run_id" in ''|\#*|run_id) continue ;; esac
  read -r -a words <<< "$command"
  [ "${words[0]:-}" = bash ] && [ "${words[1]:-}" = benchmark/beside/box_run.sh ] || {
    echo "unsupported command in $RL: $command" >&2
    exit 2
  }
  echo "== $run_id =="
  row_cap=${words[-1]}
  if (( row_cap > MAX_GIB )); then
    echo "PENDING: $run_id needs $row_cap GiB, booking provides $MAX_GIB GiB"
    pending=$((pending + 1))
    continue
  fi
  BENCH_TIME_LIMIT="$base_limit" BENCH_CPU_BASE="$CPU_BASE" BENCH_LOCAL_L20_MAX_GIB="$MAX_GIB" BENCH_LOCAL_L20_ROOT="$L20_ROOT" \
    bash "$ROOT/${words[1]}" "${flags[@]}" "${words[@]:2}"
done < "$RL"

if [ "$DRY" = 1 ]; then
  exit 0
fi
echo "local Option B queue processed, $pending row(s) outside the booking. Check receipts in $L20_ROOT/results/benchmark/beside/truesize/runs."
