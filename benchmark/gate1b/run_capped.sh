#!/usr/bin/env bash
# Gate 1b: one capped run of one "try" tool (notes/benchmark/GATE1B.md, rule iv).
#   bash benchmark/gate1b/run_capped.sh <tool> <gpu 0|1> -- <command ...>
# - one run at a time on the machine: every gate-1b run takes the same lock;
# - 30 minutes wall-clock (timeout) and 32 GB of memory with no swap (a cgroup scope: only this run can be killed);
# - elapsed time and the largest process's peak resident memory from GNU time.
# Writes results/benchmark/gate1b/<tool>/run.log, time.txt and run_status.json.
set -uo pipefail
tool="$1"; gpu="$2"; shift 2; [ "${1:-}" = "--" ] && shift
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
OUT="$ROOT/results/benchmark/gate1b/$tool"; mkdir -p "$OUT"
exec 9>"$ROOT/results/benchmark/gate1b/.run.lock"
flock 9
gpu_before=""
[ "$gpu" = "1" ] && gpu_before=$(nvidia-smi --query-gpu=memory.used,memory.total,utilization.gpu --format=csv,noheader)
started=$(date '+%F %T')
/usr/bin/time -v -o "$OUT/time.txt" \
  systemd-run --user --scope -q -p MemoryMax=32G -p MemorySwapMax=0 \
  timeout 1800 "$@" > "$OUT/run.log" 2>&1
rc=$?
finished=$(date '+%F %T')
el=$(grep -m1 "Elapsed (wall clock)" "$OUT/time.txt" | awk '{print $NF}')
rss=$(grep -m1 "Maximum resident set size" "$OUT/time.txt" | awk '{print $NF}')
case "$rc" in
  0) verdict="finished" ;;
  124) verdict="exceeded 30 minutes" ;;
  137) verdict="killed (memory limit or signal)" ;;
  *) verdict="failed (exit $rc)" ;;
esac
cat > "$OUT/run_status.json" <<EOF
{"tool": "$tool", "exit_code": $rc, "verdict": "$verdict", "elapsed": "$el", "max_rss_kb": ${rss:-null},
 "started": "$started", "finished": "$finished", "gpu_before": "$gpu_before",
 "limits": "30 min wall-clock (timeout 1800), 32 GB cgroup MemoryMax, no swap; one run at a time"}
EOF
cat "$OUT/run_status.json"
exit $rc
