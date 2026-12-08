#!/usr/bin/env bash
# Round 8, beside the panels (post hoc): one slot of CoSpar's state-only fits (results/benchmark/beside/round8/
# cospar_state/PLAN.md). The slot takes the next cohort of the queue that no slot has claimed (mkdir is the claim),
# fits it with benchmark/beside/round8/run_cospar_state.py under the 8-hour limit, writes the run's record
# (run_status.json, time.txt, run.log) and takes the next, until the queue is empty.
#   bash benchmark/beside/round8/cospar_state_slot.sh <slot name> <cores> <threads> [--when-e26-ends]
# Started as its own systemd user unit (MemoryMax set on the unit, pinned with taskset). --when-e26-ends: the slot
# waits, checking every minute, until no concurrent_job process is left, the 1-minute load is under 20 and at least
# 20 GiB are available (10 GiB kept free beside a 10 GiB fit), and checks the same before each cohort it claims.
set -uo pipefail
ROOT=.
OUT=$ROOT/results/benchmark/beside/round8/cospar_state
QUEUE="C4 C8 C2 C3 C5"
LIMIT=28800                                # the post hoc 8-hour limit (round 7's timeouts)
slot="$1"; cores="$2"; threads="$3"; when="${4:-}"
cd "$OUT"
log() { echo "$(date '+%F %T')  [$slot] $*" >> "$OUT/driver.log"; }
free_ok() {
  local avail load
  avail=$(awk '/^MemAvailable:/ {print int($2 / 1048576)}' /proc/meminfo)
  load=$(awk '{print int($1)}' /proc/loadavg)
  ! pgrep -f concurrent_job > /dev/null && [ "$load" -lt 20 ] && [ "$avail" -ge 20 ]
}
if [ "$when" = --when-e26-ends ]; then
  log "waiting for e26 to end (load < 20, >= 20 GiB available)"
  until free_ok; do sleep 60; done
  log "e26 ended; starting on cores $cores"
fi
for cid in $QUEUE; do
  mkdir -p "$OUT/runs/$cid"
  mkdir "$OUT/runs/$cid/.claim" 2> /dev/null || continue      # another slot has it
  echo "$slot cores $cores threads $threads $(date '+%F %T')" > "$OUT/runs/$cid/.claim/by"
  if [ "$when" = --when-e26-ends ] && ! free_ok; then
    rmdir "$OUT/runs/$cid/.claim" 2> /dev/null || rm -rf "$OUT/runs/$cid/.claim"
    log "$cid released: the machine no longer meets the condition"; exit 0
  fi
  d="$OUT/runs/$cid/cospar_state"
  mkdir -p "$d"
  started=$(date '+%F %T')
  log "$cid started on cores $cores ($threads threads)"
  env MPLBACKEND=Agg OMP_NUM_THREADS="$threads" OPENBLAS_NUM_THREADS="$threads" MKL_NUM_THREADS="$threads" \
      NUMBA_NUM_THREADS="$threads" NUMEXPR_NUM_THREADS="$threads" VECLIB_MAXIMUM_THREADS="$threads" \
      BENCH_DATASET="$cid" BENCH_INPUTS_DIR="$ROOT/results/benchmark/confirm/inputs/${cid}_12000" \
      BENCH_OUT="$OUT/runs/$cid" \
      /usr/bin/time -v -o "$d/time.txt" taskset -c "$cores" timeout -k 30 "$LIMIT" \
      "$ROOT/env/bench-cospar/bin/python" -I "$ROOT/benchmark/beside/round8/run_cospar_state.py" --cohort "$cid" \
      > "$d/run.log" 2>&1
  rc=$?
  finished=$(date '+%F %T')
  el=$(grep -m1 "Elapsed (wall clock)" "$d/time.txt" | awk '{print $NF}')
  rss=$(grep -m1 "Maximum resident set size" "$d/time.txt" | awk '{print $NF}')
  el_s=$(echo "${el:-0}" | awk -F: '{s = 0; for (i = 1; i <= NF; i++) s = s * 60 + $i; printf "%d", s}')
  if [ "$rc" -eq 0 ]; then v=finished
  elif [ "$rc" -eq 124 ]; then v="exceeded $LIMIT s (the time limit)"
  elif [ "$rc" -eq 137 ] && [ "$el_s" -ge "$LIMIT" ]; then v="exceeded $LIMIT s (the time limit)"
  elif [ "$rc" -eq 137 ]; then v="killed by signal 9 before the time limit (the unit's memory limit)"
  else v="failed (exit $rc)"; fi
  if [ "$rc" -ne 0 ] && [ -d "$d/data" ]; then du -sb "$d/data" > "$d/cache_size.txt"; rm -rf "$d/data"; fi
  cat > "$d/run_status.json" <<EOF
{"tool": "cospar_state", "dataset": "$cid", "exit_code": $rc, "verdict": "$v", "elapsed": "$el", "max_rss_kb": ${rss:-null},
 "started": "$started", "finished": "$finished", "slot": "$slot", "cpus": "$cores", "threads": $threads,
 "limits": "post hoc 8-hour limit (timeout $LIMIT), the slot's systemd unit MemoryMax (see PLAN.md), no swap"}
EOF
  log "$cid: $v ($el, max RSS ${rss:-?} kB)"
  if [ "$when" = --when-e26-ends ]; then
    until free_ok; do sleep 60; done
  fi
done
log "queue empty"
