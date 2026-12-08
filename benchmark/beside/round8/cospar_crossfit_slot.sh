#!/usr/bin/env bash
# Round 8 (post hoc; results/benchmark/beside/round8/cospar_crossfit/PLAN.md and its amendment): one slot of CoSpar's
# cross-fitted reference trained on clones. The slot waits for its start condition, then takes the next (cohort, fold)
# of the queue that no slot has claimed (mkdir is the claim), fits it with benchmark/beside/round8/
# run_cospar_crossfit.py under the 8-hour limit, writes the run's record and takes the next.
#   bash benchmark/beside/round8/cospar_crossfit_slot.sh <slot name> <cores> <threads> <condition> [unit ...]
# condition: e26      no concurrent_job process left, 1-minute load under 20, at least 20 GiB available (checked
#                     before every fit as well); an agent's shell whose command line only names concurrent_job (a
#                     wait loop of another session) is not an e26 process
#            after    every unit named after it is inactive (the state-only slot whose cores and memory it takes)
set -uo pipefail
ROOT=.
OUT=$ROOT/results/benchmark/beside/round8/cospar_crossfit
LIMIT=28800
slot="$1"; cores="$2"; threads="$3"; cond="$4"; shift 4; units=("$@")
mkdir -p "$OUT/runs"
cd "$OUT"
log() { echo "$(date '+%F %T')  [$slot] $*" >> "$OUT/driver.log"; }
e26_running() {
  local p
  for p in $(pgrep -f concurrent_job); do
    case "$(tr '\0' ' ' < "/proc/$p/cmdline" 2> /dev/null)" in
      "/bin/bash -c source "*"/.claude/shell-snapshots/"*) ;;   # an agent's shell that only names it
      "") ;;                                                     # gone since pgrep listed it
      *) return 0 ;;
    esac
  done
  return 1
}
ready() {
  if [ "$cond" = e26 ]; then
    local avail load
    avail=$(awk '/^MemAvailable:/ {print int($2 / 1048576)}' /proc/meminfo)
    load=$(awk '{print int($1)}' /proc/loadavg)
    ! e26_running && [ "$load" -lt 20 ] && [ "$avail" -ge 20 ]
  else
    local u
    for u in "${units[@]}"; do systemctl --user is-active --quiet "$u" && return 1; done
    return 0
  fi
}
log "waiting ($cond ${units[*]:-})"
until ready; do sleep 60; done
log "starting on cores $cores ($threads threads)"
for cid in C4 C8 C2 C3 C5; do
  for f in 0 1 2 3 4; do
    key="${cid}_f$f"
    mkdir -p "$OUT/runs/$cid"
    mkdir "$OUT/runs/$cid/.claim_f$f" 2> /dev/null || continue
    echo "$slot cores $cores $(date '+%F %T')" > "$OUT/runs/$cid/.claim_f$f/by"
    if [ "$cond" = e26 ] && ! ready; then
      rm -rf "$OUT/runs/$cid/.claim_f$f"; log "$key released: the machine no longer meets the condition"; exit 0
    fi
    d="$OUT/runs/$cid/cospar_crossfit_f$f"
    mkdir -p "$d"
    started=$(date '+%F %T')
    log "$key started"
    env MPLBACKEND=Agg OMP_NUM_THREADS="$threads" OPENBLAS_NUM_THREADS="$threads" MKL_NUM_THREADS="$threads" \
        NUMBA_NUM_THREADS="$threads" NUMEXPR_NUM_THREADS="$threads" VECLIB_MAXIMUM_THREADS="$threads" \
        BENCH_DATASET="$cid" BENCH_INPUTS_DIR="$ROOT/results/benchmark/confirm/inputs/${cid}_12000" \
        BENCH_OUT="$OUT/runs/$cid" \
        /usr/bin/time -v -o "$d/time.txt" taskset -c "$cores" timeout -k 30 "$LIMIT" \
        "$ROOT/env/bench-cospar/bin/python" -I "$ROOT/benchmark/beside/round8/run_cospar_crossfit.py" \
        --cohort "$cid" --fold "$f" > "$d/run.log" 2>&1
    rc=$?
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
{"tool": "cospar_crossfit_f$f", "dataset": "$cid", "fold": $f, "exit_code": $rc, "verdict": "$v", "elapsed": "$el",
 "max_rss_kb": ${rss:-null}, "started": "$started", "finished": "$(date '+%F %T')", "slot": "$slot", "cpus": "$cores",
 "threads": $threads, "limits": "post hoc 8-hour limit (timeout $LIMIT), the slot's systemd unit MemoryMax, no swap",
 "reserved_clones_read": false}
EOF
    log "$key: $v ($el, max RSS ${rss:-?} kB)"
    if [ "$cond" = e26 ]; then until ready; do sleep 60; done; fi
  done
done
log "queue empty"
