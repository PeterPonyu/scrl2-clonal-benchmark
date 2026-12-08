#!/usr/bin/env bash
# Round 8, beside claim 3 (post hoc; results/benchmark/beside/round8/stemnet_balanced/PLAN.md): STEMNET with balanced
# classes on claim 3's calibrated triplets (Wright-Fisher s = 0.39 and LineageSim beta = 0.40, seeds 1001-1045, 270
# members), then the unweighted copy on seeds 1001-1010 (60 members) as the reproduction check. One R process per core.
#   bash benchmark/beside/round8/stemnet_balanced.sh <cores> <parallel>
# Started as its own systemd user unit. A run already finished is skipped. One line per run in driver.log.
set -uo pipefail
ROOT=.
OUT=$ROOT/results/benchmark/beside/round8/stemnet_balanced
SIMS=$ROOT/results/benchmark/staged/sims
cores="$1"; par="$2"
mkdir -p "$OUT/runs"
jobs="$OUT/jobs.txt"
: > "$jobs"
for w in balanced none; do
  for s in $(seq 1001 1045); do
    [ "$w" = none ] && [ "$s" -gt 1010 ] && continue
    for m in base changed thinned; do
      echo "$w $SIMS/wf/wf_M100_K3_r${s}_${m}_s039" >> "$jobs"
      echo "$w $SIMS/lineagesim/ls_r${s}_${m}_b040" >> "$jobs"
    done
  done
done
one() {
  local w="$1" inp="$2" d rc started el
  d="$OUT/runs/$(basename "$inp")/stemnet_$w"
  if grep -q '"verdict": "finished"' "$d/run_status.json" 2> /dev/null; then return 0; fi
  mkdir -p "$d"
  started=$(date '+%F %T')
  env BENCH_INPUTS="$inp" BENCH_OUT_DIR="$d" BENCH_WEIGHTS="$w" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 \
      MKL_NUM_THREADS=1 PATH="$ROOT/env/bench-r-conda/stemnet/bin:/usr/bin:/bin" \
      /usr/bin/time -v -o "$d/time.txt" timeout -k 30 1800 "$ROOT/env/bench-r-conda/stemnet/bin/Rscript" --vanilla \
      "$ROOT/benchmark/beside/round8/run_stemnet_balanced.R" > "$d/run.log" 2>&1
  rc=$?
  el=$(grep -m1 "Elapsed (wall clock)" "$d/time.txt" | awk '{print $NF}')
  local v; [ "$rc" -eq 0 ] && v=finished || v="failed (exit $rc)"
  printf '{"tool": "stemnet_%s", "member": "%s", "exit_code": %d, "verdict": "%s", "elapsed": "%s", "started": "%s", "finished": "%s"}\n' \
    "$w" "$(basename "$inp")" "$rc" "$v" "$el" "$started" "$(date '+%F %T')" > "$d/run_status.json"
  echo "$(date '+%F %T')  $w $(basename "$inp"): $v ($el)" >> "$OUT/driver.log"
}
export -f one; export OUT ROOT
echo "$(date '+%F %T')  start: $(wc -l < "$jobs") runs on cores $cores, $par at a time" >> "$OUT/driver.log"
taskset -c "$cores" xargs -P "$par" -L 1 bash -c 'one "$@"' _ < "$jobs"
echo "$(date '+%F %T')  done" >> "$OUT/driver.log"
