#!/usr/bin/env bash
# Stage C, the entrants on a simulated dataset (benchmark/sims/; plan, sections 3, 12 and 28), through the capped
# wrapper. Inputs: the dataset's folder in the shared layout; outputs: results/benchmark/stagec/sims_runs/<dataset>/
# <tool>/, or <BENCH_SIMS_OUT>/<dataset>/<tool>/ where BENCH_SIMS_OUT names another folder (the development triplets,
# benchmark/stagec/dev_triplets.sh).
#   bash benchmark/stagec/draws_sims.sh <dataset folder> <tool> [<tool> ...]
# Each run starts under a scheduling cap (plan, section 28; BENCH_CAP_GIB): the smallest of 4, 8 or 12 GiB that holds
# 1.2 times the peak the size model expects at the dataset's number of cells (benchmark/stageb/matrix_size.py). A run
# stopped at its cap is not a result and is made again under the next cap; one that would need the 32 GiB cap is left
# for a window, with a line saying so. Runs take the three slots of benchmark/stageb/slots.sh (two of 8 cores and one of
# 4; BENCH_SLOTS_USED=3 unless set), so another study's job on this machine keeps cores 20-23, and each run is pinned to
# its tool's width on simulated data (benchmark/stageb/widths.sh, through run_capped.sh) unless BENCH_CORES is set. A
# GPU run starts only with under 4 GB of the GPU's memory in use. Nothing here sets BENCH_WINDOW.
# Never edit this file while a run of it is going: replace it by an atomic rename.
set -uo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
cd "$ROOT"
IN="$(cd "$1" && pwd)"; shift
name="$(basename "$IN")"
OUT_ROOT="${BENCH_SIMS_OUT:-$ROOT/results/benchmark/stagec/sims_runs}"
case "$OUT_ROOT" in /*) ;; *) OUT_ROOT="$ROOT/$OUT_ROOT" ;; esac
export BENCH_DATASET=sim BENCH_INPUTS_DIR="$IN" BENCH_INPUTS="$IN" BENCH_PARTITION="$IN/partition.csv"
export BENCH_OUT="$OUT_ROOT/$name" BENCH_RUN_DIR="$OUT_ROOT/$name"
export BENCH_SLOTS_USED="${BENCH_SLOTS_USED:-3}"
unset BENCH_WINDOW
cells=$(env/matrix/bin/python -I -c "import json, sys; print(json.load(open(sys.argv[1]))['cells'])" "$IN/manifest.json")
cap_for() {                                   # the smallest scheduling cap holding 1.2 x the expected peak
  env/matrix/bin/python -I - "$1" "$cells" <<'EOF'
import sys
sys.path.insert(0, 'benchmark/stageb')
import matrix_size as M
tool, n = sys.argv[1], int(sys.argv[2])
base = {'cellrank_remedy_direct': 'cellrank', 'palantir_fallback': 'palantir', 'floors': 'cellrank'}.get(tool, tool)
try:
    gib = M.predict_full(M.model(base), n)[2]
except Exception:
    gib = 8.0
print(next((c for c in (4, 8, 12, 32) if c >= 1.2 * gib), 32))
EOF
}
for t in "$@"; do
  export BENCH_OUT_DIR="$BENCH_OUT/$t"
  case "$t" in
    cellrank|palantir|scrl) cmd=(env/bench-main/bin/python -I "benchmark/stageb/include/$t/run.py") ;;
    cellrank_remedy_direct) cmd=(env BENCH_REMEDY=direct env/bench-main/bin/python -I benchmark/stageb/include/cellrank/run.py) ;;
    palantir_fallback) cmd=(env BENCH_PALANTIR_FALLBACK=1 env/bench-main/bin/python -I benchmark/stageb/include/palantir/run.py) ;;
    statot)    cmd=(env/bench-statot/bin/python -I benchmark/stageb/include/statot/run.py) ;;
    moscot)    cmd=(env/bench-moscot/bin/python -I benchmark/stageb/include/moscot/run.py) ;;
    slingshot) cmd=(env PATH="$ROOT/env/bench-r-conda/include/bin:/usr/bin:/bin" "$ROOT/env/bench-r-conda/include/bin/Rscript"
                    --vanilla benchmark/stageb/include/slingshot/run.R) ;;
    pba)       cmd=(env/bench-pba/bin/python -I benchmark/stageb/entrants/pba/run.py) ;;
    prescient) cmd=(env/bench-prescient/bin/python -I benchmark/stageb/entrants/prescient/run.py) ;;
    wot)       cmd=(env/bench-wot/bin/python -I benchmark/stageb/entrants/wot/run.py) ;;
    fatecompass) cmd=(env/bench-fatecompass/bin/python -I benchmark/stageb/entrants/fatecompass/run.py) ;;
    stemnet)   cmd=(env PATH="$ROOT/env/bench-r-conda/stemnet/bin:/usr/bin:/bin" "$ROOT/env/bench-r-conda/stemnet/bin/Rscript"
                    --vanilla benchmark/stageb/entrants/stemnet/run.R) ;;
    floors)    cmd=(env/bench-main/bin/python -I benchmark/stageb/floors.py) ;;
    *) echo "not on simulated data here: $t" >&2; continue ;;
  esac
  if [ "$t" = prescient ]; then
    used=$(nvidia-smi --query-gpu=memory.used --format=csv,noheader,nounits 2>/dev/null | head -1 | tr -dc 0-9)
    if [ -z "$used" ] || [ "$used" -ge 4096 ]; then
      echo "$name $t: not started (GPU memory in use ${used:-unknown} MiB)"; continue
    fi
  fi
  cap=$(cap_for "$t")
  while :; do
    if [ "$cap" = 32 ]; then echo "$name $t: needs the 32 GiB cap: left for a window"; break; fi
    rec=$(BENCH_CAP_GIB=$cap bash benchmark/stageb/run_capped.sh "$t" -- "${cmd[@]}")
    verdict=$(echo "$rec" | grep -o '"verdict": "[^"]*"' | tail -1 | cut -d'"' -f4)
    echo "$name $t (cap ${cap} GiB): ${verdict:-no verdict} $(echo "$rec" | grep -o '"elapsed": "[^"]*"' | tail -1 | cut -d'"' -f4) $(echo "$rec" | grep -o '"max_rss_kb": [0-9]*' | tail -1)"
    if [[ "$verdict" == "stopped at the scheduling cap"* ]]; then
      cap=$([ "$cap" = 4 ] && echo 8 || { [ "$cap" = 8 ] && echo 12 || echo 32; }); continue
    fi
    break
  done
done
