#!/usr/bin/env bash
# The native arm on a discovery dataset: each named tool in its own documented pipeline (benchmark/stagec/native/),
# through the capped wrapper, one run at a time. Outputs: results/benchmark/stagec/native/<dataset>/<tool>/.
#   bash benchmark/stagec/native.sh <celltag|larry> <tool> [<tool> ...]
# Tools: palantir_native, palantir_native_fallback (rule 1's remedy, fallback seed 0), cellrank_native,
# cellrank_native_remedy_direct (rule 1's remedy), scrl_native, pba_native, statot_native, fatecompass_native,
# stemnet_native. Slingshot, moscot, Waddington-OT and PRESCIENT have none: their native pipelines equal the matched ones
# under the order of plan section 22 (notes/benchmark/NATIVE_STEPS.md).
# Each run starts under its scheduling cap (benchmark/stageb/caps.sh; notes/benchmark/PROTOCOL.md, section 8.3) and is
# made again under the next cap where it is stopped at one; a run that needs the 32 GiB cap starts only in a window.
# Never edit this file while a run of it is going: bash reads a running script from the file. Replace it by an atomic
# rename (write a new file, then mv), which a running bash does not see.
set -uo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
ds="$1"; shift
case "$ds" in
  celltag) INPUTS="$ROOT/results/benchmark/gate1b/inputs/celltag"
           PARTITION="$ROOT/results/benchmark/stageb/include/inputs/partition.csv" ;;
  larry)   INPUTS="$ROOT/results/benchmark/stageb/inputs/larry"
           PARTITION="$ROOT/results/benchmark/stageb/inputs/larry/partition.csv" ;;
  *) echo "unknown dataset $ds" >&2; exit 2 ;;
esac
export BENCH_DATASET="$ds" BENCH_INPUTS="$INPUTS" BENCH_PARTITION="$PARTITION"
. "$ROOT/benchmark/stageb/caps.sh"
CELLS=$(env/matrix/bin/python -I -c "import json, sys; print(json.load(open(sys.argv[1]))['cells'])" "$INPUTS/manifest.json")
export BENCH_OUT="$ROOT/results/benchmark/stagec/native/$ds" BENCH_RUN_DIR="$ROOT/results/benchmark/stagec/native/$ds"
cd "$ROOT"
for t in "$@"; do
  export BENCH_OUT_DIR="$BENCH_OUT/$t"
  case "$t" in
    palantir_native) cmd=(env/bench-main/bin/python -I benchmark/stagec/native/palantir/run.py) ;;
    palantir_native_fallback) cmd=(env BENCH_PALANTIR_FALLBACK=1 env/bench-main/bin/python -I
                                   benchmark/stagec/native/palantir/run.py) ;;
    cellrank_native) cmd=(env/bench-main/bin/python -I benchmark/stagec/native/cellrank/run.py) ;;
    cellrank_native_remedy_direct) cmd=(env BENCH_REMEDY=direct env/bench-main/bin/python -I
                                        benchmark/stagec/native/cellrank/run.py) ;;
    scrl_native) cmd=(env/bench-main/bin/python -I benchmark/stagec/native/scrl/run.py) ;;
    pba_native) cmd=(env BENCH_PBA_NATIVE=1 env/bench-pba/bin/python -I benchmark/stageb/entrants/pba/run.py) ;;
    statot_native) cmd=(env BENCH_STATOT_NATIVE=1 env/bench-statot/bin/python -I benchmark/stageb/include/statot/run.py) ;;
    fatecompass_native) cmd=(env BENCH_FATECOMPASS_NATIVE=1 env/bench-fatecompass/bin/python -I
                             benchmark/stageb/entrants/fatecompass/run.py) ;;
    stemnet_native) NI="$ROOT/results/benchmark/stagec/native_inputs/$ds"
                    cmd=(env PATH="$ROOT/env/bench-r-conda/stemnet/bin:/usr/bin:/bin" BENCH_X_NPZ="$NI/X_expressed_log1p.npz"
                         BENCH_GENES="$NI/genes_expressed.txt" "$ROOT/env/bench-r-conda/stemnet/bin/Rscript" --vanilla
                         benchmark/stageb/entrants/stemnet/run.R) ;;
    *) echo "unknown tool $t" >&2; continue ;;
  esac
  rec=$(capped_run "$t" "$CELLS" -- "${cmd[@]}")
  echo "$ds $t: cap $(echo "$rec" | grep -o '"scheduling_cap_gib": [0-9]*' | tail -1 | grep -o '[0-9]*$') GiB $(echo "$rec" | grep -o '"verdict": "[^"]*"') $(echo "$rec" | grep -o '"elapsed": "[^"]*"') $(echo "$rec" | grep -o '"max_rss_kb": [0-9]*') $(echo "$rec" | grep -o '"scope_memory_peak": "[^"]*"')"
done
