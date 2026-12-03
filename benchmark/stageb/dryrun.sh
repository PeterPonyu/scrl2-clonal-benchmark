#!/usr/bin/env bash
# Stage B, the dry run (plan, section 8, stage B step 3): each named entrant at its documented defaults on one discovery
# dataset, through the capped wrapper, one run at a time. Outputs: results/benchmark/stageb/dryrun/<dataset>/<tool>/.
#   bash benchmark/stageb/dryrun.sh <celltag|larry> <tool> [<tool> ...]
# Tools: cellrank palantir scrl statot moscot slingshot (the include runners), pba wot stemnet fatecompass prescient
# (the ported try-tool runners in benchmark/stageb/entrants/), floors (the three floors, one run), lineageot (the
# reference, development clones only), and the remedied runs of rule 1 under their own names (cellrank_remedy_direct,
# palantir_fallback), so a remedy's status never overwrites the default run's failure.
# Each run starts under its scheduling cap (benchmark/stageb/caps.sh; PROTOCOL.md, section 8.3); one that needs the
# 32 GiB cap starts only in a window the author names.
# BENCH_DRYRUN_OUT=<folder> writes the runs there instead (plan, section 25: the laptop's reference runs at 8 pinned
# threads, results/benchmark/stagec/reference8/<dataset>/, which the cross-check and the hours read).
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
OUT_DIR="${BENCH_DRYRUN_OUT:-$ROOT/results/benchmark/stageb/dryrun/$ds}"; case "$OUT_DIR" in /*) ;; *) OUT_DIR="$ROOT/$OUT_DIR" ;; esac
export BENCH_OUT="$OUT_DIR" BENCH_RUN_DIR="$OUT_DIR"
RSCRIPT_INC="$ROOT/env/bench-r-conda/include/bin/Rscript"
RSCRIPT_STEM="$ROOT/env/bench-r-conda/stemnet/bin/Rscript"
cd "$ROOT"
for t in "$@"; do
  export BENCH_OUT_DIR="$BENCH_OUT/$t"
  case "$t" in
    cellrank|palantir|scrl) cmd=(env/bench-main/bin/python -I "benchmark/stageb/include/$t/run.py") ;;
    cellrank_remedy_direct) cmd=(env BENCH_REMEDY=direct env/bench-main/bin/python -I benchmark/stageb/include/cellrank/run.py) ;;
    palantir_fallback) cmd=(env BENCH_PALANTIR_FALLBACK=1 env/bench-main/bin/python -I benchmark/stageb/include/palantir/run.py) ;;
    statot)    cmd=(env/bench-statot/bin/python -I benchmark/stageb/include/statot/run.py) ;;
    moscot)    cmd=(env/bench-moscot/bin/python -I benchmark/stageb/include/moscot/run.py) ;;
    slingshot) cmd=(env PATH="$ROOT/env/bench-r-conda/include/bin:/usr/bin:/bin" "$RSCRIPT_INC" --vanilla
                    benchmark/stageb/include/slingshot/run.R) ;;
    pba)       cmd=(env/bench-pba/bin/python -I benchmark/stageb/entrants/pba/run.py) ;;
    wot)       cmd=(env/bench-wot/bin/python -I benchmark/stageb/entrants/wot/run.py) ;;
    fatecompass) cmd=(env/bench-fatecompass/bin/python -I benchmark/stageb/entrants/fatecompass/run.py) ;;
    prescient) cmd=(env/bench-prescient/bin/python -I benchmark/stageb/entrants/prescient/run.py) ;;
    stemnet)   cmd=(env PATH="$ROOT/env/bench-r-conda/stemnet/bin:/usr/bin:/bin" "$RSCRIPT_STEM" --vanilla
                    benchmark/stageb/entrants/stemnet/run.R) ;;
    floors)    cmd=(env/bench-main/bin/python -I benchmark/stageb/floors.py) ;;
    lineageot) cmd=(bash -c 'env/bench-lineageot/bin/python -I benchmark/stageb/include/lineageot/run.py &&
                            env/bench-wot/bin/python -I benchmark/stageb/include/lineageot/fates.py') ;;
    *) echo "unknown tool $t" >&2; continue ;;
  esac
  rec=$(capped_run "$t" "$CELLS" -- "${cmd[@]}")
  echo "$ds $t: cap $(echo "$rec" | grep -o '"scheduling_cap_gib": [0-9]*' | tail -1 | grep -o '[0-9]*$') GiB $(echo "$rec" | grep -o '"verdict": "[^"]*"') $(echo "$rec" | grep -o '"elapsed": "[^"]*"') $(echo "$rec" | grep -o '"max_rss_kb": [0-9]*')"
done
