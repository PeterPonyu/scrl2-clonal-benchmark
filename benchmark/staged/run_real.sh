#!/usr/bin/env bash
# Stage D, one run of an entrant on a real dataset's inputs, in the matched-input arm at the tool's defaults (plan,
# section 36; PROTOCOL.md, sections 2.7 and 8.3): the inputs of a confirmation dataset (benchmark/confirm/inputs.py) or
# of the culture, the run written to <runs folder>/<tool>/ through the capped wrapper (benchmark/stageb/run_capped.sh).
#   bash benchmark/staged/run_real.sh <dataset id> <inputs folder> <runs folder> <tool>
# Tools: those of benchmark/stageb/dryrun.sh (the include runners and the ported try-tool runners), and rule 1's
# remedied runs under their own names (cellrank_remedy_direct, palantir_fallback). A remedied run is made only where its
# default run stopped (benchmark/staged/remedy_real.py); where it did not, nothing runs and the printed record says why.
# The native arm (section 3.4): the native pipelines of benchmark/stagec/native.sh under the same names (palantir_native,
# cellrank_native, scrl_native, pba_native, statot_native, fatecompass_native, stemnet_native), with their remedied
# runs (cellrank_native_remedy_direct, palantir_native_fallback) decided in the same way. PBA's and STEMNET's native
# pipelines read the dataset's exported expression (benchmark/stagec/native/export_genes.py,
# results/benchmark/stagec/native_inputs/<dataset id>/): it must have been exported from these inputs (its inputs.txt),
# else the run is not started and its record says why.
# <tool>_seed<k> (any of these with the method's own seed k, section 6.2) runs the tool with BENCH_SEED=k into
# <runs folder>/<tool>_seed<k>/; its remedied run is <remedy>_seed<k>, decided against <tool>_seed<k>.
# <tool>_<id> (a setting of the grid, notes/benchmark/SETTINGS_GRID.md: CR-2, PAL-3, STOT-A1, ...) runs the tool with
# BENCH_SETTING=<id> into <runs folder>/<tool>_<id>/; its remedied run is <remedy>_<id>, decided against <tool>_<id>
# (a setting that stops at the tool's own check takes the default's remedy; the file's section 2).
# A run already made is not made again (its record is printed as "already made"): a run's result is its first finished,
# failed, over-time or at-the-32-GiB-cap record; a run not started, stopped at a cap below 32 GiB, or killed below its
# cap or by a signal from outside (a fault of the machine, section 8.3) is made again. So a part of the window tried
# again after a refused run starts at that run. A run over its time limit while sharing the machine (its record's
# "alone" 0) is no result yet: in the window (BENCH_WINDOW=1) it is made again, alone (section 8.3, "repeated alone
# before it is called unfinished"; correction C11); outside the window it stays as made, for the window's further part.
# PRESCIENT starts only with under 4 GB of the GPU's memory in use (section 8.3), else its record reads "not started".
# The cap is the caller's BENCH_CAP_GIB (the window's rows, benchmark/stagec/window.sh, which repeats a run stopped at a
# cap below 32 GiB), else the tool's scheduling cap (benchmark/stageb/caps.sh). Prints the run's record, whose verdict
# the window reads.
# A run made again keeps its earlier attempt's record beside it (run_status.attempt_<time>.json), so that every
# attempt's cap, verdict, time and machine state stay readable.
# BENCH_DRY_RUN=1 (tests only): the command a name gives is printed and nothing is run.
# Never edit this file while a run of it is going: replace it by an atomic rename.
set -uo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
cd "$ROOT"
[ $# -eq 4 ] || { echo "usage: bash benchmark/staged/run_real.sh <dataset id> <inputs folder> <runs folder> <tool>" >&2; exit 2; }
ds="$1"; IN="$2"; RUNS="$3"; t="$4"
base="$t"; seed=""                         # <tool>_seed<k>: the method's own seed k (section 6.2), BENCH_SEED
if [[ "$t" =~ ^(.+)_seed([0-9]+)$ ]]; then base="${BASH_REMATCH[1]}"; seed="${BASH_REMATCH[2]}"; fi
setting=""                                 # <tool>_<id>: a setting of the grid (SETTINGS_GRID.md), BENCH_SETTING
if [[ "$base" =~ ^(.+)_((CR|PAL|SCRL|STOT|MOS|PBA|FC|WOT|PRE|SL|STEM)-A?[0-9]+)$ ]]; then base="${BASH_REMATCH[1]}"; setting="${BASH_REMATCH[2]}"; fi
case "$IN" in /*) ;; *) IN="$ROOT/$IN" ;; esac
case "$RUNS" in /*) ;; *) RUNS="$ROOT/$RUNS" ;; esac
[ -f "$IN/manifest.json" ] && [ -f "$IN/partition.csv" ] || { echo "run_real: no inputs at $IN" >&2; exit 2; }
mkdir -p "$RUNS"
export BENCH_DATASET="$ds" BENCH_INPUTS_DIR="$IN" BENCH_INPUTS="$IN" BENCH_PARTITION="$IN/partition.csv"
export BENCH_OUT="$RUNS" BENCH_RUN_DIR="$RUNS" BENCH_OUT_DIR="$RUNS/$t"
. "$ROOT/benchmark/stageb/caps.sh"
CELLS=$(env/matrix/bin/python -I -c "import json, sys; print(json.load(open(sys.argv[1]))['cells'])" "$IN/manifest.json")
made=$(env/matrix/bin/python -I -c "import json, sys; print(json.load(open(sys.argv[1])).get('verdict', ''))" \
       "$RUNS/$t/run_status.json" 2>/dev/null || true)
alone_made=$(env/matrix/bin/python -I -c "import json, sys; print(json.load(open(sys.argv[1])).get('alone', ''))" \
             "$RUNS/$t/run_status.json" 2>/dev/null || true)
case "$made" in
  exceeded*)                                  # over its time limit: its result where it was made alone; one made while
    if [ "${BENCH_WINDOW:-0}" != 1 ] || [ "$alone_made" != 0 ]; then  # sharing the machine is repeated alone, in the
      printf '{"tool": "%s", "dataset": "%s", "verdict": "already made (%s)"}\n' "$t" "$ds" "$made"; exit 0
    fi ;;                                     # window (section 8.3, correction C11), its record kept beside (below)
  finished|"failed (exit "*|"killed by the memory limit"*)
    printf '{"tool": "%s", "dataset": "%s", "verdict": "already made (%s)"}\n' "$t" "$ds" "$made"; exit 0 ;;
esac
RSCRIPT_INC="$ROOT/env/bench-r-conda/include/bin/Rscript"
RSCRIPT_STEM="$ROOT/env/bench-r-conda/stemnet/bin/Rscript"
case "$base" in
  cellrank_remedy_direct|palantir_fallback|cellrank_native_remedy_direct|palantir_native_fallback)
    if ! why=$(env/matrix/bin/python -I benchmark/staged/remedy_real.py "$IN" "$RUNS" "$t" 2>/dev/null); then
      # the decision itself failed: nothing runs, the record says so, and a window's part goes on to its next row
      printf '{"tool": "%s", "dataset": "%s", "verdict": "%s"}\n' "$t" "$ds" \
        "not made: the decision of rule 1 failed (benchmark/staged/remedy_real.py); to be decided by hand"; exit 0
    fi
    case "$why" in
      needed*) ;;
      *) printf '{"tool": "%s", "dataset": "%s", "verdict": "%s"}\n' "$t" "$ds" "$why"; exit 0 ;;
    esac ;;
esac
case "$base" in
  cellrank|palantir|scrl) cmd=(env/bench-main/bin/python -I "benchmark/stageb/include/$base/run.py") ;;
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
                       BENCH_GENES="$NI/genes_expressed.txt" "$RSCRIPT_STEM" --vanilla benchmark/stageb/entrants/stemnet/run.R) ;;
  *) echo "run_real: unknown tool $t" >&2; exit 2 ;;
esac
[ -n "$seed" ] && cmd=(env BENCH_SEED="$seed" "${cmd[@]}")
[ -n "$setting" ] && cmd=(env BENCH_SETTING="$setting" "${cmd[@]}")
case "$t" in                               # the exported expression of PBA's and STEMNET's native pipelines
  pba_native|stemnet_native)
    from=$(cat "$ROOT/results/benchmark/stagec/native_inputs/$ds/inputs.txt" 2>/dev/null || true)
    if [ "$from" != "${IN#"$ROOT"/}" ]; then
      printf '{"tool": "%s", "dataset": "%s", "verdict": "%s"}\n' "$t" "$ds" \
        "not started: the native inputs of $ds were not exported from ${IN#"$ROOT"/} (benchmark/stagec/native/export_genes.py)"
      exit 0
    fi ;;
esac
if [ "$base" = prescient ]; then           # section 8.3: a GPU run starts with under 4 GB of the GPU's memory in use
  used=$(nvidia-smi --query-gpu=memory.used --format=csv,noheader,nounits 2>/dev/null | head -1 | tr -dc 0-9)
  if [ -z "$used" ] || [ "$used" -ge 4096 ]; then
    printf '{"tool": "%s", "dataset": "%s", "verdict": "not started: GPU memory in use (%s MiB)"}\n' "$t" "$ds" \
      "${used:-unknown}"; exit 0
  fi
fi
if [ -f "$RUNS/$t/run_status.json" ]; then   # a run made again (stopped at a cap below 32 GiB, not started, killed
  cp "$RUNS/$t/run_status.json" "$RUNS/$t/run_status.attempt_$(date +%Y%m%d-%H%M%S).json"   # below its cap): the earlier
fi                                             # attempt's record kept beside, its machine state with it
if [ -n "${BENCH_DRY_RUN:-}" ]; then          # a test of the command a name gives: printed, nothing run
  printf '%s\n' "${cmd[@]}"; exit 0
fi
capped_run "$t" "$CELLS" -- "${cmd[@]}"
