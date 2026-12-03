#!/usr/bin/env bash
# Stage B, the dry run's perturbed runs: builds the shared inputs on a subset of a dataset's cells
# (benchmark/stageb/data/prepare.py), then runs the named entrants on them through the capped wrapper, one at a time.
#   bash benchmark/stageb/dryrun_perturbed.sh <celltag|larry> <perturbation> <tool> [<tool> ...]
# Perturbations: keep:<fraction>:<seed>, deplete:<end>:<fraction>:<seed>. Inputs go to
# results/benchmark/stageb/perturbed/<dataset>/<perturbation>/ (not committed: rebuilt by the script); outputs to
# results/benchmark/stageb/dryrun/<dataset>/perturbed/<perturbation>/<tool>/.
# The inputs are built under the run lock, so they never overlap a measured run (independent review, finding 5).
# Remedied runs of rule 1 under their own names: cellrank_remedy_direct, palantir_fallback.
# A tool name ending in _seed<k> runs that tool with BENCH_SEED=<k> (a stability source, the method's own seed; the
# runners of Palantir, scRL, STEMNET, FateCompass and PRESCIENT read it), into its own folder.
# Each run starts under its scheduling cap (benchmark/stageb/caps.sh; PROTOCOL.md, section 8.3); one that needs the
# 32 GiB cap starts only in a window the author names.
# Never edit this file while a run of it is going: bash reads a running script from the file. Replace it by an atomic
# rename (write a new file, then mv), which a running bash does not see.
set -uo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
ds="$1"; spec="$2"; shift 2
tag="${spec//:/_}"
IN="$ROOT/results/benchmark/stageb/perturbed/$ds/$tag"
cd "$ROOT"
[ -f "$IN/manifest.json" ] || bash benchmark/stageb/slot.sh --cap 4 -- \
  env/matrix/bin/python -I -W ignore benchmark/stageb/data/prepare.py "$ds" "$spec" "$IN" > /dev/null || exit 3
# Rule 2 (plan, section 21): an entrant whose run on all cells in this state space did not finish (a cap) has no draws
# in that space; the run is recorded as not run. A snapshot limited in size (limit:<cells>:<seed>) is never skipped: it is
# the run at the snapshot limit (plan, section 25).
space="${spec#*@}"; [ "$space" = "$spec" ] && space=""; space="${space%%:*}"
REF="$ROOT/results/benchmark/stageb/dryrun/$ds/perturbed/full@$space"
export BENCH_DATASET="$ds" BENCH_INPUTS_DIR="$IN" BENCH_INPUTS="$IN" BENCH_PARTITION="$IN/partition.csv"
. "$ROOT/benchmark/stageb/caps.sh"
CELLS=$(env/matrix/bin/python -I -c "import json, sys; print(json.load(open(sys.argv[1]))['cells'])" "$IN/manifest.json")
# BENCH_PERTURBED_OUT=<folder>: the runs go to <folder>/<tag>/ instead (plan, section 28: the check of each tool's
# narrower core width beside its reference run).
OUT_BASE="${BENCH_PERTURBED_OUT:-$ROOT/results/benchmark/stageb/dryrun/$ds/perturbed}"; case "$OUT_BASE" in /*) ;; *) OUT_BASE="$ROOT/$OUT_BASE" ;; esac
export BENCH_OUT="$OUT_BASE/$tag" BENCH_RUN_DIR="$OUT_BASE/$tag"
for name in "$@"; do
  t="$name"; seed=""
  if [[ "$name" =~ ^(.+)_seed([0-9]+)$ ]]; then t="${BASH_REMATCH[1]}"; seed="${BASH_REMATCH[2]}"; fi
  export BENCH_OUT_DIR="$BENCH_OUT/$name"
  case "$t" in
    cellrank|palantir|scrl) cmd=(env/bench-main/bin/python -I "benchmark/stageb/include/$t/run.py") ;;
    cellrank_remedy_direct) cmd=(env BENCH_REMEDY=direct env/bench-main/bin/python -I benchmark/stageb/include/cellrank/run.py) ;;
    palantir_fallback) cmd=(env BENCH_PALANTIR_FALLBACK=1 env/bench-main/bin/python -I benchmark/stageb/include/palantir/run.py) ;;
    statot)    cmd=(env/bench-statot/bin/python -I benchmark/stageb/include/statot/run.py) ;;
    moscot)    cmd=(env/bench-moscot/bin/python -I benchmark/stageb/include/moscot/run.py) ;;
    slingshot) cmd=(env PATH="$ROOT/env/bench-r-conda/include/bin:/usr/bin:/bin" "$ROOT/env/bench-r-conda/include/bin/Rscript"
                    --vanilla benchmark/stageb/include/slingshot/run.R) ;;
    pba)       cmd=(env/bench-pba/bin/python -I benchmark/stageb/entrants/pba/run.py) ;;
    wot)       cmd=(env/bench-wot/bin/python -I benchmark/stageb/entrants/wot/run.py) ;;
    fatecompass) cmd=(env/bench-fatecompass/bin/python -I benchmark/stageb/entrants/fatecompass/run.py) ;;
    prescient) cmd=(env/bench-prescient/bin/python -I benchmark/stageb/entrants/prescient/run.py) ;;
    stemnet)   cmd=(env PATH="$ROOT/env/bench-r-conda/stemnet/bin:/usr/bin:/bin" "$ROOT/env/bench-r-conda/stemnet/bin/Rscript"
                    --vanilla benchmark/stageb/entrants/stemnet/run.R) ;;
    floors)    cmd=(env/bench-main/bin/python -I benchmark/stageb/floors.py) ;;
    lineageot) cmd=(bash -c 'env/bench-lineageot/bin/python -I benchmark/stageb/include/lineageot/run.py &&
                            env/bench-wot/bin/python -I benchmark/stageb/include/lineageot/fates.py') ;;
    *) echo "unknown tool $t" >&2; continue ;;
  esac
  [ -n "$seed" ] && cmd=(env BENCH_SEED="$seed" "${cmd[@]}")
  if [ -n "$space" ] && [ "$spec" != "full@$space" ] && [[ "$spec" != limit:* ]] && [ -f "$REF/$name/run_status.json" ] &&
     grep -q '"verdict": "\(exceeded\|killed by the memory limit\)' "$REF/$name/run_status.json"; then
    mkdir -p "$BENCH_OUT_DIR"
    printf '{"tool": "%s", "exit_code": null, "verdict": "not run: rule 2 (its run on all cells in this state space did not finish)", "elapsed": "0:00", "max_rss_kb": null, "started": "%s"}\n' \
      "$name" "$(date '+%F %T')" > "$BENCH_OUT_DIR/run_status.json"
    echo "$ds $spec $name: not run (rule 2: full@$space did not finish)"
    continue
  fi
  rec=$(capped_run "$name" "$CELLS" -- "${cmd[@]}")
  echo "$ds $spec $name: cap $(echo "$rec" | grep -o '"scheduling_cap_gib": [0-9]*' | tail -1 | grep -o '[0-9]*$') GiB $(echo "$rec" | grep -o '"verdict": "[^"]*"') $(echo "$rec" | grep -o '"elapsed": "[^"]*"') $(echo "$rec" | grep -o '"max_rss_kb": [0-9]*')"
done
