#!/usr/bin/env bash
# Box, the rehearsal's runs (results/benchmark/box/rehearsal/RUNLIST.tsv): one tiny run of FateCompass on CellTag's
# frozen inputs (in the capsule), as benchmark/stageb/dryrun.sh runs it, through the capped wrapper, but with its own
# record folder, so that a few runs of the same entrant never share one:
#   bash benchmark/box/rehearsal_run.sh <name> fatecompass
# Record and outputs: results/benchmark/box/rehearsal/runs/<name>/fatecompass/ (run_status.json, shares, logs). Light
# (FateCompass peaked at 0.84 GiB on the laptop; the light cap is 7 GiB); the time limit is job.py's BENCH_TIME_LIMIT.
set -uo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
name="${1:-}"; t="${2:-}"
[[ "$name" =~ ^[a-z0-9_-]+$ ]] || { echo "usage: rehearsal_run.sh <name> fatecompass" >&2; exit 2; }
[ "$t" = fatecompass ] || { echo "the rehearsal runs fatecompass only (its one environment)" >&2; exit 2; }
D="$ROOT/results/benchmark/box/rehearsal/runs/$name"
export BENCH_DATASET=celltag BENCH_INPUTS="$ROOT/results/benchmark/gate1b/inputs/celltag" \
       BENCH_PARTITION="$ROOT/results/benchmark/stageb/include/inputs/partition.csv" BENCH_OUT="$D" BENCH_RUN_DIR="$D"
export BENCH_OUT_DIR="$D/$t"
cd "$ROOT"
BENCH_HEAVY=0 bash benchmark/stageb/run_capped.sh "$t" -- env/bench-fatecompass/bin/python -I benchmark/stageb/entrants/fatecompass/run.py
