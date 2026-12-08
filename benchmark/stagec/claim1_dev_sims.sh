#!/usr/bin/env bash
# Claim 1 on the development seeds, before the protocol is fixed (the coordinating session's third reading): at the
# calibrated level, the base members of Wright-Fisher seeds 0-5 and LineageSim seeds 0 and 3-5. For each, its 2-D UMAP
# version and one draw of 90% of its cells (seed 0) on the principal components and on the 2-D UMAP
# (benchmark/sims/claim1_inputs.py, built on an 8-core slot), and the five claim-1 entrants with rule 1's remedies on
# each (benchmark/stagec/draws_sims.sh; three at a time). The runs on all cells on the principal components are the
# development triplets' (results/benchmark/stagec/dev_triplets/runs/). Scores: benchmark/stagec/claim1_dev.py sims.
#   bash benchmark/stagec/claim1_dev_sims.sh
# Never edit this file while a run of it is going: replace it by an atomic rename.
set -uo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
cd "$ROOT"
if [ -z "${CLAIM1_SIMS_INHIBITED:-}" ]; then
  exec env CLAIM1_SIMS_INHIBITED=1 systemd-inhibit --what=idle --who=scrl2-benchmark \
    --why="claim 1's development runs on simulated data" --mode=block bash "$0" "$@"
fi
unset BENCH_WINDOW
OUT=results/benchmark/stagec/claim1_dev
IN="$OUT/sims_inputs"
LOG="$OUT/sims.log"
# Claim 1's four entrants (plan, section 35). The development runs of 2026-11-25 included FateCompass, whose runs
# are kept; it reads no space (PROTOCOL.md, section 9.1) and is no longer run for claim 1.
TOOLS="palantir palantir_fallback statot pba cellrank_remedy_direct cellrank"
mkdir -p "$IN" "$OUT/sims_runs"
members() {
  for s in 0 1 2 3 4 5; do echo results/benchmark/sims/wf/wf_M100_K3_r${s}_base_s039; done
  for s in 0 3 4 5; do echo results/benchmark/sims/lineagesim/ls_r${s}_base_b040; done
}
echo "$(date '+%F %T')  inputs" >> "$LOG"
for m in $(members); do
  bash benchmark/stageb/slot.sh --cap 4 -- env/matrix/bin/python -I -W ignore benchmark/sims/claim1_inputs.py "$m" "$IN" \
    --seed 0 >> "$LOG" 2>&1
done
echo "$(date '+%F %T')  runs: $TOOLS" >> "$LOG"
ls -d "$IN"/*/ | xargs -P 3 -I{} env BENCH_SIMS_OUT="$OUT/sims_runs" bash benchmark/stagec/draws_sims.sh {} $TOOLS >> "$LOG" 2>&1
echo "$(date '+%F %T')  done" >> "$LOG"
