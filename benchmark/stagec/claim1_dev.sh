#!/usr/bin/env bash
# Claim 1 on the discovery data at L, before the protocol is fixed (the coordinating session's third reading): the five
# claim-1 entrants (CellRank and Palantir with rule 1's remedies, PBA, FateCompass, StationaryOT) on the snapshot
# limited to L = 12,000 cells and on three draws of 90% of it (seeds 0-2), on the 50 principal components and on the
# 2-D UMAP; the runs on all cells at L on the principal components were made for the limit's decision
# (benchmark/stagec/draws_limit.sh) and are reused. Each pipeline builds its inputs (benchmark/stageb/data/prepare.py,
# limit:L:0+keep:0.9:<seed>@<space>) and runs the tools in turn through the capped wrapper
# (benchmark/stageb/dryrun_perturbed.sh), each on its tool's width; three pipelines at a time. CellRank's default runs
# last in each, as it may run long on a UMAP. Scores: benchmark/stagec/claim1_dev.py.
#   bash benchmark/stagec/claim1_dev.sh
# Never edit this file while a run of it is going: replace it by an atomic rename.
set -uo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
cd "$ROOT"
if [ -z "${CLAIM1_DEV_INHIBITED:-}" ]; then
  exec env CLAIM1_DEV_INHIBITED=1 systemd-inhibit --what=idle --who=scrl2-benchmark \
    --why="claim 1's development runs at L" --mode=block bash "$0" "$@"
fi
unset BENCH_WINDOW
L="${BENCH_LIMIT:-12000}"
# Claim 1's four entrants (plan, section 35). The development runs of 2026-11-25 included FateCompass, whose runs
# are kept; it reads no space (PROTOCOL.md, section 9.1) and is no longer run for claim 1.
TOOLS="palantir palantir_fallback statot pba cellrank_remedy_direct cellrank"
LOG=results/benchmark/stagec/claim1_dev.log
echo "$(date '+%F %T')  start: $TOOLS at L = $L" >> "$LOG"
for ds in celltag larry; do
  echo "$ds limit:$L:0@umap2"
  for s in 0 1 2; do for sp in pca umap2; do echo "$ds limit:$L:0+keep:0.9:$s@$sp"; done; done
done | xargs -P 3 -L 1 bash -c 'bash benchmark/stageb/dryrun_perturbed.sh "$0" "$1" '"$TOOLS"' 2>&1 | sed "s/^/$(date +%T)  /" >> '"$LOG"
echo "$(date '+%F %T')  done" >> "$LOG"
