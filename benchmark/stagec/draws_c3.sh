#!/usr/bin/env bash
# Stage C, the rest of C3's depletion and the reduced-size run (plan, sections 3, 12 and 21), through the capped wrapper
# (each run under its scheduling cap, PROTOCOL.md section 8.3).
#   bash benchmark/stagec/draws_c3.sh <celltag|larry>
# Per dataset, on the 50 principal components, three draws (seeds 0-2) of each form of depletion of one end, 50% kept:
#   - CellTag, Reprogrammed: the end cluster only and the whole committed branch (Failed, the dry run's end, has no
#     cluster of the shared partition in which its cells are the majority, so its branch is its own cells);
#   - LARRY, Monocyte: the whole committed branch (draws_dryrun.sh ran the end cluster only).
# The light entrants of the dry run on that dataset. And, on LARRY, the run at 18,803 cells (every scored cell kept,
# the others drawn with seed 0) for the entrants that do not finish there and are light at that size: Slingshot (it
# stops at the time cap at full size, peaking under 1 GB). PBA, StationaryOT and LineageOT, which stop at the memory
# cap on LARRY, are heavy at that size too and wait for a window (plan, section 20).
# Never edit this file while a run of it is going: replace it by an atomic rename.
set -uo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
cd "$ROOT"
ds="$1"
P=benchmark/stageb/dryrun_perturbed.sh
case "$ds" in
  celltag) LIGHT=(cellrank palantir palantir_fallback scrl stemnet fatecompass moscot wot floors)
           for s in 0 1 2; do bash $P "$ds" "deplete:Reprogrammed:0.5:$s@pca" "${LIGHT[@]}"; done
           for s in 0 1 2; do bash $P "$ds" "branch:Reprogrammed:0.5:$s@pca" "${LIGHT[@]}"; done ;;
  larry)   LIGHT=(palantir palantir_fallback scrl stemnet fatecompass floors)
           for s in 0 1 2; do bash $P "$ds" "branch:Monocyte:0.5:$s@pca" "${LIGHT[@]}"; done
           bash $P "$ds" "limit:18803:0@pca" slingshot floors ;;
  *) echo "unknown dataset $ds" >&2; exit 2 ;;
esac
