#!/usr/bin/env bash
# Stage C, the draws behind the counts, second part (plan, sections 8 and 21). benchmark/stagec/draws_dryrun.sh draws
# for C1's entrants (those that read the state space) at 90% and 50%; this adds the third subsampling fraction, 20%,
# and the stability draws of the light entrants that do not read the state space. benchmark/stagec/counts.py reads both.
# Every run goes through the capped wrapper (each under its scheduling cap).
#   bash benchmark/stagec/draws_more.sh <celltag|larry>
# Per dataset, on the 50 principal components:
#   - C1's entrants (CellRank, Palantir with its remedy, Slingshot on CellTag, the floors): three draws of 20% of the
#     cells (seeds 0-2);
#   - the other light entrants of the dry run (CellTag: scRL, STEMNET, FateCompass, moscot, WOT; LARRY: scRL, STEMNET,
#     FateCompass): the full data, five draws of 90% (seeds 0-4), three of 50% and three of 20% (seeds 0-2).
# Inputs that draws_dryrun.sh built are reused (prepare.py is skipped where the manifest exists).
# Never edit this file while a run of it is going: replace it by an atomic rename.
set -uo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
cd "$ROOT"
ds="$1"
P=benchmark/stageb/dryrun_perturbed.sh
case "$ds" in
  celltag) C1=(cellrank palantir palantir_fallback slingshot floors)
           OTHER=(scrl stemnet fatecompass moscot wot) ;;
  larry)   C1=(cellrank palantir palantir_fallback floors)
           OTHER=(scrl stemnet fatecompass) ;;
  *) echo "unknown dataset $ds" >&2; exit 2 ;;
esac
for s in 0 1 2; do bash $P "$ds" "keep:0.2:$s@pca" "${C1[@]}" "${OTHER[@]}"; done
bash $P "$ds" "full@pca" "${OTHER[@]}"
for s in 0 1 2 3 4; do bash $P "$ds" "keep:0.9:$s@pca" "${OTHER[@]}"; done
for s in 0 1 2; do bash $P "$ds" "keep:0.5:$s@pca" "${OTHER[@]}"; done
