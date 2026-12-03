#!/usr/bin/env bash
# Stage C, the draws behind the counts (plan, sections 8 and 21): repeated perturbed runs on the discovery data, light
# entrants only, from which benchmark/stagec/counts.py derives the number of draws per subsampling fraction, of draws
# per depletion and of embedding seeds. Every run goes through the capped wrapper (each under its scheduling cap).
#   bash benchmark/stagec/draws_dryrun.sh <celltag|larry>
# Per dataset:
#   - C1's state spaces: the full data and five draws of 90% of the cells (seeds 0-4) on the 50 principal components
#     and on the 2-D UMAP; the full data and one draw (seed 0) on the 3-D UMAP; UMAP seeds 1-4 on the full data in 2-D
#     (the seed companion). Entrants that read coordinates or a graph: CellRank, Palantir (with its remedy where its
#     own helper leaves an end without a terminal state), Slingshot (CellTag; on LARRY it does not finish), floors.
#   - the other subsampling fraction: three draws of 50% (seeds 0-2) on the principal components, same entrants.
#   - depletion: three draws (seeds 0-2) of one end population kept at 50% (CellTag: Failed; LARRY: Monocyte), for the
#     light entrants of the dry run on that dataset.
# The dry run's existing runs (keep:0.9:0 and the deplete seed 0, on the shared inputs) are not repeated here: these
# draws are built by benchmark/stageb/data/prepare.py from the source, every space alike.
set -uo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
cd "$ROOT"
ds="$1"
P=benchmark/stageb/dryrun_perturbed.sh
case "$ds" in
  celltag) C1=(cellrank palantir palantir_fallback slingshot floors)
           DEPL="deplete:Failed:0.5"
           LIGHT=(cellrank palantir palantir_fallback scrl stemnet fatecompass moscot wot floors) ;;
  larry)   C1=(cellrank palantir palantir_fallback floors)
           DEPL="deplete:Monocyte:0.5"
           LIGHT=(palantir palantir_fallback scrl stemnet fatecompass floors) ;;
  *) echo "unknown dataset $ds" >&2; exit 2 ;;
esac
for space in pca umap2; do
  bash $P "$ds" "full@$space" "${C1[@]}"
  for s in 0 1 2 3 4; do bash $P "$ds" "keep:0.9:$s@$space" "${C1[@]}"; done
done
bash $P "$ds" "full@umap3" "${C1[@]}"
bash $P "$ds" "keep:0.9:0@umap3" "${C1[@]}"
for u in 1 2 3 4; do bash $P "$ds" "full@umap2:$u" "${C1[@]}"; done
for s in 0 1 2; do bash $P "$ds" "keep:0.5:$s@pca" "${C1[@]}"; done
for s in 0 1 2; do bash $P "$ds" "$DEPL:$s@pca" "${LIGHT[@]}"; done
