#!/usr/bin/env bash
# Stage C, the other stability sources on the discovery data (plan, section 6), through the capped wrapper (each run
# under its scheduling cap). An exercise of each source's code path, with two draws each; the protocol
# fixes their counts.
#   bash benchmark/stagec/draws_sources.sh <celltag|larry>
# Per dataset, all cells kept, on the 50 principal components (results/benchmark/stageb/perturbed/<ds>/full@pca):
#   - the method's own seed: seeds 1 and 2 (BENCH_SEED) for the entrants with a random component (Palantir's waypoint
#     sampling, scRL's pseudotime alignment, STEMNET's cross-validation folds, FateCompass's walks; on LARRY only the
#     first two, as STEMNET's and FateCompass's runs there take minutes each);
#   - the root cell: two other start cells drawn at random (prepare.py, root:1 and root:2) for the entrants that read
#     the root or the pseudotime computed from it (CellRank, Palantir, FateCompass);
#   - the pseudotime used: Palantir's pseudotime in place of the diffusion pseudotime (pseudotime_palantir.py), for
#     CellRank, the entrant that reads a pseudotime.
# Deterministic entrants (CellRank, Slingshot, PBA, StationaryOT, moscot, Waddington-OT) have no seed of their own.
# Never edit this file while a run of it is going: replace it by an atomic rename.
set -uo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
cd "$ROOT"
ds="$1"
P=benchmark/stageb/dryrun_perturbed.sh
case "$ds" in
  celltag) SEEDED=(palantir palantir_fallback scrl stemnet fatecompass) ;;
  larry)   SEEDED=(palantir palantir_fallback scrl) ;;
  *) echo "unknown dataset $ds" >&2; exit 2 ;;
esac
ROOTED=(cellrank palantir palantir_fallback fatecompass)
names=()
for s in 1 2; do for t in "${SEEDED[@]}"; do names+=("${t}_seed$s"); done; done
bash $P "$ds" "full@pca" "${names[@]}"
for s in 1 2; do bash $P "$ds" "root:$s@pca" "${ROOTED[@]}"; done
IN="results/benchmark/stageb/perturbed/$ds/full@pca"
OUT="results/benchmark/stageb/perturbed/$ds/pseudotime_palantir@pca"
[ -f "$OUT/manifest.json" ] || bash benchmark/stageb/slot.sh --cap 4 -- \
  env/bench-main/bin/python -I -W ignore benchmark/stagec/pseudotime_palantir.py "$IN" "$OUT"
bash $P "$ds" "pseudotime_palantir@pca" cellrank
