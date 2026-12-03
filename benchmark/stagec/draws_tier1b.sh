#!/usr/bin/env bash
# Stage C, tier 1b's code path on discovery data (plan, section 5): the snapshot entrants that are light, run on the
# cells of one time point (a single-time snapshot), for scoring with clone-mates in the same sample
# (benchmark/stagec/score_tier1b.py). CellTag: day 21 (the last day with start cells: 16). LARRY: day 4.
# PBA and StationaryOT are heavy at CellTag's size and wait for a window (plan, section 20); the entrants that need
# several time points (moscot, WOT, PRESCIENT) do not enter tier 1b.
#   bash benchmark/stagec/draws_tier1b.sh <celltag|larry>
# Never edit this file while a run of it is going: replace it by an atomic rename.
set -uo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
cd "$ROOT"
ds="$1"
case "$ds" in
  celltag) day=21 ;;
  larry)   day=4 ;;
  *) echo "unknown dataset $ds" >&2; exit 2 ;;
esac
bash benchmark/stageb/dryrun_perturbed.sh "$ds" "day:$day@pca" cellrank cellrank_remedy_direct palantir \
  palantir_fallback scrl stemnet fatecompass slingshot floors
