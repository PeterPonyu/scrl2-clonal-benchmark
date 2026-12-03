#!/usr/bin/env bash
# Stage C, C3's mixing ratio of sorted starting populations on the discovery culture (plan, sections 3 and 12), light
# runs only, through the capped wrapper (each under its scheduling cap). The culture's three experiments came from two
# sorted populations (cohort LSK: Lin-Kit+Sca1+; cohorts LK and LK2: Lin-Kit+); the scored cells are those of the
# population with more scored clones (LSK), and the other population's cells are kept at a fraction, every scored cell
# kept (benchmark/stageb/data/prepare.py, mix). Three draws at 50% (seeds 0-2), one at 10% (seed 0); the light entrants
# of the dry run on LARRY. The check that the population adds nothing beyond state is benchmark/stagec/mixing_check.py.
#   bash benchmark/stagec/draws_mixing.sh larry
# Never edit this file while a run of it is going: replace it by an atomic rename.
set -uo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
cd "$ROOT"
ds="$1"
[ "$ds" = larry ] || { echo "the mixing ratio needs per-cell starting populations: larry only" >&2; exit 2; }
P=benchmark/stageb/dryrun_perturbed.sh
LIGHT=(palantir palantir_fallback scrl stemnet fatecompass floors)
for s in 0 1 2; do bash $P "$ds" "mix:0.5:$s@pca" "${LIGHT[@]}"; done
bash $P "$ds" "mix:0.1:0@pca" "${LIGHT[@]}"
