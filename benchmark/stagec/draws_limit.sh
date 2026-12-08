#!/usr/bin/env bash
# The entrants on a discovery dataset limited to L cells (plan, section 28; L = 12,000), at the defaults on the shared
# inputs, through the capped wrapper: the dry run at L, beside the full-size dry run, and on CellTag the laptop's
# reference runs at 8 pinned threads (each tool's time and share of a core).
#   bash benchmark/stagec/draws_limit.sh <celltag|larry> <tool> [<tool> ...]
# Each run starts under a scheduling cap (BENCH_CAP_GIB): the smallest of 4, 8 or 12 GiB that holds 1.2 times the peak
# the size model expects at L (benchmark/stageb/matrix_size.py). A run stopped at its cap is not a result and is made
# again under the next cap; one that would need the 32 GiB cap is left for a window, with a line saying so. Runs take
# the three slots of benchmark/stageb/slots.sh (two of 8 cores and one of 4), each pinned to its tool's width, so another
# study's job on this machine keeps cores 20-23. A GPU run starts only with under 4 GB of the GPU's memory in use. The script holds an idle inhibitor
# (systemd-inhibit) while it runs and changes no setting. One line per run in results/benchmark/stagec/draws_limit.log.
# Never edit this file while a run of it is going: replace it by an atomic rename.
set -uo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
cd "$ROOT"
if [ -z "${DRAWS_LIMIT_INHIBITED:-}" ]; then
  exec env DRAWS_LIMIT_INHIBITED=1 systemd-inhibit --what=idle --who=scrl2-benchmark \
    --why="benchmark runs at the snapshot limit" --mode=block bash "$0" "$@"
fi
ds="$1"; shift
L="${BENCH_LIMIT:-12000}"
SPEC="limit:$L:0@pca"
LOG=results/benchmark/stagec/draws_limit.log
P=benchmark/stageb/dryrun_perturbed.sh
export BENCH_SLOTS_USED=3
unset BENCH_WINDOW
cap_for() {                                   # the smallest scheduling cap holding 1.2 x the expected peak at L
  env/matrix/bin/python -I - "$1" "$L" <<'EOF'
import sys
sys.path.insert(0, 'benchmark/stageb')
import matrix_size as M
tool, L = sys.argv[1], int(sys.argv[2])
base = {'cellrank_remedy_direct': 'cellrank', 'palantir_fallback': 'palantir', 'floors': 'cellrank'}.get(tool, tool)
try:
    gib = M.predict_full(M.model(base), L)[2]
except Exception:
    gib = 8.0
print(next((c for c in (4, 8, 12, 32) if c >= 1.2 * gib), 32))
EOF
}
for t in "$@"; do
  if [ "$t" = prescient ]; then
    used=$(nvidia-smi --query-gpu=memory.used --format=csv,noheader,nounits 2>/dev/null | head -1 | tr -dc 0-9)
    if [ -z "$used" ] || [ "$used" -ge 4096 ]; then
      echo "$(date '+%F %T')  $ds $SPEC prescient: not started (GPU memory in use ${used:-unknown} MiB)" >> "$LOG"; continue
    fi
  fi
  cap=$(cap_for "$t")
  while :; do
    if [ "$cap" = 32 ]; then
      echo "$(date '+%F %T')  $ds $SPEC $t: needs the 32 GiB cap: left for a window" >> "$LOG"; break
    fi
    out=$(BENCH_CAP_GIB=$cap bash $P "$ds" "$SPEC" "$t" 2>&1 | tail -1)
    verdict=$(echo "$out" | grep -o '"verdict": "[^"]*"' | cut -d'"' -f4)
    echo "$(date '+%F %T')  $ds $SPEC $t (cap ${cap} GiB): ${verdict:-no verdict} $(echo "$out" | grep -o '"elapsed": "[^"]*"' | cut -d'"' -f4)" >> "$LOG"
    if [[ "$verdict" == "stopped at the scheduling cap"* ]]; then
      cap=$([ "$cap" = 4 ] && echo 8 || { [ "$cap" = 8 ] && echo 12 || echo 32; }); continue
    fi
    break
  done
done
