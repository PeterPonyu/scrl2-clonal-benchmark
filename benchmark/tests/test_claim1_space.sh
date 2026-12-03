#!/usr/bin/env bash
# Claim 1's entrants read the space they are given (notes/benchmark/PROTOCOL.md, section 9.1; plan, section 35). On one
# development input, LineageSim seed 0's base member at the calibrated level (beta = 0.40), generated afresh into a
# scratch folder, each of the four entrants (CellRank and Palantir with rule 1's remedies, PBA, StationaryOT) runs on
# the principal components, on the 2-D UMAP and on the 3-D UMAP of the same cells (benchmark/sims/claim1_inputs.py),
# and its shares on each UMAP must differ from those on the principal components, over the cells covered in both. FateCompass, whose own call computes principal
# components from the expression, runs beside as the control the test has to catch: its shares must come out the same to
# the last digit, so a tool that stops reading the space fails here. Every step and run goes through the machine's slots
# (slot.sh, and benchmark/stagec/draws_sims.sh through the capped wrapper); about ten minutes. Nothing is written to the
# repository.
#   bash benchmark/tests/test_claim1_space.sh
set -uo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
cd "$ROOT"
unset BENCH_WINDOW
T="$(mktemp -d)"
trap 'rm -rf "$T"' EXIT
PY=env/matrix/bin/python
fail=0
check() { if [ "$2" -eq 0 ]; then echo "ok   $1"; else echo "FAIL $1"; fail=1; fi; }

bash benchmark/stageb/slot.sh --cap 4 -- "$PY" -I benchmark/sims/lineagesim_clones.py --seed 0 --beta 0.4 \
  --members base --out "$T/sims" > "$T/generate.log" 2>&1
M=$(ls -d "$T"/sims/ls_r0_base_b040 2>/dev/null)
check "LineageSim seed 0's base member generated" $([ -n "$M" ] && [ -f "$M/manifest.json" ]; echo $?)
[ -n "$M" ] || { echo FAILED; exit 1; }
bash benchmark/stageb/slot.sh --cap 4 -- "$PY" -I -W ignore benchmark/sims/claim1_inputs.py "$M" "$T/inputs" \
  --seed 0 > "$T/inputs.log" 2>&1
U="$T/inputs/ls_r0_base_b040@umap2"
U3="$T/inputs/ls_r0_base_b040@umap3"
check "its input on the 2-D UMAP built" $([ -f "$U/manifest.json" ]; echo $?)
check "its input on the 3-D UMAP built" $([ -f "$U3/manifest.json" ]; echo $?)
TOOLS="cellrank cellrank_remedy_direct palantir palantir_fallback pba statot fatecompass"
for d in "$M" "$U" "$U3"; do
  BENCH_SIMS_OUT="$T/runs" bash benchmark/stagec/draws_sims.sh "$d" $TOOLS > "$T/runs_$(basename "$d").log" 2>&1 &
done
wait
"$PY" -I - "$M" "$T/runs" > "$T/compare.txt" 2>&1 <<'EOF'
import json, os, sys
import numpy as np
sys.path.insert(0, 'benchmark'); sys.path.insert(0, 'benchmark/stageb')
import decide as D
from score_perturbed import entrant_run
member, runs = sys.argv[1], sys.argv[2]
name = os.path.basename(member)
man = json.load(open(os.path.join(member, 'manifest.json')))
ends, n = list(man['ends']), int(man['cells'])
rows = np.asarray(np.load(os.path.join(member, 'truth.npz'))['scored'], int)
for tool in D.CLAIM1 + ('fatecompass',):
    got = {}
    for space, tag in (('pca', name), ('umap2', f'{name}@umap2'), ('umap3', f'{name}@umap3')):
        used, P, verdict = entrant_run(os.path.join(runs, tag), tool, ends, n, rows)
        got[space] = (used, P)
    up, Pp = got['pca']
    for space in ('umap2', 'umap3'):
        uu, Pu = got[space]
        if Pp is None or Pu is None:
            print(f'{tool} {space} none {up} {uu}')
            continue
        both = np.all(np.isfinite(Pp), 1) & np.all(np.isfinite(Pu), 1)
        diff = float(np.abs(Pp[both] - Pu[both]).max()) if both.any() else float('nan')
        print(f'{tool} {space} {diff!r} {up} {uu} {int(both.sum())}')
EOF
cat "$T/compare.txt" | sed 's/^/     /'
for t in cellrank palantir pba statot; do
  for sp in umap2 umap3; do
    check "$t: its shares on the $sp space differ from those on the principal components" \
      $(awk -v t="$t" -v s="$sp" '$1 == t && $2 == s && $3 != "none" && $3 + 0 > 1e-6 {f = 1} END {exit !f}' \
        "$T/compare.txt"; echo $?)
  done
done
for sp in umap2 umap3; do
  check "the control: FateCompass, which reads no space, gives the same shares on $sp (the test catches it)" \
    $(awk -v s="$sp" '$1 == "fatecompass" && $2 == s && $3 != "none" && $3 + 0 == 0 {f = 1} END {exit !f}' \
      "$T/compare.txt"; echo $?)
done
[ "$fail" = 0 ] && echo "all checks passed" || echo "FAILED"
exit $fail
