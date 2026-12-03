#!/usr/bin/env bash
# Plan, section 30 (gate 3, first reading): claim 3's triplets on the development seeds, for the seven claim entrants,
# at the hidden and the calibrated visibility levels, so that the number of confirmation seeds and the form of the
# check at s = 0 can be fixed from the spread between seeds (benchmark/stagec/dev_triplets.py reads the scores).
#   bash benchmark/stagec/dev_triplets.sh generate   the members, in results/benchmark/sims/<generator>/
#   bash benchmark/stagec/dev_triplets.sh run        the entrants on every member (benchmark/stagec/draws_sims.sh),
#                                                    following the generation and skipping runs already made
#   bash benchmark/stagec/dev_triplets.sh score      each triplet (benchmark/stagec/score_triplet.py)
#   bash benchmark/stagec/dev_triplets.sh thinned    the Wright-Fisher and diffusion thinned members only, after a
#                                                    change to the thinning (their old folders and runs removed by
#                                                    hand first; the run stage then makes only their runs)
#   bash benchmark/stagec/dev_triplets.sh extension  Wright-Fisher seeds 6-17 at the hidden level, for the seven
#                                                    claim entrants (CellRank with its remedy, Palantir with its
#                                                    fallback) and the floors: generated, run and scored to
#                                                    extension/scores
# The development seeds are those of PROTOCOL.md, section 2.8: Wright-Fisher 0-5, LineageSim 0 and 3-5, the diffusion
# 0-3; the levels hidden (0) and calibrated (Wright-Fisher s = 0.39, LineageSim beta = 0.40, the diffusion v = 0.59).
# The confirmation seeds (1001 onwards) are never generated here. Runs and scores go to
# results/benchmark/stagec/dev_triplets/ (runs/, scores/), apart from the earlier single triplet's. Runs take the
# three slots and their scheduling caps (draws_sims.sh); generation is pinned to the second slot's cores at
# 8 threads. The script holds an idle inhibitor while it runs and changes no setting. One line per step in
# results/benchmark/stagec/dev_triplets/dev_triplets.log.
# Never edit this file while a run of it is going: replace it by an atomic rename.
set -uo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
cd "$ROOT"
if [ -z "${DEV_TRIPLETS_INHIBITED:-}" ]; then
  exec env DEV_TRIPLETS_INHIBITED=1 systemd-inhibit --what=idle --who=scrl2-benchmark \
    --why="claim 3's development triplets" --mode=block bash "$0" "$@"
fi
unset BENCH_WINDOW
OUT=results/benchmark/stagec/dev_triplets
mkdir -p "$OUT/runs" "$OUT/scores"
LOG="$OUT/dev_triplets.log"
SIMS=results/benchmark/sims
TOOLS=(cellrank cellrank_remedy_direct palantir palantir_fallback pba fatecompass statot stemnet scrl floors)
WF_SEEDS=(0 1 2 3 4 5); LS_SEEDS=(0 3 4 5); DIFF_SEEDS=(0 1 2 3)
EXT_SEEDS=(6 7 8 9 10 11 12 13 14 15 16 17)
EXT_TOOLS="statot pba stemnet cellrank cellrank_remedy_direct fatecompass palantir palantir_fallback scrl floors"
log() { echo "$(date '+%F %T')  $*" | tee -a "$LOG"; }
members() {                     # every member folder, the two families first, then the diffusion
  local s m lv
  for s in "${WF_SEEDS[@]}"; do for lv in 000 039; do for m in base changed thinned; do
    echo "$SIMS/wf/wf_M100_K3_r${s}_${m}_s${lv}"; done; done; done
  for s in "${LS_SEEDS[@]}"; do for lv in 000 040; do for m in base changed thinned; do
    echo "$SIMS/lineagesim/ls_r${s}_${m}_b${lv}"; done; done; done
  for s in "${DIFF_SEEDS[@]}"; do for lv in 000 059; do for m in base changed thinned; do
    echo "$SIMS/diffusion/diff_K2_r${s}_${m}_v${lv}"; done; done; done
}
ext_members() {                 # the extension's members: Wright-Fisher, hidden level
  local s m
  for s in "${EXT_SEEDS[@]}"; do for m in base changed thinned; do
    echo "$SIMS/wf/wf_M100_K3_r${s}_${m}_s000"; done; done
}
case "${1:-}" in
  generate)
    export OMP_NUM_THREADS=8 MKL_NUM_THREADS=8 OPENBLAS_NUM_THREADS=8 NUMBA_NUM_THREADS=8
    pin=(taskset -c 8-15)
    for s in "${WF_SEEDS[@]}"; do
      log "generate wf seed $s"
      "${pin[@]}" env/matrix/bin/python -I benchmark/sims/wf_clones.py --seed "$s" --visibility 0 0.39 >> "$LOG" 2>&1
    done
    for s in "${LS_SEEDS[@]}"; do
      log "generate lineagesim seed $s"
      "${pin[@]}" env/matrix/bin/python -I benchmark/sims/lineagesim_clones.py --seed "$s" --beta 0 0.4 >> "$LOG" 2>&1
    done
    for s in "${DIFF_SEEDS[@]}"; do
      log "generate diffusion seed $s"
      "${pin[@]}" env/matrix/bin/python -I benchmark/sims/branching_diffusion.py --seed "$s" --visibility 0 0.59 >> "$LOG" 2>&1
    done
    log "generate: done" ;;
  run)
    # two members at a time (each run takes one of the two slots), in the order they are generated; each member waits
    # for its manifest (written last) and runs only the entrants without a run yet, so the stage can be restarted
    members | xargs -P 2 -I{} bash "$0" member {} >> "$LOG" 2>&1
    log "run: done" ;;
  member)                       # one member: wait for it to be generated, then its entrants without a run yet
    d="$2"; waited=0
    until [ -f "$d/manifest.json" ]; do
      sleep 15; waited=$((waited + 15))
      [ "$waited" -ge 7200 ] && { log "member $d: not generated after 2 hours"; exit 1; }
    done
    todo=()
    read -ra tools <<< "${DEV_TOOLS:-${TOOLS[*]}}"
    for t in "${tools[@]}"; do
      f="$OUT/runs/$(basename "$d")/$t/run_status.json"
      if [ -f "$f" ] && ! grep -q '"verdict": "not started' "$f"; then continue; fi
      todo+=("$t")
    done
    [ "${#todo[@]}" -gt 0 ] && BENCH_SIMS_OUT="$OUT/runs" bash benchmark/stagec/draws_sims.sh "$d" "${todo[@]}"
    exit 0 ;;
  score)
    members | grep '_base_' | while read -r b; do
      c="${b/_base_/_changed_}"; t="${b/_base_/_thinned_}"
      env/matrix/bin/python -I benchmark/stagec/score_triplet.py "$b" "$c" "$t" --runs "$OUT/runs" \
        --out "$OUT/scores" 2>&1 | grep -v Warn | head -1 | tee -a "$LOG"
    done
    log "score: done" ;;
  thinned)
    export OMP_NUM_THREADS=8 MKL_NUM_THREADS=8 OPENBLAS_NUM_THREADS=8 NUMBA_NUM_THREADS=8
    pin=(taskset -c 8-15)
    for s in "${WF_SEEDS[@]}"; do
      log "regenerate wf seed $s, thinned members"
      "${pin[@]}" env/matrix/bin/python -I benchmark/sims/wf_clones.py --seed "$s" --visibility 0 0.39 \
        --members thinned >> "$LOG" 2>&1
    done
    for s in "${EXT_SEEDS[@]}"; do
      log "regenerate wf seed $s (extension), thinned member"
      "${pin[@]}" env/matrix/bin/python -I benchmark/sims/wf_clones.py --seed "$s" --visibility 0 \
        --members thinned >> "$LOG" 2>&1
    done
    for s in "${DIFF_SEEDS[@]}"; do
      log "regenerate diffusion seed $s, thinned members"
      "${pin[@]}" env/matrix/bin/python -I benchmark/sims/branching_diffusion.py --seed "$s" --visibility 0 0.59 \
        --members thinned >> "$LOG" 2>&1
    done
    log "thinned: done" ;;
  extension)
    export OMP_NUM_THREADS=8 MKL_NUM_THREADS=8 OPENBLAS_NUM_THREADS=8 NUMBA_NUM_THREADS=8
    mkdir -p "$OUT/extension/scores"
    for s in "${EXT_SEEDS[@]}"; do
      [ -f "$SIMS/wf/wf_M100_K3_r${s}_thinned_s000/manifest.json" ] && continue
      log "generate wf seed $s (extension)"
      taskset -c 8-15 env/matrix/bin/python -I benchmark/sims/wf_clones.py --seed "$s" --visibility 0 >> "$LOG" 2>&1
    done
    ext_members | xargs -P 2 -I{} env DEV_TOOLS="$EXT_TOOLS" bash "$0" member {} >> "$LOG" 2>&1
    ext_members | grep '_base_' | while read -r b; do
      c="${b/_base_/_changed_}"; t="${b/_base_/_thinned_}"
      env/matrix/bin/python -I benchmark/stagec/score_triplet.py "$b" "$c" "$t" --runs "$OUT/runs" \
        --out "$OUT/extension/scores" 2>&1 | grep -v Warn | head -1 | tee -a "$LOG"
    done
    log "extension: done" ;;
  *) echo "usage: bash benchmark/stagec/dev_triplets.sh generate|run|score|thinned|extension" >&2; exit 2 ;;
esac
