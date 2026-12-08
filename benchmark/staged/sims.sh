#!/usr/bin/env bash
# Stage D, the simulations on the confirmation seeds (notes/benchmark/PROTOCOL.md, sections 2.8, 8.3 and 9.3; plan,
# section 36), outside the window. The seeds and levels are the protocol's: Wright-Fisher at s = 0 (hidden), 0.39
# (calibrated) and 1 (higher); the diffusion at v = 0 (hidden), 0.59 (calibrated) and 1 (higher); LineageSim at
# beta = 0 (beside), 0.40 (calibrated) and 0.5 (higher). The calibrated level on seeds 1001-1045 of each generator, the
# hidden level on 1001-1045 in Wright-Fisher and 1001-1010 in the diffusion, and on 1001-1010 the higher levels and
# LineageSim at beta = 0: 230 triplets, 690 datasets.
#   bash benchmark/staged/sims.sh generate    every member, one seed at a time on one 8-core slot (slot.sh under the
#                                             steps' cap of 4 GiB): Wright-Fisher first, then the diffusion, then
#                                             LineageSim; a seed whose members are all written is skipped, so the stage
#                                             can be restarted
#   bash benchmark/staged/sims.sh hidden      claim 3's check: the seven claim entrants at their defaults on the hidden
#                                             level's members (Wright-Fisher 1001-1045, the diffusion 1001-1010) as they
#                                             are generated, three members at a time; then rule 1's remedy on each member
#                                             where the default stopped (benchmark/staged/remedy_needed.py); the
#                                             triplets' scores (benchmark/stagec/score_triplet.py); the check's table
#                                             (benchmark/staged/check_hidden.py: results/benchmark/staged/
#                                             check_hidden.{json,md}); and, beside it with no method, the changed and
#                                             thinned members compared (benchmark/stagec/thinning_compare.py)
#   bash benchmark/staged/sims.sh calibrated  claim 3's other triplets: the seven claim entrants at their defaults on the
#                                             calibrated level of each generator (seeds 1001-1045), and on seeds
#                                             1001-1010 on the higher level of each generator and LineageSim at
#                                             beta = 0; moscot and Waddington-OT, beside, on the calibrated level's
#                                             members of seeds 1001-1010; three members at a time; then rule 1's remedy
#                                             on each member where the default stopped. No triplet is scored here:
#                                             claim 3's scores are made once every run of the claim has finished, its
#                                             runs on real data included (section 9.3; no result of a claim is read
#                                             before then).
#   bash benchmark/staged/sims.sh scores      claim 3's other triplets scored, once every run of the claim is made (the
#                                             matrix complete; the coordinating session's plan of 2026-11-30, its step
#                                             2): each base member of the calibrated stage (the calibrated level of each
#                                             generator, and on 1001-1010 the higher levels and LineageSim at beta = 0)
#                                             by benchmark/stagec/score_triplet.py into <out>/scores/calibrated, every
#                                             triplet scored afresh at each start; each triplet's table goes to
#                                             <out>/scores_calibrated.log only, never to the terminal; a triplet that
#                                             fails is logged by name and the stage ends with exit 1
#   bash benchmark/staged/sims.sh accuracy    the simulations' accuracy runs on the triplets' base members at the
#                                             calibrated level (plan, section 33; hours.py): Slingshot on seeds
#                                             1001-1030 of each generator, three members at a time; moscot and
#                                             Waddington-OT on 1011-1030 (on 1001-1010 their runs are the time tier's,
#                                             made by the calibrated stage); PRESCIENT on 1001-1030, one run at a time
#                                             (section 8.3: GPU runs one at a time, under 4 GB of the GPU's memory in use
#                                             at the start). The claim entrants' runs there are the triplets'. No score.
#   bash benchmark/staged/sims.sh claim1      claim 1's simulations (sections 8.2 and 9.1; hours.py): on the calibrated
#                                             level's base members of Wright-Fisher seeds 1001-1010 and LineageSim seeds
#                                             1001-1030, the five inputs of benchmark/sims/claim1_inputs.py (the 2-D and
#                                             3-D UMAPs on all cells, and one draw of 90%, seed 0, on the principal
#                                             components and on each UMAP), each base member's built in one step on an
#                                             8-core slot; claim 1's four entrants on every input, three inputs at a
#                                             time; then rule 1's remedy on each input where the default stopped
#                                             (benchmark/staged/remedy_input.py). The run on all cells on the principal
#                                             components is the triplet's. L per seed comes from the principal
#                                             components and the 2-D UMAP; the 3-D UMAP is beside. No score.
# Claim 2's simulation condition takes no runs of its own (it reads the base members' runs).
# Runs go through benchmark/stagec/draws_sims.sh, one run per call, and the capped
# wrapper on the three slots, each at its tool's width on simulated data. A run not started for want of memory is made
# on a later pass, every 5 minutes, for up to 6 hours, each wait logged; a member not yet generated is waited for up to
# 12 hours.
# The stop file (<out>/STOP, written by benchmark/staged/evening.sh before a window): each stage looks for it before each
# run and each generation step and starts nothing more; what is going finishes, so no run is cut. The stage is then
# started again with the same command; what is already made is skipped.
# The hold of LineageSim's time tier (notes/benchmark/DEVIATIONS.md, deviation 3): while <out>/HOLD_lineagesim_time_tier
# exists, moscot, Waddington-OT and PRESCIENT are not run on a LineageSim member (each member's other tools run), until
# the correction of the time points they are given. A stage runs in one process at a time: a second start of a stage
# already running exits at once, so a stage can be started beside another and again by a later command.
# The script holds an idle inhibitor while it runs and changes no setting. One line per step in <out>/sims.log.
# A trial on development seeds (never confirmation seeds): STAGED_OUT=<folder outside results/> and STAGED_TRIAL_SEEDS
# ="0 1" generate Wright-Fisher's members of those seeds at s = 0 and 0.39 under that folder and run the hidden or the
# calibrated stage on them alone.
# Never edit this file while a run of it is going: replace it by an atomic rename.
set -uo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
cd "$ROOT"
if [ -z "${STAGED_INHIBITED:-}" ]; then
  exec env STAGED_INHIBITED=1 systemd-inhibit --what=idle --who=scrl2-benchmark \
    --why="the benchmark's stage D, simulations (${1:-})" --mode=block bash "$0" "$@"
fi
unset BENCH_WINDOW
OUT="${STAGED_OUT:-results/benchmark/staged}"
SIMS="$OUT/sims"
RUNS="$OUT/runs"
mkdir -p "$SIMS" "$RUNS" "$OUT/scores/hidden"
LOG="$OUT/sims.log"
PY=env/matrix/bin/python
TOOLS7=(cellrank palantir pba fatecompass statot stemnet scrl)       # claim 3's entrants (section 9)
TIME_TIER=(moscot wot)                                                # beside, on seeds 1001-1010 (plan, section 32)
range() { seq "$1" "$2" | tr '\n' ' '; }
if [ -n "${STAGED_TRIAL_SEEDS:-}" ]; then
  case "$OUT" in results/*|"$ROOT"/results/*) echo "a trial writes outside results/" >&2; exit 2 ;; esac
  WF_SEEDS=($STAGED_TRIAL_SEEDS); WF_HID=($STAGED_TRIAL_SEEDS); DIFF_SEEDS=(); DIFF_HID=(); LS_SEEDS=(); BESIDE=()
  ACC_SEEDS=($STAGED_TRIAL_SEEDS); ACC_REST=($STAGED_TRIAL_SEEDS); C1_WF=($STAGED_TRIAL_SEEDS); C1_LS=()
else
  ACC_SEEDS=($(range 1001 1030)); ACC_REST=($(range 1011 1030)); C1_WF=($(range 1001 1010)); C1_LS=($(range 1001 1030))
  WF_SEEDS=($(range 1001 1045)); WF_HID=($(range 1001 1045)); DIFF_SEEDS=($(range 1001 1045)); DIFF_HID=($(range 1001 1010))
  LS_SEEDS=($(range 1001 1045)); BESIDE=($(range 1001 1010))
fi
log() { echo "$(date '+%F %T')  $*" >> "$LOG"; }
stopped() { [ -e "$OUT/STOP" ]; }
in_list() { local x="$1"; shift; for y in "$@"; do [ "$x" = "$y" ] && return 0; done; return 1; }
levels() {                      # a seed's levels in a generator (section 2.8)
  local g="$1" s="$2"
  case "$g" in
    wf)         if in_list "$s" "${BESIDE[@]}"; then echo "0 0.39 1"; else echo "0 0.39"; fi ;;
    diffusion)  if in_list "$s" "${DIFF_HID[@]}"; then echo "0 0.59 1"; else echo "0.59"; fi ;;
    lineagesim) if in_list "$s" "${BESIDE[@]}"; then echo "0 0.4 0.5"; else echo "0.4"; fi ;;
  esac
}
member_name() {                 # generator, seed, member, level -> the member's folder
  local g="$1" s="$2" m="$3" lv; lv=$(printf '%03d' "$(echo "$4 * 100 / 1" | bc)")
  case "$g" in
    wf)         echo "$SIMS/wf/wf_M100_K3_r${s}_${m}_s${lv}" ;;
    diffusion)  echo "$SIMS/diffusion/diff_K2_r${s}_${m}_v${lv}" ;;
    lineagesim) echo "$SIMS/lineagesim/ls_r${s}_${m}_b${lv}" ;;
  esac
}
generated() {                   # every member of a seed at every one of its levels written (manifest.json is last)
  local g="$1" s="$2" lv m
  for lv in $(levels "$g" "$s"); do for m in base changed thinned; do
    [ -f "$(member_name "$g" "$s" "$m" "$lv")/manifest.json" ] || return 1
  done; done
}
generate_seed() {
  local g="$1" s="$2" script flag
  generated "$g" "$s" && return 0
  case "$g" in
    wf)         script=benchmark/sims/wf_clones.py; flag=--visibility ;;
    diffusion)  script=benchmark/sims/branching_diffusion.py; flag=--visibility ;;
    lineagesim) script=benchmark/sims/lineagesim_clones.py; flag=--beta ;;
  esac
  log "generate $g seed $s, levels $(levels "$g" "$s")"
  bash benchmark/stageb/slot.sh --cap 4 -- "$PY" -I "$script" --seed "$s" $flag $(levels "$g" "$s") \
    --out "$SIMS/$g" >> "$OUT/generate.log" 2>&1 || log "generate $g seed $s: failed (exit $?)"
  generated "$g" "$s" || log "generate $g seed $s: members missing after the step"
}
triplet_members() {             # generator, level, seeds... -> the triplets' members, base, changed, thinned per seed
  local g="$1" lv="$2" s m; shift 2
  for s in "$@"; do for m in base changed thinned; do member_name "$g" "$s" "$m" "$lv"; done; done
}
hidden_members() {
  triplet_members wf 0 "${WF_HID[@]}"
  triplet_members diffusion 0 "${DIFF_HID[@]}"
}
calibrated_members() {          # the calibrated level, then on 1001-1010 the higher levels and LineageSim at beta = 0
  triplet_members wf 0.39 "${WF_SEEDS[@]}"
  triplet_members diffusion 0.59 "${DIFF_SEEDS[@]}"
  triplet_members lineagesim 0.4 "${LS_SEEDS[@]}"
  triplet_members wf 1 "${BESIDE[@]}"
  triplet_members diffusion 1 "${DIFF_HID[@]}"
  triplet_members lineagesim 0.5 "${BESIDE[@]}"
  triplet_members lineagesim 0 "${BESIDE[@]}"
}
accuracy_bases() {              # the calibrated level's base members of the given seeds, in each generator generated
  local s                         # (a trial generates Wright-Fisher's alone)
  for s in "$@"; do member_name wf "$s" base 0.39; done
  [ "${#DIFF_SEEDS[@]}" -gt 0 ] && for s in "$@"; do member_name diffusion "$s" base 0.59; done
  [ "${#LS_SEEDS[@]}" -gt 0 ] && for s in "$@"; do member_name lineagesim "$s" base 0.4; done
  return 0
}
TOOLS_C1=(cellrank palantir pba statot)                               # claim 1's entrants (plan, section 35)
C1_TAGS=("@umap2" "@umap3" "+keep_0.9_0@pca" "+keep_0.9_0@umap2" "+keep_0.9_0@umap3")
claim1_bases() {                # claim 1's seeds: the calibrated level's base members
  local s
  for s in "${C1_WF[@]}"; do member_name wf "$s" base 0.39; done
  [ "${#C1_LS[@]}" -gt 0 ] && for s in "${C1_LS[@]}"; do member_name lineagesim "$s" base 0.4; done
  return 0
}
claim1_inputs() {               # each base member's five inputs, as claim1_inputs.py names them
  local b t
  for b in $(claim1_bases); do for t in "${C1_TAGS[@]}"; do echo "$OUT/claim1_inputs/$(basename "$b")$t"; done; done
}
time_tier_members() {           # moscot and Waddington-OT: the calibrated level's members of seeds 1001-1010
  triplet_members wf 0.39 "${BESIDE[@]}"
  triplet_members diffusion 0.59 "${BESIDE[@]}"
  triplet_members lineagesim 0.4 "${BESIDE[@]}"
}
todo_of() {                     # the tools without a run, or whose run was not started, on a member
  local d="$1"; shift; local t f
  for t in "$@"; do
    f="$RUNS/$(basename "$d")/$t/run_status.json"
    if [ -f "$f" ] && ! grep -q '"verdict": "not started' "$f"; then continue; fi
    echo "$t"
  done
}
run_member() {                  # one member: wait for it, then the given tools one run at a time, passes until every
  local d="$1"; shift; local waited=0 pass=0 todo t       # run has started; nothing more once the stop file is there
  until [ -f "$d/manifest.json" ]; do
    stopped && return 3
    sleep 30; waited=$((waited + 30))
    [ "$waited" -ge 43200 ] && { log "member $(basename "$d"): not generated after 12 hours"; return 1; }
  done
  while :; do
    todo=$(todo_of "$d" "$@" | tr '\n' ' ')
    [ -z "${todo// /}" ] && break
    if [ "$pass" -gt 0 ]; then
      [ "$pass" -ge 72 ] && { log "member $(basename "$d"): $todo not started after 6 hours of waiting"; return 1; }
      log "member $(basename "$d"): $todo not started (memory short); pass $((pass + 1)) in 5 minutes"
      for _ in 1 2 3 4 5 6 7 8 9 10; do stopped && return 3; sleep 30; done
    fi
    for t in $todo; do
      stopped && return 3
      BENCH_SIMS_OUT="$RUNS" bash benchmark/stagec/draws_sims.sh "$d" "$t" >> "$OUT/runs.log" 2>&1 < /dev/null
    done
    pass=$((pass + 1))
  done
}
remedies() {                    # the triplets' base folders (stdin) -> rule 1's remedied runs, made where a default
  local list="$1" b d t                                  # stopped; the caller looks for the stop file after it
  while read -r b; do
    "$PY" -I benchmark/staged/remedy_needed.py "$b" "${b/_base_/_changed_}" "${b/_base_/_thinned_}" --runs "$RUNS" \
      < /dev/null
  done > "$list"
  log "$(wc -l < "$list") remedied runs to make ($list)"
  while read -r d t; do
    stopped && break
    run_member "$d" "$t" < /dev/null || true
  done < "$list"
  return 0
}
stop_here() { log "$1: stopped at the stop file; started again with the same command, it skips what is made"; exit 0; }
only_once() {                   # a stage runs in one process at a time; the lock lasts as long as the stage's processes
  exec 9>"$OUT/.stage_$1.lock"
  flock -n 9 || { log "$1: already running in another process; not started twice"; exit 0; }
}
case "${1:-}" in
  generate)
    only_once generate
    log "generate: start"
    for g in wf diffusion lineagesim; do
      case "$g" in wf) seeds=("${WF_SEEDS[@]}") ;; diffusion) seeds=("${DIFF_SEEDS[@]}") ;; *) seeds=("${LS_SEEDS[@]}") ;; esac
      for s in "${seeds[@]}"; do stopped && stop_here generate; generate_seed "$g" "$s"; done
    done
    log "generate: done" ;;
  member)                       # internal: one member's runs (bash sims.sh member <folder> <tool> ...)
    shift
    if [ -e "$OUT/HOLD_lineagesim_time_tier" ] && [[ "$(basename "$1")" == ls_* ]]; then
      kept=()
      for t in "${@:2}"; do case "$t" in moscot|wot|prescient) ;; *) kept+=("$t") ;; esac; done
      if [ "${#kept[@]}" -lt $(($# - 1)) ]; then
        log "member $(basename "$1"): the time tier held (deviation 3, until the correction of its time points)"
      fi
      [ "${#kept[@]}" -eq 0 ] && exit 0
      set -- "$1" "${kept[@]}"
    fi
    run_member "$@" ;;
  hidden)
    only_once hidden
    log "hidden: start (${#WF_HID[@]} Wright-Fisher seeds, ${#DIFF_HID[@]} diffusion seeds)"
    hidden_members | xargs -P 3 -I{} bash "$0" member {} "${TOOLS7[@]}"
    stopped && stop_here hidden
    log "hidden: the defaults done; rule 1's remedies where a default stopped"
    hidden_members | grep '_base_' | remedies "$OUT/remedies_hidden.txt"
    stopped && stop_here hidden
    log "hidden: scores"
    hidden_members | grep '_base_' | while read -r b; do
      "$PY" -I benchmark/stagec/score_triplet.py "$b" "${b/_base_/_changed_}" "${b/_base_/_thinned_}" --runs "$RUNS" \
        --out "$OUT/scores/hidden" >> "$OUT/scores.log" 2>&1 || log "score $(basename "$b"): failed"
    done
    if [ -n "${STAGED_TRIAL_SEEDS:-}" ]; then wspec="${WF_HID[0]}-${WF_HID[-1]}"; dspec=""
    else wspec="1001-1045"; dspec="--diff-seeds 1001-1010"; fi
    "$PY" -I benchmark/staged/check_hidden.py --scores "$OUT/scores/hidden" --wf-seeds "$wspec" $dspec --out "$OUT" \
      >> "$LOG" 2>&1 || log "the check's table: failed"
    COMPARE_OUT="$OUT" COMPARE_TAG=thinning_compare_hidden "$PY" -I benchmark/stagec/thinning_compare.py \
      $(for s in "${WF_HID[@]}"; do member_name wf "$s" base 0; done) >> "$OUT/compare.log" 2>&1 \
      || log "the comparison with no method: failed"
    log "hidden: done" ;;
  calibrated)
    only_once calibrated
    log "calibrated: start (${#WF_SEEDS[@]}, ${#DIFF_SEEDS[@]} and ${#LS_SEEDS[@]} seeds at the calibrated level; ${#BESIDE[@]} beside)"
    calibrated_members | xargs -P 3 -I{} bash "$0" member {} "${TOOLS7[@]}"
    stopped && stop_here calibrated
    time_tier_members | xargs -P 3 -I{} bash "$0" member {} "${TIME_TIER[@]}"
    stopped && stop_here calibrated
    log "calibrated: the defaults done; rule 1's remedies where a default stopped"
    calibrated_members | grep '_base_' | remedies "$OUT/remedies_calibrated.txt"
    stopped && stop_here calibrated
    log "calibrated: done (no triplet scored: claim 3's scores wait for every run of the claim)" ;;
  scores)
    only_once scores
    mkdir -p "$OUT/scores/calibrated"
    bases=$(calibrated_members | grep '_base_')
    log "scores: start ($(echo "$bases" | grep -c .) triplets of the calibrated stage)"
    failed=0
    for b in $bases; do
      stopped && stop_here scores
      "$PY" -I benchmark/stagec/score_triplet.py "$b" "${b/_base_/_changed_}" "${b/_base_/_thinned_}" --runs "$RUNS" \
        --out "$OUT/scores/calibrated" >> "$OUT/scores_calibrated.log" 2>&1 < /dev/null \
        || { log "score $(basename "$b"): failed"; failed=$((failed + 1)); }
    done
    [ "$failed" = 0 ] || { log "scores: $failed triplets failed"; exit 1; }
    log "scores: done" ;;
  accuracy)
    only_once accuracy
    log "accuracy: start (Slingshot and PRESCIENT on ${#ACC_SEEDS[@]} seeds, moscot and Waddington-OT on ${#ACC_REST[@]})"
    accuracy_bases "${ACC_SEEDS[@]}" | xargs -P 3 -I{} bash "$0" member {} slingshot
    stopped && stop_here accuracy
    accuracy_bases "${ACC_REST[@]}" | xargs -P 3 -I{} bash "$0" member {} moscot wot
    stopped && stop_here accuracy
    accuracy_bases "${ACC_SEEDS[@]}" | xargs -P 1 -I{} bash "$0" member {} prescient     # one GPU run at a time
    stopped && stop_here accuracy
    log "accuracy: done (no score)" ;;
  claim1)
    only_once claim1
    log "claim1: start (${#C1_WF[@]} Wright-Fisher and ${#C1_LS[@]} LineageSim seeds, five inputs each)"
    mkdir -p "$OUT/claim1_inputs"
    for b in $(claim1_bases); do
      stopped && stop_here claim1
      all=1
      for t in "${C1_TAGS[@]}"; do [ -f "$OUT/claim1_inputs/$(basename "$b")$t/manifest.json" ] || all=0; done
      [ "$all" = 1 ] && continue
      log "claim1 inputs: $(basename "$b")"
      bash benchmark/stageb/slot.sh --cap 4 -- "$PY" -I -W ignore benchmark/sims/claim1_inputs.py "$b" \
        "$OUT/claim1_inputs" --seed 0 >> "$OUT/claim1_inputs.log" 2>&1 < /dev/null \
        || log "claim1 inputs $(basename "$b"): failed (exit $?)"
    done
    claim1_inputs | xargs -P 3 -I{} bash "$0" member {} "${TOOLS_C1[@]}"
    stopped && stop_here claim1
    log "claim1: the defaults done; rule 1's remedies where a default stopped"
    for b in $(claim1_bases); do for t in "${C1_TAGS[@]}"; do
      "$PY" -I benchmark/staged/remedy_input.py "$OUT/claim1_inputs/$(basename "$b")$t" "$b" --runs "$RUNS" < /dev/null
    done; done > "$OUT/remedies_claim1.txt"
    log "$(wc -l < "$OUT/remedies_claim1.txt") remedied runs to make ($OUT/remedies_claim1.txt)"
    while read -r d t; do
      stopped && break
      run_member "$d" "$t" < /dev/null || true
    done < "$OUT/remedies_claim1.txt"
    stopped && stop_here claim1
    log "claim1: done (no score)" ;;
  *) echo "usage: bash benchmark/staged/sims.sh generate|hidden|calibrated|scores|accuracy|claim1" >&2; exit 2 ;;
esac
