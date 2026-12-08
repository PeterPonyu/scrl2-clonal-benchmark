#!/usr/bin/env bash
# Item 4 beside the frozen verdicts (notes/benchmark/BESIDE_2026-12-01.md): the timing simulation, as the author
# accepted it. Claim 2's two families (section 2.8) at four visibility levels and three clone depths, seeds 1101-1110,
# the base member alone: 240 datasets, listed by benchmark/beside/timing.py's plan. Outputs under
# results/benchmark/beside/timing/: each member in sims/<name>/, its runs in runs/<name>/<tool>/.
#   generate  each member not yet written, one at a time in an 8-core slot under the steps' cap of 4 GiB
#             (benchmark/stageb/slot.sh --cap 4), as benchmark/staged/sims.sh generates its members: the family's
#             generator with --seed, --visibility, --members base, --later-scale and --name, into sims/; a member
#             whose manifest.json is written (the generator writes it last) is skipped
#   run       claim 2's seven entrants at their defaults on every member, three members at a time, each member's runs
#             one at a time through benchmark/stagec/draws_sims.sh (BENCH_SIMS_OUT=runs/: the capped wrapper on the
#             three slots, each run at its tool's width on simulated data), in passes until each has started, as
#             sims.sh's run_member: a run not started for want of memory is made on a later pass, every 5 minutes, for
#             up to 6 hours, and a member not yet generated is waited for up to 12 hours. Then rule 1's remedies where
#             a default stopped (timing.py remedies: not finished, or no estimate for any of the member's scored
#             cells, as benchmark/staged/remedy_needed.py chooses them on a triplet), made the same way, one at a time
#   plan      the 240 datasets with their parameters (timing.py plan)
#   --dry-run with generate or run: prints what the stage would start and starts nothing (generate: each step's
#             command; run: each default run not made, then the remedies of the members whose seven defaults are made)
# The stop file (results/benchmark/staged/STOP, written by benchmark/staged/evening.sh before a window) is looked for
# before each generation step and each run: nothing more starts, and what is going finishes, so no run is cut. Started
# again with the same command, a stage skips what is made. A stage runs in one process at a time.
# One line per step in results/benchmark/beside/timing/driver.log. The script holds an idle inhibitor while it
# generates or runs and changes no setting. TIMING_OUT and TIMING_STOP name other folders for a dry run alone (the
# tests'); a stage that starts anything always uses the folders above.
#   bash benchmark/beside/timing_sims.sh generate|run|plan [--dry-run]
# Never edit this file while a run of it is going: replace it by an atomic rename.
set -uo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
SELF="$ROOT/benchmark/beside/timing_sims.sh"
cd "$ROOT"
usage() { echo "usage: bash benchmark/beside/timing_sims.sh generate|run|plan [--dry-run]" >&2; exit 2; }
mode="${1:-}"
dry=0
if [ "$mode" != member ]; then
  [ $# -le 2 ] || usage
  case "${2:-}" in --dry-run) dry=1 ;; "") ;; *) usage ;; esac
  case "$mode" in generate|run|plan) ;; *) usage ;; esac
fi
if { [ "$mode" = generate ] || [ "$mode" = run ]; } && [ "$dry" = 0 ] && [ -z "${TIMING_INHIBITED:-}" ]; then
  exec env TIMING_INHIBITED=1 systemd-inhibit --what=idle --who=scrl2-benchmark \
    --why="the timing simulation beside the frozen verdicts ($mode)" --mode=block bash "$SELF" "$@"
fi
unset BENCH_WINDOW
if [ "$dry" = 1 ]; then
  OUT="${TIMING_OUT:-results/benchmark/beside/timing}"
  STOP="${TIMING_STOP:-results/benchmark/staged/STOP}"
else
  OUT=results/benchmark/beside/timing
  STOP=results/benchmark/staged/STOP
fi
SIMS="$OUT/sims"
RUNS="$OUT/runs"
LOG="$OUT/driver.log"
PY=env/matrix/bin/python
TOOLS7=(cellrank palantir pba fatecompass statot stemnet scrl)       # claim 2's entrants (decide.CLAIM23)
log() { [ "$dry" = 1 ] || echo "$(date '+%F %T')  $*" >> "$LOG"; }
stopped() { [ -e "$STOP" ]; }
stop_here() {
  if [ "$dry" = 1 ]; then echo "the stop file ($STOP) is there: $1 starts nothing more"; exit 0; fi
  log "$1: stopped at the stop file; started again with the same command, it skips what is made"; exit 0
}
only_once() {                   # a stage runs in one process at a time; the lock lasts as long as the stage's processes
  exec 9>"$OUT/.stage_$1.lock"
  flock -n 9 || { log "$1: already running in another process; not started twice"; exit 0; }
}
load_plan() {                   # PLAN: the 240 datasets, one tab-separated line each (timing.py's PLAN_COLUMNS)
  local n
  PLAN=$("$PY" -I benchmark/beside/timing.py plan) || { echo "timing.py plan failed" >&2; exit 1; }
  PLAN=$(echo "$PLAN" | grep -v '^#')
  n=$(echo "$PLAN" | grep -c .)
  [ "$n" = 240 ] || { echo "the plan holds $n datasets, not 240" >&2; exit 1; }
}
generate_one() {                # name family level visibility later_scale seed generator
  local name="$1" vis="$4" scale="$5" seed="$6" script="$7" cmd
  [ -f "$SIMS/$name/manifest.json" ] && return 0
  cmd=(bash benchmark/stageb/slot.sh --cap 4 -- "$PY" -I "$script" --seed "$seed" --visibility "$vis"
       --members base --later-scale "$scale" --name "$name" --out "$SIMS")
  if [ "$dry" = 1 ]; then echo "${cmd[*]}"; return 0; fi
  log "generate $name"
  "${cmd[@]}" >> "$OUT/generate.log" 2>&1 < /dev/null || log "generate $name: failed (exit $?)"
  [ -f "$SIMS/$name/manifest.json" ] || log "generate $name: not written after the step"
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
case "$mode" in
  plan)
    "$PY" -I benchmark/beside/timing.py plan ;;
  generate)
    load_plan
    if [ "$dry" = 0 ]; then mkdir -p "$SIMS"; only_once generate; log "generate: start (240 members)"; fi
    while IFS=$'\t' read -r name fam level vis scale seed script; do
      stopped && stop_here generate
      generate_one "$name" "$fam" "$level" "$vis" "$scale" "$seed" "$script"
    done <<< "$PLAN"
    log "generate: done" ;;
  member)                       # internal: one member's runs (bash timing_sims.sh member <folder> <tool> ...)
    shift
    run_member "$@" ;;
  run)
    load_plan
    members=$(echo "$PLAN" | cut -f1 | sed "s|^|$SIMS/|")
    if [ "$dry" = 1 ]; then
      stopped && stop_here run
      for d in $members; do for t in $(todo_of "$d" "${TOOLS7[@]}"); do echo "default $d $t"; done; done
      made=$(for d in $members; do
               [ -f "$d/truth.npz" ] && [ -z "$(todo_of "$d" "${TOOLS7[@]}")" ] && echo "$d"; done)
      if [ -n "$made" ]; then
        "$PY" -I benchmark/beside/timing.py remedies --runs "$RUNS" $made | sed 's/^/remedy /'
      fi
      exit 0
    fi
    mkdir -p "$SIMS" "$RUNS"
    only_once run
    log "run: start (240 members, claim 2's seven entrants)"
    echo "$members" | xargs -P 3 -I{} bash "$SELF" member {} "${TOOLS7[@]}"
    stopped && stop_here run
    log "run: the defaults done; rule 1's remedies where a default stopped"
    "$PY" -I benchmark/beside/timing.py remedies --runs "$RUNS" $members > "$OUT/remedies.txt" 2>> "$LOG"
    log "$(wc -l < "$OUT/remedies.txt") remedied runs to make ($OUT/remedies.txt)"
    while read -r d t; do
      stopped && break
      run_member "$d" "$t" < /dev/null || true
    done < "$OUT/remedies.txt"
    stopped && stop_here run
    log "run: done" ;;
esac
