#!/usr/bin/env bash
# Stage D, one evening of the window (plan, section 36; PROTOCOL.md, section 8.3), on an evening the author named:
# Thursday 26 and Friday 27 November 2026 (relayed by the coordinating session at 02:25 on the 26th), each part opening
# at 21:00.
#   bash benchmark/staged/evening.sh <scale|timed|further> <resume list>
# The further part (notes/benchmark/DEVIATIONS.md, deviation 1 and correction C11) on the night the coordinating session
# plans (FURTHER_DATES; the author's laptop is always on, so no date is asked of the author: the coordinating session's
# ruling of 2026-11-29), at rest at 22:30 and opening at 23:00, so that the machine is quiet; its evening is started only
# once every other driver of the benchmark has ended, so that nothing waits behind the stop file after the window.
# 1. At 20:30 the stop file is written (results/benchmark/staged/STOP). Every driver of stage D outside the window looks
#    for it before each run or step and starts nothing more; what is going finishes, so no run is cut.
# 2. It waits until no driver of the benchmark is running (benchmark/stagec/machine_state.py drivers), and until 21:00.
# 3. BENCH_WINDOW=1 bash benchmark/stagec/window.sh <part>: the part's opening checks (no other run of the benchmark, the
#    other study's jobs gone at their own boundary within 15 minutes, at least 40 GiB available) and its runs, one at a
#    time. If the part stops with a run refused or before its first run, it is tried again every 15 minutes, at most 8
#    times; the runs already made are not made again (benchmark/staged/run_real.sh).
# 4. The stop file is removed, and each line of <resume list> (a command run from the repository; '#' lines are
#    comments) is started again in the background, its output appended to results/benchmark/staged/resume.log. The
#    drivers skip what is already made.
# It never runs on another date than the named evenings (the further part's: the planned nights), and sets
# BENCH_WINDOW=1 only for the window's own command.
# Test settings, honoured only where EVENING_DIR is not results/benchmark/staged (a test's own folder): EVENING_REST,
# EVENING_OPEN (HH:MM[:SS]), EVENING_DATES, EVENING_WINDOW (a command run in place of the window), EVENING_DRIVERS (a
# command run in place of the check for other drivers), EVENING_POLL_S and EVENING_RETRY_S (seconds).
# The script holds an idle inhibitor while it runs and changes no setting. One line per step in <dir>/evening.log.
# Never edit this file while a run of it is going: replace it by an atomic rename.
set -uo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
cd "$ROOT"
PART="${1:-}"; RESUME="${2:-}"
case "$PART" in scale|timed|further) ;; *) echo "usage: bash benchmark/staged/evening.sh <scale|timed|further> <resume list>" >&2; exit 2 ;; esac
[ -n "$RESUME" ] && [ -f "$RESUME" ] || { echo "evening: no resume list '$RESUME'" >&2; exit 2; }
PROD="$ROOT/results/benchmark/staged"
DIR="${EVENING_DIR:-$PROD}"; case "$DIR" in /*) ;; *) DIR="$ROOT/$DIR" ;; esac
REST=20:30; OPEN=21:00; DATES="2026-11-26 2026-11-27"; POLL=60; RETRY=900; WINDOW=""; DRIVERS=""
FURTHER_DATES="2026-11-30"                      # the further part's nights, set when the coordinating session plans one:
                                                # Monday 30 November 2026, by day: all its rows (its plan of 2026-11-30,
                                                # rest 04:45, open 05:00); then larry/slingshot and larry/moscot at
                                                # 49,116 cells made again alone (its rulings 1 and 2 of 2026-11-30;
                                                # WINDOW_RUNLIST=results/benchmark/matrix/window_again.tsv)
case "$PART" in further) REST=16:00; OPEN=16:15; DATES="$FURTHER_DATES" ;; esac
if [ "$DIR" != "$PROD" ]; then                  # a test's own folder: its settings
  REST="${EVENING_REST:-$REST}"; OPEN="${EVENING_OPEN:-$OPEN}"; DATES="${EVENING_DATES:-$DATES}"
  POLL="${EVENING_POLL_S:-$POLL}"; RETRY="${EVENING_RETRY_S:-$RETRY}"; WINDOW="${EVENING_WINDOW:-}"
  DRIVERS="${EVENING_DRIVERS:-}"
fi
today=$(date +%F)
case " $DATES " in *" $today "*) ;; *) echo "evening: $today is not an evening the author named or a night planned ($PART: ${DATES:-none})" >&2; exit 2 ;; esac
if [ -z "${EVENING_INHIBITED:-}" ]; then
  exec env EVENING_INHIBITED=1 systemd-inhibit --what=idle --who=scrl2-benchmark \
    --why="the benchmark's evening ($PART)" --mode=block bash "$0" "$@"
fi
mkdir -p "$DIR"
STOP="$DIR/STOP"; LOG="$DIR/evening.log"
MS="env/matrix/bin/python -I benchmark/stagec/machine_state.py"
log() { echo "$(date '+%F %T')  $*" >> "$LOG"; }
until_time() { local t; t=$(date -d "$today $1" +%s); while [ "$(date +%s)" -lt "$t" ]; do sleep "$POLL"; done; }
power=$(cat /sys/class/power_supply/A*/online 2>/dev/null | head -1)
log "evening ($PART): started; rest at $REST, open at $OPEN; on mains power: ${power:-unknown}; resume list $RESUME"

until_time "$REST"
touch "$STOP"
log "the stop file written ($STOP): the outside drivers start nothing more"
waited=0
others_running() {
  if [ -n "$DRIVERS" ]; then others=$(bash -c "$DRIVERS" < /dev/null); return $?; fi
  others=$($MS drivers --exclude $$ "$(ps -o ppid= -p $$ | tr -d ' ')")
}
until others_running; do
  [ $((waited % 600)) -eq 0 ] && log "waiting for the outside runs to finish: $(echo "$others" | tr '\n' ';' | cut -c1-300)"
  sleep "$POLL"; waited=$((waited + POLL))
done
log "no driver of the benchmark running"
until_time "$OPEN"

tries=0
while :; do
  tries=$((tries + 1))
  log "the window's part '$PART': try $tries"
  if [ -n "$WINDOW" ]; then bash -c "$WINDOW" < /dev/null >> "$LOG" 2>&1; rc=$?
  else BENCH_WINDOW=1 bash benchmark/stagec/window.sh "$PART" < /dev/null >> "$LOG" 2>&1; rc=$?; fi
  log "the window's part '$PART' ended (exit $rc)"
  case "$rc" in
    0) break ;;
    3|4|5|6) if [ "$tries" -ge 8 ]; then log "not tried again: 8 tries"; break; fi
             log "tried again in $((RETRY / 60)) minutes"; sleep "$RETRY" ;;
    *) log "not tried again (exit $rc)"; break ;;
  esac
done

rm -f "$STOP"
log "the stop file removed; the outside drivers resumed:"
while IFS= read -r line; do
  case "$line" in ''|'#'*) continue ;; esac
  setsid nohup bash -c "cd '$ROOT' && $line" >> "$DIR/resume.log" 2>&1 < /dev/null &
  log "  started (pid $!): $line"
done < "$RESUME"
log "evening ($PART): done"
