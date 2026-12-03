#!/usr/bin/env bash
# The matrix's one window (plan, sections 28 and 29; PROTOCOL.md, section 8.3), run as two parts on two evenings that
# the author names:
#   BENCH_WINDOW=1 bash benchmark/stagec/window.sh timed   the runs whose time is a result: the accuracy runs at the
#                                                           defaults, in both arms, and tier 1b's (about 4.1 hours)
#   BENCH_WINDOW=1 bash benchmark/stagec/window.sh scale   the runs at 49,116 cells on four datasets, under the 32 GiB
#                                                           cap (about 6.1 hours)
#   BENCH_WINDOW=1 bash benchmark/stagec/window.sh further the further part (notes/benchmark/DEVIATIONS.md, deviation 1
#                                                           and correction C11): the runs over their time limit while
#                                                           sharing, made again alone, and those that need the 32 GiB
#                                                           cap (its list by benchmark/staged/window_further.py)
# Each part reads its run list, results/benchmark/matrix/window_<part>.tsv (tab-separated: run_id, cap_gib, command;
# '#' lines are comments), written with the matrix's run list after the protocol is fixed, and runs its rows in order,
# one at a time and alone (every run holds every slot: BENCH_ALONE=1, benchmark/stageb/slots.sh), each pinned to 8 cores
# at 8 threads. A row starts under its scheduling cap; a run stopped at a
# cap below 32 GiB is not a result and is repeated under the next cap; a run that is refused (not started) stops the
# part there, with a line in the log. One line per run in results/benchmark/stagec/window.log.
# The opening (benchmark/stagec/machine_state.py: exact arguments, never a pattern over command lines):
#   1. no benchmark driver running besides this window (a shell whose own script argument is one of them);
#   2. the other long jobs on this machine stop themselves at their next unit boundary once this window is open (they
#      look for a shell running this script): wait for them to leave, up to 15 minutes, sending them no signal;
#   3. available memory at least the 40 GiB a heavy run needs (its 32 GiB cap plus 8 GiB).
# Each failure stops the window before anything is started, with a message in the log. The script holds an idle
# inhibitor (systemd-inhibit) while it runs and changes no setting.
# Never edit this file while a run of it is going: replace it by an atomic rename.
set -uo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
cd "$ROOT"
PART="${1:-}"
case "$PART" in timed|scale|further) ;; *) echo "usage: BENCH_WINDOW=1 bash benchmark/stagec/window.sh <timed|scale|further>" >&2; exit 2 ;; esac
[ "${BENCH_WINDOW:-0}" = 1 ] || { echo "the window's runs start only in a window the author names: BENCH_WINDOW=1" >&2; exit 2; }
LIST="${WINDOW_RUNLIST:-results/benchmark/matrix/window_$PART.tsv}"
[ -f "$LIST" ] || { echo "no run list $LIST: it is written with the matrix's run list, after the protocol is fixed" >&2; exit 2; }
if [ -z "${WINDOW_INHIBITED:-}" ]; then
  exec env WINDOW_INHIBITED=1 systemd-inhibit --what=idle --who=scrl2-benchmark --why="the benchmark's window ($PART)" \
    --mode=block bash "$0" "$@"
fi
LOG="${WINDOW_LOG:-results/benchmark/stagec/window.log}"
MS="env/matrix/bin/python -I benchmark/stagec/machine_state.py"
STUDY="${WINDOW_STUDY_DIR:-/home/zeyufu/Desktop/labs/active/scrl3-design/code}"
parent=$(ps -o ppid= -p $$ | tr -d ' ')       # systemd-inhibit, which ran this shell
if ! others=$($MS drivers --exclude $$ "$parent"); then
  printf 'other benchmark runs are going: the window needs the machine to itself:\n%s\n' "$others" >&2; exit 3
fi
export BENCH_WINDOW=1
echo "$(date '+%F %T')  window opened (part $PART, $LIST)" >> "$LOG"
if ! $MS wait-study "$STUDY" --timeout "${WINDOW_WAIT_S:-900}" --log "$LOG" > /dev/null; then
  echo "stopped: the other study's job is still running after the wait (see $LOG); nothing was started" >&2; exit 5
fi
if ! mem=$($MS memory --min-gib "${WINDOW_MIN_GIB:-40}"); then
  echo "$(date '+%F %T')  stopped at the opening: $mem; nothing was started" >> "$LOG"
  echo "stopped at the opening: $mem; nothing was started" >&2; exit 6
fi
echo "$(date '+%F %T')  opening checks passed: $mem" >> "$LOG"
[ "${WINDOW_OPENING_ONLY:-0}" = 1 ] && { echo "opening checks passed: $mem (opening only: nothing started)"; exit 0; }
export BENCH_SLOTS_USED=1 BENCH_ALONE=1       # alone: every run holds every slot, on the first slot's 8 cores

next_cap() { case "$1" in 4) echo 8 ;; 8) echo 12 ;; *) echo 32 ;; esac; }
n=0
while IFS=$'\t' read -r run_id cap cmd; do
  case "$run_id" in ''|'#'*|run_id) continue ;; esac
  n=$((n + 1))
  while :; do
    # each command reads /dev/null, never the run list that feeds this loop (a command reading its input would
    # otherwise take the rows after its own, and they would not run)
    out=$(BENCH_CAP_GIB="$cap" bash -c "$cmd" 2>&1 < /dev/null)
    verdict=$(echo "$out" | grep -o '"verdict": "[^"]*"' | tail -1 | cut -d'"' -f4)
    printf '%s  %-40s cap %s GiB: %s; %s\n' "$(date '+%F %T')" "$run_id" "$cap" "${verdict:-no verdict (driver error)}" \
      "$(echo "$out" | grep -o '"elapsed": "[^"]*"' | tail -1 | cut -d'"' -f4)" >> "$LOG"
    if [[ "$verdict" == "stopped at the scheduling cap"* ]] && [ "$cap" != 32 ]; then cap=$(next_cap "$cap"); continue; fi
    if [ -z "$verdict" ] || [[ "$verdict" == "not started"* ]]; then
      echo "$(date '+%F %T')  stopped: refused or failed at $run_id; the rest of the part is not started" >> "$LOG"
      exit 4
    fi
    break
  done
done < "$LIST"
echo "$(date '+%F %T')  window closed (part $PART): $n runs made" >> "$LOG"
