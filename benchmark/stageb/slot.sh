#!/usr/bin/env bash
# Run a step that builds inputs (prepare.py) or generates simulated datasets in one of the machine's run slots
# (benchmark/stageb/slots.sh; PROTOCOL.md, section 8.3), so that it counts against the same three slots and the same
# budget of caps as the runs: an 8-core slot, whatever BENCH_CORES holds, under the step's scheduling cap, which is
# counted against the 28 GiB like a run's and is its memory limit (a transient scope, no swap), pinned to the slot's
# cores with the fixed number of threads.
#   bash benchmark/stageb/slot.sh --cap <4|8|12> -- <command ...>          one slot
#   bash benchmark/stageb/slot.sh --all --cap <4|8|12|32> -- <command ...> every slot, alone on the machine (32 GiB only
#                                                                          in a window named by the author)
# The drivers give their steps 4 GiB, which holds 1.2 times the largest peak these steps reached on the discovery data
# and the development seeds (2.9 GiB, the culture's input of 44,204 cells; 1.4 GiB for a simulated member). A step
# starts only while the available memory is at least its cap plus 8 GiB, as a run does: once it holds its slot it
# checks, and otherwise gives the slot back and waits, trying again every 15 seconds for up to two hours, after which it
# is not started (exit 75). A step killed at its own memory limit (the journal's out-of-memory record for its scope,
# with the scope's peak at the cap) is repeated under the next cap (4, 8, 12 GiB), as a run is; a step killed at 12 GiB
# stops (the 32 GiB cap needs the window), and a kill from outside the step is not repeated. A cap that is missing or
# not one of these is refused (exit 2), and the 32 GiB cap outside a window is refused before any slot is taken
# (exit 75). The command's arguments reach it as written (systemd-run's expansion of $VAR is turned off).
# SLOT_TEST_MIB_PER_GIB (each GiB of the cap that many MiB of memory limit), SLOT_TEST_AVAIL_KB (the available memory
# read) and SLOT_TEST_WAIT_S (the longest wait) serve only the tests: they are honoured only where SLOT_DIR names a
# folder of the test's own, never the machine's slots in results/benchmark/gate1b.
# Replace this file only by an atomic rename (write a new file, then mv): bash reads a running script from the file.
set -uo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
PROD="$ROOT/results/benchmark/gate1b"
testing=0
if [ -n "${SLOT_DIR:-}" ] && [ "$(cd "$SLOT_DIR" 2>/dev/null && pwd)" != "$PROD" ]; then testing=1; fi
. "$ROOT/benchmark/stageb/slots.sh"
all=0; cap=""
while [ $# -gt 0 ]; do
  case "$1" in
    --all) all=1; shift ;;
    --cap) cap="${2:-}"; if [ $# -ge 2 ]; then shift 2; else shift; fi ;;
    --) shift; break ;;
    *) break ;;
  esac
done
case "$cap" in
  4|8|12) ;;
  32) [ "$all" = 1 ] || { echo "slot.sh: the 32 GiB cap takes every slot: --all --cap 32" >&2; exit 2; } ;;
  *) echo "slot.sh: a step takes its slot under its scheduling cap: --cap 4, 8 or 12 (--all --cap 32 in a window)" >&2
     exit 2 ;;
esac
[ $# -gt 0 ] || { echo "slot.sh: no command" >&2; exit 2; }
if [ "$cap" = 32 ] && [ "${BENCH_WINDOW:-0}" != 1 ]; then
  echo "slot.sh: not started: a step under the 32 GiB cap outside a window named by the author" >&2; exit 75
fi
next_cap() { case "$1" in 4) echo 8 ;; 8) echo 12 ;; *) echo "" ;; esac; }
limit_of() {                      # the memory limit of cap $1 (GiB), or the test's smaller one in a test's own slots
  if [ "$testing" = 1 ] && [ -n "${SLOT_TEST_MIB_PER_GIB:-}" ]; then echo "$(($1 * SLOT_TEST_MIB_PER_GIB))M"
  else echo "${1}G"; fi
}
avail_kb() {
  if [ "$testing" = 1 ] && [ -n "${SLOT_TEST_AVAIL_KB:-}" ]; then echo "$SLOT_TEST_AVAIL_KB"
  else awk '/^MemAvailable:/ {print $2}' /proc/meminfo; fi
}
WAIT_MAX=7200; [ "$testing" = 1 ] && WAIT_MAX="${SLOT_TEST_WAIT_S:-7200}"
attempt() {                       # one attempt under cap $1 in scope $2, in a subshell: its slot is released when it exits
  local c="$1" unit="$2"; shift 2
  ( BENCH_CORES=8                 # a step takes an 8-core slot, on its first 8 cores
    if [ "$all" = 1 ]; then acquire_all_slots "$c"; else acquire_slot "$c"; fi
    [ "$(avail_kb)" -ge $((c * 1048576 + 8388608)) ] || exit 76     # the memory a step needs: give the slot back
    exec systemd-run --user --scope --unit="$unit" -q --expand-environment=no -p MemoryMax="$(limit_of "$c")" \
      -p MemorySwapMax=0 taskset -c "$(slot_cpus)" "$@" )
}
killed_at_cap() {                 # the scope's own out-of-memory kill, its peak at the limit (run_capped.sh's reading)
  local unit="$1" since="$2" limit="$3" journal peak pb lb
  for _ in $(seq 1 30); do
    journalctl --user -u "$unit.scope" --since "$since" --no-pager -o cat 2>/dev/null | grep -q "memory peak" && break
    sleep 0.1
  done
  journal=$(journalctl --user -u "$unit.scope" --since "$since" --no-pager -o cat 2>/dev/null | tail -5)
  echo "$journal" | grep -qi "oom" || return 1
  peak=$(echo "$journal" | grep -o '[0-9.]*[KMGT]\{0,1\} memory peak' | tail -1 | awk '{print $1}')
  [ -n "$peak" ] || return 1
  to_bytes() { awk -v v="$1" 'BEGIN { u = substr(v, length(v)); n = v + 0;
    m = (u == "K") ? 1024 : (u == "M") ? 1048576 : (u == "G") ? 1073741824 : (u == "T") ? 1099511627776 : 1;
    printf "%.0f", n * m }'; }
  pb=$(to_bytes "$peak"); lb=$(to_bytes "$limit")
  [ "$pb" -ge $((lb / 100 * 95)) ]
}
waited=0
while :; do
  unit="bench-step-$(date +%Y%m%d-%H%M%S)-$$-$RANDOM"
  started=$(date '+%F %T')
  attempt "$cap" "$unit" "$@"; rc=$?
  if [ "$rc" = 76 ]; then                          # too little memory available: wait without holding a slot
    if [ "$waited" -ge "$WAIT_MAX" ]; then
      echo "slot.sh: not started: available memory below the cap of $cap GiB plus 8 GiB for $waited s" >&2; exit 75
    fi
    step_wait=$([ "$testing" = 1 ] && echo 1 || echo 15)
    sleep "$step_wait"; waited=$((waited + step_wait)); continue
  fi
  if [ "$rc" = 137 ] && killed_at_cap "$unit" "$started" "$(limit_of "$cap")"; then
    nxt=$(next_cap "$cap")
    if [ -n "$nxt" ]; then                         # killed at its own limit: not a result, repeated under the next cap
      echo "slot.sh: the step was killed at its cap of $cap GiB; repeated under $nxt GiB" >&2
      cap="$nxt"; continue
    fi
    echo "slot.sh: the step was killed at its cap of $cap GiB; a larger cap needs the window" >&2
  elif [ "$rc" = 137 ]; then
    echo "slot.sh: the step was killed, not at its memory limit (no out-of-memory record at its cap): not repeated" >&2
  fi
  exit "$rc"
done
