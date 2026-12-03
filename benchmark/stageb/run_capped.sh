#!/usr/bin/env bash
# One capped run of one entrant (notes/benchmark/PROTOCOL.md, section 8.3).
#   bash benchmark/stageb/run_capped.sh <tool> -- <command ...>
# - the scheduling cap (BENCH_CAP_GIB, required): 4, 8 or 12 GiB for a run outside the window, the smallest that holds
#   1.2 times its expected peak (the driver chooses it from benchmark/stageb/matrix_size.py), or 32 GiB for a run in the
#   window. A run under 4, 8 or 12 GiB takes one run slot (benchmark/stageb/slots.sh) and is pinned to its slot's
#   first 2, 4 or 8 cores (BENCH_CORES; when it is not set, the tool's width, benchmark/stageb/widths.sh, on simulated
#   data where BENCH_DATASET is "sim", and 8 cores in a window); it starts only while available memory is at least its
#   cap plus 8 GiB, else it
#   is recorded as not started (exit 75), which is not a result. A run stopped at one of these caps is not a result
#   either: it is repeated under the next cap. A run under the 32 GiB cap takes every slot, so it runs alone, and
#   starts only inside a window named by the author (BENCH_WINDOW=1) with at least 40 GiB available (32 plus 8).
#   BENCH_HEAVY=1 without BENCH_CAP_GIB is the 32 GiB cap; a run with neither is refused (exit 2). On the rented box
#   alone (root beside /root/bench/out/.box), a cap above 32 GiB, a whole number, is accepted for the runs beside the
#   verdicts at a dataset's true size (DEVIATIONS A15); it follows the 32 GiB cap's rules. Every run has 8
#   threads (OMP, MKL, OpenBLAS, numba, R);
# - 30 minutes wall-clock (timeout, then SIGKILL 30 s later if the run ignores SIGTERM), and the memory cap with no
#   swap, in a named transient scope, so only this run can be killed;
# - the verdict reads the scope's own result from the user journal, not from the exit code alone: an out-of-memory
#   kill is called the cap's only when the scope's memory peak reached the cap (else a system-wide kill below it is
#   named as such, and is a fault of the machine, not a result);
# - elapsed time and the largest process's peak resident memory from GNU time, and the scope's memory peak (every
#   process of the run) from the journal;
# - an earlier run's folder of the same name is moved aside to <tool>_run<k>_superseded before the run, after the
#   lock is taken, so no shares of an earlier run can be read as this run's; a not-started record goes to
#   <tool>_run<k>_not_started when the folder holds an earlier run, so that run is not displaced;
# - the machine's state at the start, after the lock is taken: available memory, swap in use, and the session's memory
#   pressure (the user service's memory.pressure, some and full, avg10 and avg60; systemd-oomd acts on it).
# Writes <BENCH_RUN_DIR or results/benchmark/stageb/include>/<tool>/run.log, time.txt and run_status.json.
# BENCH_TEST_MEMMAX, BENCH_TEST_TIMEOUT and BENCH_TEST_LOCK serve only to test the wrapper itself (the last is read
# only for a tool named wrapper_test*, so a stray export cannot escape the shared lock). BENCH_TIME_LIMIT, in seconds,
# replaces the 30 minutes where it is set; only the rented machine's kit (benchmark/box/) sets it, and the protocol's runs
# do not use that kit.
# systemd-run expands ${...} in the command's arguments: pass such text through a script, not on the command line.
# Replace this file only by an atomic rename (write a new file, then mv): bash reads a running script from the file.
set -uo pipefail
tool="$1"; shift; [ "${1:-}" = "--" ] && shift
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
OUT="${BENCH_RUN_DIR:-$ROOT/results/benchmark/stageb/include}/$tool"                    # BENCH_RUN_DIR: the dry run
mkdir -p "$(dirname "$OUT")"
case "$tool" in wrapper_test*) [ -n "${BENCH_TEST_LOCK:-}" ] && SLOT_DIR="$(dirname "$BENCH_TEST_LOCK")" ;; esac
. "$ROOT/benchmark/stageb/slots.sh"
. "$ROOT/benchmark/stageb/widths.sh"
# The run's width (section 8.3), unless BENCH_CORES names one: in a window 8 cores, alone; otherwise its tool's.
if [ -z "${BENCH_CORES:-}" ]; then
  if [ "${BENCH_WINDOW:-0}" = 1 ]; then BENCH_CORES=8; else BENCH_CORES=$(width_for "$tool" "${BENCH_DATASET:-}"); fi
  export BENCH_CORES
fi
capg="${BENCH_CAP_GIB:-}"
[ -z "$capg" ] && [ "${BENCH_HEAVY:-}" = 1 ] && capg=32      # the window's cap
on_the_box() {   # the rented box: root beside its marker, which up.sh writes (benchmark/box/; never on the laptop)
  case "$tool" in
    wrapper_test*) [ -n "${BENCH_TEST_BOX_MARKER:-}" ] && { [ -f "$BENCH_TEST_BOX_MARKER" ]; return; } ;;
  esac
  [ "$(id -u)" = 0 ] && [ -f /root/bench/out/.box ]
}
on_local_l20() {
  [ "${BENCH_LOCAL_L20:-0}" = 1 ] || return 1
  case "${BENCH_LOCAL_L20_MAX_GIB:-}" in
    ''|*[!0-9]*) return 1 ;;
  esac
  [ "$BENCH_LOCAL_L20_MAX_GIB" -gt 32 ]
}
case "$capg" in 4|8|12|32) ;;
  '') echo "run_capped: a run starts under its scheduling cap: set BENCH_CAP_GIB to 4, 8 or 12 (32 in the window)" >&2
      exit 2 ;;
  *) # Beside the verdicts only (notes/benchmark/DEVIATIONS.md, A15): on the rented box, a whole number of GiB above 32
     # for a run at a dataset's true size (benchmark/beside/box_run.sh). The protocol's runs keep 4, 8, 12 and 32.
     if ! { [[ "$capg" =~ ^[1-9][0-9]*$ ]] && [ "$capg" -gt 32 ] \
            && { on_the_box || { on_local_l20 && [ "$capg" -le "$BENCH_LOCAL_L20_MAX_GIB" ]; }; }; }; then
       echo "run_capped: BENCH_CAP_GIB must be 4, 8, 12 or 32 (PROTOCOL.md, section 8.3); above 32 only on a registered box or an explicitly bounded local L20 reservation" >&2
       exit 2
     fi ;;
esac
heavy=$([ "$capg" -ge 32 ] && echo 1 || echo 0)    # 32, or a box cap above it: the window's rule, alone
# A run under the 32 GiB cap, and every run of the window (BENCH_ALONE=1, set by benchmark/stagec/window.sh), holds
# every slot: alone on the machine. Any other run takes one slot, within the budget of the caps in progress (slots.sh).
alone=$([ "$heavy" = 1 ] || [ "${BENCH_ALONE:-0}" = 1 ] && echo 1 || echo 0)
mem="${BENCH_TEST_MEMMAX:-${capg}G}"                         # the scheduling cap (section 8.3)
machine_now() {                          # the machine's state now: available memory, swap in use, memory pressure
  avail_kb=$(awk '/^MemAvailable:/ {print $2}' /proc/meminfo)
  swap_used_kb=$(awk '/^SwapTotal:/ {t = $2} /^SwapFree:/ {f = $2} END {print t - f}' /proc/meminfo)
  psi="/sys/fs/cgroup/user.slice/user-$(id -u).slice/user@$(id -u).service/memory.pressure"
  pressure=$( [ -r "$psi" ] && awk '{printf "%s%s avg10 %s avg60 %s", (NR > 1 ? "; " : ""), $1,
              substr($2, 7), substr($3, 7)}' "$psi" || echo unknown)
  machine="\"mem_available_kb\": ${avail_kb:-null}, \"swap_used_kb\": ${swap_used_kb:-null}, \"session_memory_pressure\": \"$pressure\""
}
not_started() {                          # $1: why. The record of a run not started (exit 75), which is not a result
  local rec="$OUT" k
  if [ -e "$OUT/run_status.json" ]; then
    k=1; while [ -e "${OUT}_run${k}_not_started" ]; do k=$((k + 1)); done
    rec="${OUT}_run${k}_not_started"
  fi
  mkdir -p "$rec"
  cat > "$rec/run_status.json" <<EOF
{"tool": "$tool", "exit_code": 75, "verdict": "$1", "elapsed": "0:00", "max_rss_kb": null,
 "started": "$(date '+%F %T')", "heavy": $heavy, $machine,
 "scheduling_cap_gib": ${capg:-null},
 "limits": "a run under the 32 GiB cap starts only in a window named by the author; every run only with available memory of at least its cap ($mem) plus 8 GiB"}
EOF
  cat "$rec/run_status.json"
  exit 75
}
# A run under the 32 GiB cap starts only inside a window named by the author: outside one it is refused before it
# takes any slot, so it holds none while it is refused.
if [ "$heavy" = 1 ] && [ "${BENCH_WINDOW:-0}" != 1 ]; then
  machine_now; not_started "not started: a run under the 32 GiB cap outside a window named by the author"
fi
if [ "$alone" = 1 ]; then acquire_all_slots "$capg"; else acquire_slot "$capg"; fi
cpus=$(slot_cpus)
# The time limit: 30 minutes (section 8.3). BENCH_TEST_TIMEOUT serves only the wrapper's own tests.
lim="${BENCH_TEST_TIMEOUT:-${BENCH_TIME_LIMIT:-1800}}"
machine_now                              # the machine at the start, once the slot is taken
cap_kb=$(awk -v v="$mem" 'BEGIN { u = substr(v, length(v)); n = v + 0;
  m = (u == "K") ? 1 : (u == "M") ? 1024 : (u == "G") ? 1048576 : (u == "T") ? 1073741824 : 1 / 1024;
  printf "%.0f", n * m }')
if [ "$heavy" = 1 ] && [ "${avail_kb:-0}" -lt $((cap_kb + 8388608)) ]; then
  not_started "not started: machine busy ($((avail_kb / 1048576)) GiB available, below the cap plus 8 GiB)"
elif [ "${avail_kb:-0}" -lt $((cap_kb + 8388608)) ]; then
  not_started "not started: machine busy ($((avail_kb / 1048576)) GiB available, below the scheduling cap $mem plus 8 GiB)"
fi
if [ -e "$OUT/run_status.json" ]; then
  k=1; while [ -e "${OUT}_run${k}_superseded" ]; do k=$((k + 1)); done
  mv "$OUT" "${OUT}_run${k}_superseded"
fi
mkdir -p "$OUT"
unit="bench-$tool-$(date +%Y%m%d-%H%M%S)-$$"
started=$(date '+%F %T')
/usr/bin/time -v -o "$OUT/time.txt" \
  systemd-run --user --scope --unit="$unit" -q -p MemoryMax="$mem" -p MemorySwapMax=0 \
  taskset -c "$cpus" timeout -k 30 "$lim" "$@" > "$OUT/run.log" 2>&1
rc=$?
finished=$(date '+%F %T')
el=$(grep -m1 "Elapsed (wall clock)" "$OUT/time.txt" | awk '{print $NF}')
rss=$(grep -m1 "Maximum resident set size" "$OUT/time.txt" | awk '{print $NF}')
# The journal tail goes into a JSON string: tabs and newlines to spaces, other control characters dropped, backslashes
# escaped, double quotes to single (a command line with escapes otherwise made run_status.json unreadable).
for _ in $(seq 1 30); do                 # the scope's "memory peak" line can reach the journal a moment late: wait for
  journalctl --user -u "$unit.scope" --since "$started" --no-pager -o cat 2>/dev/null | grep -q "memory peak" && break
  sleep 0.1                              # it up to 3 s, as before, but stop as soon as it is there
done
journal=$(journalctl --user -u "$unit.scope" --since "$started" --no-pager -o cat 2>/dev/null | tail -5 | tr '\t\n' '  ' |
          tr -d '\000-\037' | sed -e 's/\\/\\\\/g' | tr '"' "'")
peak=$(echo "$journal" | grep -o '[0-9.]*[KMGT]\{0,1\} memory peak' | tail -1 | awk '{print $1}')
to_bytes() { awk -v v="$1" 'BEGIN { u = substr(v, length(v)); n = v + 0;
  m = (u == "K") ? 1024 : (u == "M") ? 1048576 : (u == "G") ? 1073741824 : (u == "T") ? 1099511627776 : 1;
  printf "%.0f", n * m }'; }
peak_b=$( [ -n "$peak" ] && to_bytes "$peak" || echo 0 )
cap_b=$(to_bytes "$mem")
el_s=$(echo "${el:-0}" | awk -F: '{s = 0; for (i = 1; i <= NF; i++) s = s * 60 + $i; printf "%d", s}')
over_time=$([ "$rc" -eq 124 ] || { [ "$rc" -eq 137 ] && [ "$el_s" -ge "$lim" ]; } && echo 1 || echo 0)
if [ "$rc" -eq 0 ]; then verdict="finished"
elif echo "$journal" | grep -qi "oom"; then
  if [ "$peak_b" -ge $((cap_b / 100 * 95)) ] && [ -n "$capg" ] && [ "$heavy" != 1 ]; then
    verdict="stopped at the scheduling cap of $mem: not a result; repeated under the next cap"
  elif [ "$peak_b" -ge $((cap_b / 100 * 95)) ]; then verdict="killed by the memory limit (journal: OOM at the cap)"
  else verdict="killed by an out-of-memory kill below the cap (journal: OOM; scope peak ${peak:-unknown})"; fi
elif [ "$over_time" = 1 ]; then          # 124: stopped by SIGTERM; 137 at the limit: killed 30 s after ignoring it
  verdict=$([ "$lim" = 1800 ] && echo "exceeded 30 minutes" || echo "exceeded ${lim} s (the time limit)")
elif [ "$rc" -eq 137 ]; then verdict="killed by a signal (no OOM in the journal)"
else verdict="failed (exit $rc)"; fi
cat > "$OUT/run_status.json" <<EOF
{"tool": "$tool", "exit_code": $rc, "verdict": "$verdict", "elapsed": "$el", "max_rss_kb": ${rss:-null},
 "scope_memory_peak": "${peak:-unknown}", "started": "$started", "finished": "$finished", "scope": "$unit.scope",
 "heavy": $heavy, "window": ${BENCH_WINDOW:-0}, "scheduling_cap_gib": ${capg:-null}, "slot": $SLOT, "alone": $alone, "caps_in_progress_gib": ${CAPS_AT_START:-0}, "cpus": "$cpus",
 "threads": $THREADS, $machine,
 "journal_tail": "$journal",
 "limits": "$((lim / 60)) min wall-clock (timeout $lim, then SIGKILL after 30 s), cgroup MemoryMax $mem, no swap; $([ "$alone" = 1 ] && echo "alone on the machine (every slot)" || echo "one of $SLOTS slots, cores $cpus, the caps in progress $CAPS_AT_START GiB"), $THREADS threads"}
EOF
cat "$OUT/run_status.json"
exit $rc
