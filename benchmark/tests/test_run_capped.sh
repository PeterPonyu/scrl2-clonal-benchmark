#!/usr/bin/env bash
# Known-answer test of the capped wrapper (benchmark/stageb/run_capped.sh; notes/benchmark/PROTOCOL.md, section 8.3):
# its verdicts, its record of the machine at the start, the scheduling caps and the slots. Tiny commands only, in a
# scratch folder, under a lock of its own (tool names wrapper_test*), so it never waits for or disturbs the benchmark's
# runs. The checks of runs in the window set BENCH_WINDOW=1, which stops another study's job on this machine, so they
# run only when the argument --window is given, inside a window named by the author; without it they are skipped.
#   bash benchmark/tests/test_run_capped.sh [--window] [wrapper]   (default: benchmark/stageb/run_capped.sh)
# Prints one line per check and exits 1 if any failed.
set -uo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
WINDOW_TESTS=0; [ "${1:-}" = "--window" ] && { WINDOW_TESTS=1; shift; }
W="${1:-$ROOT/benchmark/stageb/run_capped.sh}"
T="$(mktemp -d)"
trap 'rm -rf "$T"' EXIT
unset BENCH_WINDOW BENCH_CAP_GIB BENCH_HEAVY BENCH_CORES BENCH_SLOTS_USED
export BENCH_RUN_DIR="$T/runs" BENCH_TEST_LOCK="$T/lock"
PY="$ROOT/env/matrix/bin/python"
fail=0
field() { "$PY" -I -c "import json, sys; print(json.load(open(sys.argv[1])).get(sys.argv[2]))" "$1" "$2"; }
check() {  # name, condition (0 = true)
  if [ "$2" -eq 0 ]; then echo "ok   $1"; else echo "FAIL $1"; fail=1; fi
}
skip() { echo "skip $1 (needs --window inside a named window)"; }
run() { bash "$W" "$@" > /dev/null 2>&1; echo $?; }

# 1. A run under a scheduling cap finishes and records the machine at its start, in valid JSON.
rc=$(BENCH_CAP_GIB=4 run wrapper_test_capped -- "$PY" -I -c "print('hi')")
s="$BENCH_RUN_DIR/wrapper_test_capped/run_status.json"
check "capped run: finished (exit $rc)" $([ "$rc" = 0 ] && [ "$(field "$s" verdict)" = finished ]; echo $?)
check "capped run: available memory, swap and session pressure recorded" \
  $([ "$(field "$s" mem_available_kb)" -gt 0 ] && [ "$(field "$s" swap_used_kb)" != None ] &&
    field "$s" session_memory_pressure | grep -q "avg10"; echo $?)
check "capped run: heavy 0, window 0, under its cap of 4 GiB" $([ "$(field "$s" heavy)" = 0 ] &&
  [ "$(field "$s" window)" = 0 ] && field "$s" limits | grep -q "MemoryMax 4G"; echo $?)
check "capped run on 8 cores: slot 0 or 1, 8 threads, 8 pinned cores" $([ "$(field "$s" threads)" = 8 ] &&
  field "$s" slot | grep -q '^[01]$' && field "$s" cpus | grep -qE '^(0-7|8-15)$'; echo $?)

# 2. A run that names no scheduling cap is refused, and its command never runs.
rc=$(run wrapper_test_nocap -- touch "$T/ran_0")
check "no scheduling cap: refused (exit 2), command not run" $([ "$rc" = 2 ] && [ ! -e "$T/ran_0" ]; echo $?)

# 3. A run under the 32 GiB cap outside a window does not start, and its command never runs.
rc=$(BENCH_CAP_GIB=32 run wrapper_test_heavy_nowindow -- touch "$T/ran_1")
s="$BENCH_RUN_DIR/wrapper_test_heavy_nowindow/run_status.json"
check "32 GiB cap outside a window: not started (exit 75), command not run" \
  $([ "$rc" = 75 ] && [ ! -e "$T/ran_1" ] && field "$s" verdict | grep -q "outside a window"; echo $?)
rc=$(BENCH_HEAVY=1 run wrapper_test_heavy_flag -- touch "$T/ran_1b")
check "BENCH_HEAVY=1 without a cap is the 32 GiB cap: not started outside a window" \
  $([ "$rc" = 75 ] && [ ! -e "$T/ran_1b" ] && [ "$(field "$BENCH_RUN_DIR/wrapper_test_heavy_flag/run_status.json" \
    scheduling_cap_gib)" = 32 ]; echo $?)

# 4. In a window: a run does not start when available memory is below its cap plus 8 GiB (a 60G test cap makes the
#    threshold 68 GiB, above this machine's 60 GiB), and runs when there is memory to spare.
if [ "$WINDOW_TESTS" = 1 ]; then
  rc=$(BENCH_WINDOW=1 BENCH_CAP_GIB=32 BENCH_TEST_MEMMAX=60G run wrapper_test_heavy_busy -- touch "$T/ran_2")
  check "window, machine busy: not started (exit 75), command not run" $([ "$rc" = 75 ] && [ ! -e "$T/ran_2" ] &&
    field "$BENCH_RUN_DIR/wrapper_test_heavy_busy/run_status.json" verdict | grep -q "machine busy"; echo $?)
  rc=$(BENCH_WINDOW=1 BENCH_CAP_GIB=32 BENCH_TEST_MEMMAX=1G run wrapper_test_heavy_ok -- touch "$T/ran_3")
  s="$BENCH_RUN_DIR/wrapper_test_heavy_ok/run_status.json"
  check "window with memory to spare: finished, alone (every slot)" \
    $([ "$rc" = 0 ] && [ -e "$T/ran_3" ] && [ "$(field "$s" heavy)" = 1 ] && [ "$(field "$s" window)" = 1 ]; echo $?)
  rc=$(BENCH_WINDOW=1 BENCH_CAP_GIB=32 BENCH_TEST_MEMMAX=1G run wrapper_test_oom -- "$PY" -I -c "import numpy as np; a = np.ones(300_000_000); print(a.sum())")
  check "window: killed at the 32 GiB cap is the memory limit's result" \
    $(field "$BENCH_RUN_DIR/wrapper_test_oom/run_status.json" verdict | grep -q "memory limit (journal: OOM at the cap)"; echo $?)
else
  skip "window, machine busy: not started"; skip "window with memory to spare: finished"
  skip "window: killed at the 32 GiB cap"
fi

# 5. A not-started record beside an earlier run leaves that run in place.
rc=$(BENCH_CAP_GIB=32 run wrapper_test_capped -- touch "$T/ran_4")
check "not started beside an earlier run: recorded in <tool>_run1_not_started, the earlier run kept" \
  $([ "$rc" = 75 ] && [ ! -e "$T/ran_4" ] && [ "$(field "$BENCH_RUN_DIR/wrapper_test_capped/run_status.json" verdict)" = finished ] &&
    field "$BENCH_RUN_DIR/wrapper_test_capped_run1_not_started/run_status.json" verdict | grep -q "not started"; echo $?)

# 6. A rerun under the same name moves the earlier run aside.
rc=$(BENCH_CAP_GIB=4 run wrapper_test_capped -- "$PY" -I -c "print('again')")
check "rerun: the earlier run moved to <tool>_run1_superseded" \
  $([ "$rc" = 0 ] && [ -e "$BENCH_RUN_DIR/wrapper_test_capped_run1_superseded/run_status.json" ]; echo $?)

# 7. The verdicts: a kill at a scheduling cap, the time limit (also when SIGTERM is ignored), a failure.
rc=$(BENCH_CAP_GIB=4 BENCH_TEST_MEMMAX=1G run wrapper_test_cap_kill -- "$PY" -I -c "import numpy as np; a = np.ones(300_000_000); print(a.sum())")
check "memory: a run killed at its scheduling cap is not a result, repeated under the next cap" \
  $(field "$BENCH_RUN_DIR/wrapper_test_cap_kill/run_status.json" verdict | grep -q "stopped at the scheduling cap of 1G: not a result"; echo $?)
rc=$(BENCH_CAP_GIB=4 BENCH_TEST_TIMEOUT=3 run wrapper_test_slow -- "$PY" -I -c "import time; time.sleep(20)")
check "time: exceeded" $(field "$BENCH_RUN_DIR/wrapper_test_slow/run_status.json" verdict | grep -q "exceeded 3 s"; echo $?)
rc=$(BENCH_CAP_GIB=4 BENCH_TEST_TIMEOUT=3 run wrapper_test_stubborn -- "$PY" -I -c "import signal, time; signal.signal(signal.SIGTERM, signal.SIG_IGN); time.sleep(60)")
check "time: SIGTERM ignored, killed 30 s later, still the time limit" \
  $([ "$rc" = 137 ] && field "$BENCH_RUN_DIR/wrapper_test_stubborn/run_status.json" verdict | grep -q "exceeded 3 s"; echo $?)
rc=$(BENCH_CAP_GIB=4 run wrapper_test_fail -- "$PY" -I -c "raise SystemExit(3)")
check "failure: exit code kept" $(field "$BENCH_RUN_DIR/wrapper_test_fail/run_status.json" verdict | grep -q "failed (exit 3)"; echo $?)

# 8. Every record is valid JSON.
bad=0; for f in $(find "$BENCH_RUN_DIR" -name run_status.json); do "$PY" -I -c "import json, sys; json.load(open(sys.argv[1]))" "$f" || bad=1; done
check "every run_status.json is valid JSON" $bad

[ "$fail" = 0 ] && echo "all checks passed" || echo "FAILED"
exit $fail
