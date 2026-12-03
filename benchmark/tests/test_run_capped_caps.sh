#!/usr/bin/env bash
# Known-answer test of the capped wrapper's scheduling caps and slots (benchmark/stageb/run_capped.sh, BENCH_CAP_GIB;
# notes/benchmark/PROTOCOL.md, section 8.3): a run under a cap of 4, 8 or 12 GiB starts without a window, in one slot,
# with that cap as its MemoryMax;
# it does not start while available memory is below the cap plus 8 GiB; a run stopped at a scheduling cap is recorded
# as not a result, to be repeated under the next cap; another value, or none, is refused; 32 is the window's cap; a run
# on 2 or 4 cores takes the 4-core slot first, a run on 8 cores an 8-core slot only; without BENCH_CORES, a run takes
# its tool's width (benchmark/stageb/widths.sh), and a given BENCH_CORES wins; a run of the window (BENCH_ALONE=1)
# holds every slot; a run waits while the caps in progress plus its own exceed the budget; a run under the 32 GiB cap
# outside a window is refused before it takes any slot; the steps that build inputs (slot.sh) take a slot under their
# own cap, which counts against the budget and is their memory limit, a step killed at its own limit being repeated
# under the next one and a kill from outside not, on an 8-core slot whatever BENCH_CORES holds, waiting while memory is
# short; slot.sh refuses a missing cap and honours its test settings only in a test's own slots; every caller under
# benchmark/ gives its step a cap; and window.sh gives each command /dev/null as its input. One check takes one of
# the machine's own slots for a moment (a tiny step under the 4 GiB cap), to show the test settings ignored there.
# Never sets BENCH_WINDOW: another study's job on this machine stops itself when a run_capped.sh carries it.
# Tiny commands only, in a scratch folder, under a lock of its own (tool names wrapper_test*).
#   bash benchmark/tests/test_run_capped_caps.sh [wrapper]
set -uo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
W="${1:-$ROOT/benchmark/stageb/run_capped.sh}"
T="$(mktemp -d)"
trap 'rm -rf "$T"' EXIT
unset BENCH_WINDOW
export BENCH_RUN_DIR="$T/runs" BENCH_TEST_LOCK="$T/lock"
PY="$ROOT/env/matrix/bin/python"
fail=0
field() { "$PY" -I -c "import json, sys; print(json.load(open(sys.argv[1])).get(sys.argv[2]))" "$1" "$2"; }
check() { if [ "$2" -eq 0 ]; then echo "ok   $1"; else echo "FAIL $1"; fail=1; fi; }
run() { bash "$W" "$@" > /dev/null 2>&1; echo $?; }

rc=$(BENCH_CAP_GIB=4 run wrapper_test_cap4 -- "$PY" -I -c "print('hi')")
s="$BENCH_RUN_DIR/wrapper_test_cap4/run_status.json"
check "cap 4: finished without a window (exit $rc)" $([ "$rc" = 0 ] && [ "$(field "$s" verdict)" = finished ]; echo $?)
check "cap 4: MemoryMax 4G, heavy 0, one slot, 8 threads, scheduling cap recorded" \
  $(field "$s" limits | grep -q "MemoryMax 4G" && [ "$(field "$s" heavy)" = 0 ] && [ "$(field "$s" threads)" = 8 ] &&
    [ "$(field "$s" scheduling_cap_gib)" = 4 ] && field "$s" slot | grep -q '^[0-2]$'; echo $?)

rc=$(BENCH_CAP_GIB=12 BENCH_TEST_MEMMAX=1G run wrapper_test_cap_hit -- "$PY" -I -c "import numpy as np; a = np.ones(300_000_000); print(a.sum())")
check "a run stopped at its scheduling cap: not a result, repeated under the next cap" \
  $(field "$BENCH_RUN_DIR/wrapper_test_cap_hit/run_status.json" verdict | grep -q "stopped at the scheduling cap of 1G: not a result"; echo $?)

rc=$(BENCH_CAP_GIB=12 BENCH_TEST_MEMMAX=60G run wrapper_test_cap_busy -- touch "$T/ran_busy")
check "a scheduling cap above available memory less 8 GiB: not started (exit 75), command not run" \
  $([ "$rc" = 75 ] && [ ! -e "$T/ran_busy" ] &&
    field "$BENCH_RUN_DIR/wrapper_test_cap_busy/run_status.json" verdict | grep -q "below the scheduling cap"; echo $?)

rc=$(BENCH_CAP_GIB=7 run wrapper_test_cap_bad -- touch "$T/ran_bad")
check "a cap other than 4, 8, 12 or 32: refused (exit 2), command not run" $([ "$rc" = 2 ] && [ ! -e "$T/ran_bad" ]; echo $?)

rc=$(BENCH_CAP_GIB=32 run wrapper_test_cap32 -- touch "$T/ran_32")
check "cap 32 without a window: the heavy rule, not started (exit 75)" \
  $([ "$rc" = 75 ] && [ ! -e "$T/ran_32" ] &&
    field "$BENCH_RUN_DIR/wrapper_test_cap32/run_status.json" verdict | grep -q "outside a window"; echo $?)

rc=$(run wrapper_test_nocap -- touch "$T/ran_nocap")
check "without BENCH_CAP_GIB (or BENCH_HEAVY=1): refused (exit 2), command not run" \
  $([ "$rc" = 2 ] && [ ! -e "$T/ran_nocap" ]; echo $?)

# The slots (benchmark/stageb/slots.sh): two of 8 cores (0-7, 8-15) and one of 4 (16-19); cores 20-23 left free.
rc=$(BENCH_CAP_GIB=4 BENCH_CORES=2 run wrapper_test_w2 -- "$PY" -I -c "print(2)")
s="$BENCH_RUN_DIR/wrapper_test_w2/run_status.json"
check "2 cores: slot 2 first, cores 16-17" $([ "$rc" = 0 ] && [ "$(field "$s" slot)" = 2 ] && [ "$(field "$s" cpus)" = 16-17 ]; echo $?)
rc=$(BENCH_CAP_GIB=4 BENCH_CORES=4 run wrapper_test_w4 -- "$PY" -I -c "print(4)")
s="$BENCH_RUN_DIR/wrapper_test_w4/run_status.json"
check "4 cores: slot 2, cores 16-19" $([ "$rc" = 0 ] && [ "$(field "$s" slot)" = 2 ] && [ "$(field "$s" cpus)" = 16-19 ]; echo $?)
rc=$(BENCH_CAP_GIB=4 BENCH_CORES=8 run wrapper_test_w8 -- "$PY" -I -c "print(8)")
s="$BENCH_RUN_DIR/wrapper_test_w8/run_status.json"
check "8 cores: slot 0, cores 0-7 (never the 4-core slot)" $([ "$rc" = 0 ] && [ "$(field "$s" slot)" = 0 ] && [ "$(field "$s" cpus)" = 0-7 ]; echo $?)
rc=$(BENCH_CAP_GIB=4 BENCH_CORES=2 BENCH_SLOTS_USED=2 run wrapper_test_w2_two -- "$PY" -I -c "print(2)")
s="$BENCH_RUN_DIR/wrapper_test_w2_two/run_status.json"
check "2 cores with two slots used: slot 0, cores 0-1" $([ "$rc" = 0 ] && [ "$(field "$s" slot)" = 0 ] && [ "$(field "$s" cpus)" = 0-1 ]; echo $?)

# Each tool's width when BENCH_CORES is not set (benchmark/stageb/widths.sh; PROTOCOL.md, section 8.3): CellRank,
# STEMNET and Slingshot 2 cores, Palantir, scRL and PRESCIENT 4, the others 8; on simulated data Waddington-OT 2.
. "$ROOT/benchmark/stageb/widths.sh"
bad=0
for c in cellrank:celltag:2 cellrank_remedy_direct:larry:2 stemnet:celltag:2 slingshot:larry:2 palantir:celltag:4 \
         palantir_fallback:sim:4 scrl:sim:4 prescient:celltag:4 pba:sim:8 fatecompass:sim:8 statot:celltag:8 \
         moscot:sim:8 wot:celltag:8 wot:sim:2 wot_seed1:sim:2 floors:sim:8 fatecompass_seed2:celltag:8; do
  IFS=: read -r t ds w <<< "$c"
  [ "$(width_for "$t" "$ds")" = "$w" ] || { echo "     $t on $ds: $(width_for "$t" "$ds") cores, not $w"; bad=1; }
done
check "each tool's width, its variants' and on simulated data (widths.sh)" $bad
unset BENCH_CORES BENCH_DATASET
for c in cellrank::2:2:16-17 palantir_fallback::4:2:16-19 statot::8:0:0-7 wot:sim:2:2:16-17 wot:celltag:8:0:0-7; do
  IFS=: read -r t ds w slot cpus <<< "$c"
  rc=$(BENCH_CAP_GIB=4 BENCH_DATASET="$ds" run "wrapper_test_${t}_${ds:-none}" -- "$PY" -I -c "print($w)")
  s="$BENCH_RUN_DIR/wrapper_test_${t}_${ds:-none}/run_status.json"
  check "without BENCH_CORES, $t${ds:+ on $ds}: its width, $w cores (slot $slot, cores $cpus)" \
    $([ "$rc" = 0 ] && [ "$(field "$s" slot)" = "$slot" ] && [ "$(field "$s" cpus)" = "$cpus" ]; echo $?)
done
rc=$(BENCH_CAP_GIB=4 BENCH_CORES=8 run wrapper_test_cellrank_given8 -- "$PY" -I -c "print(8)")
s="$BENCH_RUN_DIR/wrapper_test_cellrank_given8/run_status.json"
check "BENCH_CORES given: it wins over the tool's width (CellRank on 8 cores, cores 0-7)" \
  $([ "$rc" = 0 ] && [ "$(field "$s" cpus)" = 0-7 ]; echo $?)

# A run of the window (BENCH_ALONE=1, as benchmark/stagec/window.sh sets it) holds every slot: no slot can be taken
# while it runs. (BENCH_WINDOW itself is never set here.)
rc=$(BENCH_CAP_GIB=4 BENCH_ALONE=1 run wrapper_test_alone -- bash -c \
  'for i in 0 1 2; do flock -n "'"$T"'/.slot$i.lock" true && echo "free $i"; done; echo checked' )
s="$BENCH_RUN_DIR/wrapper_test_alone/run_status.json"
check "a run of the window (BENCH_ALONE=1) holds every slot while it runs" \
  $([ "$rc" = 0 ] && [ "$(field "$s" alone)" = 1 ] && grep -q checked "$BENCH_RUN_DIR/wrapper_test_alone/run.log" &&
    ! grep -q "free" "$BENCH_RUN_DIR/wrapper_test_alone/run.log"; echo $?)
check "window.sh sets BENCH_ALONE=1 for its runs, and no driver uses fewer than the three slots" \
  $(grep -q "BENCH_ALONE=1" "$ROOT/benchmark/stagec/window.sh" &&
    ! grep -l "BENCH_SLOTS_USED=[12]\b\|BENCH_SLOTS_USED:-[12]}" "$ROOT"/benchmark/stage[bc]/*.sh | grep -v window.sh | grep -q .; echo $?)

# The caps in progress (slots.sh): a run takes a slot only while the caps of the runs holding one, plus its own, are
# within the budget (here 12 GiB): a 4 GiB run beside an 8 GiB one starts at once, a second 8 GiB run waits for it.
(BENCH_CAPS_BUDGET_GIB=12 BENCH_CAP_GIB=8 run wrapper_test_budget_a -- bash -c "sleep 4; date +%s.%N > $T/a_done" > /dev/null &)
sleep 1.5
BENCH_CAPS_BUDGET_GIB=12 BENCH_CAP_GIB=4 run wrapper_test_budget_b -- bash -c "date +%s.%N > $T/b_start" > /dev/null
BENCH_CAPS_BUDGET_GIB=12 BENCH_CAP_GIB=8 run wrapper_test_budget_c -- bash -c "date +%s.%N > $T/c_start" > /dev/null
for _ in $(seq 30); do [ -f "$T/a_done" ] && break; sleep 0.5; done
check "within the budget, a run starts beside one in progress (4 + 8 GiB of 12)" \
  $([ -f "$T/b_start" ] && [ -f "$T/a_done" ] && awk -v b="$(cat $T/b_start)" -v a="$(cat $T/a_done)" 'BEGIN{exit !(b < a)}' &&
    [ "$(field "$BENCH_RUN_DIR/wrapper_test_budget_b/run_status.json" caps_in_progress_gib)" = 8 ]; echo $?)
check "beyond the budget, a run waits until the caps in progress make room (8 + 8 GiB of 12)" \
  $([ -f "$T/c_start" ] && awk -v c="$(cat $T/c_start)" -v a="$(cat $T/a_done)" 'BEGIN{exit !(c >= a)}'; echo $?)

# A run under the 32 GiB cap outside a window is refused before it takes any slot: with another run holding slot 1,
# it is refused at once instead of waiting for every slot.
(flock "$T/.slot1.lock" sleep 8 &)
sleep 0.5
t0=$(date +%s.%N)
rc=$(BENCH_CAP_GIB=32 run wrapper_test_cap32_held -- touch "$T/ran_32_held")
t1=$(date +%s.%N)
check "cap 32 outside a window, another run holding a slot: refused at once (exit 75), no slot taken" \
  $([ "$rc" = 75 ] && [ ! -e "$T/ran_32_held" ] && awk -v a="$t0" -v b="$t1" 'BEGIN{exit !(b - a < 4)}'; echo $?)

# The steps that build inputs (benchmark/stageb/slot.sh): a slot under their own cap, counted against the budget like
# a run's and their memory limit; a step killed at its cap repeated under the next one; the refusals.
S="$ROOT/benchmark/stageb/slot.sh"
step() { SLOT_DIR="$T" bash "$S" "$@" > /dev/null 2>&1; echo $?; }
check "slot.sh without a cap, or with 7, or 32 on one slot: refused (exit 2), command not run" \
  $([ "$(step -- touch "$T/s1")" = 2 ] && [ "$(step --cap 7 -- touch "$T/s1")" = 2 ] &&
    [ "$(step --cap 32 -- touch "$T/s1")" = 2 ] && [ ! -e "$T/s1" ]; echo $?)
(flock "$T/.slot0.lock" sleep 8 &)
sleep 0.5
t0=$(date +%s.%N); rc=$(step --all --cap 32 -- touch "$T/s32"); t1=$(date +%s.%N)
check "slot.sh --all --cap 32 outside a window, a slot held: refused at once (exit 75), command not run" \
  $([ "$rc" = 75 ] && [ ! -e "$T/s32" ] && awk -v a="$t0" -v b="$t1" 'BEGIN{exit !(b - a < 4)}'; echo $?)
sleep 8
SLOT_DIR="$T" bash "$S" --cap 4 -- bash -c 'grep Cpus_allowed_list /proc/self/status; echo "threads $OMP_NUM_THREADS"' \
  > "$T/step_pin" 2>&1
check "a step under --cap 4: one 8-core slot (cores 0-7), 8 threads" \
  $(grep -q "0-7" "$T/step_pin" && grep -q "threads 8" "$T/step_pin"; echo $?)
(SLOT_DIR="$T" bash "$S" --cap 8 -- sleep 4 > /dev/null 2>&1 &)
sleep 1.5
BENCH_CAP_GIB=4 run wrapper_test_beside_step -- true > /dev/null
check "a step's cap counts against the budget: a run beside a step under 8 GiB sees 8 GiB in progress" \
  $([ "$(field "$BENCH_RUN_DIR/wrapper_test_beside_step/run_status.json" caps_in_progress_gib)" = 8 ]; echo $?)
sleep 3
SLOT_DIR="$T" SLOT_TEST_MIB_PER_GIB=40 bash "$S" --cap 4 -- "$PY" -I -c \
  "import numpy as np; a = np.ones(25_000_000); print('allocated', a.nbytes // 2**20)" > "$T/step_kill" 2>&1
rc=$?
check "a step killed at its own limit (4 -> 160 MiB here) is repeated under the next one (8 -> 320 MiB), and finishes" \
  $([ "$rc" = 0 ] && grep -q "repeated under 8 GiB" "$T/step_kill" && grep -q "allocated 190" "$T/step_kill"; echo $?)
SLOT_DIR="$T" bash "$S" --cap 4 -- bash -c 'kill -9 $$' > "$T/step_outside" 2>&1
rc=$?
check "a step killed from outside (no out-of-memory record at its cap) is not repeated" \
  $([ "$rc" = 137 ] && grep -q "not repeated" "$T/step_outside" && ! grep -q "repeated under" "$T/step_outside"; echo $?)
SLOT_DIR="$T" BENCH_CORES=2 bash "$S" --cap 4 -- grep Cpus_allowed_list /proc/self/status > "$T/step_cores" 2>&1
check "a step takes an 8-core slot whatever BENCH_CORES holds (BENCH_CORES=2: cores 0-7)" \
  $(grep -q "0-7" "$T/step_cores"; echo $?)
t0=$(date +%s)
SLOT_DIR="$T" SLOT_TEST_AVAIL_KB=1000 SLOT_TEST_WAIT_S=2 bash "$S" --cap 4 -- touch "$T/ran_low" > "$T/step_low" 2>&1
rc=$?
check "a step waits while available memory is below its cap plus 8 GiB, and is not started after the wait (exit 75)" \
  $([ "$rc" = 75 ] && [ ! -e "$T/ran_low" ] && grep -q "not started" "$T/step_low" && [ $(( $(date +%s) - t0 )) -ge 2 ]; echo $?)
# On the machine's own slots (SLOT_DIR unset) the test's limit is ignored: 190 MiB under the 4 GiB cap finishes at once.
SLOT_TEST_MIB_PER_GIB=40 bash "$S" --cap 4 -- "$PY" -I -c \
  "import numpy as np; a = np.ones(25_000_000); print('allocated', a.nbytes // 2**20)" > "$T/step_prod" 2>&1
rc=$?
check "the test's memory limit is honoured only in a test's own slots, never on the machine's" \
  $([ "$rc" = 0 ] && grep -q "allocated 190" "$T/step_prod" && ! grep -q "repeated" "$T/step_prod"; echo $?)
check "every caller of slot.sh, anywhere under benchmark/, gives its step a cap" \
  $(! grep -rn "slot.sh\( --all\)\? --\( \|$\)\|SLOT, '--'" "$ROOT/benchmark" --include=*.sh --include=*.py \
      --exclude-dir=tests | grep -v "benchmark/stageb/slot.sh:" | grep -q .; echo $?)
check "window.sh gives each command /dev/null as its input, never the run list" \
  $(grep -q 'bash -c "$cmd" 2>&1 < /dev/null)' "$ROOT/benchmark/stagec/window.sh"; echo $?)

bad=0; for f in $(find "$BENCH_RUN_DIR" -name run_status.json); do "$PY" -I -c "import json, sys; json.load(open(sys.argv[1]))" "$f" || bad=1; done
check "every run_status.json is valid JSON" $bad
[ "$fail" = 0 ] && echo "all checks passed" || echo "FAILED"
exit $fail
