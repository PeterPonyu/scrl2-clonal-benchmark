# Sourced by benchmark/stageb/run_capped.sh and slot.sh: the machine's run slots (notes/benchmark/PROTOCOL.md, section
# 8.3). Three slots, each a lock file results/benchmark/gate1b/.slot<i>.lock held by an open file descriptor until the
# process exits: slots 0 and 1 hold 8 cores each (base+0-7 and base+8-15), slot 2 holds 4 (base+16-19), and the last
# 4 cores of the 24-core block are left to other work. BENCH_CPU_BASE defaults to 0 on the laptop and is 16 in the
# booked L20 window. A run takes one slot and is pinned to the first 2, 4 or 8 of
# its slot's cores (BENCH_CORES; 8 when unset). A run on 8 cores takes slot 0 or 1 only; a run on 2 or 4 cores tries
# slot 2 first, then slots 0 and 1. A run under the 32 GiB cap, and every run of the window (BENCH_ALONE=1), takes every
# slot, so it runs alone, on slot 0's cores. Every run gets the same fixed number of threads (8).
# The memory caps (PROTOCOL.md, section 8.3): a run takes a slot only while the scheduling caps of the runs holding a
# slot, plus its own, are within BENCH_CAPS_BUDGET_GIB (28: the 36 GiB available beside the desktop session and the
# other study's jobs with no run of the benchmark, measured 2026-11-25, less the 8 GiB margin). Each slot's cap is
# written beside its lock (.slot<i>.cap) and read only while that lock is held; the check and the taking of a slot are
# done under one lock (.sched.lock), so that two runs cannot pass the check together.
SLOTS=3
# BENCH_SLOTS_USED: how many of the slots runs may take (the first ones; default all three).
SLOTS_USED="${BENCH_SLOTS_USED:-$SLOTS}"
SLOT_DIR="${SLOT_DIR:-$ROOT/results/benchmark/gate1b}"
CAPS_BUDGET="${BENCH_CAPS_BUDGET_GIB:-28}"
THREADS=8
export OMP_NUM_THREADS=$THREADS MKL_NUM_THREADS=$THREADS OPENBLAS_NUM_THREADS=$THREADS NUMBA_NUM_THREADS=$THREADS \
  VECLIB_MAXIMUM_THREADS=$THREADS NUMEXPR_NUM_THREADS=$THREADS MC_CORES=$THREADS R_DATATABLE_NUM_THREADS=$THREADS
if [ "$(getconf _NPROCESSORS_ONLN)" -lt 24 ]; then  # getconf, not nproc: nproc obeys OMP_NUM_THREADS
  echo "slots.sh: the slots need 24 cores; this machine has $(getconf _NPROCESSORS_ONLN)" >&2; exit 2
fi
slot_first() {
  case "$1" in
    0) echo "$(( ${BENCH_CPU_BASE:-0} + 0 ))" ;;
    1) echo "$(( ${BENCH_CPU_BASE:-0} + 8 ))" ;;
    2) echo "$(( ${BENCH_CPU_BASE:-0} + 16 ))" ;;
  esac
}
slot_width() { case "$1" in 0|1) echo 8 ;; 2) echo 4 ;; esac; }
run_cores() {                    # the run's width: BENCH_CORES (2, 4 or 8), else 8
  case "${BENCH_CORES:-8}" in 2|4|8) echo "${BENCH_CORES:-8}" ;; *) echo 8 ;; esac
}
caps_in_progress() {             # the sum of the caps of the runs holding a slot now (GiB)
  local i sum=0 c
  for i in $(seq 0 $((SLOTS - 1))); do
    [ -f "$SLOT_DIR/.slot$i.cap" ] || continue
    flock -n "$SLOT_DIR/.slot$i.lock" true 2> /dev/null && continue      # the slot is free: its cap file is stale
    c=$(cat "$SLOT_DIR/.slot$i.cap" 2> /dev/null); sum=$((sum + ${c:-0}))
  done
  echo "$sum"
}
acquire_slot() {                 # one free slot wide enough for the run, waiting while none is free or while the caps in
  local cap="${1:-0}" k order i  # progress plus the run's own exceed the budget; sets SLOT and CAPS_AT_START
  k=$(run_cores)
  if [ "$k" -le 4 ]; then order="2 0 1"; else order="0 1"; fi
  while :; do
    exec {SCHED_FD}>"$SLOT_DIR/.sched.lock"
    flock "$SCHED_FD"
    CAPS_AT_START=$(caps_in_progress)
    if [ $((CAPS_AT_START + cap)) -le "$CAPS_BUDGET" ]; then
      for i in $order; do
        [ "$i" -lt "$SLOTS_USED" ] || continue
        exec {SLOT_FD}>"$SLOT_DIR/.slot$i.lock"
        if flock -n "$SLOT_FD"; then
          SLOT=$i; echo "$cap" > "$SLOT_DIR/.slot$i.cap"; exec {SCHED_FD}>&-; return 0
        fi
        exec {SLOT_FD}>&-
      done
    fi
    exec {SCHED_FD}>&-
    sleep 3
  done
}
acquire_all_slots() {            # every slot, in order (a run under the 32 GiB cap, or in the window): alone; SLOT=0
  local cap="${1:-0}"
  for i in $(seq 0 $((SLOTS - 1))); do
    exec {fd}>"$SLOT_DIR/.slot$i.lock"
    flock "$fd"
    echo $([ "$i" = 0 ] && echo "$cap" || echo 0) > "$SLOT_DIR/.slot$i.cap"
  done
  SLOT=0; CAPS_AT_START=0
}
slot_cpus() {                    # the run's cores within its slot, e.g. 16-19
  local k f w
  k=$(run_cores); f=$(slot_first "$SLOT"); w=$(slot_width "$SLOT")
  [ "$k" -le "$w" ] || k=$w
  echo "$f-$((f + k - 1))"
}
