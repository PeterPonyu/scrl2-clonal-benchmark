#!/usr/bin/env bash
# Laptop dry run of option B, beside the frozen verdicts (notes/benchmark/BESIDE_2026-12-01.md, item 3; DEVIATIONS
# A15): its run list (results/benchmark/box/beside-optionB/RUNLIST.tsv) through the job launcher with stand-in runs
# (job.py --fake: nothing of the benchmark runs), its run script (benchmark/beside/box_run.sh --dry-run), the return's
# classification of a true-size snapshot's large files (manifest.py), and the wrapper's cap above 32 GiB, refused
# where the box's marker is not (run_capped.sh). Checks:
# - the six runs ran one at a time, in the run list's order, each its own command, with the job's time limit;
# - each run script names its dataset's true-size snapshot, the build where it is not built, and the run under the
#   run's own cap with 8 times the job's time limit;
# - completeness passes on the fake box; its strict check reads the overall share of finished runs only over 10 runs or
#   more (six runs, two not finished, are no share to read; twelve, half not finished, still fail it);
# - a file over the limit under results/benchmark/beside/truesize/inputs/ stays on the box as a "true-size input" (a
#   kind that is never a result), and a small file there comes back;
# - the wrapper refuses a cap of 40 GiB without the box's marker (exit 2, the command not run); with a stand-in marker
#   (honoured for a test tool only) it takes it as the 32 GiB cap's rule: outside a window, not started (exit 75).
#   bash benchmark/box/tests/test_option_b.sh
set -uo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
ROOT="$(cd "$HERE/../.." && pwd)"
T="$(mktemp -d "${TMPDIR:-/tmp}/optionb-test.XXXXXX")"; trap 'rm -rf "$T"' EXIT
fail=0
check() { if [ "$2" -eq 0 ]; then echo "ok   $1"; else echo "FAIL $1"; fail=1; fi; }
RL="$ROOT/results/benchmark/box/beside-optionB/RUNLIST.tsv"
B="$T/box"; mkdir -p "$B/capsule" "$B/out/data" "$B/out/xcheck"
echo '{"r": 1.5}' > "$B/out/xcheck/R-FIXED.json"

# 1. the job: one at a time, in order, each its own command and the job's limit
python3 -I "$HERE/job.py" run --runlist "$RL" --box "$B" --slots 4 --ram-gib 237 --reserve-gib 40 --tag beside-b \
  --fake --fake-seconds 0.5 > "$T/job.txt" 2>&1
python3 - "$B/out/job/beside-b/receipts" "$RL" > "$T/order.txt" <<'PY'
import csv, glob, json, os, sys
rows = [r for r in csv.DictReader((l for l in open(sys.argv[2]) if not l.startswith('#')), delimiter='\t')]
rs = {json.load(open(p))['run_id']: json.load(open(p)) for p in glob.glob(sys.argv[1] + '/*.json')
      if os.path.basename(p).count('.') == 1}
ran = [rs[r['run_id']] for r in rows if r['run_id'] in rs]
seq = all(a['t_end'] <= b['t_start'] for a, b in zip(ran, ran[1:]))      # one at a time, in the list's order
cmds = all(rs[r['run_id']]['command'] == r['command'] for r in rows)
lim = all(x.get('time_limit_s') == 2700 for x in ran)                     # round(1800 x 1.5)
fin = all(x.get('record_verdict') == 'finished' for x in ran)
print(len(rows), len(ran), int(seq), int(cmds), int(lim), int(fin))
PY
read -r n_rows n_ran seq cmds lim fin < "$T/order.txt"
check "the job: $n_ran of $n_rows runs, one at a time in the run list's order" $([ "$n_rows" = 6 ] && [ "$n_ran" = 6 ] && [ "$seq" = 1 ]; echo $?)
check "the job: each run its own command, the job's time limit round(1800 x r)" $([ "$cmds" = 1 ] && [ "$lim" = 1 ] && [ "$fin" = 1 ]; echo $?)
python3 -I "$HERE/complete.py" --root "$B" --tag beside-b > "$T/complete.txt" 2>&1
check "completeness on the fake box" $?

python3 - "$HERE" "$T/strict" > "$T/strict.txt" <<'PY'
import os, sys
sys.path.insert(0, sys.argv[1])
import complete as CP
root = sys.argv[2]
os.makedirs(os.path.join(root, 'out'), exist_ok=True)


def case(n, n_finished):
    runs = [dict(run_id=f'r{i}', tool='statot', record=f'results/x/r{i}/run_status.json') for i in range(n)]
    out = [dict(kind='finished' if i < n_finished else 'a result, with its cause', ran=True, why=None) for i in range(n)]
    with open(os.path.join(root, 'out', 'RETURN-SHA256.txt'), 'w') as fh:
        fh.writelines(f"{'0' * 64}  capsule/{r['record']}\n" for r in runs)
    problems, _ = CP.strict_checks(root, runs, out)
    return any('runs finished overall' in p for p in problems)
print(int(not case(6, 4)), int(case(12, 6)))      # 4 of 6 is below the laptop share less 0.10 too
PY
read -r small large < "$T/strict.txt"
check "completeness (strict): six runs, two not finished, are no overall share to read" $([ "$small" = 1 ]; echo $?)
check "completeness (strict): twelve runs, half of them not finished, still fail the overall share" $([ "$large" = 1 ]; echo $?)

# 2. the run script: the snapshot, its build, the run's own cap and 8 times the job's limit
out=$(cd "$ROOT" && BENCH_TRUESIZE_ROOT="$T/test-truesize" BENCH_TIME_LIMIT=2700 \
  bash benchmark/beside/box_run.sh --dry-run C2 cytokine 65075 statot 200)
check "box_run: builds the true-size snapshot where it is not built" \
  $(echo "$out" | grep -q "^build: env/matrix/bin/python -I -W ignore benchmark/confirm/inputs.py cytokine 65075 $T/test-truesize/inputs/C2_65075" ; echo $?)
check "box_run: the run under its own cap (200 GiB) and 8 x the job's limit (21600 s)" \
  $(echo "$out" | grep -q "^run: env BENCH_CAP_GIB=200 BENCH_TIME_LIMIT=21600 bash benchmark/staged/run_real.sh C2 $T/test-truesize/inputs/C2_65075 $T/test-truesize/runs/C2 statot$"; echo $?)
(cd "$ROOT" && bash benchmark/beside/box_run.sh C2 cytokine 6x5 statot 200 > /dev/null 2>&1); rc=$?
check "box_run: refuses cells or a cap that is not a whole number (exit 2)" $([ "$rc" = 2 ]; echo $?)

# 3. the return: a true-size snapshot's large files stay on the box, its small files come back
M="$T/mbox"; S="$M/capsule/results/benchmark/beside/truesize/inputs/C2_65075"
mkdir -p "$S" "$M/out"; : > "$M/capsule/CAPSULE-SHA256.txt"
head -c 2000000 /dev/zero > "$S/X_hvg_log1p.npz"; echo '{"cells": 65075}' > "$S/manifest.json"
python3 -I "$HERE/manifest.py" --box "$M" --max-mb 1 > "$T/manifest.txt" 2>&1
check "manifest: the large file stays as a true-size input, never a result" \
  $(grep -q "X_hvg_log1p.npz.*true-size input" "$M/out/RETURN-EXCLUDED.tsv"; echo $?)
check "manifest: the snapshot's small manifest.json comes back" \
  $(grep -q "truesize/inputs/C2_65075/manifest.json" "$M/out/RETURN-SHA256.txt"; echo $?)

# 4. the wrapper: a cap above 32 GiB only where the box's marker is (never BENCH_WINDOW here)
unset BENCH_WINDOW
export BENCH_RUN_DIR="$T/runs" BENCH_TEST_LOCK="$T/lock"
rc=$(BENCH_CAP_GIB=40 bash "$ROOT/benchmark/stageb/run_capped.sh" wrapper_test_box40 -- touch "$T/ran40" > /dev/null 2>&1; echo $?)
check "run_capped: a cap of 40 GiB without the box's marker is refused (exit 2), nothing run" \
  $([ "$rc" = 2 ] && [ ! -e "$T/ran40" ]; echo $?)
: > "$T/marker"
rc=$(BENCH_TEST_BOX_MARKER="$T/marker" BENCH_CAP_GIB=40 bash "$ROOT/benchmark/stageb/run_capped.sh" wrapper_test_box40m -- touch "$T/ran40m" > /dev/null 2>&1; echo $?)
check "run_capped: with the box's marker, 40 GiB follows the 32 GiB rule (outside a window: not started, exit 75)" \
  $([ "$rc" = 75 ] && [ ! -e "$T/ran40m" ] && grep -q '"scheduling_cap_gib": 40' "$T/runs/wrapper_test_box40m/run_status.json"; echo $?)
rc=$(BENCH_TEST_BOX_MARKER="$T/marker" BENCH_CAP_GIB=40G bash "$ROOT/benchmark/stageb/run_capped.sh" wrapper_test_box40g -- touch "$T/ran40g" > /dev/null 2>&1; echo $?)
check "run_capped: a cap that is not a whole number of GiB is refused even with the marker (exit 2)" $([ "$rc" = 2 ]; echo $?)
rc=$(BENCH_TEST_BOX_MARKER="$T/marker" BENCH_CAP_GIB=40 bash "$ROOT/benchmark/stageb/run_capped.sh" other_tool_box40 -- touch "$T/ran40o" > /dev/null 2>&1; echo $?)
check "run_capped: the stand-in marker serves a test tool only (another tool: refused, exit 2)" $([ "$rc" = 2 ]; echo $?)

# 5. the no-rental L20 path: explicit memory reservation, booked CPU base and a separate return capsule
lout=$(BENCH_LOCAL_L20_MAX_GIB=250 BENCH_LOCAL_L20_ROOT="$T/l20-return/capsule" \
  bash "$ROOT/benchmark/beside/box_run.sh" --dry-run --local-l20 C2 cytokine 65075 statot 200)
check "local L20: cap 200 is explicitly bounded by the 250 GiB booking" \
  $(echo "$lout" | grep -q 'BENCH_LOCAL_L20=1 BENCH_LOCAL_L20_MAX_GIB=250' ; echo $?)
check "local L20: output uses the separate return capsule, not the laptop run tree" \
  $(echo "$lout" | grep -q '/l20-return/capsule/results/benchmark/beside/truesize/runs/C2' ; echo $?)
lr=$(BENCH_LOCAL_L20_MAX_GIB=250 bash "$ROOT/benchmark/beside/local_l20_runlist.sh" --dry-run)
check "local L20: all six Option B rows remain in their installed order" \
  $([ "$(echo "$lr" | grep -c '^== bB_')" = 6 ] && echo 0 || echo 1)
rc=$(BENCH_WINDOW=1 BENCH_ALONE=1 BENCH_LOCAL_L20=1 BENCH_LOCAL_L20_MAX_GIB=250 BENCH_CPU_BASE=16 \
     BENCH_TEST_MEMMAX=64M BENCH_CAP_GIB=40 \
     bash "$ROOT/benchmark/stageb/run_capped.sh" wrapper_test_l20 -- touch "$T/l20ran" > /dev/null 2>&1; echo $?)
check "local L20: the explicit reservation accepts the high-memory wrapper and pins booked cores" \
  $([ "$rc" = 0 ] && [ -f "$T/l20ran" ] && grep -q '"cpus": "16-23"' "$T/runs/wrapper_test_l20/run_status.json"; echo $?)

# Exercise the local queue with the installed run list and a recording-only row command.
L="$T/local"
queue="$L/benchmark/beside/local_l20_runlist.sh"
xcheck="$L/results/benchmark/l20-local/crosscheck/crosscheck.json"
mkdir -p "$(dirname "$queue")" "$(dirname "$xcheck")" "$L/results/benchmark/box/beside-optionB"
cp "$ROOT/benchmark/beside/local_l20_runlist.sh" "$queue"
cp "$RL" "$L/results/benchmark/box/beside-optionB/RUNLIST.tsv"
cat > "$L/benchmark/beside/box_run.sh" <<'SH'
printf '%s %s %s\n' "$2" "$5" "$BENCH_TIME_LIMIT" >> "$OPTION_B_TEST_CALLS"
SH
export OPTION_B_TEST_CALLS="$T/local-calls"
bash "$queue" > "$T/local.log" 2>&1
rc=$?
check "local queue refuses a missing cross-check before executing a row" \
  $([ "$rc" != 0 ] && [ ! -e "$OPTION_B_TEST_CALLS" ] && grep -q 'needs the completed CellTag' "$T/local.log"; echo $?)
for gate in ok r_ok pba_memory_ok; do
  python3 -c 'import json,sys; d=dict(ok=True,r_ok=True,pba_memory_ok=True,r=1.5); d[sys.argv[1]]=False; print(json.dumps(d))' "$gate" > "$xcheck"
  bash "$queue" > "$T/local.log" 2>&1
  rc=$?
  check "local queue refuses a failed $gate cross-check" \
    $([ "$rc" != 0 ] && [ ! -e "$OPTION_B_TEST_CALLS" ] && grep -q 'failed the cross-check' "$T/local.log"; echo $?)
done
preview=$(bash "$ROOT/benchmark/beside/local_l20_runlist.sh" --dry-run --max-gib 160)
check "a smaller booking previews five runnable rows and the pending 200 GiB C2 StationaryOT row" \
  $([ "$(echo "$preview" | grep -c '^run:')" = 5 ] && echo "$preview" | grep -q 'PENDING: bB_C2_statot'; echo $?)

# Scale the fixture caps to fit this workstation. Every real row command is still a stand-in.
sed -E -i '/^bB_/s/ [0-9]+$/ 1/' "$L/results/benchmark/box/beside-optionB/RUNLIST.tsv"
echo '{"ok":true,"r_ok":true,"pba_memory_ok":true,"r":1.5}' > "$xcheck"
base=$(python3 -c 'import os; cores=os.sched_getaffinity(0); print(next(i for i in sorted(cores) if set(range(i,i+8)) <= cores))')
bash "$queue" --max-gib 1 --cpu-base "$base" > "$T/local.log" 2>&1
rc=$?
awk -F '\t' '$1 ~ /^bB_/ {print $2, $3, 2700}' "$RL" > "$T/local-expected"
check "the admitted local queue passes the measured time limit to every row in order" \
  $([ "$rc" = 0 ] && cmp -s "$T/local-expected" "$OPTION_B_TEST_CALLS"; echo $?)
exit $fail
