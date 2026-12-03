#!/usr/bin/env bash
# Laptop dry run of the job launcher (job.py --fake: each run is a stand-in that writes a run_status.json; nothing of the
# benchmark runs) and of the completeness check (complete.py), in scratch box folders.
# Checks: on 252 GiB with a 40 GiB reserve and 8 slots, at most 6 heavy runs (32 GiB) run at once and light runs fill the
# other slots; a Q5 run (alone) runs with nothing beside it; runs sharing a lock never overlap; one GPU run at a time;
# a shared run that exceeds its limit is repeated alone; a light run stopped at the light cap is run again as heavy;
# PRESCIENT_ON_BOX=0 leaves PRESCIENT's runs with a receipt saying so; a full disk in a run's log is recorded; with
# nothing running and nothing able to start for want of disk the job writes STOP-REQUEST and ends; the run list and its
# sha256 are written at the start; another list under the same tag is refused; a run whose data never arrive gets its
# cause, at once once the fetch has ended; with no cross-check record nothing runs; the cross-check's runs get
# BENCH_TIME_LIMIT=7200 and the matrix's round(1800 x r); completeness passes, then fails once a record is removed.
set -uo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
T="$(mktemp -d "${TMPDIR:-/tmp}/job-test.XXXXXX")"; trap 'rm -rf "$T"' EXIT
fail=0
check() { if [ "$2" -eq 0 ]; then echo "ok   $1"; else echo "FAIL $1"; fail=1; fi; }
H='run_id\tdataset\ttool\theavy\talone\tneeds\tlock\trecord\tcommand\n'
row() { printf '%s\tc3\t%s\t%s\t%s\t-\t%s\tresults/t/%s/run_status.json\tbash x\n' "$1" "$2" "$3" "$4" "$5" "$1"; }
B="$T/box"; mkdir -p "$B/capsule" "$B/out/data"
RL="$T/runlist.tsv"; printf "$H" > "$RL"
row q5a cellrank 0 1 - >> "$RL"                                      # a Q5 run: alone
for i in $(seq 1 9); do row "h$i" pba 1 0 "-" >> "$RL"; done          # nine heavy shared runs
for i in $(seq 1 6); do row "l$i" cellrank 0 0 "spec$((i % 2))" >> "$RL"; done
row g1 prescient 0 0 - >> "$RL"; row g2 prescient 0 0 - >> "$RL"      # two GPU runs
row slow1 moscot 0 0 - >> "$RL"                                       # exceeds its limit while sharing
row diskfull1 wot 0 0 - >> "$RL"
row lightcap1 cellrank 0 0 - >> "$RL"                                 # stopped at the light cap: run again as heavy
row sigkill1 cellrank 0 0 - >> "$RL"                                  # killed by a signal while shared: run again alone
row oomfault1 cellrank 0 0 - >> "$RL"                                 # killed below the cap, again when alone: no result
python3 -I "$HERE/job.py" run --runlist "$RL" --box "$B" --slots 8 --ram-gib 252 --reserve-gib 40 --dry-run > "$T/plan.txt" 2>&1
check "dry run: prints the plan, runs nothing" $(grep -q "q5a: heavy=0 alone=1" "$T/plan.txt" && [ -z "$(ls "$B/out/job/matrix/receipts" 2>/dev/null)" ]; echo $?)
PRESCIENT_ON_BOX=1 python3 -I "$HERE/job.py" run --runlist "$RL" --box "$B" --slots 8 --ram-gib 252 --reserve-gib 40 \
  --fake --fake-seconds 1.0 > "$T/job.txt" 2>&1
python3 - "$B/out/job/matrix/receipts" > "$T/ov.txt" <<'PY'
import glob, json, sys
import os
rs = [json.load(open(p)) for p in glob.glob(sys.argv[1] + '/*.json') if os.path.basename(p).count('.') == 1]   # final receipts
ran = [r for r in rs if r.get('t_start')]
ov = lambda a, b: a['t_start'] < b['t_end'] and b['t_start'] < a['t_end']
times = sorted({r['t_start'] for r in ran} | {r['t_end'] - 1e-6 for r in ran})
peak_heavy = max(sum(1 for r in ran if r['heavy'] and r['t_start'] <= t < r['t_end']) for t in times)
peak_all = max(sum(1 for r in ran if r['t_start'] <= t < r['t_end']) for t in times)
peak_gib = max(sum(r['reserved_gib'] for r in ran if r['t_start'] <= t < r['t_end']) for t in times)
alone_ok = all(not ov(a, b) for a in ran if a['alone'] for b in ran if b is not a)
locks = {'l1': 1, 'l3': 1, 'l5': 1, 'l2': 0, 'l4': 0, 'l6': 0}
byid = {r['run_id']: r for r in ran}
lock_ok = all(not ov(byid[a], byid[b]) for a in locks for b in locks if a < b and locks[a] == locks[b])
gpu_ok = not ov(byid['g1'], byid['g2'])
shared = json.load(open(sys.argv[1] + '/slow1.shared.json'))
slow = byid['slow1']
disk = json.load(open(sys.argv[1] + '/diskfull1.json'))
lc_first = json.load(open(sys.argv[1] + '/lightcap1.lightcap.json'))
lc = byid['lightcap1']
lc_ok = 'light cap' in lc_first['record_verdict'] and not lc_first['heavy'] and lc['heavy'] and lc['record_verdict'] == 'finished'
sk_first, sk = json.load(open(sys.argv[1] + '/sigkill1.fault.json')), byid['sigkill1']
om_first, om = json.load(open(sys.argv[1] + '/oomfault1.fault.json')), byid['oomfault1']
fault_ok = (sk_first['record_verdict'].startswith('killed by a signal') and sk['alone'] and sk['record_verdict'] == 'finished'
            and om_first['record_verdict'].startswith('killed by an out-of-memory kill below the cap') and om['alone']
            and om['record_verdict'].startswith('killed by an out-of-memory kill below the cap'))
print(int(fault_ok), peak_heavy, peak_all, peak_gib, int(alone_ok), int(lock_ok), int(gpu_ok),
      int(shared['record_verdict'].startswith('exceeded') and slow['alone'] and slow['record_verdict'] == 'finished'),
      int(disk['disk_full']), len({r['slot'] for r in ran}), int(lc_ok))
PY
read -r fo ph pa pg ao lo go sl df ns lc < "$T/ov.txt"
check "memory budget: at most 6 heavy runs at once on 252 GiB less a 40 GiB reserve (peak $ph)" $([ "$ph" = 6 ]; echo $?)
check "slots: at most 8 runs at once (peak $pa), reserved caps never above 212 GiB (peak $pg GiB)" $([ "$pa" -le 8 ] && python3 -c "import sys; sys.exit(0 if float(sys.argv[1]) <= 212 else 1)" "$pg"; echo $?)
check "the Q5 run ran alone" $([ "$ao" = 1 ]; echo $?)
check "runs sharing a lock never overlapped" $([ "$lo" = 1 ]; echo $?)
check "one GPU run at a time" $([ "$go" = 1 ]; echo $?)
check "a shared run past its limit was repeated alone (first receipt kept)" $([ "$sl" = 1 ]; echo $?)
check "a full disk in a run's log is recorded" $([ "$df" = 1 ]; echo $?)
check "a light run stopped at the light cap was run again as heavy (first receipt kept)" $([ "$lc" = 1 ]; echo $?)
check "machine faults (a signal, an out-of-memory kill below the cap): run again alone, once; a second fault stays a fault" $([ "$fo" = 1 ]; echo $?)
check "the run list and its sha256 were written at the start" $([ -f "$B/out/job/matrix/RUNLIST.tsv" ] && (cd "$B/out/job/matrix" && sha256sum -c --quiet RUNLIST.tsv.sha256); echo $?)
python3 -I "$HERE/complete.py" --root "$B" > "$T/c1.txt"; rc1=$?
check "completeness: COMPLETE (every run has a record), the machine's fault counted as no result" $([ "$rc1" = 0 ] && grep -q '^COMPLETE' "$T/c1.txt" && grep -q '"recorded, not a result": 1' "$T/c1.txt"; echo $?)
rm "$B/out/job/matrix/receipts/l4.json" "$B/capsule/results/t/l4/run_status.json"
python3 -I "$HERE/complete.py" --root "$B" > "$T/c2.txt"; rc2=$?
check "completeness: a run without record or receipt makes it INCOMPLETE and is named" $([ "$rc2" = 1 ] && grep -q '"l4"' "$T/c2.txt"; echo $?)
printf "${H}z\tc3\tpba\t1\t0\t-\t-\t-\tbash x\n" > "$T/other.tsv"
python3 -I "$HERE/job.py" run --runlist "$T/other.tsv" --box "$B" --slots 3 --fake > "$T/other.txt" 2>&1
check "another run list under the same tag is refused" $(grep -q "holds a different run list" "$T/other.txt"; echo $?)
# PRESCIENT_ON_BOX=0
B2="$T/box2"; mkdir -p "$B2/capsule" "$B2/out/data"
printf "$H" > "$T/g.tsv"; row g9 prescient 0 0 - >> "$T/g.tsv"
PRESCIENT_ON_BOX=0 python3 -I "$HERE/job.py" run --runlist "$T/g.tsv" --box "$B2" --slots 2 --ram-gib 64 --fake > /dev/null 2>&1
check "PRESCIENT_ON_BOX=0: its run is left to the laptop GPU, with a receipt saying so" $(grep -q "PRESCIENT_ON_BOX=0" "$B2/out/job/matrix/receipts/g9.json"; echo $?)
# the free-disk floor
B3="$T/box3"; mkdir -p "$B3/capsule" "$B3/out/data"
printf "$H" > "$T/d.tsv"; row d1 cellrank 0 0 - >> "$T/d.tsv"
timeout 20 python3 -I "$HERE/job.py" run --runlist "$T/d.tsv" --box "$B3" --slots 2 --ram-gib 64 --fake --fake-free-gib 5 > "$T/d.txt" 2>&1; rc=$?
check "below the free-disk floor with nothing running: nothing starts, STOP-REQUEST written, the job ends (exit 5)" \
  $([ "$rc" = 5 ] && [ ! -f "$B3/out/job/matrix/receipts/d1.json" ] && grep -q "below its floor" "$B3/out/guard/STOP-REQUEST"; echo $?)
# data never arriving, and no cross-check record (not --fake: the receipts say why)
B4="$T/box4"; mkdir -p "$B4/capsule" "$B4/out/data" "$B4/out/setup" "$B4/out/xcheck"
echo '{"ok": true, "envs": {"main": {"ok": true}, "matrix": {"ok": true}}}' > "$B4/out/setup/status.json"
printf "$H" > "$T/w.tsv"; printf 'w1\tt2\tcellrank\t0\t0\tT2\t-\tresults/t/w1/run_status.json\tbash x\n' >> "$T/w.tsv"
python3 -I "$HERE/job.py" run --runlist "$T/w.tsv" --box "$B4" --slots 1 --ram-gib 64 > "$T/w4.txt" 2>&1; rc=$?
check "no r measured: the job refuses to start" $([ "$rc" = 4 ] && [ -f "$B4/out/job/matrix/REFUSED" ]; echo $?)
echo '{"r": 2.5, "entrants": ["pba"], "machine": "synthetic", "measured_utc": "2026-11-26T00:00:00Z"}' > "$B4/out/xcheck/R-FIXED.json"
rm -rf "$B4/out/job"
python3 -I "$HERE/job.py" run --runlist "$T/w.tsv" --box "$B4" --slots 1 --ram-gib 64 > /dev/null 2>&1
check "no cross-check record: nothing runs, the receipt says why" $(grep -q "no cross-check record" "$B4/out/job/matrix/receipts/w1.json"; echo $?)
B5="$T/box5"; mkdir -p "$B5/capsule" "$B5/out/data" "$B5/out/setup" "$B5/out/xcheck"
cp "$B4/out/setup/status.json" "$B5/out/setup/"
echo '{"tools": {"cellrank": {"verdict": "PASS-EXACT"}}}' > "$B5/out/xcheck/crosscheck.json"
echo '{"r": 2.5, "entrants": ["pba"], "machine": "synthetic", "measured_utc": "2026-11-26T00:00:00Z"}' > "$B5/out/xcheck/R-FIXED.json"
python3 -I "$HERE/job.py" run --runlist "$T/w.tsv" --box "$B5" --slots 1 --ram-gib 64 --data-wait-hours 0.0003 > "$T/w5.txt" 2>&1
check "a run whose data never arrive: 'not run: dataset T2 not available'" $(grep -q "not available" "$B5/out/job/matrix/receipts/w1.json"; echo $?)
B6="$T/box6"; mkdir -p "$B6/capsule" "$B6/out/data" "$B6/out/setup" "$B6/out/xcheck"
cp "$B5/out/setup/status.json" "$B5/out/xcheck/crosscheck.json" "$B5/out/xcheck/R-FIXED.json" "$B6/out/setup/" 2>/dev/null
mv "$B6/out/setup/crosscheck.json" "$B6/out/setup/R-FIXED.json" "$B6/out/xcheck/"
date -u > "$B6/out/data/FETCH-DONE"
timeout 20 python3 -I "$HERE/job.py" run --runlist "$T/w.tsv" --box "$B6" --slots 1 --ram-gib 64 > /dev/null 2>&1
check "the fetch has ended without the dataset: the receipt at once, no wait" $(grep -q "the fetch ended without it" "$B6/out/job/matrix/receipts/w1.json"; echo $?)
check "the time limit is round(1800 x r) = 4500 s, and the ledger line names r" $(grep -q '"time_limit_s": 4500' "$B5/out/job/matrix/receipts/w1.json" && grep -q "r = 2.5" "$B5/out/job/matrix/LEDGER-LINES.md"; echo $?)
echo '{"r": 4.6, "entrants": ["pba"]}' > "$B5/out/xcheck/R-FIXED.json"; rm -rf "$B5/out/job"
python3 -I "$HERE/job.py" run --runlist "$T/w.tsv" --box "$B5" --slots 1 --ram-gib 64 > "$T/w6.txt" 2>&1; rc=$?
check "r above 4: the job refuses to start" $([ "$rc" = 4 ] && grep -q "quoted again" "$T/w6.txt"; echo $?)
# the time limit each run receives in its environment (BENCH_TIME_LIMIT, which run_capped.sh reads)
B7="$T/box7"; mkdir -p "$B7/capsule" "$B7/out/data" "$B7/out/xcheck"
printf "$H" > "$T/x.tsv"; row xc1 cellrank 0 1 - >> "$T/x.tsv"
python3 -I "$HERE/job.py" run --runlist "$T/x.tsv" --box "$B7" --tag xcheck --slots 1 --ram-gib 64 --fake > /dev/null 2>&1
echo '{"r": 2.5, "entrants": ["pba"], "machine": "synthetic", "measured_utc": "2026-11-26T00:00:00Z"}' > "$B7/out/xcheck/R-FIXED.json"
printf "$H" > "$T/m.tsv"; row mx1 cellrank 0 0 - | sed 's#results/t/mx1#results/t/mx1m#' >> "$T/m.tsv"
python3 -I "$HERE/job.py" run --runlist "$T/m.tsv" --box "$B7" --slots 1 --ram-gib 64 --fake > /dev/null 2>&1
check "BENCH_TIME_LIMIT in the run's environment: 7200 for the cross-check's runs, round(1800 x 2.5) = 4500 for the matrix's" \
  $(grep -q '"bench_time_limit": "7200"' "$B7/capsule/results/t/xc1/run_status.json" && grep -q '"bench_time_limit": "4500"' "$B7/capsule/results/t/mx1m/run_status.json"; echo $?)
sed 's/^/      /' "$T/job.txt" | grep -E "start (h1|h6|h7|q5a|g1|slow1)|repeated alone|run again as heavy" | head -9
[ "$fail" = 0 ] && echo "job dry run: all checks passed" || echo "job dry run: FAILED"
exit "$fail"
