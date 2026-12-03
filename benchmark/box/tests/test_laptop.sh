#!/usr/bin/env bash
# Laptop dry run of the laptop side against a REAL instance record from an earlier rental, scrubbed into a temporary
# folder (tests/scrub_record.py: ids, prices, charges and times replaced; field names, types and units kept), with the
# vastai CLI replaced by tests/vastai_replay.py (which behaves as the real CLI 1.11.0 does: exit 0 on refusals and HTTP
# errors, {"instances": null} for a gone instance; its offer search runs the real CLI's own parser, offline) and the
# box by a local folder. No network, no box, no benchmark run; the ledger, the key file and every record are scratch.
#   CAPSULE=<capsule built from a commit, holding the run lists> bash benchmark/box/tests/test_laptop.sh [REAL_RECORD.json]
#   default record: ~/Desktop/data/external/vast-box-mirror-m4-20261109/machine.json (`vastai show instance --raw` saved
#   by the 2026-11-09 rental; read in place, never copied into the repository)
# The instance id comes from the scrubbed record (the fixture) or, for the create, from the create's answer; the
# approvals are the exact forms of rental_approval.py.
set -uo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
REAL="${1:-$HOME/Desktop/data/external/vast-box-mirror-m4-20261109/machine.json}"
T="$(mktemp -d "${TMPDIR:-/tmp}/laptop-test.XXXXXX")"; UNITS=()
cleanup() { for u in "${UNITS[@]}"; do systemctl --user stop "$u" 2>/dev/null; done; rm -rf "$T"; }
trap cleanup EXIT
fail=0
check() { if [ "$2" -eq 0 ]; then echo "ok   $1"; else echo "FAIL $1"; fail=1; fi; }
python3 -I "$HERE/tests/scrub_record.py" "$REAL" "$T/scrubbed" || { echo "cannot scrub $REAL"; exit 1; }
export VASTAI_BIN="$HERE/tests/vastai_replay.py" FINISH_RETRY_S=0 VAST_POLL_S=0 PULL_BACKOFF_S=0 \
  VASTAI_LEDGER="$T/VASTAI-LEDGER.md" VAST_KEY_FILE="$T/fake_account_key"
printf 'FAKEACCOUNTKEY%s\n' "$(printf 'a%.0s' $(seq 1 50))" > "$VAST_KEY_FILE"
ID=$(python3 -c "import json,sys; print(json.load(open(sys.argv[1]))['id'])" "$T/scrubbed/record.json")
OFFER=70000001; LABEL=scrl2-matrix-test-0001; APPROVE="rent offer $OFFER, cap \$100 / 24 h, auto-destroy"
replay() { local R="$T/replay-$1"; mkdir -p "$R"; cp "$T/scrubbed/record.json" "$R/"; echo "$R"; }
newrec() { local D="$T/rec-$1"; mkdir -p "$D"
  python3 -c "import json,sys; json.dump(dict(instance_id=sys.argv[1], label=sys.argv[2], offer_id=sys.argv[3], auto_destroy=dict(approval_words=sys.argv[4])), open(sys.argv[5], 'w'))" \
    "${3:-$ID}" "$LABEL" "$OFFER" "${2-$APPROVE}" "$D/RENTAL.json"
  echo "$D"; }
fakebox() {   # a finished job: the kit, a run list run with job.py --fake, receipts, records, PIPELINE-DONE, identity
  local B="$T/box-$1"; mkdir -p "$B/capsule/benchmark" "$B/out/guard" "$B/out/data"
  cp -r "$HERE" "$B/capsule/benchmark/box"; rm -rf "$B/capsule/benchmark/box/dryrun"
  mkdir -p "$B/capsule/results/benchmark/stageb/dryrun/celltag/cellrank"
  echo '{"verdict": "finished", "started": "2026-11-24 00:00:00"}' > "$B/capsule/results/benchmark/stageb/dryrun/celltag/cellrank/run_status.json"
  { echo "# fake capsule"; (cd "$B/capsule" && sha256sum ./results/benchmark/stageb/dryrun/celltag/cellrank/run_status.json); } > "$B/capsule/CAPSULE-SHA256.txt"
  printf 'run_id\tdataset\ttool\theavy\talone\tneeds\tlock\trecord\tcommand\n' > "$B/runlist.tsv"
  for i in 1 2 3 4; do
    printf 'r%s\tc1\tcellrank\t0\t0\tC1\tc1/keep\tresults/benchmark/box-test/r%s/cellrank/run_status.json\tbash x\n' "$i" "$i" >> "$B/runlist.tsv"
  done
  printf 'r5-fail\tc1\tpba\t1\t0\t-\t-\tresults/benchmark/box-test/r5/pba/run_status.json\tbash x\n' >> "$B/runlist.tsv"
  printf 'r6\tc1\tprescient\t0\t1\t-\t-\tresults/benchmark/box-test/r6/prescient/run_status.json\tbash x\n' >> "$B/runlist.tsv"
  [ "${2:-}" = diskfull ] && printf 'r7-diskfull\tc1\twot\t0\t0\t-\t-\tresults/benchmark/box-test/r7/wot/run_status.json\tbash x\n' >> "$B/runlist.tsv"
  [ "${2:-}" = datafail ] && printf 'r8\tt9\tcellrank\t0\t0\tT9\t-\tresults/benchmark/box-test/r8/cellrank/run_status.json\tbash x\n' >> "$B/runlist.tsv"
  date -u > "$B/out/data/C1.ok"; [ "${2:-}" = datafail ] && echo "T9.loom: not complete within its deadline" > "$B/out/data/T9.failed"
  PRESCIENT_ON_BOX="$([ "${2:-}" = gpu-on-laptop ] && echo 0 || echo 1)" python3 -I "$HERE/job.py" run --runlist "$B/runlist.tsv" --box "$B" --slots 2 --ram-gib 252 --fake --fake-data > "$B/job.txt" 2>&1
  date -u +%FT%TZ > "$B/out/PIPELINE-DONE"
  python3 -c "import json,sys; json.dump(dict(container_id=sys.argv[1], api_id=sys.argv[1], api_label=sys.argv[2]), open(sys.argv[3], 'w'))" "$ID" "$LABEL" "$B/out/IDENTITY-TEST.json"
  echo "$B"
}
finish() { local R="$1" B="$2" D="$3"; shift 3
  REPLAY_DIR="$R" bash "$HERE/finish_and_destroy.sh" "$ID" --record "$D" --dry-run ${B:+--fake-box "$B"} "$@" > "$D/finish.txt" 2>&1; echo $?; }
stops() { grep -c '^stop instance' "$1/calls.log" 2>/dev/null || true; }
destroys() { grep -c '^destroy instance' "$1/calls.log" 2>/dev/null || true; }
W="$HERE/watchdog.py"
wd() { local R="$1" D="$2"; shift 2; REPLAY_DIR="$R" python3 -I "$W" "$ID" --label "$LABEL" --dph 1.0 --cap-usd 100 --cap-hours 24 --dir "$D" --every 0 --retry-s 0 --dry-run "$@" > "$D/wd.txt" 2>&1; echo $?; }
setstate() { python3 -c "import json,sys; json.dump(dict(status=sys.argv[2], counts={}, id=sys.argv[3]), open(sys.argv[1] + '/state.json', 'w'))" "$1" "$2" "$ID"; }

# A. the watchdog's evaluation of the record (no call), and its margins
R=$(replay a)
o=$(python3 -I "$W" --test "$R/record.json" --cap-usd 25 --cap-hours 24)
echo "      record as saved (scrubbed): $o"
check "record: 2 h at the scrubbed \$1/h, cost 2 + traffic, under the cap; margin longer than the worst loop" $(echo "$o" | python3 -c "import json,sys; d=json.load(sys.stdin); sys.exit(0 if d['api_ok'] and abs(d['hours'] - 2) < 1e-6 and 2 < d['cost_usd'] < 2.01 and not d['over_cap_usd'] and d['margin_s'] > 3600 else 1)"; echo $?)
o=$(python3 -I "$W" --test "$R/record.json" --cap-usd 25 --cap-hours 24 --now 1700090000)
check "record 25 h later: over the hour cap and the dollar cap's stop point" $(echo "$o" | python3 -c "import json,sys; d=json.load(sys.stdin); sys.exit(0 if d['over_cap_hours'] and d['over_cap_usd'] else 1)"; echo $?)
m=$(python3 -I "$W" --test "$R/record.json" --cap-usd 2 --cap-hours 2 --profile rehearsal | python3 -c "import json,sys; print(json.load(sys.stdin)['margin_s'])")
check "the rehearsal's margin ($m s) leaves a 2 h cap meaningful (stop point after 1 h 30)" $([ "$m" -le 1800 ]; echo $?)
echo '<html>502</html>' > "$T/broken.json"
o=$(python3 -I "$W" --test "$T/broken.json" --cap-usd 25 --cap-hours 24)
check "a broken reading: unknown, never over a cap" $(echo "$o" | python3 -c "import json,sys; d=json.load(sys.stdin); sys.exit(0 if not d['api_ok'] and not d['over_cap_usd'] and not d['over_cap_hours'] else 1)"; echo $?)
echo '{"instances": null}' > "$T/gone.json"
o=$(python3 -I - "$T/gone.json" <<PY
import json, sys
sys.path.insert(0, "$HERE")
import vast_api as V
d = json.load(open(sys.argv[1]))
print(int(V.is_gone({'gone': True}) and not V.is_stopped({'gone': True}) and d['instances'] is None))
PY
)
check "a gone instance ({\"instances\": null}, exit 0) is gone, neither stopped nor a record without states" $([ "$o" = 1 ]; echo $?)
python3 -c "import json,sys; d=json.load(open(sys.argv[1])); d['inet_down_billed']=1e15; json.dump(d, open(sys.argv[2],'w'))" "$R/record.json" "$T/kb.json"
o=$(python3 -I "$W" --test "$T/kb.json" --cap-usd 25 --cap-hours 24)
check "traffic no link could carry (the KB-read-as-GB trap): dropped, not over" $(echo "$o" | python3 -c "import json,sys; d=json.load(sys.stdin); sys.exit(0 if d['notes'] and not d['over_cap_usd'] else 1)"; echo $?)
python3 -c "import json,sys; d=json.load(open(sys.argv[1])); d.update(actual_status='exited', cur_state='running', intended_status='running'); json.dump(d, open(sys.argv[2],'w'))" "$R/record.json" "$T/exited.json"
o=$(python3 -I "$W" --test "$T/exited.json" --cap-usd 25 --cap-hours 24)
check "exited while meant to run: needs a stop, not stopped" $(echo "$o" | python3 -c "import json,sys; d=json.load(sys.stdin); sys.exit(0 if d['needs_stop'] and not d['stopped'] else 1)"; echo $?)

# A2. the approvals: one exact form each, matched whole; negations and stray amounts refused
RA="$HERE/rental_approval.py"; ok=0
for w in "rent offer 70000001, cap \$100 / 24 h, auto-destroy" "rent offer 70000001, cap \$100 / 24 h"; do python3 -I "$RA" rent "$w" > /dev/null || ok=1; done
for w in "rent offer 70000001, cap \$100 / 24 h, no auto-destroy" "rent offer 70000001, cap \$100 / 24 h, auto-destroy, not \$500" \
         "yes: rent offer 70000001, cap \$100 / 24 h, auto-destroy" "rent offer 70000001 at \$3/h, cap \$100 / 24 h, auto-destroy" \
         "rent offer 70000001, cap \$100 / 24 h, do not auto-destroy" "rent offer 70000001, cap \$0 / 24 h"; do
  python3 -I "$RA" rent "$w" > /dev/null && ok=1; done
python3 -I "$RA" destroy "destroy instance $ID" > /dev/null || ok=1
for w in "do not destroy instance $ID" "destroy instance $ID, not yet" "don't destroy instance $ID"; do python3 -I "$RA" destroy "$w" > /dev/null && ok=1; done
check "approval words: the two rent forms and \"destroy instance N\" accepted; 6 rent and 3 destroy variants with negations or stray amounts refused" $([ "$ok" = 0 ]; echo $?)

# B. the hour cap reached in a live loop: copy back, stop (verified), never destroy, alert on the exit
R=$(replay b); B=$(fakebox b); D=$(newrec b)
rc=$(REPLAY_ELAPSED_H=30 wd "$R" "$D" --fake-box "$B" --max-cycles 3)
check "hour cap: exit 4, outputs copied back and checked, the box stopped, no destroy" $([ "$rc" = 4 ] && grep -q '"partial": 1' "$D/pull.json" && grep -q '^stop instance' "$R/calls.log" && ! grep -q destroy "$R/calls.log"; echo $?)
check "every exit raises an alert with the box's state (ALERTS.log, WATCHDOG-EXIT)" $(grep -q 'WATCHDOG-EXIT: .*stopped at a cap.*instance now stopped' "$D/ALERTS.log"; echo $?)
python3 -I "$HERE/rental_record.py" --record "$D" --instance "$ID" --status "a later state" --ledger "$VASTAI_LEDGER" > /dev/null
check "the rental record filled; ONE ledger line per rental; 'stopped' stamped as confirmed" $([ -s "$D/RENTAL.md" ] && [ "$(grep -c "| $ID | $LABEL |" "$VASTAI_LEDGER")" = 1 ] && grep -q "| a later state |" "$VASTAI_LEDGER" && python3 -c "import json,sys; sys.exit(0 if json.load(open(sys.argv[1]))['times_utc'].get('stopped') else 1)" "$D/RENTAL.json"; echo $?)
R=$(replay b2); D=$(newrec b2)
rc=$(REPLAY_ELAPSED_H=30 REPLAY_FAIL=stop:100 wd "$R" "$D" --fake-box "$T/nobox" --max-cycles 2 --max-stop-attempts 2 --stop-alert-after 1)
check "a stop not confirmed: the record does NOT stamp 'stopped'" $([ "$rc" = 4 ] && python3 -c "import json,sys; sys.exit(0 if not json.load(open(sys.argv[1]))['times_utc'].get('stopped') else 1)" "$D/RENTAL.json"; echo $?)

# C. failed API calls: unknown, retried, never over a cap; no stop for it
R=$(replay c); D=$(newrec c)
rc=$(REPLAY_FAIL=instance:3,user:5 wd "$R" "$D" --fake-box "$T/nobox" --max-cycles 2)
check "failed calls (HTTP errors, exit 0, nothing on stdout): unknown, retried three times; no stop, no destroy" $([ "$rc" = 0 ] && grep -q 'instance record unknown (try 3 of 3)' "$D/watchdog.log" && ! grep -qE '^(stop|destroy)' "$R/calls.log"; echo $?)

# C2. a network loss at the cap: the stop is asked again and again, with an alert, never given up silently
R=$(replay c2); B=$(fakebox c2); D=$(newrec c2)
rc=$(REPLAY_ELAPSED_H=30 REPLAY_FAIL=stop:100 wd "$R" "$D" --fake-box "$B" --max-cycles 2 --max-stop-attempts 4 --stop-alert-after 3)
check "stop failing: retried, alerted (ALERT-STOP-PENDING), exit alert says NOT CONFIRMED STOPPED" $([ "$rc" = 4 ] && [ -f "$D/ALERT-STOP-PENDING" ] && grep -q "NOT CONFIRMED STOPPED" "$D/ALERTS.log" && [ "$(stops "$R")" -ge 4 ]; echo $?)
R=$(replay c2b); B=$(fakebox c2b); D=$(newrec c2b)
rc=$(REPLAY_ELAPSED_H=30 REPLAY_STOP_REFUSE=2 REPLAY_STOP_LAG=2 wd "$R" "$D" --fake-box "$B" --max-cycles 2)
check "stop answered success:false twice (CLI exit 0), then lagging: stopped only once the API reports it stopped" $([ "$rc" = 4 ] && [ "$(stops "$R")" -ge 3 ] && grep -q 'stopped at a cap.*; stopped; not destroyed' "$D/ALERTS.log"; echo $?)

# C3. neither the box guard nor the pipeline alive, no DONE marker: a checked copy, then the stop
R=$(replay c3); D=$(newrec c3); B=$(fakebox c3); rm -f "$B/out/PIPELINE-DONE"
rc=$(wd "$R" "$D" --fake-box "$B" --max-cycles 3 --dead-grace-s 0)
check "no guard, no pipeline, no DONE: the copy checked, then the box stopped (exit 7)" $([ "$rc" = 7 ] && grep -q '^stop instance' "$R/calls.log" && [ -f "$B/out/guard/PULLED" ]; echo $?)

# C4. the 30-minute check of the box's use: slots idle while runs wait, twice: an alert
R=$(replay c4); D=$(newrec c4); B="$T/box-idle"; mkdir -p "$B/capsule/benchmark" "$B/out/guard" "$B/out/job/matrix"; cp -r "$HERE" "$B/capsule/benchmark/box"
sleep 300 & keep=$!; for f in loop pipeline; do echo "$keep $(awk '{print $22}' "/proc/$keep/stat")" > "$B/out/guard/$f.pid"; done
python3 -c "import json,sys,time; json.dump(dict(updated=time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()), pending=50, running=[], running_since={}, done=0, all_done=False, slots=8, reserved_gib=0, time_limit_s=4500), open(sys.argv[1],'w'))" "$B/out/job/matrix/STATUS.json"
rc=$(wd "$R" "$D" --fake-box "$B" --max-cycles 3 --util-every 0)
check "utilization: idle slots while runs wait, twice: ALERT-UTILIZATION; logged" $([ -f "$D/ALERT-UTILIZATION" ] && grep -q "0 of 8 slots busy while 50 runs wait" "$D/utilization.log"; echo $?)
kill "$keep" 2>/dev/null

# C5. the container exited while the API means it to run: within the grace an alert and no stop (its restart hook may
#     act first); after it, a copy tried, then the stop
R=$(replay c5); D=$(newrec c5)
rc=$(REPLAY_EXITED=1 wd "$R" "$D" --fake-box "$T/nobox" --max-cycles 2)
check "exited, within the grace: ALERT-EXITED, no stop yet" $([ "$rc" = 0 ] && [ -f "$D/ALERT-EXITED" ] && [ "$(stops "$R")" = 0 ]; echo $?)
R=$(replay c5b); D=$(newrec c5b); B=$(fakebox c5b)
rc=$(REPLAY_EXITED=1 wd "$R" "$D" --fake-box "$B" --max-cycles 2 --exited-grace-s 0)
check "exited, past the grace: a copy tried first, then the stop (exit 5)" $([ "$rc" = 5 ] && grep -q '"partial": 1' "$D/pull.json" && grep -q '^stop instance' "$R/calls.log" && grep -q 'a copy verified' "$D/ALERTS.log"; echo $?)

# C6. up.sh gone without bringing the box up (killed, no UP-DONE): the watchdog stops the box
R=$(replay c6); D=$(newrec c6)
sleep 0.1 & dead=$!; wait "$dead"; echo "$dead 12345" > "$D/up.pid"
rc=$(wd "$R" "$D" --fake-box "$T/nobox" --max-cycles 2)
check "up.sh ended without UP-DONE: the box stopped (exit 5)" $([ "$rc" = 5 ] && grep -q 'up.sh ended without bringing the box up' "$D/ALERTS.log" && grep -q '^stop instance' "$R/calls.log"; echo $?)

# C7. an uncaught exception: an alert each time (systemd restarts the unit); the third stops the box
R=$(replay c7); D=$(newrec c7)
r1=$(wd "$R" "$D" --fake-box "$T/nobox" --crash-test); r2=$(wd "$R" "$D" --fake-box "$T/nobox" --crash-test); r3=$(wd "$R" "$D" --fake-box "$T/nobox" --crash-test)
check "crashes: alerts (ALERT-CRASH), exit 9 for a restart, the third stops the box (exit 8)" $([ "$r1" = 9 ] && [ "$r2" = 9 ] && [ "$r3" = 8 ] && grep -q 'crashed (3 of 3)' "$D/ALERTS.log" && grep -q '^stop instance' "$R/calls.log"; echo $?)

# C8. the API no longer has the instance ({"instances": null}): gone, an alert, no stop asked
R=$(replay c8); D=$(newrec c8); setstate "$R" destroyed
rc=$(wd "$R" "$D" --fake-box "$T/nobox" --max-cycles 2)
check "gone: 'no longer has this instance', exit 0, no stop asked" $([ "$rc" = 0 ] && grep -q 'no longer has this instance' "$D/ALERTS.log" && [ "$(stops "$R")" = 0 ]; echo $?)

# C9. the label held from before the create: the id found by the label; a label that never appears
R=$(replay c9); D=$(newrec c9)
rc=$(REPLAY_DIR="$R" REPLAY_LABEL="$LABEL" python3 -I "$W" --label "$LABEL" --dph 1.0 --cap-usd 100 --cap-hours 24 --dir "$D" --every 0 --retry-s 0 --dry-run --fake-box "$T/nobox" --max-cycles 1 --wait-poll-s 0 > "$D/wd.txt" 2>&1; echo $?)
check "no id given: found by its label in show instances, written to instance_id.txt, watched" $([ "$rc" = 0 ] && [ "$(cat "$D/instance_id.txt")" = "$ID" ] && grep -q "found by its label $LABEL" "$D/watchdog.log"; echo $?)
R=$(replay c9b); D=$(newrec c9b)
rc=$(REPLAY_DIR="$R" python3 -I "$W" --label "$LABEL" --dph 1.0 --cap-usd 100 --cap-hours 24 --dir "$D" --every 0 --retry-s 0 --dry-run --fake-box "$T/nobox" --wait-poll-s 0.1 --label-wait-s 0.5 > "$D/wd.txt" 2>&1; echo $?)
check "a label that never appears: ALERT-NO-INSTANCE after the label wait, nothing stopped" $([ "$rc" = 0 ] && [ -f "$D/ALERT-NO-INSTANCE" ] && [ "$(stops "$R")" = 0 ]; echo $?)

# C10. the rehearsal's forced cap: the done box is held until it, then the cap path (a partial copy, the stop)
R=$(replay c10); B=$(fakebox c10); D=$(newrec c10); date -u +%FT%TZ > "$D/UP-DONE"
rc=$(wd "$R" "$D" --fake-box "$B" --profile rehearsal --force-cap-after-min 0.02 --every 0 --max-cycles 400)
check "rehearsal: the done box held for the forced cap, then stopped at it (exit 4), never destroyed" $([ "$rc" = 4 ] && grep -q "the rehearsal's forced cap" "$D/ALERTS.log" && grep -q '^stop instance' "$R/calls.log" && [ "$(destroys "$R")" = 0 ]; echo $?)

# C11. the laptop's disk too full for the copy: no copy, an alert, no stop (the box guard's idle limit acts)
R=$(replay c11); B=$(fakebox c11); D=$(newrec c11)
rc=$(PULL_MIN_FREE_GB=1000000 wd "$R" "$D" --fake-box "$B" --max-cycles 2)
check "laptop disk short: ALERT-LAPTOP-DISK, nothing copied, the box not stopped" $([ -f "$D/ALERT-LAPTOP-DISK" ] && grep -q '"laptop_disk_short": true' "$D/pull.json" && [ "$(stops "$R")" = 0 ]; echo $?)

# D. the job done, auto-finish approved before the create (the exact form, for RENTAL.json's offer): fetch, check,
#    complete, approval, identity, destroy once, confirm by the list, spend
R=$(replay d); B=$(fakebox d); D=$(newrec d)
rc=$(wd "$R" "$D" --fake-box "$B" --max-cycles 2 --auto-finish)
check "done + auto-finish: finish exit 0, exactly one destroy with -y" $([ "$rc" = 0 ] && [ "$(grep -c "^destroy instance $ID -y$" "$R/calls.log")" = 1 ]; echo $?)
check "done + auto-finish: the exact approval for the offer; identity checked; the instance gone from the list, the other session's untouched" $(grep -q "exactly the auto-destroy form, for offer $OFFER" "$D/finish.log" && grep -q "the box reports container $ID" "$D/finish.log" && grep -q 'is gone; 1 other instance' "$D/finish.log" && ! grep -q 99999999 "$R/calls.log"; echo $?)
check "done + auto-finish: every file checked, strict completeness passed; PULLED carries the manifest's time" $(grep -q '"complete": true' "$D/completeness.json" && python3 -c "import json,sys; sys.exit(0 if not json.load(open(sys.argv[1]))['summary']['strict_problems'] else 1)" "$D/completeness.json" && [ "$(( $(stat -c %Y "$B/out/guard/PULLED") - $(stat -c %Y "$B/out/RETURN-SHA256.txt") ))" -le 1 ] && [ "$(( $(stat -c %Y "$B/out/RETURN-SHA256.txt") - $(stat -c %Y "$B/out/guard/PULLED") ))" -le 1 ]; echo $?)
check "done + auto-finish: spend from this instance's (synthetic) charge line; RENTAL.json says destroyed, credit after kept" $(python3 -c "import json,sys; d=json.load(open(sys.argv[1])); r=json.load(open(sys.argv[2])); sys.exit(0 if d['own_cost_usd'] == 1.0 and r['status'] == 'destroyed' and r['credit_usd']['after'] == 20.0 else 1)" "$D/spend.json" "$D/RENTAL.json"; echo $?)

# D2. the job done, no auto-destroy, the copy never verified: the box is NOT stopped (rule 14); an alert
R=$(replay d2); B=$(fakebox d2); D=$(newrec d2)
rc=$(PULL_TEST_TAMPER=out/job/matrix/RUNLIST.tsv wd "$R" "$D" --fake-box "$B" --max-cycles 2)
check "done, copy not verified after 3 attempts: no stop, ALERT-PULL naming the idle limit, retried later" $([ "$rc" = 0 ] && grep -q 'idle limit' "$D/ALERT-PULL" && [ "$(stops "$R")" = 0 ] && [ "$(grep -c '"partial": 0' "$D/pull.json")" -ge 3 ]; echo $?)
R=$(replay d3); B=$(fakebox d3); D=$(newrec d3)
rc=$(wd "$R" "$D" --fake-box "$B" --max-cycles 2)
check "done, no auto-destroy: the copy verified, then the box stopped; never destroyed" $([ "$rc" = 0 ] && grep -q 'outputs copied and checked; box stopped' "$D/ALERTS.log" && [ "$(destroys "$R")" = 0 ]; echo $?)

# E. a checksum failure at the finish: three attempts, then exit 1 with the box left running (rule 14), not destroyed
R=$(replay e); B=$(fakebox e); D=$(newrec e)
rc=$(PULL_TEST_TAMPER=out/job/matrix/RUNLIST.tsv finish "$R" "$B" "$D")
check "checksum failure: exit 1, three attempts, the box NOT stopped, not destroyed" $([ "$rc" = 1 ] && [ "$(stops "$R")" = 0 ] && [ "$(destroys "$R")" = 0 ] && grep -q "not verified after 3 attempt" "$D/finish.log"; echo $?)

# F. an incomplete run list: stop (after the verified copy), exit 2, the run named
R=$(replay f); B=$(fakebox f); D=$(newrec f)
rm -f "$B/out/job/matrix/receipts/r3.json" "$B/capsule/results/benchmark/box-test/r3/cellrank/run_status.json"
rc=$(finish "$R" "$B" "$D")
check "incomplete: exit 2, box stopped, not destroyed, the missing run named" $([ "$rc" = 2 ] && grep -q '^stop instance' "$R/calls.log" && [ "$(destroys "$R")" = 0 ] && grep -q '"r3"' "$D/completeness.json"; echo $?)
R=$(replay f2); B=$(fakebox f2 diskfull); D=$(newrec f2)
rc=$(finish "$R" "$B" "$D")
check "a run ended on a full disk: exit 2, not destroyed" $([ "$rc" = 2 ] && grep -q "full disk" "$D/completeness.json" && [ "$(destroys "$R")" = 0 ]; echo $?)
R=$(replay f3); B=$(fakebox f3); D=$(newrec f3)
head -c 53000000 /dev/zero > "$B/capsule/results/benchmark/box-test/r1/cellrank/shares.csv"
rc=$(finish "$R" "$B" "$D")
check "a file over 50 MB left behind is not a kind that is never a result: exit 2" $([ "$rc" = 2 ] && grep -q "over 50 MB" "$D/completeness.json"; echo $?)
R=$(replay f4); B=$(fakebox f4); D=$(newrec f4)
printf 'import os, sys\nb = sys.argv[sys.argv.index("--box") + 1]\nopen(os.path.join(b, "out", "RETURN-SHA256.txt"), "w").write("# empty\\n")\nopen(os.path.join(b, "out", "RETURN-EXCLUDED.tsv"), "w").write("path\\tbytes\\tkind\\treason\\n")\nopen(os.path.join(b, "out", "RETURN-SECRETS.txt"), "w").write("0 file(s)\\n")\n' > "$B/capsule/benchmark/box/manifest.py"
rc=$(finish "$R" "$B" "$D")
check "an empty manifest: exit 1, not destroyed, not stopped" $([ "$rc" = 1 ] && grep -q '"empty_manifest": true' "$D/pull.json" && [ "$(stops "$R")" = 0 ]; echo $?)
R=$(replay f5); B=$(fakebox f5); D=$(newrec f5)
cat "$VAST_KEY_FILE" >> "$B/out/job/matrix/logs/r1.log"
rc=$(finish "$R" "$B" "$D")
check "the account key in a fetched log: exit 1, not accepted, file named in SECRET-HITS.txt, one attempt" $([ "$rc" = 1 ] && grep -q "r1.log" "$D/SECRET-HITS.txt" && [ "$(destroys "$R")" = 0 ] && [ "$(grep -c '"secrets": 1' "$D/pull.json")" = 1 ]; echo $?)
R=$(replay f6); B=$(fakebox f6); D=$(newrec f6)
echo "INSTANCEKEYFORTEST0123456789abcdef" >> "$B/out/job/matrix/logs/r2.log"
rc=$(CONTAINER_API_KEY=INSTANCEKEYFORTEST0123456789abcdef finish "$R" "$B" "$D")
check "the instance key in a log: the file stays on the box, the finish stops (exit 2)" $([ "$rc" = 2 ] && grep -q "contains a secret" "$D/RETURN-EXCLUDED.tsv"; echo $?)
R=$(replay f7); B=$(fakebox f7 datafail); D=$(newrec f7)
rc=$(finish "$R" "$B" "$D")
check "a dataset not available: 'did not run on the box (a whole step failed)', exit 2, stopped, not destroyed" $([ "$rc" = 2 ] && grep -q 'did not run on the box (a whole step failed): 1 x dataset T9 failed' "$D/completeness.json" && grep -q '^stop instance' "$R/calls.log" && [ "$(destroys "$R")" = 0 ]; echo $?)
R=$(replay f8); B=$(fakebox f8 gpu-on-laptop); D=$(newrec f8)
rc=$(finish "$R" "$B" "$D")
check "the planned exception (PRESCIENT_ON_BOX=0 leaves its run to the laptop): complete, destroyed" $([ "$rc" = 0 ] && grep -q "PRESCIENT_ON_BOX=0" "$B/out/job/matrix/receipts/r6.json"; echo $?)
R=$(replay f9); B=$(fakebox f9); D=$(newrec f9)
rc=$(PULL_MIN_FREE_GB=1000000 finish "$R" "$B" "$D")
check "the laptop's disk too full at the finish: exit 7, nothing copied, the box NOT stopped" $([ "$rc" = 7 ] && [ "$(stops "$R")" = 0 ] && grep -q "laptop's disk" "$D/FINISH-FAILED"; echo $?)

# G. the destroy: the real CLI exits 0 even when refused; only the list confirms it
R=$(replay g); B=$(fakebox g); D=$(newrec g)
rc=$(REPLAY_DESTROY_REFUSE=1 finish "$R" "$B" "$D")
check "a destroy refused once (CLI exit 0): still listed, asked again, confirmed gone by the list (exit 0, 2 requests)" $([ "$rc" = 0 ] && [ "$(destroys "$R")" = 2 ]; echo $?)
R=$(replay g2); B=$(fakebox g2); D=$(newrec g2)
rc=$(REPLAY_FAIL=destroy:10 finish "$R" "$B" "$D")
check "destroy failing (HTTP errors, CLI exit 0): still listed after three requests: exit 4, box stopped" $([ "$rc" = 4 ] && [ "$(destroys "$R")" = 3 ] && grep -q '^stop instance' "$R/calls.log" && grep -q 'still listed after three destroy requests' "$D/FINISH-FAILED"; echo $?)

# H. approvals and identity: stop, never destroy
for words in "rent, auto-destroy" "rent offer $OFFER, cap \$100 / 24 h, no auto-destroy" "rent offer $OFFER, cap \$100 / 24 h, auto-destroy, not \$500"; do
  R=$(replay h$RANDOM); B=$(fakebox h$RANDOM); D=$(newrec h$RANDOM "$words")
  rc=$(finish "$R" "$B" "$D"); [ "$rc" = 3 ] && [ "$(destroys "$R")" = 0 ] || { echo "      words accepted: $words (exit $rc)"; fail=1; }
done
check "RENTAL.json's words not exactly the auto-destroy form (a negation, a stray amount): exit 3, no destroy" 0
R=$(replay h1); B=$(fakebox h1); D=$(newrec h1 "rent offer $OFFER, cap \$100 / 24 h")
rc=$(finish "$R" "$B" "$D" --approved "do not destroy instance $ID")
check "later words that negate (\"do not destroy instance N\"): exit 3, no destroy" $([ "$rc" = 3 ] && [ "$(destroys "$R")" = 0 ]; echo $?)
R=$(replay h1b); B=$(fakebox h1b); D=$(newrec h1b "rent offer $OFFER, cap \$100 / 24 h")
rc=$(finish "$R" "$B" "$D" --approved "destroy instance $ID")
check "no auto-destroy before the create, the user's later words exactly \"destroy instance N\": destroyed" $([ "$rc" = 0 ] && grep -q "exactly \"destroy instance $ID\"" "$D/finish.log"; echo $?)
R=$(replay h2); B=$(fakebox h2); D=$(newrec h2)
python3 -c "import json,sys; json.dump(dict(container_id=sys.argv[2], api_id=sys.argv[2], api_label='another-label'), open(sys.argv[1],'w'))" "$B/out/IDENTITY-TEST.json" "$ID"
rc=$(finish "$R" "$B" "$D")
check "the box's label is not the one create.sh gave: exit 5, no destroy" $([ "$rc" = 5 ] && [ "$(destroys "$R")" = 0 ]; echo $?)
R=$(replay h3); B=$(fakebox h3); D=$(newrec h3)
python3 -c "import json,sys; json.dump(dict(container_id='20000002', api_id='20000002', api_label='$LABEL'), open(sys.argv[1],'w'))" "$B/out/IDENTITY-TEST.json"
rc=$(finish "$R" "$B" "$D")
check "the box the results came from is another instance: exit 5, no destroy" $([ "$rc" = 5 ] && [ "$(destroys "$R")" = 0 ]; echo $?)
R=$(replay h4); B=$(fakebox h4); D=$(newrec h4 "$APPROVE" 20000002)
rc=$(finish "$R" "$B" "$D")
check "RENTAL.json names another instance: exit 5, no destroy" $([ "$rc" = 5 ] && [ "$(destroys "$R")" = 0 ]; echo $?)
R=$(replay h5); B=$(fakebox h5); D=$(newrec h5); setstate "$R" destroyed
rc=$(finish "$R" "$B" "$D")
check "the instance already gone at the finish: exit 8, nothing asked of it" $([ "$rc" = 8 ] && [ "$(destroys "$R")" = 0 ] && [ "$(stops "$R")" = 0 ]; echo $?)

# I. the finish has a time limit: past it, the box is stopped
R=$(replay i0); B=$(fakebox i0); D=$(newrec i0)
t0=$(date +%s); rc=$(FINISH_TEST_DELAY_S=40 wd "$R" "$D" --fake-box "$B" --max-cycles 2 --auto-finish --finish-timeout-s 2); t1=$(date +%s); sleep 2
check "a finish past its time limit: its whole process group stopped ($((t1 - t0)) s, not 40), exit 6, box stopped, no destroy" $([ "$rc" = 6 ] && [ $((t1 - t0)) -lt 30 ] && grep -q '^stop instance' "$R/calls.log" && [ "$(destroys "$R")" = 0 ] && grep -q 'whole process group stopped' "$D/watchdog.log"; echo $?)

# K. the destroy after a stop at a cap: no SSH; the API's id and label against RENTAL.json; the last copy verified
R=$(replay k); B=$(fakebox k); D=$(newrec k)
REPLAY_DIR="$R" PULL_TIMEOUT_S=60 bash "$HERE/pull.sh" --record "$D" --partial --fake-box "$B" > /dev/null 2>&1; setstate "$R" stopped
rc=$(REPLAY_LABEL="$LABEL" finish "$R" "" "$D" --after-stop --approved "destroy instance $ID")
check "after a stop: identity by the API's id and label (the container id stated as uncheckable), destroyed (exit 0)" $([ "$rc" = 0 ] && grep -q "container id cannot be checked" "$D/finish.log" && [ "$(destroys "$R")" = 1 ]; echo $?)
R=$(replay k2); B=$(fakebox k2); D=$(newrec k2)
REPLAY_DIR="$R" PULL_TIMEOUT_S=60 bash "$HERE/pull.sh" --record "$D" --partial --fake-box "$B" > /dev/null 2>&1; setstate "$R" stopped
rc=$(REPLAY_LABEL="$LABEL" finish "$R" "" "$D" --after-stop)
check "after a stop, the auto-destroy words alone (no later \"destroy instance N\"): exit 3, no destroy" $([ "$rc" = 3 ] && [ "$(destroys "$R")" = 0 ]; echo $?)
R=$(replay k3); D=$(newrec k3); setstate "$R" stopped
rc=$(REPLAY_LABEL="$LABEL" finish "$R" "" "$D" --after-stop --approved "destroy instance $ID")
check "after a stop with no verified copy: exit 1, no destroy" $([ "$rc" = 1 ] && [ "$(destroys "$R")" = 0 ]; echo $?)
R=$(replay k4); B=$(fakebox k4); D=$(newrec k4)
REPLAY_DIR="$R" PULL_TIMEOUT_S=60 bash "$HERE/pull.sh" --record "$D" --partial --fake-box "$B" > /dev/null 2>&1; setstate "$R" stopped
rc=$(REPLAY_LABEL=another-label finish "$R" "" "$D" --after-stop --approved "destroy instance $ID")
check "after a stop, the API's label is not RENTAL.json's: exit 5, no destroy" $([ "$rc" = 5 ] && [ "$(destroys "$R")" = 0 ]; echo $?)
R=$(replay k5); B=$(fakebox k5); D=$(newrec k5); setstate "$R" stopped
rc=$(finish "$R" "$B" "$D")
check "the ordinary finish on a stopped box: exit 9 (use --after-stop), nothing destroyed" $([ "$rc" = 9 ] && [ "$(destroys "$R")" = 0 ]; echo $?)

# J. create.sh: the quotes through the real CLI parser, every refusal before a create, the create with --auto-finish
#    and up.sh end to end, a lost create answer held by the watchdog, the rehearsal's create
R=$(replay j); D="$T/rec-j"; mkdir -p "$D"; B="$T/box-up"
REPLAY_DIR="$R" bash "$HERE/create.sh" quote --record "$D" --dry-run > "$T/j1.txt" 2>&1
check "quote (the real CLI's parser): the three 240 GB+ amd64 datacenter offers with a 16 GB GPU, disk priced in" $(python3 -c "import json,sys; q=json.load(open(sys.argv[1])); sys.exit(0 if [o['id'] for o in q['offers']] == [70000001, 70000003, 70000002] and q['offers'][0]['caps']['usd'] > 0 else 1)" "$D/QUOTE.json" && ! grep -q '^create' "$R/calls.log"; echo $?)
check "the parsed request: cpu_ram >= 240,000 MB, gpu_ram >= 16,000 MB, cpu_arch amd64, 150 GB allocated; \$/GB up quoted" $(python3 -c "import json,sys; b=json.load(open(sys.argv[1])); sys.exit(0 if b['cpu_ram']=={'gte': 240000.0} and b['gpu_ram']=={'gte': 16000.0} and b['cpu_arch']=={'eq': 'amd64'} and b['allocated_storage']==150.0 else 1)" "$R/offers-query.json" && grep -q '\$/GB up' "$D/QUOTE.md"; echo $?)
o=$(REPLAY_DIR="$R" python3 -I "$HERE/vast_api.py" offers "verified=true rentable=true datacenter=true reliability>=0.98 inet_down>=500 cpu_cores_effective>=64 cpu_ram>=204800 disk_space>=150 num_gpus>=1 gpu_ram>=16000" 150)
check "the old units (cpu_ram in MB): the parser asks for 204,800,000 MB and finds nothing" $([ "$o" = "[]" ] && grep -q '"gte": 204800000.0' "$R/offers-query.json"; echo $?)
cr() { REPLAY_DIR="$R" bash "$HERE/create.sh" create --record "$D" --dry-run "$@" > "$T/jr.txt" 2>&1; echo $?; }
CAPS="${CAPSULE:-$(ls "${TMPDIR:-/tmp}"/capsule-commit/capsule-*.tar.gz 2>/dev/null | grep -v worktree | head -1)}"
UPA=(--capsule "${CAPS:-none}" --runlist results/benchmark/box/RUNLIST.tsv --slots 8 --fake-box "$B" --every 0)
pf() { python3 -c "import json,sys; json.dump(dict(image_tag='ok: ubuntu:noble-20261024.1 -> HTTP 200', capsule='ok: from a commit', capsule_sha256=sys.argv[2], **{'pass': True}), open(sys.argv[1],'w'))" "$1" "$2"; }
pf "$D/preflight.json" "$(cut -d' ' -f1 "${CAPS:-none}.sha256" 2>/dev/null)"
GOOD="rent offer 70000001, cap \$100 / 24 h, auto-destroy"
r1=$(cr --offer 70000001 --approved "yes: $GOOD" --auto-finish -- "${UPA[@]}")
r2=$(cr --offer 70000001 --approved "rent offer 70000001, auto-destroy" --auto-finish -- "${UPA[@]}")
r3=$(cr --offer 70000001 --approved "rent offer 70000001, cap \$100 / 24 h" --auto-finish -- "${UPA[@]}")
r3b=$(cr --offer 70000001 --approved "rent offer 70000001, cap \$100 / 24 h, no auto-destroy" --auto-finish -- "${UPA[@]}")
r3c=$(cr --offer 70000001 --approved "rent offer 70000001 at \$3/h, cap \$100 / 24 h, auto-destroy" --auto-finish -- "${UPA[@]}")
r4=$(cr --offer 70000004 --approved "rent offer 70000004, cap \$100 / 24 h, auto-destroy" --auto-finish -- "${UPA[@]}")
r5=$(QUOTE_MAX_AGE_S=-1 cr --offer 70000001 --approved "$GOOD" --auto-finish -- "${UPA[@]}")
r6=$(cr --offer 70000001 --approved "$GOOD" --auto-finish -- --capsule "${CAPS:-none}" --slots 8 --fake-box "$B" --every 0)
r7=$(REPLAY_CREDIT=50 cr --offer 70000001 --approved "$GOOD" --auto-finish -- "${UPA[@]}")
pf "$D/preflight.json" 0000000000000000000000000000000000000000000000000000000000000000
r8=$(cr --offer 70000001 --approved "$GOOD" --auto-finish -- "${UPA[@]}")
pf "$D/preflight.json" "$(cut -d' ' -f1 "${CAPS:-none}.sha256" 2>/dev/null)"
check "create refused before any call: not the exact form (a prefix, no caps, no auto-destroy, a negation, a stray amount), offer not quoted, old quote, up.sh's options, credit, a preflight of another capsule" \
  $([ "$r1$r2$r3$r3b$r3c$r4$r5$r6$r7$r8" = 3333333333 ] && ! grep -q '^create' "$R/calls.log"; echo $?)
B0="$T/rec-real"; mkdir -p "$B0"; n0=$(grep -c . "$R/calls.log")
REPLAY_DIR="$R" bash "$HERE/create.sh" quote --record "$B0" > "$T/j0.txt" 2>&1; rc=$?
check "a real run (no --dry-run) refuses a record folder outside the repository's results/ before any call" $([ "$rc" = 2 ] && grep -q "must lie under" "$T/j0.txt" && [ "$(grep -c . "$R/calls.log")" = "$n0" ]; echo $?)
if [ -n "$CAPS" ]; then
  NEWID=31000017
  rc=$(REPLAY_CREDIT=500 cr --offer 70000001 --approved "$GOOD" --auto-finish -- "${UPA[@]}")
  L=$(python3 -c "import json,sys; print(json.load(open(sys.argv[1]))['label'])" "$D/RENTAL.json" 2>/dev/null); UNITS+=("box-watchdog-$L")
  check "create with --auto-finish: one create call; RENTAL.json holds the new instance id (not the fixture's), the unique label, the words" \
    $([ "$rc" = 0 ] && [ "$(grep -c '^create instance 70000001' "$R/calls.log")" = 1 ] && python3 -c "
import json, sys
r = json.load(open(sys.argv[1])); a = r['auto_destroy']
sys.exit(0 if r['instance_id'] == sys.argv[2] and r['instance_id'] != sys.argv[3] and r['label'].startswith('scrl2-matrix-') and a['approval_words'] == sys.argv[4] and a['approved'] else 1)" "$D/RENTAL.json" "$NEWID" "$ID" "$GOOD"; echo $?)
  check "create: this rental's watchdog started BEFORE the paid call, holding the label" $(python3 -c "
import sys
t = open(sys.argv[1]).read()
sys.exit(0 if 0 <= t.find(\"this rental's watchdog started\") < t.find('creating offer') else 1)" "$D/create.log" && grep -q "box-watchdog-$L" "$D/create.log"; echo $?)
  check "create: the approved offer's own price and the user's caps recorded; code commit and capsule sha256; credit before" $(python3 -c "
import json, sys
r = json.load(open(sys.argv[1]))
sys.exit(0 if r['price_per_hour_usd']['quoted'] == 0.8812 and r['caps']['usd'] == 100 and r['caps']['hours'] == 24 and r['code']['commit'] and len(r['code']['capsule_sha256']) == 64 and r['credit_usd']['before'] == 500.0 else 1)" "$D/RENTAL.json"; echo $?)
  check "create: the key never printed or kept; the onstart holds the self-stop deadline; up.sh done (UP-DONE), machine.json saved" $(! grep -rq SYNTHETICKEY "$D" "$T/jr.txt" && grep -q 'ONSTART-SELFSTOP' "$D/RENTAL.json" && [ -f "$D/UP-DONE" ] && [ -f "$D/times.json" ] && [ -f "$D/machine.json" ]; echo $?)
  check "up: the box's folder made before the capsule copy, checked file by file, the guard start checked" $(grep -q "the box's folder, then the capsule" "$D/up.log" && [ -f "$B/out/.box" ] && grep -q 'guard and pipeline running on the box' "$D/up.log"; echo $?)
  sleep 300 & live=$!; echo "$live $(awk '{print $22}' "/proc/$live/stat")" > "$B/out/guard/loop.pid"; m0=$(stat -c %Y "$B/capsule/CAPSULE-SHA256.txt")
  REPLAY_DIR="$R" bash "$HERE/up.sh" "$NEWID" --dph 0.8812 --cap-usd 100 --cap-hours 24 --record "$D" --capsule "$CAPS" --runlist results/benchmark/box/RUNLIST.tsv --label "$L" --dry-run --fake-box "$B" --every 0 > "$T/j5.txt" 2>&1; rc=$?
  check "up.sh again over a live box: nothing uploaded, unpacked or started" $([ "$rc" = 0 ] && grep -q "the capsule is not uploaded or unpacked again" "$D/up.log" && [ "$(stat -c %Y "$B/capsule/CAPSULE-SHA256.txt")" = "$m0" ]; echo $?)
  kill "$live" 2>/dev/null
  systemctl --user stop "box-watchdog-$L" 2>/dev/null; sleep 0.5
  REPLAY_DIR="$R" bash "$HERE/up.sh" "$NEWID" --record "$D" --watchdog-only --dry-run --fake-box "$B" > "$T/j6.txt" 2>&1; rc=$?
  check "after a laptop reboot: up.sh --watchdog-only starts this rental's watchdog from RENTAL.json, touches nothing else" $([ "$rc" = 0 ] && grep -q "watchdog only: this rental's watchdog" "$D/up.log" && ! grep -q "4. the box's folder" "$T/j6.txt"; echo $?)
  systemctl --user stop "box-watchdog-$L" 2>/dev/null
  R2=$(replay j4); D2=$(newrec j4)
  REPLAY_DIR="$R2" GUARD_UP_TEST_RC=3 GUARD_UP_TEST_RESULT="START FAILED" bash "$HERE/up.sh" "$ID" --dph 1.0 --cap-usd 30 --cap-hours 24 \
    --record "$D2" --capsule "$CAPS" --runlist results/benchmark/box/RUNLIST.tsv --label "$LABEL" --dry-run --fake-box "$T/box-up2" --every 0 > "$T/j4.txt" 2>&1; rc=$?
  UNITS+=("box-watchdog-$LABEL")
  check "up: a guard start that fails ends in a verified stop (exit 5, UP-FAILED, 'box stopped')" $([ "$rc" = 5 ] && grep -q '^stop instance' "$R2/calls.log" && [ -f "$D2/UP-FAILED" ] && grep -q 'box stopped, not destroyed' "$D2/ALERTS.log"; echo $?)
  systemctl --user stop "box-watchdog-$LABEL" 2>/dev/null
  for mode in garbage timeout; do
    R3=$(replay "j5$mode"); D3="$T/rec-j5$mode"; mkdir -p "$D3"; cp "$D/QUOTE.json" "$D/preflight.json" "$D3/"
    WATCHDOG_TEST_CYCLES=200 REPLAY_DIR="$R3" REPLAY_CREDIT=500 REPLAY_CREATE_MODE=$mode REPLAY_CREATE_SLEEP=5 VAST_CREATE_TIMEOUT_S=2 \
      bash "$HERE/create.sh" create --record "$D3" --dry-run --offer 70000001 --approved "$GOOD" -- "${UPA[@]}" > "$T/j5.txt" 2>&1; rc=$?
    L3=$(python3 -c "import json,sys; print(json.load(open(sys.argv[1]))['label'])" "$D3/RENTAL.json" 2>/dev/null); UNITS+=("box-watchdog-$L3")
    for _ in $(seq 1 120); do grep -q "found by its label" "$D3/ALERTS.log" 2>/dev/null && break; sleep 0.25; done
    check "the create's answer $([ $mode = garbage ] && echo unreadable || echo late): exit 4 with the watchdog holding the label; it finds the instance and stops it" \
      $([ "$rc" = 4 ] && [ -f "$D3/CREATE-LOST" ] && grep -q "found by its label" "$D3/ALERTS.log" && grep -q '^stop instance' "$R3/calls.log" && [ ! -f "$D3/up.pid" ]; echo $?)
    systemctl --user stop "box-watchdog-$L3" 2>/dev/null
  done
  RR=$(replay jr); DR="$T/rec-jr"; mkdir -p "$DR"; BR="$T/box-reh"
  REPLAY_DIR="$RR" bash "$HERE/create.sh" quote --record "$DR" --dry-run --rehearsal > "$T/jr1.txt" 2>&1
  pf "$DR/preflight.json" "$(cut -d' ' -f1 "$CAPS.sha256")"
  RO=$(python3 -c "import json,sys; print(json.load(open(sys.argv[1]))['offers'][0]['id'])" "$DR/QUOTE.json")
  REPLAY_DIR="$RR" REPLAY_CREDIT=50 bash "$HERE/create.sh" create --record "$DR" --dry-run --rehearsal --force-cap-after-min 30 --offer "$RO" \
    --approved "rent offer $RO, cap \$2 / 2 h" -- --capsule "$CAPS" --runlist results/benchmark/box/rehearsal/RUNLIST.tsv --fake-box "$BR" --every 0 > "$T/jr2.txt" 2>&1; rc=$?
  LR=$(python3 -c "import json,sys; print(json.load(open(sys.argv[1]))['label'])" "$DR/RENTAL.json" 2>/dev/null); UNITS+=("box-watchdog-$LR")
  check "the rehearsal: a small host quoted (16 GB, no GPU, 40 GB priced), \$2 / 2 h; the create, the watchdog's rehearsal profile and forced cap, the guard started with the rehearsal's settings" \
    $([ "$rc" = 0 ] && python3 -c "import json,sys; q=json.load(open(sys.argv[1])); b=json.load(open(sys.argv[2])); sys.exit(0 if q['rehearsal'] and q['offers'][0]['caps'] == {'usd': 2, 'hours': 2.0} and b['cpu_ram'] == {'gte': 16000.0} and 'num_gpus' not in b and b['allocated_storage'] == 40.0 else 1)" "$DR/QUOTE.json" "$RR/offers-query.json" &&
       grep -q 'profile rehearsal' "$DR/watchdog.log" && grep -q 'forced cap 30.0 min' "$DR/watchdog.log" && grep -q -- '--runlist results/benchmark/box/rehearsal/RUNLIST.tsv .*--rehearsal --grace-min 5 --idle-limit-min 20' "$DR/up.log"; echo $?)
  systemctl --user stop "box-watchdog-$LR" 2>/dev/null
else echo "FAIL create/up: no capsule from a commit (CAPSULE=... or \$TMPDIR/capsule-commit/)"; fail=1; fi

[ "$fail" = 0 ] && echo "laptop dry run: all checks passed" || echo "laptop dry run: FAILED"
exit "$fail"
