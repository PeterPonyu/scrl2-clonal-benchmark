#!/usr/bin/env bash
# Laptop dry run of the box guard (guard.sh loop): a scratch box folder, a fast clock (each cycle adds hours), and a
# stand-in for the API (tests/fake_box_api.py: the stop request's answers, then the instance's state). No network, no
# box, no benchmark run.
#   bash benchmark/box/tests/test_guard.sh        (also: bash benchmark/box/guard.sh --dry-run)
# Checks: the hour cap and the dollar cap stop the job and request a stop after the manifest, and the stop counts as
# done only when the API reports the instance stopped (answers of success: false are asked again); a stopped pipeline
# with no laptop heartbeat stops the box; a finished job with the laptop away does too, and with the laptop present it
# does not; a stop request waits for the laptop's checked copy (PULLED newer than the reason) while the laptop is
# present, and not when it is away; the idle limit stops a done or stopped box, or a pending request, with the laptop
# present and no verified copy, keeping its results on its disk; the disk; a container restart, even with a live
# process under an old PID; the onstart's self-stop deadline (with no guard: stop requests, the key on stdin only;
# with a live guard: none); the guard never calls a destroy; start refuses a machine that is not a box.
set -uo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
T="$(mktemp -d "${TMPDIR:-/tmp}/guard-test.XXXXXX")"; trap 'rm -rf "$T"' EXIT
fail=0
check() { if [ "$2" -eq 0 ]; then echo "ok   $1"; else echo "FAIL $1"; fail=1; fi; }
pidrec() { echo "$1 $(awk '{print $22}' "/proc/$1/stat")"; }
newbox() {   # name rate cap_usd cap_hours idle after [idle_limit_min]
  local B="$T/$1"; mkdir -p "$B/out/guard" "$B/capsule/results/benchmark/x" "$B/out/job/matrix"
  echo "# fake capsule" > "$B/capsule/CAPSULE-SHA256.txt"
  echo '{"verdict": "finished"}' > "$B/capsule/results/benchmark/x/run_status.json"
  printf 'rate=%s\ncap_usd=%s\ncap_hours=%s\ncreated_epoch=%s\ndown_usd_per_gb=0\nup_usd_per_gb=0\nslots=2\nrunlist=x\nlabel=test\nprescient_on_box=1\nidle_hours=%s\nafter_done_hours=%s\ngrace_min=0\nidle_limit_min=%s\nrehearsal=0\n' \
    "$2" "$3" "$4" "$(date +%s)" "$5" "$6" "${7:-120}" > "$B/out/guard/guard.conf"
  echo "$B"
}
API="python3 -I $HERE/tests/fake_box_api.py"
loop() {   # box hours_per_cycle cycles
  GUARD_TEST=1 GUARD_EVERY=0 GUARD_FAKE_HOURS_PER_CYCLE="$2" GUARD_MAX_CYCLES="$3" \
    BOX_SELFSTOP_CMD="$API stop '$1'" BOX_APISTATE_CMD="$API state '$1'" bash "$HERE/guard.sh" loop --box "$1" > "$1/loop.txt" 2>&1
}
requested() { [ -f "$1/out/guard/FAKE-SELFSTOP" ]; }

# 1. the hour cap: a live pipeline and a running run session are stopped, the manifest written, the stop requested
#    and confirmed by the API's state
B=$(newbox hours 1.0 100 2 2 3)
setsid sleep 300 & pidrec $! > "$B/out/guard/pipeline.pid"
setsid sleep 300 & rp=$!; echo "$rp" > "$B/out/job/matrix/running.pids"
loop "$B" 0.6 6
check "hour cap: STOP-REASON names the hour cap" $(grep -q "cap in hours" "$B/out/guard/STOP-REASON" 2>/dev/null; echo $?)
check "hour cap: the pipeline and the run session were killed" $( ! kill -0 "$(cut -d' ' -f1 "$B/out/guard/pipeline.pid")" 2>/dev/null && ! kill -0 "$rp" 2>/dev/null; echo $?)
check "hour cap: the return manifest was written before the stop" $([ -f "$B/out/RETURN-SHA256.txt" ] && grep -q run_status.json "$B/out/RETURN-SHA256.txt"; echo $?)
check "hour cap: the stop requested, then confirmed by the API's state (SELFSTOP.confirmed)" $(requested "$B" && [ -f "$B/out/guard/SELFSTOP.confirmed" ] && grep -q "reports this instance stopped" "$B/out/guard/guard.log"; echo $?)
sed -n '1,8p' "$B/out/guard/guard.log" | sed 's/^/      /'

# 2. the dollar cap ($10 at $8/h): the stop point is the cap less (interval + grace + stop sequence) x the rate
B=$(newbox dollars 8.0 10 24 2 3)
loop "$B" 0.5 6
check "dollar cap: stopped at the dollar stop point (10 - (0 + 0 + 900 s)/3600 x 8 = \$8)" $(grep -q 'cap in dollars' "$B/out/guard/STOP-REASON" && grep -q 'reached the stop point \$8.0000' "$B/out/guard/STOP-REASON"; echo $?)

# 2b. HTTP 200 with success: false is not a stop: asked again until accepted and the API reports the instance stopped
B=$(newbox refused 1.0 100 1 2 3)
FAKE_STOP_ANSWERS=false,false,ok loop "$B" 1 8
check "success: false twice: not counted as stopped, asked again, confirmed only after an accepted request" \
  $([ "$(grep -c . "$B/out/guard/FAKE-SELFSTOP")" = 3 ] && [ "$(grep -c 'NOT accepted' "$B/out/guard/guard.log")" = 2 ] && [ -f "$B/out/guard/SELFSTOP.confirmed" ]; echo $?)
B=$(newbox never 1.0 100 1 2 3)
FAKE_STOP_ANSWERS=false loop "$B" 1 6
check "the API never accepts: never marked stopped, still asking on every cycle" $([ ! -f "$B/out/guard/SELFSTOP.confirmed" ] && [ "$(grep -c . "$B/out/guard/FAKE-SELFSTOP")" -ge 5 ]; echo $?)

# 3. the pipeline stopped (setup failed), no laptop heartbeat: stopped after the idle time (0 h here)
B=$(newbox idle 1.0 100 24 0 3)
echo "setup did not pass (exit 2)" > "$B/out/PIPELINE-STOPPED"
loop "$B" 0.01 3
check "pipeline stopped, laptop silent: stopped" $(grep -q "the pipeline stopped" "$B/out/guard/STOP-REASON" && requested "$B"; echo $?)

# 4. the job finished and the laptop is away: stopped after --after-done-hours (0 h here)
B=$(newbox done-away 1.0 100 24 2 0)
date -u > "$B/out/PIPELINE-DONE"
loop "$B" 0.01 3
check "done, laptop away: stopped, not destroyed" $(grep -q "the job finished and the laptop has not finished" "$B/out/guard/STOP-REASON" && requested "$B"; echo $?)

# 5. the job finished and the laptop's heartbeat is fresh: the guard waits for the laptop's finish
B=$(newbox done-here 1.0 100 24 2 0.5)
date -u > "$B/out/PIPELINE-DONE"; touch "$B/out/guard/LAPTOP-HEARTBEAT"
loop "$B" 0.01 2
check "done, laptop present: no stop" $([ ! -f "$B/out/guard/STOP-REASON" ]; echo $?)

# 6. the guard has no destroy path: no code line (comments aside) sends a DELETE or calls the vastai CLI; its only
#    write to the API is the PUT of {"state": "stopped"} (the identity and state checks only read)
check "guard.sh never destroys (no DELETE, no vastai call; its one write is a stop)" \
  $(! grep -v '^\s*#' "$HERE/guard.sh" | grep -qE 'DELETE|vastai |destroy instance' &&
    [ "$(grep -v '^\s*#' "$HERE/guard.sh" | grep -c -- '-X PUT')" = 1 ] &&
    grep -v '^\s*#' "$HERE/guard.sh" | grep -A1 -- '-X PUT' | grep -q '"state": "stopped"'; echo $?)

# 6b. a STOP-REQUEST with the laptop present waits for the laptop's checked copy (PULLED newer than the reason)
B=$(newbox request-here 1.0 100 24 2 3)
echo "r = 4.6 is above 4: the machine is quoted again" > "$B/out/guard/STOP-REQUEST"; touch "$B/out/guard/LAPTOP-HEARTBEAT"
touch -d '-1 hour' "$B/out/guard/PULLED"                             # an older copy does not count
loop "$B" 0.01 2
first=$(requested "$B"; echo $?)
touch "$B/out/guard/LAPTOP-HEARTBEAT"; sleep 1; touch "$B/out/guard/PULLED"
loop "$B" 0.01 3
check "STOP-REQUEST, laptop present: no stop before PULLED; an older PULLED ignored; stopped once PULLED is newer" \
  $([ "$first" = 1 ] && requested "$B" && grep -q "stop requested: r = 4.6" "$B/out/guard/STOP-REASON"; echo $?)
B=$(newbox request-away 1.0 100 24 2 3)
echo "r = 4.6 is above 4: the machine is quoted again" > "$B/out/guard/STOP-REQUEST"
loop "$B" 0.01 3
check "STOP-REQUEST, laptop away: stopped once the grace has passed (0 min here)" $(requested "$B"; echo $?)

# 6b2. the idle limit: the laptop present (fresh heartbeat), no verified copy: a done box, or a pending request, is
#      stopped once the limit has passed (0 min here), its results kept on its disk; before the limit (120 min), not
B=$(newbox idle-done 1.0 100 24 2 3 0)
date -u > "$B/out/PIPELINE-DONE"; touch "$B/out/guard/LAPTOP-HEARTBEAT"
loop "$B" 0.01 3
check "idle limit, the job done, laptop present, no verified copy: stopped, RESULTS-KEPT-ON-DISK written" \
  $(requested "$B" && grep -q "idle limit" "$B/out/guard/STOP-REASON" && grep -q "with no verified copy" "$B/out/RESULTS-KEPT-ON-DISK"; echo $?)
B=$(newbox idle-request 1.0 100 24 2 3 0)
echo "the cross-check failed for pba (FAIL-NUMERIC)" > "$B/out/guard/STOP-REQUEST"; touch "$B/out/guard/LAPTOP-HEARTBEAT"
loop "$B" 0.01 3
check "idle limit, a stop requested, laptop present, no verified copy: stopped (results kept on its disk)" $(requested "$B" && [ -f "$B/out/RESULTS-KEPT-ON-DISK" ]; echo $?)
B=$(newbox idle-early 1.0 100 24 2 3 120)
date -u > "$B/out/PIPELINE-DONE"; touch "$B/out/guard/LAPTOP-HEARTBEAT"
loop "$B" 0.01 2
check "before the idle limit (120 min), laptop present: no stop" $([ ! -f "$B/out/guard/STOP-REASON" ] && ! requested "$B"; echo $?)

# 6c. the disk nearly full: stopped before it fills
B=$(newbox disk 1.0 100 24 2 3)
GUARD_FAKE_FREE_GIB=6 loop "$B" 0.01 3
check "disk below 10 GiB free: stopped before it fills" $(grep -q "disk nearly full" "$B/out/guard/STOP-REASON" && requested "$B"; echo $?)

# 6d. a container restart: the onstart hook writes STOP-REQUEST and starts the guard loop again, which stops the box;
#     loop.pid from the old container names a live process here (another PID owner), which must not count as the guard
B=$(newbox restart 1.0 100 24 2 3)
sleep 300 & other=$!; echo "$other 1" > "$B/out/guard/loop.pid"         # a live PID with another process's start time
GUARD_TEST=1 GUARD_EVERY=0 GUARD_MAX_CYCLES=4 BOX_SELFSTOP_CMD="$API stop '$B'" BOX_APISTATE_CMD="$API state '$B'" \
  bash "$HERE/guard.sh" on-restart --box "$B" > "$B/restart.txt" 2>&1
for _ in $(seq 1 50); do [ -f "$B/out/guard/SELFSTOP.confirmed" ] && break; sleep 0.2; done
check "restart: an old container's PID not trusted; STOP-REQUEST written, the loop started, the box stopped" \
  $(grep -q "container restarted" "$B/out/guard/STOP-REQUEST" && grep -q "guard loop started" "$B/out/guard/guard.log" && requested "$B"; echo $?)
kill "$other" 2>/dev/null
B=$(newbox first-start 1.0 100 24 2 3); rm "$B/out/guard/guard.conf"
bash "$HERE/guard.sh" on-restart --box "$B" > /dev/null 2>&1
check "first start (no guard.conf): the hook does nothing" $([ ! -f "$B/out/guard/STOP-REQUEST" ]; echo $?)

# 6e. the onstart's self-stop deadline (onstart.sh), with a stand-in for curl: no guard: stop requests, the instance key
#     on stdin and never in the arguments; a live guard loop (PID and start time): no request
O="$T/onstart"; mkdir -p "$O/bin" "$O/box/out/guard"
printf '#!/usr/bin/env bash\n{ echo "args: $*"; echo "stdin-has-key: $(grep -c "Bearer FAKEINSTANCEKEY" -)"; } >> %s/curl.log\n' "$O" > "$O/bin/curl"; chmod +x "$O/bin/curl"
run_onstart() { ( PATH="$O/bin:$PATH" CONTAINER_API_KEY=FAKEINSTANCEKEY CONTAINER_ID=4242 \
  bash -c "$(bash "$HERE/onstart.sh" --parts deadline --deadline-s 0.5 --retry-s 1 --box "$O/box" --stamp "$O/stamp")" ) ; }
sleep 300 & live=$!; echo "$live $(awk '{print $22}' "/proc/$live/stat")" > "$O/box/out/guard/loop.pid"; touch "$O/box/out/guard/guard.conf"
run_onstart; sleep 2.5
with_guard=$( [ -f "$O/curl.log" ] && grep -c PUT "$O/curl.log" || echo 0 )
kill "$live" 2>/dev/null; rm -f "$O/curl.log"
run_onstart; sleep 2.8
check "onstart deadline: a live guard, no request ($with_guard); no guard, stop requests ($(grep -c PUT "$O/curl.log")) with the key on stdin only" \
  $([ "${with_guard:-0}" = 0 ] && [ "$(grep -c PUT "$O/curl.log")" -ge 2 ] && [ "$(grep -c 'stdin-has-key: 1' "$O/curl.log")" = "$(grep -c PUT "$O/curl.log")" ] && ! grep -q 'args:.*FAKEINSTANCEKEY' "$O/curl.log"; echo $?)
for p in $(pgrep -f -- "--stamp $O/stamp" 2>/dev/null) $(ps -eo pid,args | awk -v s="$O/stamp" 'index($0, s) && !/awk/ {print $1}'); do [ "$p" != "$$" ] && kill "$p" 2>/dev/null; done

# 7. start refuses other caps on a box that has a guard.conf (no extension); here as an unprivileged dry run it is
#    refused even earlier, as not a box
B=$(newbox refuse 1.0 100 24 2 3)
bash "$HERE/guard.sh" start --box "$B" --rate 1 --cap-usd 999 --cap-hours 99 --slots 1 --runlist x > "$B/start.txt" 2>&1
check "start on a machine that is not a box: refused" $(grep -q "refused: not a box" "$B/start.txt"; echo $?)

[ "$fail" = 0 ] && echo "guard dry run: all checks passed" || echo "guard dry run: FAILED"
exit "$fail"
