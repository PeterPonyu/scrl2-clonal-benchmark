#!/usr/bin/env bash
# Box: the cost guard (rules, item 9) and the job launcher. The laptop's watchdog (watchdog.py) is the first guard;
# this one holds the caps when the laptop is asleep or offline. Nothing here can destroy the box.
#   bash benchmark/box/guard.sh start --rate USD_H --cap-usd X --cap-hours H --created-utc 2026-11-26T03:04:42Z \
#        --runlist results/benchmark/box/RUNLIST.tsv --label LABEL [--slots N] [--prescient-on-box 1|0]
#        [--down-usd-per-gb G] [--up-usd-per-gb G] [--idle-hours 2] [--after-done-hours 3] [--grace-min 15]
#        [--idle-limit-min 120] [--rehearsal] [--box /root/bench]
#   bash benchmark/box/guard.sh status | manifest | identity | stop-job | on-restart     [--box /root/bench]
#   bash benchmark/box/guard.sh --dry-run      (laptop: a scratch box folder, a fast clock, a stand-in for the stop call)
# start (once: a second start finds the running guard and pipeline and starts nothing) writes out/guard/guard.conf,
# which cannot be changed later (a cap is never extended), and starts two processes with nohup setsid, each recorded
# by its PID and that process's start time (a PID left by an earlier container is never taken for a live process). It
# exits 0 only if both are alive a few seconds later.
# - the pipeline: setup_box.sh and fetch_data.sh side by side; the cross-check only once both have ended (the fetch,
#   its checksums and tier 2's builds never overlap the timed runs); then the job (job.py), each waited on by its PID;
#   at the end the return manifest and out/PIPELINE-DONE. A setup or cross-check that does not let the job start, or a
#   job that ends without ALL-DONE, leaves out/PIPELINE-STOPPED.
# - the guard loop, every minute: hours since the create and this box's own cost = hours x the rate (the larger of the
#   quote and the API's dph_total, from the laptop) + bytes received and sent x the offer's $/GB down and up. It stops
#   the box, never destroys it, when
#     a. the cost reaches the dollar cap less the margin, or the hours the hour cap less the margin; the margin is one
#        interval plus the whole stop sequence (the grace for the laptop's copy, the job's stop and the manifest, the
#        stop's confirmation);
#     b. out/guard/STOP-REQUEST exists (r above 4 or not measured, a cross-check failure, PBA's memory off by more than
#        10%, the instance key refused for reading or writing, a container restart, the job unable to start anything
#        for want of disk);
#     c. the free disk falls below 10 GiB or 3% of the disk;
#     d. the pipeline stopped (setup or cross-check, or a crash) and --idle-hours passed with no laptop heartbeat
#        (out/guard/LAPTOP-HEARTBEAT, touched by the watchdog);
#     e. the job finished and --after-done-hours passed without the laptop's finish (which destroys the box);
#     f. the idle limit: once the job is done or stopped, or a stop is requested, the box runs at most
#        --idle-limit-min longer (120; the rehearsal's 20), whatever the laptop does or says: a copy that never
#        verifies, or a laptop that never stops or destroys the box, cannot leave it billing until its cap. It is then
#        stopped with its results kept on its disk (out/RESULTS-KEPT-ON-DISK says so; a stopped box keeps its disk until
#        it is destroyed, and starting it again gives the copy back). This stops a box whose outputs the laptop has
#        not verified, against rule 14 (no stop before a verified fetch): the rule's author settles that conflict.
#   Stopping: out/guard/STOP-REASON, the job stopped (its runs recorded as stopped by the guard), the return manifest;
#   then the stop request as soon as the laptop has copied the outputs back after the reason (out/guard/PULLED, which
#   pull.sh touches after a checked pull, newer than STOP-REASON), or once --grace-min has passed for a cap or the
#   disk, or for any reason while the laptop is away (no heartbeat for an hour). While the laptop is present it
#   leaves the stop of a requested or idle stop to the laptop, which stops only after a checked copy (rule 14).
#   The stop request goes with the instance's own key (read from the container's environment, passed on stdin, never
#   printed). It counts as done only when the API reports the instance stopped: an answer of HTTP 200 with
#   success: false is not a stop. Until then it is asked again every 2 minutes; afterwards the state is checked every
#   15 minutes and the stop asked again if the API ever reports the instance running.
# identity prints this container's id and the label the API gives it (for finish_and_destroy.sh's check before a
# destroy). on-restart (the create's onstart runs it at every container start) does nothing on the first start; after a
# restart it writes STOP-REQUEST and starts the guard loop again: nothing else is relaunched.
set -uo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
CAP="$(cd "$HERE/../.." && pwd)"
MODE="${1:-}"; shift || true
BOX=/root/bench; RATE=""; CAPUSD=""; CAPH=""; CREATED=""; DOWN=0; UP=0; SLOTS=""; RUNLIST=""; IDLE=2; AFTER=3; GRACE=15
IDLELIM=120; REHEARSAL=0
LABEL=""; PRESCIENT=1
while [ $# -gt 0 ]; do
  case "$1" in
    --box) BOX="$2"; shift 2 ;; --rate) RATE="$2"; shift 2 ;; --cap-usd) CAPUSD="$2"; shift 2 ;;
    --cap-hours) CAPH="$2"; shift 2 ;; --created-utc) CREATED="$2"; shift 2 ;; --down-usd-per-gb) DOWN="$2"; shift 2 ;;
    --up-usd-per-gb) UP="$2"; shift 2 ;; --idle-limit-min) IDLELIM="$2"; shift 2 ;; --rehearsal) REHEARSAL=1; shift ;;
    --slots) SLOTS="$2"; shift 2 ;; --runlist) RUNLIST="$2"; shift 2 ;; --idle-hours) IDLE="$2"; shift 2 ;;
    --after-done-hours) AFTER="$2"; shift 2 ;; --grace-min) GRACE="$2"; shift 2 ;; --label) LABEL="$2"; shift 2 ;;
    --prescient-on-box) PRESCIENT="$2"; shift 2 ;;
    *) echo "unknown option $1" >&2; exit 2 ;;
  esac
done
# refuse to act on a machine that is not a box (the laptop): root, and the marker up.sh writes after the capsule check
require_box() { if [ "$(id -u)" != 0 ] || [ ! -f "$BOX/out/.box" ]; then
  echo "refused: not a box (needs root and $BOX/out/.box, which up.sh writes); use --dry-run here" >&2; exit 2; fi; }
case "$MODE" in start|pipeline|stop-job|identity) require_box ;; loop) [ "${GUARD_TEST:-0}" = 1 ] || require_box ;; esac
G="$BOX/out/guard"; mkdir -p "$G"
EVERY="${GUARD_EVERY:-60}"
log() { echo "[guard $(date -u +%FT%TZ)] $*" | tee -a "$G/guard.log"; }
pidrec() { echo "$1 $(awk '{print $22}' "/proc/$1/stat" 2>/dev/null)"; }     # the PID and its start time (ticks since boot)
pidof_rec() { cut -d' ' -f1 "$1" 2>/dev/null; }
alive() {   # the recorded process is alive: same PID and same start time (a PID from an earlier container never counts)
  [ -f "$1" ] || return 1
  local p t; read -r p t < "$1"
  [ -n "$p" ] && [ -n "$t" ] && kill -0 "$p" 2>/dev/null && [ "$(awk '{print $22}' "/proc/$p/stat" 2>/dev/null)" = "$t" ]
}
conf() { grep "^$1=" "$G/guard.conf" | cut -d= -f2-; }
envkey() { [ -n "${!1:-}" ] && echo "${!1}" || tr '\0' '\n' < /proc/1/environ 2>/dev/null | sed -n "s/^$1=//p"; }

manifest() {   # out/RETURN-SHA256.txt and out/RETURN-EXCLUDED.tsv (manifest.py); without python3, out/ only
  log "writing the return manifest"                       # logged first: guard.log must not change after hashing
  if command -v python3 > /dev/null; then python3 -I "$HERE/manifest.py" --box "$BOX"
  else
    { echo "# box return manifest $(date -u +%FT%TZ): out/ only (python3 missing: setup ended early)"
      (cd "$BOX" && find out -type f ! -name 'RETURN-SHA256.txt' -size -50M -print0 | sort -z | xargs -0 -r sha256sum); } \
      > "$BOX/out/RETURN-SHA256.txt"
    printf 'path\tbytes\tkind\treason\n' > "$BOX/out/RETURN-EXCLUDED.tsv"
    echo "unknown: python3 missing, no secret scan" > "$BOX/out/RETURN-SECRETS.txt"
    echo "manifest: out/ only, $(($(wc -l < "$BOX/out/RETURN-SHA256.txt") - 1)) files"
  fi
}

selfstop() {   # one stop request with the instance's own key (on stdin, never on a command line); 0 only if the API
               # answered success: true (vast.ai can answer HTTP 200 with success: false)
  local id resp ok
  if [ -n "${BOX_SELFSTOP_CMD:-}" ]; then resp=$(bash -c "$BOX_SELFSTOP_CMD")       # tests: a stand-in for the API
  else
    id="$(envkey CONTAINER_ID)"
    if [ -z "$id" ] || [ -z "$(envkey CONTAINER_API_KEY)" ]; then log "self-stop unavailable: no instance id or key here"; return 1; fi
    resp=$(printf 'Authorization: Bearer %s\n' "$(envkey CONTAINER_API_KEY)" | curl -s --max-time 60 -X PUT -H @- \
           -H 'Content-Type: application/json' --data '{"state": "stopped"}' "https://console.vast.ai/api/v0/instances/$id/")
  fi
  ok=$(printf '%s' "$resp" | python3 -c "
import json, sys
try:
    d = json.load(sys.stdin)
    print('1' if isinstance(d, dict) and d.get('success') is True else
          '0 ' + (str(d.get('msg') or d.get('error') or d)[:120] if isinstance(d, dict) else 'not an object'))
except Exception:
    print('0 unparsable answer')" 2>/dev/null)
  log "stop request: $( [ "${ok%% *}" = 1 ] && echo 'accepted (success: true)' || echo "NOT accepted (${ok#0 })")"
  [ "${ok%% *}" = 1 ]
}

api_state() {   # "intended current actual" as the API reports this instance (asked with its own key; never printed)
  local id json
  if [ -n "${BOX_APISTATE_CMD:-}" ]; then json=$(bash -c "$BOX_APISTATE_CMD")      # tests: a stand-in for the API
  else
    id="$(envkey CONTAINER_ID)"
    [ -n "$id" ] && [ -n "$(envkey CONTAINER_API_KEY)" ] || { echo "unknown unknown unknown"; return; }
    json=$(printf 'Authorization: Bearer %s\n' "$(envkey CONTAINER_API_KEY)" | curl -s --max-time 60 -H @- \
           "https://console.vast.ai/api/v0/instances/$id/?owner=me")
  fi
  printf '%s' "$json" | python3 -c "
import json, sys
try:
    d = json.load(sys.stdin)
    d = d.get('instances', d) if isinstance(d, dict) else {}
    d = d if isinstance(d, dict) else {}
    print(d.get('intended_status') or 'unknown', d.get('cur_state') or 'unknown', d.get('actual_status') or 'unknown')
except Exception:
    print('unknown unknown unknown')" 2>/dev/null || echo "unknown unknown unknown"
}

api_stopped() {   # the API reports the instance stopped: intended stopped, and current stopped or the container exited
  local i c a; read -r i c a < <(api_state)
  echo "$i $c $a" > "$G/API-STATE"
  [ "$i" = stopped ] && { [ "$c" = stopped ] || [ "$a" = exited ] || [ "$a" = stopped ]; }
}

stop_job() {   # the job first (job.py records its running runs as stopped by the guard), then the pipeline, then a sweep
  if alive "$G/job.pid"; then
    kill -TERM "$(pidof_rec "$G/job.pid")" 2>/dev/null
    for _ in $(seq 1 150); do alive "$G/job.pid" || break; sleep 1; done
  fi
  if alive "$G/pipeline.pid"; then
    kill -TERM -- "-$(pidof_rec "$G/pipeline.pid")" 2>/dev/null
    for _ in $(seq 1 30); do alive "$G/pipeline.pid" || break; sleep 1; done
    alive "$G/pipeline.pid" && kill -KILL -- "-$(pidof_rec "$G/pipeline.pid")" 2>/dev/null
  fi
  # each run lives in its own session (job.py lists their leaders in running.pids): none may outlive the stop
  for f in "$BOX"/out/job/*/running.pids; do
    [ -f "$f" ] || continue
    while read -r pid; do [ -n "$pid" ] && kill -KILL -- "-$pid" 2>/dev/null; done < "$f"
  done
  log "job stopped"
}

start_loop() {
  nohup setsid bash "$HERE/guard.sh" loop --box "$BOX" > "$G/loop.out" 2>&1 < /dev/null & pidrec $! > "$G/loop.pid"
}

case "$MODE" in
--dry-run)
  exec bash "$HERE/tests/test_guard.sh" ;;
start)
  exec 8>"$G/start.lock"; flock -n 8 || { echo "another start is in progress"; exit 1; }
  if alive "$G/loop.pid" || alive "$G/pipeline.pid"; then
    log "start: the guard ($(pidof_rec "$G/loop.pid")) or the pipeline ($(pidof_rec "$G/pipeline.pid")) is already running: nothing started"
    exit 0
  fi
  for v in RATE CAPUSD CAPH RUNLIST LABEL; do [ -n "${!v}" ] || { echo "start needs --rate --cap-usd --cap-hours --runlist --label" >&2; exit 2; }; done
  [ -f "$CAP/$RUNLIST" ] || { echo "no run list at $CAP/$RUNLIST" >&2; exit 2; }
  t0=$( [ -n "$CREATED" ] && date -u -d "$CREATED" +%s || stat -c %Y /proc/1 )
  new="rate=$RATE
cap_usd=$CAPUSD
cap_hours=$CAPH
created_epoch=$t0
down_usd_per_gb=$DOWN
up_usd_per_gb=$UP
slots=$SLOTS
runlist=$RUNLIST
label=$LABEL
prescient_on_box=$PRESCIENT
idle_hours=$IDLE
after_done_hours=$AFTER
grace_min=$GRACE
idle_limit_min=$IDLELIM
rehearsal=$REHEARSAL"
  if [ -f "$G/guard.conf" ] && [ "$(cat "$G/guard.conf")" != "$new" ]; then
    log "start refused: guard.conf exists with other values (caps are never changed or extended on a running box)"; exit 2
  fi
  [ -f "$G/guard.conf" ] || echo "$new" > "$G/guard.conf"
  nohup setsid bash "$HERE/guard.sh" pipeline --box "$BOX" > "$BOX/out/pipeline.out" 2>&1 < /dev/null & pidrec $! > "$G/pipeline.pid"
  start_loop
  sleep 5
  if alive "$G/loop.pid" && alive "$G/pipeline.pid"; then
    log "started: guard loop $(pidof_rec "$G/loop.pid"), pipeline $(pidof_rec "$G/pipeline.pid"); caps \$$CAPUSD and ${CAPH} h at \$$RATE/h"
    echo "started guard_alive=1 pipeline_alive=1"
  else
    log "START FAILED: guard alive $(alive "$G/loop.pid" && echo 1 || echo 0), pipeline alive $(alive "$G/pipeline.pid" && echo 1 || echo 0) (out/pipeline.out, out/guard/loop.out)"
    exit 3
  fi
  ;;
pipeline)
  exec 7>"$G/pipeline.lock"; flock -n 7 || { log "pipeline already running"; exit 1; }
  P="$BOX/out"; S="$(conf slots)"; RL="$(conf runlist)"; export PRESCIENT_ON_BOX="$(conf prescient_on_box)"
  RH=$( [ "$(conf rehearsal)" = 1 ] && echo --rehearsal || true )
  log "pipeline: setup and data fetch side by side (PRESCIENT_ON_BOX=$PRESCIENT_ON_BOX${RH:+; the rehearsal})"
  bash "$HERE/setup_box.sh" --box "$BOX" ${S:+--slots "$S"} --prescient-on-box "$PRESCIENT_ON_BOX" $RH > "$P/setup.out" 2>&1 & sp=$!
  bash "$HERE/fetch_data.sh" --box "$BOX" $RH > "$P/fetch.out" 2>&1 & fp=$!
  wait "$sp"; rc=$?
  if [ "$rc" != 0 ]; then
    echo "setup did not pass (exit $rc; out/setup/status.json)" > "$P/PIPELINE-STOPPED"; log "pipeline STOPPED: $(cat "$P/PIPELINE-STOPPED")"
    kill "$fp" 2>/dev/null; manifest; exit 2
  fi
  log "pipeline: setup passed; waiting for the fetch, its checksums and tier 2's builds before any timed run"
  wait "$fp"; frc=$?
  [ "$frc" = 0 ] || log "pipeline: the fetch ended with exit $frc (out/data/*.failed): those datasets' runs get receipts, the matrix is then incomplete (no destroy; the user decides)"
  log "pipeline: cross-check (each entrant alone; r and the memory check)"
  bash "$HERE/crosscheck.sh" --box "$BOX" ${RH:+--tools fatecompass} > "$P/xcheck.out" 2>&1; rc=$?
  if [ "$rc" != 0 ]; then
    echo "the cross-check did not let the job start (exit $rc; out/xcheck/)" > "$P/PIPELINE-STOPPED"
    log "pipeline STOPPED: $(cat "$P/PIPELINE-STOPPED")"; manifest; exit 3
  fi
  . "$BOX/box_env.sh"
  log "pipeline: the job ($CAP/$RL; ${BOX_SLOTS:-1} slots, memory budget ${BOX_RAM_GIB:-?} GiB less ${BOX_RESERVE_GIB:-?} GiB)"
  python3 -I "$HERE/job.py" run --runlist "$CAP/$RL" --tag matrix --box "$BOX" > "$P/job.out" 2>&1 & jp=$!
  pidrec "$jp" > "$G/job.pid"
  wait "$jp"; rc=$?
  manifest
  if [ -f "$P/job/matrix/ALL-DONE" ]; then date -u +%FT%TZ > "$P/PIPELINE-DONE"; log "pipeline DONE"
  else echo "the job ended without ALL-DONE (exit $rc)" > "$P/PIPELINE-STOPPED"; log "pipeline STOPPED: $(cat "$P/PIPELINE-STOPPED")"; fi
  ;;
loop)
  exec 6>"$G/loop.lock"; flock -n 6 || { log "guard loop already running"; exit 1; }
  rate=$(conf rate); capusd=$(conf cap_usd); caph=$(conf cap_hours); t0=$(conf created_epoch); down=$(conf down_usd_per_gb)
  up=$(conf up_usd_per_gb); up=${up:-0}
  idle=$(conf idle_hours); after=$(conf after_done_hours); grace=$(conf grace_min)
  idle_limit=$(conf idle_limit_min); idle_limit=${idle_limit:-120}
  win=$(( grace * 60 + 600 + 300 ))      # the stop sequence: the grace, the job's stop and the manifest, the confirmation
  away_s=$(( grace * 60 > 3600 ? grace * 60 : 3600 ))   # the laptop counts as away after an hour without its heartbeat
                                                          # (longer than a pull's three attempts, which refresh it)
  fake_h=0
  log "guard loop: caps \$$capusd and $caph h at \$$rate/h (+ \$$down/GB down, \$$up/GB up); every $EVERY s; margin $((EVERY + win)) s; idle limit $idle_limit min; never destroys"
  while :; do
    now=$(date +%s)
    if [ -n "${GUARD_FAKE_HOURS_PER_CYCLE:-}" ]; then fake_h=$(awk -v a="$fake_h" -v b="$GUARD_FAKE_HOURS_PER_CYCLE" 'BEGIN {print a + b}'); fi
    read -r rx tx < <(awk -F'[: ]+' 'NR > 2 && $2 != "lo" {r += $3; t += $11} END {print r + 0, t + 0}' /proc/net/dev)
    read -r hours cost stop_usd stop_h < <(awk -v n="$now" -v t="$t0" -v f="$fake_h" -v r="$rate" -v rx="$rx" -v tx="$tx" \
      -v d="$down" -v u="$up" -v cu="$capusd" -v ch="$caph" -v e="$EVERY" -v w="$win" 'BEGIN {
        h = (n - t) / 3600 + f; c = h * r + rx / 1e9 * d + tx / 1e9 * u; m = (e + w) / 3600
        printf "%.4f %.4f %.4f %.4f\n", h, c, cu - m * r, ch - m }')
    read -r free_gib free_pct < <(df -P -k "$BOX" | awk 'NR == 2 {printf "%.1f %.1f\n", $4 / 1048576, 100 * $4 / $2}')
    [ -n "${GUARD_FAKE_FREE_GIB:-}" ] && free_gib=$GUARD_FAKE_FREE_GIB
    hb=$( [ -f "$G/LAPTOP-HEARTBEAT" ] && echo $(( now - $(stat -c %Y "$G/LAPTOP-HEARTBEAT") )) || echo none )
    state=running
    [ -f "$BOX/out/PIPELINE-DONE" ] && state=done
    [ -f "$BOX/out/PIPELINE-STOPPED" ] && state=stopped
    if [ "$state" = running ] && [ -f "$G/pipeline.pid" ] && ! alive "$G/pipeline.pid"; then
      echo "the pipeline ended without finishing (a crash)" > "$BOX/out/PIPELINE-STOPPED"; state=stopped
    fi
    log "hours $hours cost \$$cost (stop at \$$stop_usd or $stop_h h) state $state free_disk ${free_gib} GiB laptop_heartbeat_age_s $hb"
    reason=""; kind=""
    awk -v c="$cost" -v s="$stop_usd" 'BEGIN {exit !(c >= s)}' && reason="cap in dollars: \$$cost reached the stop point \$$stop_usd of the \$$capusd cap" && kind=cap
    [ -z "$reason" ] && awk -v h="$hours" -v s="$stop_h" 'BEGIN {exit !(h >= s)}' && reason="cap in hours: $hours h reached the stop point $stop_h h of the $caph h cap" && kind=cap
    [ -z "$reason" ] && [ -f "$G/STOP-REQUEST" ] && reason="stop requested: $(head -c 300 "$G/STOP-REQUEST")" && kind=request
    [ -z "$reason" ] && awk -v f="$free_gib" -v p="$free_pct" 'BEGIN {exit !(f < 10 || p < 3)}' && reason="disk nearly full: ${free_gib} GiB free (${free_pct}%)" && kind=disk
    if [ -z "$reason" ] && [ "$state" != running ]; then
      since=$(( now - $(stat -c %Y "$BOX/out/PIPELINE-$( [ "$state" = done ] && echo DONE || echo STOPPED)") ))
      lim=$(awk -v x="$( [ "$state" = done ] && echo "$after" || echo "$idle")" 'BEGIN {printf "%d", x * 3600}')
      quiet=$( [ "$hb" = none ] || [ "$hb" -gt "$lim" ] && echo 1 || echo 0 )
      if [ "$since" -ge "$lim" ] && [ "$quiet" = 1 ]; then
        reason="$( [ "$state" = done ] && echo "the job finished and the laptop has not finished the rental" || echo "the pipeline stopped ($(cat "$BOX/out/PIPELINE-STOPPED"))" ) for $((since / 60)) min with no laptop heartbeat"
        kind=idle
      fi
    fi
    # f. the idle limit: the job done or stopped, or a stop requested, for idle_limit min: stop, the results kept on disk
    idle_hit=0; mark=""
    [ "$state" = done ] && mark="$BOX/out/PIPELINE-DONE"
    [ "$state" = stopped ] && mark="$BOX/out/PIPELINE-STOPPED"
    [ -z "$mark" ] && [ -f "$G/STOP-REQUEST" ] && mark="$G/STOP-REQUEST"
    if [ -n "$mark" ] && [ $(( now - $(stat -c %Y "$mark") )) -ge $(( idle_limit * 60 )) ]; then
      idle_hit=1
      copied=$( [ -f "$G/PULLED" ] && [ "$G/PULLED" -nt "$mark" ] && echo "after a verified copy, without the laptop's stop or destroy" || echo "with no verified copy" )
      if [ ! -f "$BOX/out/RESULTS-KEPT-ON-DISK" ]; then
        { echo "$(date -u +%FT%TZ) the idle limit: $(basename "$mark") for $(( (now - $(stat -c %Y "$mark")) / 60 )) min ($idle_limit min allowed), $copied: the box is stopped, not destroyed."
          echo "Its results stay on its disk (out/RETURN-SHA256.txt lists them): a stopped box keeps its disk until it is destroyed; start it again to copy them."; } > "$BOX/out/RESULTS-KEPT-ON-DISK"
        log "IDLE LIMIT: $(head -1 "$BOX/out/RESULTS-KEPT-ON-DISK")"
      fi
      [ -z "$reason" ] && reason="idle limit: $(basename "$mark") for over $idle_limit min, $copied; the results kept on the box's disk" && kind=idlelimit
    fi
    if [ -n "$reason" ]; then
      [ -f "$G/STOP-REASON" ] || { echo "$reason" > "$G/STOP-REASON"; echo "$kind" > "$G/STOP-KIND"; log "STOPPING: $reason"; stop_job; manifest; }
      kind=$(cat "$G/STOP-KIND" 2>/dev/null || echo "$kind")
      t_grace=$(( $(stat -c %Y "$G/STOP-REASON") + grace * 60 ))
      away=$( [ "$hb" = none ] || [ "$hb" -gt "$away_s" ] && echo 1 || echo 0 )
      due=0
      if [ "$idle_hit" = 1 ]; then due=1                                                          # the idle limit
      elif [ -f "$G/PULLED" ] && [ "$G/PULLED" -nt "$G/STOP-REASON" ]; then due=1                # the laptop has the outputs
      elif [ "$now" -ge "$t_grace" ] && { [ "$kind" = cap ] || [ "$kind" = disk ] || [ "$away" = 1 ]; }; then due=1; fi
      if [ "$due" = 0 ]; then
        [ -f "$G/STOP-WAIT.logged" ] || { log "waiting for the laptop's checked copy (PULLED newer than the reason)$( [ "$kind" = cap ] || [ "$kind" = disk ] && echo ", at most until $(date -u -d "@$t_grace" +%T)Z" || echo ", or its absence ($away_s s without a heartbeat)")"; touch "$G/STOP-WAIT.logged"; }
      elif api_stopped; then
        if [ ! -f "$G/SELFSTOP.confirmed" ] || [ $(( now - $(stat -c %Y "$G/SELFSTOP.confirmed") )) -ge 900 ]; then
          date -u +%FT%TZ > "$G/SELFSTOP.confirmed"; log "the API reports this instance stopped ($(cat "$G/API-STATE")); not destroyed (the user decides)"
        fi
      else
        rm -f "$G/SELFSTOP.confirmed"
        last=$( [ -f "$G/SELFSTOP.requested" ] && stat -c %Y "$G/SELFSTOP.requested" || echo 0 )
        if [ $(( now - last )) -ge 120 ] || [ "${GUARD_TEST:-0}" = 1 ]; then
          if selfstop; then date -u +%FT%TZ > "$G/SELFSTOP.requested"; log "stop accepted; waiting for the API to report the instance stopped (API: $(cat "$G/API-STATE"))"
          else touch "$G/SELFSTOP.requested"; log "ALERT: the stop was not accepted (API: $(cat "$G/API-STATE")); asked again in 2 min (the laptop watchdog also stops the box)"; fi
        fi
      fi
    fi
    [ -n "${GUARD_MAX_CYCLES:-}" ] && { GUARD_MAX_CYCLES=$((GUARD_MAX_CYCLES - 1)); [ "$GUARD_MAX_CYCLES" -le 0 ] && break; }
    sleep "$EVERY"
  done
  ;;
manifest) manifest ;;
stop-job) stop_job ;;
on-restart)
  # the create's onstart runs this at every start of the container; on the first start there is no guard.conf yet
  [ -f "$G/guard.conf" ] || exit 0
  echo "the container restarted at $(date -u +%FT%TZ): the pipeline and the job are not relaunched; the box is stopped for the user" > "$G/STOP-REQUEST"
  # a PID file from the previous container may name a live process of this one: alive() checks the start time too
  if alive "$G/loop.pid"; then log "container restart detected: STOP-REQUEST written; the guard loop is running"
  else start_loop; log "container restart detected: STOP-REQUEST written; guard loop started ($(pidof_rec "$G/loop.pid"))"; fi
  ;;
identity)
  # this container's id, and the id and label the API gives it now (the instance key on stdin; never printed)
  id="$(envkey CONTAINER_ID)"
  api=$(printf 'Authorization: Bearer %s\n' "$(envkey CONTAINER_API_KEY)" | curl -s --max-time 60 -H @- \
        "https://console.vast.ai/api/v0/instances/$id/?owner=me" | python3 -c "
import json, sys
try:
    d = json.load(sys.stdin).get('instances') or {}
    print(json.dumps(dict(api_id=str(d.get('id')), api_label=d.get('label'))))
except Exception:
    print(json.dumps(dict(api_id=None, api_label=None)))")
  python3 -c "import json,sys; d=json.loads(sys.argv[2]); d['container_id']=sys.argv[1]; print(json.dumps(d))" "$id" "$api"
  ;;
status)
  echo "box=$BOX"
  [ -f "$G/guard.conf" ] && sed 's/^/conf_/' "$G/guard.conf"
  echo "guard_alive=$(alive "$G/loop.pid" && echo 1 || echo 0)"            # one key=value a line: the watchdog reads them so
  echo "pipeline_alive=$(alive "$G/pipeline.pid" && echo 1 || echo 0)"
  echo "job_alive=$(alive "$G/job.pid" && echo 1 || echo 0)"
  echo "last_guard_line=$(tail -1 "$G/guard.log" 2>/dev/null)"
  for f in PIPELINE-DONE PIPELINE-STOPPED xcheck/NEEDS-DECISION job/matrix/ALL-DONE guard/STOP-REQUEST guard/STOP-REASON guard/SELFSTOP.requested guard/SELFSTOP.confirmed data/FETCH-DONE RESULTS-KEPT-ON-DISK; do
    [ -f "$BOX/out/$f" ] && echo "marker_${f//\//_}=$(head -c 300 "$BOX/out/$f" | tr '\n' ' ')"
  done
  echo "load1=$(cut -d' ' -f1 /proc/loadavg)"
  echo "ncpu=$(getconf _NPROCESSORS_ONLN)"
  echo "free_disk_gib=$(df -P -k "$BOX" | awk 'NR == 2 {printf "%.1f", $4 / 1048576}')"
  [ -f "$BOX/out/job/matrix/STATUS.json" ] && python3 -c "
import calendar, json, sys, time
d = json.load(open(sys.argv[1]))
utc = lambda v: calendar.timegm(time.strptime(v, '%Y-%m-%dT%H:%M:%SZ'))
age = time.time() - utc(d['updated']) if d.get('updated') else -1
print(f\"job_pending={d['pending']}\\njob_running={len(d['running'])}\\njob_done={d['done']}\\njob_all_done={d['all_done']}\\njob_slots={d.get('slots')}\\njob_reserved_gib={d.get('reserved_gib')}\\njob_limit_s={d.get('time_limit_s')}\\njob_status_age_s={int(age)}\")
since = d.get('running_since') or {}
old = [k for k, v in since.items() if time.time() - utc(v) > (d.get('time_limit_s') or 1800) + 900]
print('job_stragglers=' + ','.join(old))" "$BOX/out/job/matrix/STATUS.json"
  echo "data_ok=$(ls "$BOX/out/data/"*.ok 2>/dev/null | wc -l)"
  echo "data_failed=$(ls "$BOX/out/data/"*.failed 2>/dev/null | wc -l)"
  ;;
*) sed -n '2,33p' "$0"; exit 2 ;;
esac
