#!/usr/bin/env bash
# Laptop, right after the create (create.sh execs it at once; the create's output, which holds an instance key, is never
# echoed): brings the box up and hands it to the box's own guard and pipeline.
#   bash benchmark/box/up.sh ID --dph QUOTED --cap-usd X --cap-hours H --record DIR --capsule FILE.tar.gz \
#        --runlist results/benchmark/box/RUNLIST.tsv --label LABEL [--offer OFFER] [--slots N] [--prescient-on-box 1|0]
#        [--created-utc T] [--down-usd-per-gb G] [--up-usd-per-gb G] [--auto-finish] [--every 300]
#        [--profile matrix|rehearsal] [--rehearsal [--force-cap-after-min M]]
#   bash benchmark/box/up.sh ID --record DIR --watchdog-only
#        after a laptop reboot (transient units do not survive it): this rental's watchdog again, from RENTAL.json's
#        label, caps and price; nothing else (no SSH, no capsule)
#   bash benchmark/box/up.sh ID ... --validate      every check of the options, the capsule, the run list and the record
#                                                    folder, with no call and no box (create.sh runs it before the create)
#   bash benchmark/box/up.sh ID ... --dry-run --fake-box LOCAL_DIR     (VASTAI_BIN=tests/vastai_replay.py; no network)
# The dry run takes the same steps in the same order; only the transport differs (bash and cp for ssh and scp).
# 1. This rental's watchdog (watchdog_unit.sh: the transient user unit box-watchdog-<label>, which create.sh started
#    before the paid create, holding the label) is checked; if it does not run, it is started from the instance id.
#    This rental's unit and lock are checked, not any other box's; it is never started twice.
#    Then the options are checked again (as by --validate). With --auto-finish, RENTAL.json's approval words must name
#    the offer this instance was created from and say auto-destroy; otherwise the watchdog will stop, not destroy.
# 2. Waits for "running" (15 s polls, 15 minutes); a daemon error, a container that exits, or no "running" in time:
#    the box is stopped (exit 2).
# 3. SSH within 2 minutes of "running": the direct address, then the gateway, 15-second connection attempts; refused
#    after 2 minutes: `vastai logs` is read at once, reduced to flags (never printed); "bad ownership or modes" needs a
#    recycle, which only the user approves. The box is stopped (exit 3). DIR/ssh.env is written.
#    The instance record is saved (DIR/machine.json) once the box runs.
# 4. If the box already runs a guard or a pipeline (up.sh run again over a live box), nothing is uploaded, unpacked
#    or started. Otherwise the box's folder is made first, then the capsule goes up with its sha256, is checked on the box file by file and
#    unpacked into /root/bench/capsule (exit 4 and a stopped box if any check fails). /root/bench/out/.box marks the
#    machine as a box for the box scripts.
# 5. `guard.sh status` first: a guard or pipeline already running is never started twice. Then `guard.sh start` with the
#    caps, the rate (max of the quote and the API's dph_total) and the label; its exit status and both processes being
#    alive are checked, or the box is stopped (exit 5). DIR/UP-DONE marks success.
# Every exit before UP-DONE ends in a verified stop: the stop is asked and the instance record polled until the API
# reports it stopped (15 minutes; 5 in a rehearsal), with an alert either way; DIR/UP-FAILED tells the watchdog, which
# keeps asking if the API has not confirmed. If no watchdog runs, up.sh does not exit until the API reports the
# instance stopped: it keeps asking, alerting every round. An unexpected end (an error, a signal) does the same, and if
# this shell is killed outright the watchdog sees up.sh gone without UP-DONE and stops the box itself.
set -uo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT="$(cd "$HERE/../.." && pwd)"
ID="${1:-}"; shift || true
DPH=""; CAPUSD=""; CAPH=""; REC=""; CAPSULE=""; SLOTS=""; RUNLIST=""; CREATED=""; DOWN=0; UPC=0; AUTO=0; LABEL=""; OFFER=""
PRESCIENT="${PRESCIENT_ON_BOX:-1}"; EVERY=""; DRY=0; FAKE=""; BOX=/root/bench; VALIDATE=0; STEP=0
PROFILE=matrix; REH=0; FORCE=""; WDONLY=0
while [ $# -gt 0 ]; do
  case "$1" in
    --dph) DPH="$2"; shift 2 ;; --cap-usd) CAPUSD="$2"; shift 2 ;; --cap-hours) CAPH="$2"; shift 2 ;;
    --record) REC="$2"; shift 2 ;; --capsule) CAPSULE="$2"; shift 2 ;; --slots) SLOTS="$2"; shift 2 ;;
    --runlist) RUNLIST="$2"; shift 2 ;; --created-utc) CREATED="$2"; shift 2 ;; --down-usd-per-gb) DOWN="$2"; shift 2 ;;
    --up-usd-per-gb) UPC="$2"; shift 2 ;; --auto-finish) AUTO=1; shift ;; --label) LABEL="$2"; shift 2 ;;
    --offer) OFFER="$2"; shift 2 ;; --prescient-on-box) PRESCIENT="$2"; shift 2 ;; --every) EVERY="$2"; shift 2 ;;
    --dry-run) DRY=1; shift ;; --fake-box) FAKE="$2"; shift 2 ;; --validate) VALIDATE=1; shift ;;
    --profile) PROFILE="$2"; shift 2 ;; --rehearsal) REH=1; PROFILE=rehearsal; shift ;;
    --force-cap-after-min) FORCE="$2"; shift 2 ;; --watchdog-only) WDONLY=1; shift ;;
    *) echo "unknown option $1" >&2; exit 2 ;;
  esac
done
[ "$DRY" = 1 ] && [ -n "$FAKE" ] && BOX="$FAKE"
COLS=$'run_id\tdataset\ttool\theavy\talone\tneeds\tlock\trecord\tcommand'

validate() {   # everything up.sh needs, with no call and no box
  local bad=() v head list
  for v in ID DPH CAPUSD CAPH REC CAPSULE RUNLIST LABEL; do [ -n "${!v}" ] || bad+=("${v} missing"); done
  for v in DPH CAPUSD CAPH DOWN UPC; do [[ "${!v}" =~ ^[0-9]+(\.[0-9]+)?$ ]] || bad+=("$v is not a number (${!v})"); done
  [ -z "$EVERY" ] || [[ "$EVERY" =~ ^[0-9]+$ ]] || bad+=("--every is not a whole number")
  [ "$PROFILE" = matrix ] || [ "$PROFILE" = rehearsal ] || bad+=("--profile must be matrix or rehearsal")
  [ -z "$FORCE" ] || { [ "$REH" = 1 ] && [[ "$FORCE" =~ ^[0-9]+(\.[0-9]+)?$ ]]; } || bad+=("--force-cap-after-min is for the rehearsal only")
  [ -z "$SLOTS" ] || [[ "$SLOTS" =~ ^[1-9][0-9]*$ ]] || bad+=("--slots is not a positive number")
  [ "$PRESCIENT" = 0 ] || [ "$PRESCIENT" = 1 ] || bad+=("--prescient-on-box must be 0 or 1")
  [[ "$LABEL" =~ ^scrl2-matrix-[A-Za-z0-9-]+$ ]] || bad+=("the label is not one create.sh makes ($LABEL)")
  if [ ! -f "$CAPSULE" ] || [ ! -f "$CAPSULE.sha256" ]; then bad+=("no capsule or no .sha256 ($CAPSULE)")
  elif ! (cd "$(dirname "$CAPSULE")" && sha256sum -c --quiet "$(basename "$CAPSULE").sha256" > /dev/null 2>&1); then bad+=("the capsule does not match its .sha256")
  else
    head=$(tar -xzOf "$CAPSULE" ./CAPSULE-SHA256.txt 2>/dev/null | head -1)
    case "$head" in *"capsule of scrl2-paper: commit "*) ;; *WORKTREE*) [ "$DRY" = 1 ] || bad+=("the capsule is not from a commit (WORKTREE)") ;; *) bad+=("the capsule has no CAPSULE-SHA256.txt header") ;; esac
    if [ -n "$RUNLIST" ]; then
      list=$(tar -tzf "$CAPSULE" 2>/dev/null)                     # (no grep -q on a pipe: pipefail and SIGPIPE)
      grep -qx "./$RUNLIST" <<< "$list" || bad+=("the run list $RUNLIST is not in the capsule")
      [ "$(tar -xzOf "$CAPSULE" "./$RUNLIST" 2>/dev/null | grep -v '^#' | head -1)" = "$COLS" ] || bad+=("the run list's header is not job.py's")
    fi
  fi
  if [ "$DRY" = 1 ]; then
    case "${VASTAI_BIN:-}" in *vastai_replay*) ;; *) bad+=("--dry-run needs VASTAI_BIN=tests/vastai_replay.py") ;; esac
    [ -n "$FAKE" ] || bad+=("--dry-run needs --fake-box")
  else
    case "$(mkdir -p "$REC" && cd "$REC" && pwd)/" in "$ROOT/results/"*) ;; *) bad+=("the record folder must lie under $ROOT/results/ (never /tmp)") ;; esac
  fi
  [ "${#bad[@]}" = 0 ] && return 0
  printf 'up.sh --validate: %s\n' "$(IFS=';'; echo "${bad[*]}")"; return 1
}
if [ "$VALIDATE" = 1 ]; then validate && { echo "up.sh --validate: ok"; exit 0; } || exit 2; fi
[ -n "$ID" ] && [ -n "$REC" ] || { sed -n '2,10p' "$0"; exit 2; }   # nothing can be guarded without the id and a record

mkdir -p "$REC"
API=(timeout 180 python3 -I "$HERE/vast_api.py")
STOPC=$([ "$PROFILE" = rehearsal ] && echo 300 || echo 900)                   # how long one verified stop may take
STOP=(timeout $((STOPC + 60)) python3 -I "$HERE/vast_api.py")                   # (no shorter outer limit cuts it)
WDU() {   # this rental's watchdog: check, else start (watchdog_unit.sh)
  [ -n "$LABEL" ] || LABEL=$(python3 -c "import json,sys; print(json.load(open(sys.argv[1])).get('label') or '')" "$REC/RENTAL.json" 2>/dev/null)
  bash "$HERE/watchdog_unit.sh" check --label "$LABEL" --record "$REC" 2>&1 && return 0
  local a=(--label "$LABEL" --record "$REC" --dph "$DPH" --cap-usd "$CAPUSD" --cap-hours "$CAPH" --id "$ID" --profile "$PROFILE")
  [ -n "$EVERY" ] && a+=(--every "$EVERY"); [ "$AUTO" = 1 ] && a+=(--auto-finish); [ -n "$FORCE" ] && a+=(--force-cap-after-min "$FORCE")
  [ "$DRY" = 1 ] && a+=(--dry-run --fake-box "$FAKE")
  bash "$HERE/watchdog_unit.sh" start "${a[@]}" 2>&1
}
if [ "$WDONLY" = 1 ]; then          # after a laptop reboot: the watchdog only, from RENTAL.json; no SSH, no capsule
  read -r LABEL CAPUSD CAPH DPH AUTO PROFILE < <(python3 -c "
import json, sys
r = json.load(open(sys.argv[1])); c = r.get('caps') or {}; a = r.get('auto_destroy') or {}
print(r.get('label') or '-', c.get('usd') or '-', c.get('hours') or '-', (r.get('price_per_hour_usd') or {}).get('quoted') or '-',
      int(bool(a.get('approved'))), r.get('profile') or 'matrix')" "$REC/RENTAL.json" 2>/dev/null)
  [ "${LABEL:--}" != - ] && [ "${CAPUSD:--}" != - ] && [ "${DPH:--}" != - ] || { echo "--watchdog-only: RENTAL.json lacks the label, caps or price"; exit 2; }
  out=$(WDU) && { echo "[up $(date -u +%FT%TZ)] watchdog only: $out" | tee -a "$REC/up.log"; exit 0; }
  echo "[up $(date -u +%FT%TZ)] watchdog only: FAILED: $out" | tee -a "$REC/up.log"; exit 1
fi
LEDGER="${VASTAI_LEDGER:-$ROOT/notes/benchmark/VASTAI-LEDGER.md}"
say() { echo "[up $(date -u +%FT%TZ)] $*" | tee -a "$REC/up.log"; }
field() { python3 -c "import json,sys; t=sys.stdin.read(); print(json.loads(t).get(sys.argv[1], '') if t.startswith('{') else '')" "$1"; }
mark() { python3 -c "
import json, os, sys, time
p = os.path.join(sys.argv[1], 'times.json')
d = json.load(open(p)) if os.path.exists(p) else {}
d.setdefault(sys.argv[2], time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())); json.dump(d, open(p, 'w'), indent=1)" "$REC" "$1" 2>/dev/null; }
record() { python3 -I "$HERE/rental_record.py" --record "$REC" --instance "$ID" --status "$1" --ledger "$LEDGER" ${2:-} >> "$REC/up.log" 2>&1 || true; }
stop_exit() {   # code, reason: a verified stop (the API must report the instance stopped), an alert, a record
  trap - EXIT INT TERM HUP
  say "STOP: $2"
  echo "$(date -u +%FT%TZ) $2" > "$REC/UP-FAILED"
  local res n=0
  while :; do
    n=$((n + 1))
    res=$(VAST_POLL_S="$([ "$DRY" = 1 ] && echo 0 || echo 20)" "${STOP[@]}" stop-verified "$ID" "$([ "$DRY" = 1 ] && echo 1 || echo "$STOPC")")
    [ "$res" = stopped ] && break
    if bash "$HERE/watchdog_unit.sh" check --label "$LABEL" --record "$REC" > /dev/null 2>&1; then
      res="NOT CONFIRMED STOPPED (this rental's watchdog runs and keeps asking)"; break; fi
    # no watchdog runs: up.sh does not exit until the API reports the instance stopped
    echo "$(date -u +%FT%TZ) up.sh, instance $ID: NOT CONFIRMED STOPPED after round $n and no watchdog runs: up.sh keeps asking" >> "$REC/ALERTS.log"
    [ "$DRY" = 1 ] || notify-send -u critical "box $ID" "not confirmed stopped; no watchdog; up.sh keeps asking" 2>/dev/null || true
    [ -n "${UP_TEST_MAX_STOP_ROUNDS:-}" ] && [ "$n" -ge "$UP_TEST_MAX_STOP_ROUNDS" ] && { res="NOT CONFIRMED STOPPED (test: rounds ended)"; break; }
    sleep "$([ "$DRY" = 1 ] && echo 0 || echo 60)"
  done
  echo "$(date -u +%FT%TZ) up.sh, instance $ID, step $STEP: $2; box $res, not destroyed" | tee -a "$REC/INCIDENTS.txt" >> "$REC/ALERTS.log"
  [ "$DRY" = 1 ] || notify-send -u critical "box $ID" "$2; box $res" 2>/dev/null || true
  record "stopped by up.sh at step $STEP: $2 ($res)" "$([ "$res" = stopped ] && echo --stopped)"
  say "box $res; not destroyed"
  exit "$1"
}
on_exit() { local rc=$?; [ -f "$REC/UP-DONE" ] || stop_exit 9 "up.sh ended unexpectedly at step $STEP (exit $rc)"; }
trap on_exit EXIT
trap 'stop_exit 8 "up.sh interrupted by a signal at step $STEP"' INT TERM HUP
echo "$$ $(awk '{print $22}' "/proc/$$/stat")" > "$REC/up.pid"; rm -f "$REC/UP-DONE" "$REC/UP-FAILED"
CREATED="${CREATED:-$(cat "$REC/created_utc.txt" 2>/dev/null || date -u +%FT%TZ)}"
echo "$CREATED" > "$REC/created_utc.txt"

STEP=1
say "1. this rental's watchdog (box-watchdog-$LABEL; caps \$$CAPUSD and $CAPH h at quoted \$$DPH/h; profile $PROFILE)"
w=$(WDU) || stop_exit 1 "this rental's watchdog does not run and could not be started ($w)"
say "$w"
case "$w" in *"NO lock listed"*) echo "$(date -u +%FT%TZ) no sleep lock for box-watchdog-$LABEL" >> "$REC/INCIDENTS.txt" ;; esac
validate > "$REC/validate.txt" 2>&1 || stop_exit 2 "$(tail -1 "$REC/validate.txt")"
[ -f "$REC/RENTAL.json" ] || cp "$HERE/RENTAL.json" "$REC/RENTAL.json"
if [ "$AUTO" = 1 ]; then
  read -r rid _ roffer rok < <(python3 -I "$HERE/rental_approval.py" record "$REC/RENTAL.json" 2>/dev/null)
  if [ "${rok:-0}" = 1 ] && { [ -z "$OFFER" ] || [ "$OFFER" = "$roffer" ]; } && { [ "$rid" = None ] || [ "$rid" = "$ID" ]; }; then
    say "auto-finish: RENTAL.json's approval is exactly the auto-destroy form for offer $roffer"
  else
    say "WARNING: --auto-finish, but RENTAL.json's words are not exactly the auto-destroy form for this instance's offer: the watchdog will stop the box, not destroy it"
    echo "$(date -u +%FT%TZ) auto-finish without a matching approval: stop only" >> "$REC/INCIDENTS.txt"
  fi
fi
record "starting (watchdog running)"

STEP=2
say "2. waiting for running"
st=""
for i in $(seq 1 60); do
  r=$("${API[@]}" instance "$ID"); st=$(echo "$r" | field actual_status); msg=$(echo "$r" | field status_msg)
  case "$msg" in *"Error response from daemon"*|*"manifest unknown"*|*"manifest for"*"not found"*) stop_exit 2 "daemon error at start: ${msg:0:160}" ;; esac
  [ "$st" = running ] && break
  [ "$st" = exited ] && [ "$i" -gt 4 ] && stop_exit 2 "the container exited before running (status_msg: ${msg:0:120})"
  sleep "$([ "$DRY" = 1 ] && echo 0 || echo 15)"
done
[ "$st" = running ] || stop_exit 2 "not running after 15 minutes (actual_status $st)"
t_run=$(date +%s); mark running; say "running"
"${API[@]}" instance "$ID" > "$REC/machine.json.new" && grep -q '^{' "$REC/machine.json.new" && mv "$REC/machine.json.new" "$REC/machine.json" ||
  rm -f "$REC/machine.json.new"                                               # the record at setup, not only at the finish

STEP=3
say "3. SSH within 2 minutes (direct, then the gateway)"
if [ "$DRY" = 1 ]; then printf 'HOST=fake-box\nPORT=0\n' > "$REC/ssh.env"; SSH=(bash -c); else
  eps=$("${API[@]}" ssh "$ID")
  ok=""; H=""; P=""
  while [ -z "$ok" ] && [ $(( $(date +%s) - t_run )) -lt 120 ]; do
    for which in direct gateway; do
      hp=$(python3 -c "import json,sys; d=json.loads(sys.argv[1]); x=d.get(sys.argv[2]); print(f'{x[0]} {x[1]}' if x else '')" "$eps" "$which" 2>/dev/null)
      [ -n "$hp" ] || continue
      read -r H P <<< "$hp"
      O=(-p "$P" -o IdentitiesOnly=yes -i "$HOME/.ssh/id_ed25519" -o ConnectTimeout=15 -o BatchMode=yes
         -o ServerAliveInterval=30 -o "UserKnownHostsFile=$REC/vast_known_hosts" -o StrictHostKeyChecking=accept-new)
      timeout 30 ssh "${O[@]}" "root@$H" true 2>> "$REC/ssh.err" && { ok="$which"; break; }
    done
    [ -z "$ok" ] && sleep 5
  done
  if [ -z "$ok" ]; then
    flags=$("${API[@]}" logs-flags "$ID")
    case "$flags" in *'"bad_ownership_or_modes": true'*) stop_exit 3 "SSH refused: bad ownership or modes of authorized_keys; the fix is a recycle with the SSH onstart, which the user approves" ;; esac
    stop_exit 3 "SSH refused within 2 minutes of running, on the direct address and the gateway (log flags: $flags)"
  fi
  printf 'HOST=%s\nPORT=%s\n' "$H" "$P" > "$REC/ssh.env"; SSH=(timeout 600 ssh "${O[@]}" "root@$H")
  say "ssh ok ($ok)"
fi
mark ssh_ok

STEP=4
live=$("${SSH[@]}" "[ -f $BOX/capsule/benchmark/box/guard.sh ] && bash $BOX/capsule/benchmark/box/guard.sh status --box $BOX" 2>/dev/null)
if echo "$live" | grep -q 'guard_alive=1\|pipeline_alive=1'; then         # up.sh again over a live box: touch nothing
  say "4-5. the box already runs its guard or pipeline: the capsule is not uploaded or unpacked again, and nothing is started"
  mark guard_started; date -u +%FT%TZ > "$REC/UP-DONE"; trap - EXIT INT TERM HUP
  record "running: guard and pipeline already running"; say "up: done (nothing changed on the box)"; exit 0
fi
say "4. the box's folder, then the capsule (checked file by file), unpacked"
"${SSH[@]}" "mkdir -p $BOX/capsule $BOX/out" || stop_exit 4 "could not make $BOX on the box"
if [ "$DRY" = 1 ]; then cp "$CAPSULE" "$CAPSULE.sha256" "$BOX/" || stop_exit 4 "capsule upload failed"
else timeout 1800 scp -q -P "$P" -o IdentitiesOnly=yes -i "$HOME/.ssh/id_ed25519" -o "UserKnownHostsFile=$REC/vast_known_hosts" \
       "$CAPSULE" "$CAPSULE.sha256" "root@$H:$BOX/" 2>> "$REC/ssh.err" || stop_exit 4 "capsule upload failed"; fi
c=$(basename "$CAPSULE")
"${SSH[@]}" "cd $BOX && sha256sum -c --quiet $c.sha256 && tar -xzf $c -C capsule &&
  cd capsule && grep -v '^#' CAPSULE-SHA256.txt | sha256sum -c --quiet && touch $BOX/out/.box && head -1 CAPSULE-SHA256.txt" \
  | tee -a "$REC/up.log"; [ "${PIPESTATUS[0]}" = 0 ] || stop_exit 4 "the capsule did not match its checksums on the box"
mark capsule_uploaded

STEP=5
say "5. guard and pipeline (never started twice; the start is checked)"
st=$("${SSH[@]}" "bash $BOX/capsule/benchmark/box/guard.sh status --box $BOX" 2>/dev/null)
if echo "$st" | grep -q 'guard_alive=1\|pipeline_alive=1'; then say "already running on the box: nothing started"; else
  api=$("${API[@]}" instance "$ID" | field dph_total)
  rate=$(python3 -c "import sys; print(max(float(x) for x in sys.argv[1:] if x))" "$DPH" "${api:-}")
  args="--rate $rate --cap-usd $CAPUSD --cap-hours $CAPH --created-utc $CREATED --runlist $RUNLIST --label $LABEL --prescient-on-box $PRESCIENT --down-usd-per-gb $DOWN --up-usd-per-gb $UPC --box $BOX${SLOTS:+ --slots $SLOTS}"
  [ "$REH" = 1 ] && args="$args --rehearsal --grace-min 5 --idle-limit-min 20"
  if [ "$DRY" = 1 ]; then out="$(GUARD_UP_TEST_RESULT="${GUARD_UP_TEST_RESULT:-started guard_alive=1 pipeline_alive=1}"; echo "$GUARD_UP_TEST_RESULT")"; rc=${GUARD_UP_TEST_RC:-0}
    say "would run on the box: guard.sh start $args"
  else out=$("${SSH[@]}" "bash $BOX/capsule/benchmark/box/guard.sh start $args" 2>&1); rc=$?; fi
  echo "$out" >> "$REC/up.log"
  [ "$rc" = 0 ] && echo "$out" | grep -q 'started guard_alive=1 pipeline_alive=1' ||
    stop_exit 5 "guard.sh start did not leave the guard and the pipeline running (exit $rc): $(echo "$out" | tail -1)"
  say "guard and pipeline running on the box"
fi
mark guard_started
date -u +%FT%TZ > "$REC/UP-DONE"
trap - EXIT INT TERM HUP
record "running: guard and pipeline started"
say "up: done. Follow: tail -f $REC/watchdog.log; alerts in $REC/ALERTS.log; the box: guard.sh status"
