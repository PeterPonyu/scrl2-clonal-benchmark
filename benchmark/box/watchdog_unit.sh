#!/usr/bin/env bash
# Laptop: the watchdog of one rental, named by the rental's unique label, so that it starts before the paid create and
# holds the label from then on: it finds the instance by RECORD/instance_id.txt (create.sh writes it at once) or by the
# label in `show instances`, and guards it (watchdog.py). create.sh starts it; up.sh checks it, and starts it if it is
# not running (after a laptop reboot: `up.sh ID --watchdog-only`).
#   bash benchmark/box/watchdog_unit.sh start --label L --record DIR --dph Q --cap-usd X --cap-hours H [--id ID]
#        [--auto-finish] [--every S] [--profile matrix|rehearsal] [--force-cap-after-min M] [--dry-run --fake-box B]
#   bash benchmark/box/watchdog_unit.sh check --label L --record DIR
# The command is `systemd-inhibit --what=sleep:idle:handle-lid-switch --who=box-watchdog-L ... python3 watchdog.py`,
# as the transient user unit box-watchdog-L (it outlives the shell and any time limit on it; systemd restarts it after
# a crash, exit 9, never after a deliberate exit). If systemd-run fails, the same command runs as a detached process
# (setsid nohup; its PID and start time in RECORD/watchdog.pid). Never started twice.
# check: exit 0 when this rental's watchdog runs (the unit is active, or the fallback process is alive with its start
# time) and logind lists this rental's lock; 1 otherwise. start: exit 0 when it runs afterwards, 1 when it could not.
set -uo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
MODE="${1:-}"; shift || true
LABEL=""; REC=""; DPH=""; CAPUSD=""; CAPH=""; ID=""; AUTO=0; EVERY=""; PROFILE=matrix; FORCE=""; DRY=0; FAKE=""
while [ $# -gt 0 ]; do
  case "$1" in
    --label) LABEL="$2"; shift 2 ;; --record) REC="$2"; shift 2 ;; --dph) DPH="$2"; shift 2 ;;
    --cap-usd) CAPUSD="$2"; shift 2 ;; --cap-hours) CAPH="$2"; shift 2 ;; --id) ID="$2"; shift 2 ;;
    --auto-finish) AUTO=1; shift ;; --every) EVERY="$2"; shift 2 ;; --profile) PROFILE="$2"; shift 2 ;;
    --force-cap-after-min) FORCE="$2"; shift 2 ;; --dry-run) DRY=1; shift ;; --fake-box) FAKE="$2"; shift 2 ;;
    *) echo "unknown option $1" >&2; exit 2 ;;
  esac
done
[ -n "$LABEL" ] && [ -n "$REC" ] || { sed -n '2,16p' "$0"; exit 2; }
UNIT="box-watchdog-$LABEL"; WHO="box-watchdog-$LABEL"
fallback_alive() { local p t; [ -f "$REC/watchdog.pid" ] && read -r p t < "$REC/watchdog.pid" && [ -n "$p" ] &&
  kill -0 "$p" 2>/dev/null && [ "$(awk '{print $22}' "/proc/$p/stat" 2>/dev/null)" = "$t" ]; }
running() { systemctl --user is-active --quiet "$UNIT" || fallback_alive; }
locked() { systemd-inhibit --list 2>/dev/null | grep -F "$WHO" > /dev/null; }     # (no grep -q on a pipe: pipefail)
case "$MODE" in
check)
  running || { echo "this rental's watchdog ($UNIT) is not running"; exit 1; }
  locked && { echo "this rental's watchdog ($UNIT) runs; logind lists its lock ($WHO)"; exit 0; }
  echo "this rental's watchdog ($UNIT) runs, but no lock for $WHO is listed"; exit 1 ;;
start)
  if running; then echo "this rental's watchdog ($UNIT) is already running: not started twice"; exit 0; fi
  for v in DPH CAPUSD CAPH; do [ -n "${!v}" ] || { echo "start needs --dph --cap-usd --cap-hours" >&2; exit 2; }; done
  mkdir -p "$REC"
  WD=(python3 -I "$HERE/watchdog.py" ${ID:+"$ID"} --label "$LABEL" --dph "$DPH" --cap-usd "$CAPUSD" --cap-hours "$CAPH"
      --dir "$REC" --profile "$PROFILE")
  [ -n "$EVERY" ] && WD+=(--every "$EVERY")
  [ "$AUTO" = 1 ] && WD+=(--auto-finish)
  [ -n "$FORCE" ] && WD+=(--force-cap-after-min "$FORCE")
  [ "$DRY" = 1 ] && WD+=(--dry-run --fake-box "$FAKE" --max-cycles "${WATCHDOG_TEST_CYCLES:-3}" --retry-s 0 --wait-poll-s 0.2)
  INH=(systemd-inhibit --what=sleep:idle:handle-lid-switch "--who=$WHO" "--why=vast.ai rental $LABEL" --mode=block)
  ENVS=(); for v in VASTAI_BIN REPLAY_DIR VASTAI_LEDGER TMPDIR PATH HOME VAST_POLL_S PULL_BACKOFF_S FINISH_RETRY_S \
                    VAST_KEY_FILE REPLAY_CREDIT; do [ -n "${!v:-}" ] && ENVS+=("--setenv=$v=${!v}"); done
  systemctl --user reset-failed "$UNIT" 2>/dev/null
  if [ "${WATCHDOG_TEST_NO_SYSTEMD:-0}" != 1 ] &&
     systemd-run --user --unit="$UNIT" --collect --quiet -p Restart=on-failure -p RestartSec=60 \
       -p 'RestartPreventExitStatus=0 2 3 4 5 6 7 8' "${ENVS[@]}" -- "${INH[@]}" "${WD[@]}"; then
    how="the transient user unit $UNIT"
  else                                          # systemd-run failed: the same command, detached from this shell
    nohup setsid "${INH[@]}" "${WD[@]}" >> "$REC/watchdog.out" 2>&1 < /dev/null &
    p=$!; echo "$p $(awk '{print $22}' "/proc/$p/stat" 2>/dev/null)" > "$REC/watchdog.pid"
    how="a detached process ($p; systemd-run failed)"
  fi
  for _ in $(seq 1 20); do running && locked && break; sleep 0.25; done
  if running; then echo "this rental's watchdog started as $how$(locked && echo "; logind lists its lock ($WHO)" || echo "; NO lock listed for $WHO")"; exit 0; fi
  [ "$DRY" = 1 ] && [ -f "$REC/watchdog.log" ] && { echo "this rental's watchdog started as $how (dry run: it may already have ended its cycles)"; exit 0; }
  echo "this rental's watchdog could not be started ($how)"; exit 1 ;;
*) sed -n '2,16p' "$0"; exit 2 ;;
esac
