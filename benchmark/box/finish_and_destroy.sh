#!/usr/bin/env bash
# Laptop: ends a rental, in this order, each step confirmed before the next.
# The job done (the box running):
#   1. fetch every result, record and log from the box (pull.sh: results only; the laptop's free disk checked first;
#      time limits on every transfer; PULL_TRIES attempts, PULL_BACKOFF_S apart, tripled each time);
#   2. check their sha256 against the manifest the box wrote (not empty; every file must match), and that no fetched
#      file holds a key. A copy that cannot be verified leaves the box RUNNING (rule 14: no stop before a verified
#      fetch): FINISH-FAILED, an alert, exit 1 (7 when the laptop's disk is short); the watchdog tries again later, the
#      box guard's idle limit stops a box whose copy never verifies (its results kept on its disk), the caps still hold;
#   3. the strict completeness check (complete.py --strict): every planned run ran and has a record, finished or with
#      its recorded cause (a run that a whole step kept from running, or that the machine killed, makes the matrix
#      incomplete); the manifest holds the record of every run that ran; each entrant's finished share is not far below
#      the laptop's; no run ended on a full disk; everything left on the box is of a kind that is never a result;
#   4. the approval and the identity: RENTAL.json's approval, the user's words given before the create, exactly
#      "rent offer <id>, cap $X / H h, auto-destroy" for the offer RENTAL.json records, or the user's later words
#      (--approved) exactly "destroy instance <ID>" (rental_approval.py: anything else, a negation included, is no);
#      RENTAL.json names this instance and the label create.sh gave it; over SSH, the box the results came from reports
#      this instance's id as its own container id, and the API, asked with that box's own key, gives the same id and
#      label;
#   5. only then `vastai destroy instance ID -y`. The real CLI exits 0 even when the API refuses or fails, so the
#      destroy counts only when `vastai show instances` no longer lists the instance (asked again up to three times;
#      other sessions' instances are not touched);
#   6. the spend: this instance's charge lines (`vastai show invoices-v1 --charges`), else its record's dph_total x hours
#      + billed traffic; RENTAL.json and RENTAL.md filled, the credit after, and the rental's line in the ledger.
# After a stop at a cap (--after-stop; the box is stopped, so nothing can be fetched or asked over SSH now):
#   the API must report the instance stopped; the last copy in pull.json (the cap's partial pull) must be verified;
#   the approval must be the user's later words exactly "destroy instance <ID>" (an auto-destroy covers only a checked,
#   complete return); the identity is checked by the API's id and label against RENTAL.json; the box's own container
#   id CANNOT be checked then (the container is not running); no completeness is asked (the cap cut the job: what the
#   last verified copy holds is what is kept); then steps 5 and 6.
# If a step after the verified copy fails: the stop is asked until the API reports the instance stopped, no destroy,
# the reason in DIR/FINISH-FAILED, RENTAL.json and the ledger line, an alert (DIR/ALERTS.log and a desktop notice), and
# a non-zero exit: 2 completeness, 3 no approval, 4 destroy not confirmed, 5 identity; 8 the instance is already gone;
# 9 the instance is stopped (use --after-stop).
#   bash benchmark/box/finish_and_destroy.sh ID --record DIR [--approved "destroy instance ID"]
#   bash benchmark/box/finish_and_destroy.sh ID --record DIR --after-stop --approved "destroy instance ID"
#   bash benchmark/box/finish_and_destroy.sh ID --record DIR ... --dry-run --fake-box LOCAL_DIR
#        (dry run: VASTAI_BIN must point at tests/vastai_replay.py; the "box" is a local folder; no network, no box)
# Its time limits (the watchdog passes those of its profile; its own limit covers them): VAST_CALL_TIMEOUT_S (90),
# PULL_TIMEOUT_S (900 a attempt), PULL_TRIES (3), COMPLETE_TIMEOUT_S (1800), IDENT_TIMEOUT_S (300), STOP_CONFIRM_S
# (900), FINISH_RETRY_S (30). No API output is echoed: every call goes through vast_api.py, which keeps named fields only.
set -uo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ID="${1:-}"; shift || true
REC=""; APPROVED=""; BOX=/root/bench; DRY=0; FAKE=""; AFTER=0; LEDGER="${VASTAI_LEDGER:-$(cd "$HERE/../.." && pwd)/notes/benchmark/VASTAI-LEDGER.md}"
while [ $# -gt 0 ]; do
  case "$1" in
    --record) REC="$2"; shift 2 ;; --approved) APPROVED="$2"; shift 2 ;; --box) BOX="$2"; shift 2 ;;
    --after-stop) AFTER=1; shift ;; --dry-run) DRY=1; shift ;; --fake-box) FAKE="$2"; shift 2 ;;
    --ledger) LEDGER="$2"; shift 2 ;; *) echo "unknown option $1" >&2; exit 2 ;;
  esac
done
[ -n "$ID" ] && [ -n "$REC" ] || { sed -n '2,40p' "$0"; exit 2; }
if [ "$DRY" = 1 ]; then
  case "${VASTAI_BIN:-}" in *vastai_replay*) ;; *) echo "--dry-run needs VASTAI_BIN=tests/vastai_replay.py" >&2; exit 2 ;; esac
  [ -n "$FAKE" ] || [ "$AFTER" = 1 ] || { echo "--dry-run needs --fake-box" >&2; exit 2; }
fi
mkdir -p "$REC"
CT="${VAST_CALL_TIMEOUT_S:-90}"; RETRY="${FINISH_RETRY_S:-30}"
API=(timeout $((${CT%.*} + 30)) python3 -I "$HERE/vast_api.py")
say() { echo "[finish $(date -u +%FT%TZ)] $*" | tee -a "$REC/finish.log"; }
alert() {
  echo "$(date -u +%FT%TZ) finish_and_destroy.sh, instance $ID: $*" >> "$REC/ALERTS.log"
  [ "$DRY" = 1 ] || notify-send -u critical "box $ID" "$*" 2>/dev/null || true
}
credit() { "${API[@]}" credit 2>/dev/null | grep -E '^[0-9.]+$' || true; }
record() { local c; c=$(credit)   # status [--stopped]: --stopped only when the API has confirmed the stop
  python3 -I "$HERE/rental_record.py" --record "$REC" --instance "$ID" --status "$1" --ledger "$LEDGER" ${2:-} ${c:+--credit-after "$c"} >> "$REC/finish.log" 2>&1 || true; }
stop_and_fail() {   # code, reason: only after a verified copy (rule 14); the stop is verified by the API's state
  say "FAILED: $2; stopping the box (not destroying it)"
  local state
  state=$(VAST_POLL_S="$([ "$DRY" = 1 ] && echo 0 || echo 20)" timeout $(( ${STOP_CONFIRM_S:-900} + 60 )) python3 -I "$HERE/vast_api.py" \
          stop-verified "$ID" "$([ "$DRY" = 1 ] && echo 1 || echo "${STOP_CONFIRM_S:-900}")")
  [ "$state" = stopped ] || state="NOT CONFIRMED STOPPED (the watchdog keeps asking)"
  echo "$(date -u +%FT%TZ) step failed: $2; box $state; not destroyed" > "$REC/FINISH-FAILED"
  alert "not destroyed: $2; box $state"
  record "stopped after a failed finish: $2" "$([ "$state" = stopped ] && echo --stopped)"
  exit "$1"
}
fail_running() {   # code, reason: the copy is not verified, so the box is NOT stopped (rule 14); the watchdog retries
  say "FAILED: $2; the box is left running until a copy is verified (the caps and the box guard's idle limit hold)"
  echo "$(date -u +%FT%TZ) step failed: $2; box left running (no stop before a verified fetch); not destroyed" > "$REC/FINISH-FAILED"
  alert "not destroyed, not stopped: $2"
  record "finish: copy not verified; box running: $2"
  exit "$1"
}
fail_plain() { say "FAILED: $2"; echo "$(date -u +%FT%TZ) step failed: $2; not destroyed" > "$REC/FINISH-FAILED"; alert "not destroyed: $2"; exit "$1"; }

say "finish of instance $ID$([ "$AFTER" = 1 ] && echo ' after a stop'); record $REC"
[ "$DRY" = 1 ] && [ -n "${FINISH_TEST_DELAY_S:-}" ] && sleep "$FINISH_TEST_DELAY_S"     # tests only: a finish that hangs
st=$("${API[@]}" stopped "$ID")
python3 -c "import json,sys; sys.exit(0 if json.loads(sys.argv[1]).get('gone') else 1)" "$st" 2>/dev/null &&
  { record "gone before the finish (destroyed elsewhere?)"; fail_plain 8 "instance $ID no longer exists (the API has no record of it)"; }
is_stopped=$(python3 -c "import json,sys; print(int(bool(json.loads(sys.argv[1]).get('stopped'))))" "$st" 2>/dev/null || echo unknown)
"${API[@]}" instance "$ID" > "$REC/machine.json.new" && grep -q '^{' "$REC/machine.json.new" && ! grep -q '"gone": true' "$REC/machine.json.new" &&
  mv "$REC/machine.json.new" "$REC/machine.json" || { rm -f "$REC/machine.json.new"; say "instance record unknown now (kept the last saved one)"; }

if [ "$AFTER" = 0 ]; then
  [ "$is_stopped" = 1 ] && fail_plain 9 "instance $ID is stopped: nothing can be fetched now; run with --after-stop and the user's words \"destroy instance $ID\""
  say "1-2. fetch, check against the box's manifest, and search the copy for keys (${PULL_TRIES:-3} attempts)"
  PULL_TIMEOUT_S="${PULL_TIMEOUT_S:-900}" bash "$HERE/pull.sh" --record "$REC" --tries "${PULL_TRIES:-3}" ${FAKE:+--fake-box "$FAKE"} --box "$BOX" | tee -a "$REC/finish.log"
  prc=${PIPESTATUS[0]}
  [ "$prc" = 5 ] && fail_running 7 "the laptop's disk is too full for the copy ($(tail -1 "$REC/finish.log" | cut -c1-160))"
  [ "$prc" = 0 ] || fail_running 1 "fetch, checksum or key search: the copy does not match the box's manifest, or holds a key ($REC/verify.txt, $REC/SECRET-HITS.txt)"

  say "3. completeness, strict"
  timeout "${COMPLETE_TIMEOUT_S:-1800}" python3 -I "$HERE/complete.py" --root "$REC/return" --tag matrix --strict --json "$REC/completeness.json" | tail -3 | tee -a "$REC/finish.log"
  [ "${PIPESTATUS[0]}" = 0 ] || stop_and_fail 2 "completeness: $(python3 -c "import json,sys; s=json.load(open(sys.argv[1]))['summary']; print('; '.join((s.get('strict_problems') or [])[:3]) or f\"{len(s.get('missing', []))} planned runs without a record\")" "$REC/completeness.json" 2>/dev/null)"
else
  [ "$is_stopped" = 1 ] || fail_plain 2 "--after-stop, but the API does not report instance $ID stopped ($st): use the finish of a running box"
  read -r pver pwhen < <(python3 - "$REC/pull.json" <<'PY'
import json, sys
try:
    rows = [json.loads(x) for x in open(sys.argv[1]) if x.startswith('{')]
except OSError:
    rows = []
last = next((r for r in reversed(rows) if 'files' in r), None)
ok = bool(last and last.get('files') and last.get('matched') == last.get('files') and not last.get('secrets'))
print(int(ok), (last or {}).get('time', '-'))
PY
)
  [ "${pver:-0}" = 1 ] || fail_plain 1 "--after-stop: the last copy is not verified (pull.json): start the instance and pull first, or the outputs not copied are lost with the destroy"
  say "1-3. the box is stopped: no fetch now; the last verified copy ($pwhen) is what is kept; no completeness is asked (the cap cut the job)"
fi

say "4. the approval, and the identity of the box against this instance"
read -r rid rlabel roffer rwords_ok < <(python3 -I "$HERE/rental_approval.py" record "$REC/RENTAL.json" 2>/dev/null)
later=$(python3 -I "$HERE/rental_approval.py" destroy "$APPROVED" 2>/dev/null)
if [ "$AFTER" = 0 ] && [ "${rwords_ok:-0}" = 1 ]; then say "approval: the user's words before the create, exactly the auto-destroy form, for offer $roffer, which RENTAL.json records for instance $rid"
elif [ -n "$later" ] && [ "$later" = "$ID" ]; then say "approval: the user's later words, exactly \"destroy instance $ID\""
elif [ "$AFTER" = 1 ]; then stop_and_fail 3 "no approval to destroy after a stop: the user's later words must be exactly \"destroy instance $ID\""
else stop_and_fail 3 "no approval to destroy: RENTAL.json's words are not the exact auto-destroy form for offer ${roffer:-?}, and no later words are exactly \"destroy instance $ID\""; fi
[ "$rid" = "$ID" ] || stop_and_fail 5 "RENTAL.json names instance ${rid:-none}, not $ID"
if [ "$AFTER" = 1 ]; then
  read -r aid alabel < <(python3 -c "import json,sys; d=json.load(open(sys.argv[1])); print(d.get('id'), d.get('label'))" "$REC/machine.json" 2>/dev/null)
  say "the API gives instance $aid labelled $alabel; RENTAL.json: $rid labelled $rlabel; the box's container id cannot be checked (the box is stopped)"
  [ "$aid" = "$ID" ] && [ "$alabel" = "$rlabel" ] && [ -n "$rlabel" ] ||
    stop_and_fail 5 "identity: the API's instance $aid labelled $alabel is not RENTAL.json's $ID labelled $rlabel"
else
  if [ -n "$FAKE" ]; then ident=$(cat "$FAKE/out/IDENTITY-TEST.json" 2>/dev/null)
  else
    . "$REC/ssh.env"
    ident=$(timeout "${IDENT_TIMEOUT_S:-300}" ssh -p "$PORT" -o IdentitiesOnly=yes -i "$HOME/.ssh/id_ed25519" -o ConnectTimeout=60 -o BatchMode=yes \
            -o "UserKnownHostsFile=$REC/vast_known_hosts" "root@$HOST" "bash $BOX/capsule/benchmark/box/guard.sh identity --box $BOX" 2>/dev/null)
  fi
  read -r cid aid alabel < <(python3 -c "import json,sys; d=json.loads(sys.argv[1]); print(d.get('container_id'), d.get('api_id'), d.get('api_label'))" "$ident" 2>/dev/null)
  say "the box reports container $cid; the API, asked with its key, gives instance $aid labelled $alabel; RENTAL.json: $rid labelled $rlabel"
  [ "$cid" = "$ID" ] && [ "$aid" = "$ID" ] && [ "$alabel" = "$rlabel" ] && [ -n "$rlabel" ] ||
    stop_and_fail 5 "identity: the box the results came from is not instance $ID labelled $rlabel (container $cid, API $aid, label $alabel)"
fi

say "5. destroy (approved; the box is instance $ID); counted only when show instances no longer lists it"
gone=0; others=unknown
for n in 1 2 3; do
  "${API[@]}" destroy "$ID" > /dev/null || say "destroy request $n: the CLI did not report it accepted (its exit status says nothing)"
  for k in $(seq 1 10); do
    r=$("${API[@]}" instances)
    if [ "$r" != unknown ]; then
      gone=$(python3 -c "import json,sys; d=json.loads(sys.argv[1]); print(int(all(str(x['id']) != sys.argv[2] for x in d)))" "$r" "$ID")
      others=$(python3 -c "import json,sys; print(len(json.loads(sys.argv[1])))" "$r")
      [ "$gone" = 1 ] && break 2
    fi
    sleep "$RETRY"
  done
  say "instance $ID still listed after destroy request $n"
done
[ "$gone" = 1 ] || stop_and_fail 4 "instance $ID still listed after three destroy requests"
say "instance $ID is gone; $others other instance(s) on the account (other sessions'; not touched)"

say "6. spend and the records"
since=$(python3 -c "import json,sys; d=json.load(open(sys.argv[1])); print(d.get('start_date') or '')" "$REC/machine.json" 2>/dev/null)
ch=$(timeout $(( 2 * ${CT%.*} + 30 )) python3 -I "$HERE/vast_api.py" charges "$ID" "${since:-$(date -d '-3 days' +%s)}")
python3 -I - "$REC" "${ch:-unknown}" <<'PY' | tee -a "$REC/finish.log"
import json, math, os, sys, time
rec, ch = sys.argv[1], sys.argv[2]
m = json.load(open(os.path.join(rec, 'machine.json'))) if os.path.exists(os.path.join(rec, 'machine.json')) else {}
def f(k):
    try:
        return float(m.get(k))
    except (TypeError, ValueError):
        return math.nan
hours = f('duration') / 3600 if not math.isnan(f('duration')) else (time.time() - f('start_date')) / 3600
est = hours * f('dph_total') + sum(f(f'inet_{k}_billed') / 1e6 * f(f'inet_{k}_cost') for k in ('down', 'up')
                                   if not math.isnan(f(f'inet_{k}_billed')) and not math.isnan(f(f'inet_{k}_cost')))
inv = json.loads(ch) if ch.startswith('{') else None
out = dict(time=time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()), hours=round(hours, 3),
           estimate_usd=None if math.isnan(est) else round(est, 2), invoice=inv,
           own_cost_usd=(inv['usd'] if inv and inv.get('rows') else (None if math.isnan(est) else round(est, 2))),
           source='charge lines (vastai show invoices-v1 --charges)' if inv and inv.get('rows') else
                  "the instance record (dph_total x hours + billed traffic): no charge lines found")
json.dump(out, open(os.path.join(rec, 'spend.json'), 'w'), indent=1)
print(f"spend: {out['own_cost_usd']} USD over {out['hours']} h ({out['source']})")
PY
record destroyed
alert "destroyed$([ "$AFTER" = 1 ] && echo ' after a stop, with the last verified copy kept' || echo ' after a checked, complete return'); spend in $REC/spend.json; credit now \$$(credit)"
say "done: results in $REC/return (checked), spend in $REC/spend.json, RENTAL.md and RENTAL.json filled"
