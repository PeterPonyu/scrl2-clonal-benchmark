#!/usr/bin/env bash
# Laptop: copy the box's results, receipts and logs back and check every file against the manifest the box writes
# (manifest.py: results only; never data, environments, caches, perturbed inputs or files over 50 MB).
#   bash benchmark/box/pull.sh --record DIR [--partial] [--tries 3] [--box /root/bench]
#   bash benchmark/box/pull.sh --record DIR --fake-box LOCAL_DIR [--partial] [--tries 3]   (dry run: a local folder)
# DIR/ssh.env (from up.sh) names the box; the copy lands in DIR/return/ (the box's layout: out/, capsule/results/...).
# Every step has a time limit: SSH keep-alives, rsync's I/O timeout (--timeout 300), and each attempt under
# PULL_TIMEOUT_S (default 900 s), so a hung transfer never freezes the watchdog. --tries N makes up to N attempts,
# PULL_BACKOFF_S apart (default 60 s, tripled after each), until one is verified (a key found in the copy is not
# retried). After a verified pull, out/guard/PULLED is stamped on the box with the box's own time when it wrote the
# manifest this copy was checked against (not the end of the copy): the box guard stops the box at once only when
# PULLED is newer than its stop reason, so a copy begun before the stop reason never passes for one made after it.
# The laptop's disk: before any copy, the bytes the manifest lists and the laptop lacks, plus PULL_MIN_FREE_GB (5),
# must be free where the record lies; otherwise the pull stops with a report (exit 5, never retried).
# A full pull (the job is over) must match the manifest file for file (the box guard's own log and state files, which
# it rewrites while stopping the box, are taken as they are at the pull), and the manifest must not be empty: exit 0, else 1. A partial pull (during the run,
# or at a cap) also tolerates the logs and status files of a running job.
# Secrets: the copy is searched for the account key (grep -F with the key file as the pattern list; only file names are
# written, to DIR/SECRET-HITS.txt) and for key-like text (instance_api_key, "Authorization: Bearer"); any hit fails the
# pull, and the files stay out of every accepted result. DIR/pull.json records each pull.
set -uo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REC=""; PARTIAL=0; BOX=/root/bench; FAKE=""; TRIES=1
while [ $# -gt 0 ]; do
  case "$1" in
    --record) REC="$2"; shift 2 ;; --partial) PARTIAL=1; shift ;; --box) BOX="$2"; shift 2 ;;
    --fake-box) FAKE="$2"; shift 2 ;; --inner) INNER=1; shift ;; --tries) TRIES="$2"; shift 2 ;;
    *) echo "unknown option $1" >&2; exit 2 ;;
  esac
done
[ -n "$REC" ] || { echo "--record DIR is required" >&2; exit 2; }
if [ -z "${INNER:-}" ]; then           # each attempt under one time limit; up to --tries attempts, with backoff
  back="${PULL_BACKOFF_S:-60}"; rc=1
  for k in $(seq 1 "$TRIES"); do
    timeout -k 30 "${PULL_TIMEOUT_S:-900}" bash "$0" --inner --record "$REC" --box "$BOX" ${FAKE:+--fake-box "$FAKE"} \
      $([ "$PARTIAL" = 1 ] && echo --partial); rc=$?
    [ "$rc" = 124 ] && echo "pull: stopped after ${PULL_TIMEOUT_S:-900} s (a hung transfer)" && echo "{\"time\": \"$(date -u +%FT%TZ)\", \"timed_out\": true}" >> "$REC/pull.json"
    [ "$rc" = 0 ] && exit 0
    [ "$rc" = 4 ] && exit 1                                     # a key in the copy: not a transfer fault, not retried
    [ "$rc" = 5 ] && exit 5                                     # the laptop's disk is short: not retried
    if [ "$k" -lt "$TRIES" ]; then echo "pull: attempt $k of $TRIES not verified (exit $rc); again in $back s"; sleep "$back"; back=$((back * 3)); fi
  done
  echo "pull: not verified after $TRIES attempt(s)"; exit 1
fi
mkdir -p "$REC/return"
if [ -n "$FAKE" ]; then
  BOX="$FAKE"; SSH=(bash -c); SRC="$FAKE/"; RSH=()
else
  # shellcheck disable=SC1091
  . "$REC/ssh.env" || { echo "no $REC/ssh.env" >&2; exit 2; }
  O=(-p "$PORT" -o IdentitiesOnly=yes -i "$HOME/.ssh/id_ed25519" -o ConnectTimeout=60 -o BatchMode=yes
     -o ServerAliveInterval=30 -o ServerAliveCountMax=4 -o "UserKnownHostsFile=$REC/vast_known_hosts"
     -o StrictHostKeyChecking=accept-new)
  SSH=(timeout 1800 ssh "${O[@]}" "root@$HOST"); SRC="root@$HOST:$BOX/"; RSH=(-e "ssh ${O[*]}")
fi
t0=$("${SSH[@]}" "mkdir -p $BOX/out/guard && touch $BOX/out/guard/LAPTOP-HEARTBEAT && bash $BOX/capsule/benchmark/box/guard.sh manifest --box $BOX > /dev/null 2>&1 && date +%s" 2>/dev/null | tail -1)
[[ "$t0" =~ ^[0-9]+$ ]] || { echo "the box did not write its manifest" >&2; exit 1; }   # t0: the box's time at the manifest
rsync -a --timeout=300 "${RSH[@]}" "${SRC}out/RETURN-SHA256.txt" "${SRC}out/RETURN-EXCLUDED.tsv" "${SRC}out/RETURN-SECRETS.txt" "$REC/" ||
  { echo "manifest copy failed" >&2; exit 1; }
grep -v '^#' "$REC/RETURN-SHA256.txt" | cut -c67- > "$REC/return.list"
mkdir -p "$REC/return/out" && cp "$REC/RETURN-SHA256.txt" "$REC/RETURN-EXCLUDED.tsv" "$REC/RETURN-SECRETS.txt" "$REC/return/out/"   # the box's lists, for complete.py
n=$(wc -l < "$REC/return.list")
[ "$n" -gt 0 ] || { echo "pull: the box's manifest lists no file" >&2; echo "{\"time\": \"$(date -u +%FT%TZ)\", \"empty_manifest\": true}" >> "$REC/pull.json"; exit 1; }
# the laptop's disk, before any copy: the manifest's bytes less those already here, plus a floor, must be free
read -r need free_b < <(python3 - "$REC/RETURN-SHA256.txt" "$REC/return" "$REC" <<'PY'
import os, re, shutil, sys
man, ret, rec = sys.argv[1:]
head = open(man).readline()
m = re.search(r'([0-9]+) bytes', head)
total = int(m.group(1)) if m else 0
have = 0
for line in open(man):
    if line.startswith('#') or len(line) < 67:
        continue
    p = os.path.join(ret, line[66:].rstrip('\n'))
    if os.path.isfile(p):
        have += os.path.getsize(p)
print(max(total - have, 0), shutil.disk_usage(rec).free)
PY
)
floor=$(( ${PULL_MIN_FREE_GB:-5} * 1000000000 ))
if [ "$(( ${free_b:-0} ))" -lt "$(( ${need:-0} + floor ))" ]; then
  echo "{\"time\": \"$(date -u +%FT%TZ)\", \"laptop_disk_short\": true, \"need_bytes\": ${need:-0}, \"free_bytes\": ${free_b:-0}}" >> "$REC/pull.json"
  echo "pull: the laptop's disk has $(( ${free_b:-0} / 1000000000 )) GB free where the record lies; the copy needs $(( ${need:-0} / 1000000 )) MB plus a ${PULL_MIN_FREE_GB:-5} GB floor: nothing copied (free space, then pull again)"
  exit 5
fi
rsync -az --partial --timeout=300 "${RSH[@]}" --files-from="$REC/return.list" "$SRC" "$REC/return/" 2> "$REC/rsync.err"; rc=$?
# tests only (tests/test_laptop.sh): damage one copied file, as a broken transfer would
[ -n "${PULL_TEST_TAMPER:-}" ] && [ -f "$REC/return/$PULL_TEST_TAMPER" ] && printf 'x' >> "$REC/return/$PULL_TEST_TAMPER"
( cd "$REC/return" && grep -v '^#' "$REC/RETURN-SHA256.txt" | sha256sum -c 2>/dev/null ) > "$REC/verify.txt"
ok=$(grep -c ': OK$' "$REC/verify.txt"); bad=$(grep -c ': FAILED$' "$REC/verify.txt"); miss=$(grep -c 'FAILED open or read' "$REC/verify.txt")
bytes=$(cd "$REC/return" && tr '\n' '\0' < "$REC/return.list" | du -cb --files0-from=- 2>/dev/null | tail -1 | cut -f1)
# the box guard's own log keeps growing while the box lives: a copy of it is its state at the pull (any pull); a
# partial pull also tolerates the files of a running job (logs, status)
guard_live=$(grep ': FAILED$' "$REC/verify.txt" | grep -cE '^out/guard/(guard\.log|loop\.out|LAPTOP-HEARTBEAT|API-STATE|SELFSTOP\.requested|SELFSTOP\.confirmed): ' || true)
changed_live=$(grep ': FAILED$' "$REC/verify.txt" | grep -cE '(\.log|STATUS\.json|running\.pids|heartbeat|HEARTBEAT|\.out|API-STATE|SELFSTOP\.requested|SELFSTOP\.confirmed): ' || true)
# secrets: the account key (the key file as grep's pattern list: nothing of it is printed) and key-like text
KEYFILE="${VAST_KEY_FILE:-$HOME/.config/vastai/vast_api_key}"
: > "$REC/SECRET-HITS.txt"
[ -r "$KEYFILE" ] && grep -rlF -f "$KEYFILE" "$REC/return" >> "$REC/SECRET-HITS.txt" 2>/dev/null
grep -rlE 'instance_api_key|Authorization: Bearer [A-Za-z0-9]' "$REC/return" >> "$REC/SECRET-HITS.txt" 2>/dev/null
secrets=$(sort -u "$REC/SECRET-HITS.txt" | grep -c . || true)
printf '{"time": "%s", "partial": %s, "files": %s, "bytes": %s, "matched": %s, "changed": %s, "changed_still_written": %s, "guard_log_live": %s, "missing": %s, "secrets": %s, "rsync_exit": %s}\n' \
  "$(date -u +%FT%TZ)" "$PARTIAL" "$n" "${bytes:-0}" "$ok" "$bad" "$changed_live" "$guard_live" "$miss" "$secrets" "$rc" >> "$REC/pull.json"
echo "pull: $ok of $n files match the box's manifest (${bytes:-0} bytes); changed $bad, missing $miss, files with a secret $secrets, rsync exit $rc"
[ "$secrets" = 0 ] || { echo "pull: $secrets file(s) hold a key or key-like text (file names in SECRET-HITS.txt): not accepted" >&2; exit 4; }
if [ "$PARTIAL" = 1 ]; then [ "$miss" = 0 ] && [ "$bad" = "$changed_live" ] || exit 1
else [ "$((ok + guard_live))" = "$n" ] && [ "$rc" = 0 ] || exit 1; fi
# verified: PULLED carries the box's time at the manifest this copy was checked against
"${SSH[@]}" "mkdir -p $BOX/out/guard && touch -d @$t0 $BOX/out/guard/PULLED" > /dev/null 2>&1 &&
  echo "pull: verified; out/guard/PULLED stamped with the manifest's time ($(date -u -d "@$t0" +%FT%TZ))"
exit 0
