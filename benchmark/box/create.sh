#!/usr/bin/env bash
# Laptop, the parent session: the steps before and including the paid create (rules, sections A3, A4, B and C6).
#   bash benchmark/box/create.sh quote --record results/benchmark/box/rentals/NAME [--min-cores 64] [--min-ram-gb 240]
#        [--disk-gb 150] [--prescient-on-box 1|0] [--min-vram-gb 16] [--r 2.6] [--margin 1.5] [--rehearsal]
#   bash benchmark/box/create.sh create --record DIR --offer OFFER \
#        --approved "rent offer OFFER, cap $X / H h, auto-destroy" [--auto-finish] [--rehearsal [--force-cap-after-min M]] \
#        -- --capsule FILE.tar.gz --runlist results/benchmark/box/RUNLIST.tsv [--slots N] [--every 300]
#   VASTAI_BIN=benchmark/box/tests/vastai_replay.py bash benchmark/box/create.sh ... --dry-run (no network, no box)
# The record folder lies under the repository's results/ (never /tmp; a dry run may use a scratch folder); create.sh
# writes a .gitignore into it, since it holds ids and billing (rules, item 18).
# quote: `vastai show instances` (how many instances the account has: other sessions rent on it too), the account
#   credit, and a search of on-demand offers right before renting, in the CLI's own units (its parser multiplies
#   cpu_ram and gpu_ram by 1000 into the API's MB): verified datacenter `amd64` hosts, reliability >= 0.98, download
#   >= 500 Mb/s, at least --min-cores effective cores, --min-ram-gb GB of RAM and --disk-gb GB of disk, and with
#   PRESCIENT_ON_BOX=1 a GPU of at least --min-vram-gb GB; --storage DISK, so that dph_total includes the disk.
#   DIR/QUOTE.json and DIR/QUOTE.md list the five cheapest: offer id, GPU and VRAM, CPU and cores, RAM, disk, location,
#   reliability, download, $/h, $/GB down and up, the hours (r x 51 laptop-hours of wall clock with sharing, plus 1.5 h
#   of setup and cross-check, times --margin), the total, and each offer's own hard caps: r x (51 + 40) hours (the 40 if
#   every shared run predicted over a cap is repeated alone) plus 1.5 h, times 1.1, and the dollars those hours cost
#   at that offer's rate. --rehearsal: a small verified host (8 effective cores, 16 GB, 40 GB of disk, no GPU, any
#   hosting), about 40 minutes, and the caps $2 / 2 h. Nothing is rented.
# create: only with --approved, the user's words, given before the create, in one exact form matched whole
#   (rental_approval.py): "rent offer <id>, cap $<amount> / <hours> h", with ", auto-destroy" for --auto-finish; no
#   other words, no negation, no second amount. The caps used are the user's. Refused before the paid call if anything
#   is missing or wrong: the quote (offers, at most QUOTE_MAX_AGE_S old, default 1 h, the offer in it), a passing
#   preflight.json from the last 24 h for this image and for this capsule (matched by its sha256), every option up.sh
#   needs (`up.sh --validate`), the account's credit (at least the dollar cap plus the floor), an answer from `show
#   instances`, and this rental's watchdog, which starts BEFORE the paid call holding the rental's unique label
#   (watchdog_unit.sh: box-watchdog-<label>). The image is the checked tag, the label unique (scrl2-matrix-<UTC>-<4
#   hex>), the onstart onstart.sh's (the rules' SSH fix, the box guard's restart hook, and a self-stop 30 minutes after
#   the container starts unless the box guard's loop runs). RENTAL.json before the call (the offer and its own price,
#   the caps, the label, the words, the image, the commit and capsule sha256, the credit before), the instance id at
#   once after it. The CLI's answer holds the instance's key: it is never printed, and its copy in
#   DIR/private/create.scrubbed.json has every key-like field removed (mode 600). Then up.sh. If the create's answer is
#   late or unreadable, DIR/CREATE-LOST tells the watchdog, which finds the instance by its label and stops it, never
#   giving up; create.sh exits 4 only once that watchdog runs, and otherwise becomes the watchdog itself.
set -uo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT="$(cd "$HERE/../.." && pwd)"
MODE="${1:-}"; shift || true
REC=""; CORES=""; RAMG=""; DISK=""; PRESCIENT="${PRESCIENT_ON_BOX:-1}"; VRAM=16; R_EST=2.6; MARGIN=1.5; OFFER=""
APPROVED=""; AUTO=0; DRY=0; REH=0; FORCE=""
IMAGE=ubuntu:noble-20261024.1; CREDIT_FLOOR=1.0
UPARGS=()
while [ $# -gt 0 ]; do
  case "$1" in
    --record) REC="$2"; shift 2 ;; --min-cores) CORES="$2"; shift 2 ;; --min-ram-gb) RAMG="$2"; shift 2 ;;
    --disk-gb) DISK="$2"; shift 2 ;; --prescient-on-box) PRESCIENT="$2"; shift 2 ;; --min-vram-gb) VRAM="$2"; shift 2 ;;
    --r) R_EST="$2"; shift 2 ;; --margin) MARGIN="$2"; shift 2 ;; --offer) OFFER="$2"; shift 2 ;;
    --approved) APPROVED="$2"; shift 2 ;; --auto-finish) AUTO=1; shift ;; --dry-run) DRY=1; shift ;;
    --rehearsal) REH=1; shift ;; --force-cap-after-min) FORCE="$2"; shift 2 ;;
    --) shift; UPARGS=("$@"); break ;;
    *) echo "unknown option $1" >&2; exit 2 ;;
  esac
done
[ -n "$REC" ] || { sed -n '2,37p' "$0"; exit 2; }
[ -z "$FORCE" ] || [ "$REH" = 1 ] || { echo "--force-cap-after-min is for the rehearsal only" >&2; exit 2; }
if [ "$REH" = 1 ]; then CORES=${CORES:-8}; RAMG=${RAMG:-16}; DISK=${DISK:-40}; PRESCIENT=0; PROFILE=rehearsal
else CORES=${CORES:-64}; RAMG=${RAMG:-240}; DISK=${DISK:-150}; PROFILE=matrix; fi
if [ "$DRY" = 1 ]; then case "${VASTAI_BIN:-}" in *vastai_replay*) ;; *) echo "--dry-run needs VASTAI_BIN=tests/vastai_replay.py" >&2; exit 2 ;; esac; fi
mkdir -p "$REC"; REC="$(cd "$REC" && pwd)"
if [ "$DRY" = 0 ]; then
  case "$REC/" in "$ROOT/results/"*) ;; *) echo "refused: the record folder must lie under $ROOT/results/ (never /tmp)" >&2; exit 2 ;; esac
  [ -f "$REC/.gitignore" ] || printf '# ids, billing and logs of a rental stay local (rules, item 18)\n*\n' > "$REC/.gitignore"
fi
API=(timeout 300 python3 -I "$HERE/vast_api.py")
say() { echo "[create $(date -u +%FT%TZ)] $*" | tee -a "$REC/create.log"; }
refuse() { say "refused (nothing created): $*"; exit 3; }
QUERY="verified=true rentable=true$([ "$REH" = 1 ] || echo ' datacenter=true') reliability>=0.98 inet_down>=500 cpu_arch=amd64 cpu_cores_effective>=$CORES cpu_ram>=$RAMG disk_space>=$DISK"
[ "$PRESCIENT" = 1 ] && QUERY="$QUERY num_gpus>=1 gpu_ram>=$VRAM"

case "$MODE" in
print-query) echo "$QUERY" ;;
quote)
  ins=$("${API[@]}" instances); cr=$("${API[@]}" credit)
  say "account: $(python3 -c "import json,sys; t=sys.argv[1]; print(f'{len(json.loads(t))} instance(s) running or stopped (other sessions rent on this account)' if t.startswith('[') else 'instances unknown')" "$ins"); credit \$${cr}"
  say "offer search (on-demand, --storage $DISK$([ "$REH" = 1 ] && echo '; the rehearsal')): $QUERY"
  off=$("${API[@]}" offers "$QUERY" "$DISK")
  [ "$off" != unknown ] || { say "the offer search failed (unknown): no quote"; exit 3; }
  python3 - "$off" "$REC" "$R_EST" "$MARGIN" "$cr" "$PRESCIENT" "$IMAGE" "$DISK" "$QUERY" "$REH" <<'PY' | tee -a "$REC/create.log"
import json, math, sys, time
offers, rec, r, margin, credit, prescient, image, disk, query, reh = json.loads(sys.argv[1]), sys.argv[2], float(sys.argv[3]), \
    float(sys.argv[4]), sys.argv[5], sys.argv[6], sys.argv[7], sys.argv[8], sys.argv[9], sys.argv[10] == '1'
if reh:
    # the rehearsal: about 40 minutes of running (BOX_KIT.md, "The rehearsal"), caps $2 / 2 h whatever the host
    hours, cap_h = 1.0, 2.0
else:
    # BOX_KIT.md: Q5's runs alone 16.5 h + 274.5 h shared over 8 slots = 51 laptop-hours of wall clock; up to 40 more
    # if every shared run predicted over a cap is repeated alone (section 23)
    LAPTOP_WALL_H, REPEAT_ALONE_H, SETUP_H = 51.0, 40.0, 1.5
    hours = round((r * LAPTOP_WALL_H + SETUP_H) * margin, 1)
    cap_h = round((r * (LAPTOP_WALL_H + REPEAT_ALONE_H) + SETUP_H) * 1.1, 1)
rows = []
for o in sorted(offers, key=lambda x: x.get('dph_total') or 1e9)[:5]:
    dph = o.get('dph_total') or math.nan
    rows.append(dict(o, est_hours=hours, est_total_usd=round(hours * dph, 2),
                     caps=dict(usd=max(2, math.ceil(cap_h * dph)) if reh else math.ceil(cap_h * dph), hours=cap_h)))
q = dict(time=time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()), epoch=int(time.time()), credit_usd=credit,
         r_assumed=r, margin=margin, image=image, disk_gb=int(disk), storage_priced_gb=int(disk), query=query,
         prescient_on_box=prescient == '1', rehearsal=reh, offers=rows)
json.dump(q, open(f'{rec}/QUOTE.json', 'w'), indent=1)
lines = ['| offer | CPU (cores) | RAM GB | disk GB | GPU (VRAM MB) | location | reliability | down Mb/s | $/h (with disk) | $/GB down | $/GB up | hours | total $ | caps |',
         '|---|---|---|---|---|---|---|---|---|---|---|---|---|---|']
for o in rows:
    lines.append(f"| {o.get('id')} | {o.get('cpu_name')} ({o.get('cpu_cores_effective')}) | {round((o.get('cpu_ram') or 0) / 1000)} | "
                 f"{o.get('disk_space')} | {o.get('gpu_name')} x{o.get('num_gpus')} ({o.get('gpu_ram')}) | {o.get('geolocation')} | "
                 f"{o.get('reliability2') or o.get('reliability')} | {o.get('inet_down')} | {o.get('dph_total')} | "
                 f"{o.get('inet_down_cost')} | {o.get('inet_up_cost')} | {o.get('est_hours')} | {o.get('est_total_usd')} | "
                 f"${o['caps']['usd']} / {o['caps']['hours']} h |")
ex = (f"rent offer {rows[0]['id']}, cap ${rows[0]['caps']['usd']} / {rows[0]['caps']['hours']:g} h" + ('' if reh else ', auto-destroy')
      if rows else '')
open(f'{rec}/QUOTE.md', 'w').write(f"# Quote{' (the rehearsal)' if reh else ''}, {q['time']}\n\nr assumed {r} (measured on the box before any run), margin {margin}; "
                                   f"image `{image}`; {disk} GB of disk priced in $/h; credit ${credit}.\n\n" + '\n'.join(lines) +
                                   (f"\n\nThe user's approval, exactly in this form: \"{ex}\".\n" if rows else '\nNo offer.\n'))
print('\n'.join(lines))
print(f'quote written: {rec}/QUOTE.md; {len(rows)} offer(s); nothing rented. ' +
      (f'The create needs the user\'s words in exactly this form: "{ex}".' if rows else 'No offer matched.'))
sys.exit(0 if rows else 3)
PY
  exit "${PIPESTATUS[0]}"
  ;;
create)
  [ -n "$OFFER" ] || { echo "create needs --offer" >&2; exit 2; }
  # 1. the user's words, of the exact form only
  read -r w_offer cap_usd cap_h words_auto < <(python3 -I "$HERE/rental_approval.py" rent "$APPROVED")
  [ -n "${w_offer:-}" ] || refuse "the user's words are not exactly \"rent offer <id>, cap \$<amount> / <hours> h[, auto-destroy]\" (\"$APPROVED\")"
  [ "$w_offer" = "$OFFER" ] || refuse "the user's words name offer $w_offer, not $OFFER"
  [ "$AUTO" = 0 ] || [ "$words_auto" = 1 ] || refuse "--auto-finish, but the user's words do not end in \", auto-destroy\""
  # 2. the quote: not empty, recent, and the approved offer in it; its own price
  read -r qok qage dph down up qcap_usd qcap_h < <(python3 - "$REC/QUOTE.json" "$OFFER" <<'PY'
import json, sys, time
try:
    q = json.load(open(sys.argv[1]))
except (OSError, ValueError):
    print('noquote 0 - - - - -'); sys.exit()
o = next((x for x in q.get('offers') or [] if str(x.get('id')) == sys.argv[2]), None)
age = int(time.time() - q.get('epoch', 0))
if not q.get('offers'):
    print('empty', age, '- - - - -')
elif o is None:
    print('notinquote', age, '- - - - -')
else:
    print('ok', age, o.get('dph_total'), o.get('inet_down_cost') or 0, o.get('inet_up_cost') or 0, o['caps']['usd'], o['caps']['hours'])
PY
)
  case "$qok" in
    ok) [ "$qage" -le "${QUOTE_MAX_AGE_S:-3600}" ] || refuse "the quote is $qage s old (at most ${QUOTE_MAX_AGE_S:-3600} s): quote again" ;;
    notinquote) refuse "offer $OFFER is not in the quote ($REC/QUOTE.json)" ;;
    *) refuse "no quote with offers in $REC/QUOTE.json ($qok)" ;;
  esac
  # 3. the preflight: passing, recent, this image, and this very capsule (matched by its sha256, not by its name)
  CAPSULE=""; FAKE=""
  for ((i = 0; i < ${#UPARGS[@]}; i++)); do
    [ "${UPARGS[$i]}" = --capsule ] && CAPSULE="${UPARGS[$((i + 1))]:-}"; [ "${UPARGS[$i]}" = --fake-box ] && FAKE="${UPARGS[$((i + 1))]:-}"
  done
  [ -n "$CAPSULE" ] && [ -f "$CAPSULE.sha256" ] || refuse "up.sh needs --capsule (after --), with its .sha256"
  python3 -c "
import json, sys
d = json.load(open(sys.argv[1]))
ok = d.get('pass') and 'HTTP 200' in d.get('image_tag', '') and sys.argv[2] in d.get('image_tag', '') and \
     d.get('capsule_sha256') == sys.argv[3]
sys.exit(0 if ok else 1)" "$REC/preflight.json" "$IMAGE" "$(cut -d' ' -f1 "$CAPSULE.sha256")" 2>/dev/null &&
    [ "$(( $(date +%s) - $(stat -c %Y "$REC/preflight.json") ))" -lt 86400 ] ||
    refuse "no passing preflight.json from the last 24 h in $REC for image $IMAGE and this capsule (sha256 $(cut -c1-12 "$CAPSULE.sha256")…)"
  # 4. everything up.sh needs, checked by up.sh itself (no call, no box)
  LABEL="scrl2-matrix-$(date -u +%Y%m%dT%H%M%SZ)-$(od -An -N2 -tx2 /dev/urandom | tr -d ' ')"
  UP=("$OFFER" --dph "$dph" --cap-usd "$cap_usd" --cap-hours "$cap_h" --record "$REC" --label "$LABEL" --offer "$OFFER"
      --down-usd-per-gb "$down" --up-usd-per-gb "$up" --profile "$PROFILE" "${UPARGS[@]}")
  [ "$AUTO" = 1 ] && UP+=(--auto-finish)
  [ "$REH" = 1 ] && UP+=(--rehearsal)
  [ -n "$FORCE" ] && UP+=(--force-cap-after-min "$FORCE")
  [ "$DRY" = 1 ] && UP+=(--dry-run)
  v=$(bash "$HERE/up.sh" "${UP[@]}" --validate 2>&1) || refuse "up.sh --validate: $(echo "$v" | tail -1)"
  # 5. the account: instances answered, credit at least the dollar cap plus the floor
  ins=$("${API[@]}" instances)
  [ "$ins" != unknown ] || refuse "vastai show instances did not answer"
  cr=$("${API[@]}" credit)
  python3 -c "import sys; sys.exit(0 if float(sys.argv[1]) >= float(sys.argv[2]) + float(sys.argv[3]) else 1)" "$cr" "$cap_usd" "$CREDIT_FLOOR" 2>/dev/null ||
    refuse "the account credit (\$$cr) is below the dollar cap \$$cap_usd plus the floor \$$CREDIT_FLOOR"
  # 6. RENTAL.json before the call: everything but the instance id
  ONSTART=$(bash "$HERE/onstart.sh" --deadline-min "${ONSTART_DEADLINE_MIN:-30}")
  python3 - "$REC" "$HERE/RENTAL.json" "$OFFER" "$LABEL" "$IMAGE" "$APPROVED" "$AUTO" "$cap_usd" "$cap_h" "$dph" "$down" "$up" "$qcap_usd" "$qcap_h" "$cr" "$CAPSULE" "$ONSTART" "$PROFILE" "$REH" <<'PY' ||
import json, os, sys, tarfile, time
rec, tpl, offer, label, image, words, auto, cu, ch, dph, down, up, qcu, qch, credit, capsule, onstart, profile, reh = sys.argv[1:]
r = json.load(open(tpl)); r.pop('_template', None)
now = time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())
with tarfile.open(capsule) as t:
    head = t.extractfile('./CAPSULE-SHA256.txt').readline().decode().strip()
commit = head.split('commit ', 1)[1].split()[0] if 'commit ' in head else None
r.update(status='create requested', offer_id=offer, instance_id=None, label=label, image=image, onstart=onstart,
         profile=profile, rehearsal=reh == '1',
         code=dict(commit=commit, capsule=os.path.basename(capsule), capsule_sha256=open(capsule + '.sha256').read().split()[0],
                   capsule_bytes=os.path.getsize(capsule), capsule_header=head),
         price_per_hour_usd=dict(r.get('price_per_hour_usd') or {}, quoted=float(dph), source='the approved offer in QUOTE.json'),
         inet_cost_usd_per_gb=dict(down=float(down), up=float(up)),
         caps=dict(r.get('caps') or {}, usd=float(cu), hours=float(ch), source="the user's words",
                   quoted_for_this_offer=dict(usd=float(qcu), hours=float(qch))),
         auto_destroy=dict(r.get('auto_destroy') or {}, approved=auto == '1', approval_words=words, offer_named=offer),
         credit_usd=dict(r.get('credit_usd') or {}, before=float(credit), before_utc=now))
r.setdefault('times_utc', {})['create_requested'] = now
json.dump(r, open(os.path.join(rec, 'RENTAL.json'), 'w'), indent=1)
PY
    refuse "RENTAL.json could not be written before the create"
  # 7. this rental's watchdog, BEFORE the paid call, holding the label (it waits for the instance id, or the label)
  WDU=(--label "$LABEL" --record "$REC" --dph "$dph" --cap-usd "$cap_usd" --cap-hours "$cap_h" --profile "$PROFILE")
  [ "$AUTO" = 1 ] && WDU+=(--auto-finish)
  [ -n "$FORCE" ] && WDU+=(--force-cap-after-min "$FORCE")
  for ((i = 0; i < ${#UPARGS[@]}; i++)); do [ "${UPARGS[$i]}" = --every ] && WDU+=(--every "${UPARGS[$((i + 1))]}"); done
  [ "$DRY" = 1 ] && WDU+=(--dry-run --fake-box "${FAKE:-$REC/fake-box}")
  w=$(bash "$HERE/watchdog_unit.sh" start "${WDU[@]}" 2>&1) || refuse "this rental's watchdog could not be started: $w"
  say "$w"
  # 8. the paid call
  mkdir -p "$REC/private"; chmod 700 "$REC/private"
  say "creating offer $OFFER ($IMAGE, $DISK GB, label $LABEL; caps \$$cap_usd / $cap_h h at \$$dph/h; the user's words: \"$APPROVED\")"
  date -u +%FT%TZ > "$REC/created_utc.txt"
  ID=$(VAST_CREATE_TIMEOUT_S="${VAST_CREATE_TIMEOUT_S:-300}" "${API[@]}" create "$OFFER" "$IMAGE" "$DISK" "$LABEL" "$ONSTART" "$REC/private/create.scrubbed.json")
  if ! [[ "$ID" =~ ^[0-9]+$ ]]; then
    why="the create's answer was lost or unreadable: this rental's watchdog (box-watchdog-$LABEL) looks for the instance by its label and stops it, never giving up"
    date -u +%FT%TZ > "$REC/CREATE-LOST"
    echo "$(date -u +%FT%TZ) create.sh: $why" | tee -a "$REC/ALERTS.log" >> "$REC/INCIDENTS.txt"
    [ "$DRY" = 1 ] || notify-send -u critical "vast.ai create" "$why" 2>/dev/null || true
    if bash "$HERE/watchdog_unit.sh" check --label "$LABEL" --record "$REC" > /dev/null 2>&1 ||
       bash "$HERE/watchdog_unit.sh" start "${WDU[@]}" > /dev/null 2>&1; then say "STOP: $why"; exit 4; fi
    say "STOP: $why; the watchdog is not running, so create.sh becomes it (holding the label, in the foreground)"
    exec python3 -I "$HERE/watchdog.py" --label "$LABEL" --dph "$dph" --cap-usd "$cap_usd" --cap-hours "$cap_h" --dir "$REC" --profile "$PROFILE" \
      $([ "$DRY" = 1 ] && echo "--dry-run --fake-box ${FAKE:-$REC/fake-box} --retry-s 0 --wait-poll-s 0.2")
  fi
  # 9. the instance id into RENTAL.json at once (the watchdog reads instance_id.txt); then up.sh
  echo "$ID" > "$REC/instance_id.txt"
  python3 -c "
import json, sys
p = sys.argv[1]; r = json.load(open(p)); r.update(instance_id=sys.argv[2], status='created'); json.dump(r, open(p, 'w'), indent=1)" \
    "$REC/RENTAL.json" "$ID" || say "WARNING: RENTAL.json not updated (the id is in instance_id.txt)"
  say "instance $ID created (label $LABEL); RENTAL.json holds its id, label and the user's words; the watchdog holds it; up.sh starts now"
  UP[0]="$ID"
  exec bash "$HERE/up.sh" "${UP[@]}"
  ;;
*) sed -n '2,37p' "$0"; exit 2 ;;
esac
