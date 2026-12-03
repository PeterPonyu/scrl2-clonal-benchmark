#!/usr/bin/env bash
# Box: fetches every dataset of benchmark/box/datasets.tsv from its public source, checks every file, extracts the zip
# members the harness reads, and builds tier 2 from its public records (build_tier2.py). guard.sh's pipeline starts it
# beside setup_box.sh; by hand:
#   bash benchmark/box/fetch_data.sh [--box /root/bench] [--conn 4] [--only C1,C3] [--with-optional] [--rehearsal]
#        (--rehearsal: only the "rehearsal" rows of datasets.tsv: one tiny file, R1)
#   bash benchmark/box/fetch_data.sh --dry-run        (laptop: the plan and the table's checks; no network, no box)
# - At most --conn (4) downloads at a time, all hosts together; curl -f (an HTTP error never becomes a data file),
#   resume (-C -; restarted from zero where a server refuses ranges), retries, a 30-second connect timeout. A stalled
#   transfer cannot hold the box: each attempt ends below 100 kB/s for 2 minutes (--speed-limit, --speed-time) and at
#   --max-time (10 minutes plus 1 s per MB, 1 h for a file of unknown size) and is resumed by the next attempt; a file
#   not complete within its own deadline (3 attempts' worth) or the fetch's (FETCH_DEADLINE_S, 4 h) is recorded as
#   failed with the reason, and its datasets' runs get receipts at once.
# - "box" rows: accepted only if the byte count and every recorded checksum (sha256 from the laptop's records, or the
#   source's MD5) match; otherwise removed and fetched again, three times at most, then the dataset is marked failed.
# - "box-record" rows (no published checksum: the dentate loom, GEO GSE255019's files): the byte count is checked where
#   the server stated one; the size and sha256 are recorded at fetch (out/data/recorded-sums.tsv), and job.py prints
#   them as ledger lines.
# - Zip members (cord blood, TREX, iTracer) are extracted from the checked zip and checked; nothing is executed.
# - Tier 2 (T1-T5): once env/matrix is built (setup_box.sh), build_tier2.py builds each dataset from its record and
#   checks it against the protocol's section 14; it writes T<k>.ok or T<k>.failed itself.
# Markers per dataset id: out/data/<id>.ok or <id>.failed (with the reason); the job starts a run only when its datasets
# are .ok. out/data/FETCH-DONE marks the end of the fetch (any exit): a dataset without .ok by then is not available. Records: out/data/fetch.tsv (a line per file), out/data/recorded-sums.tsv, out/data/data-sha256.txt,
# out/data/tier2_build.json, out/fetch.log. Files land in $BOX/data/<LineageTraced|DevelopmentDatasets>/..., which
# setup_box.sh links at the laptop's paths.
set -uo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
CAP="$(cd "$HERE/../.." && pwd)"
TSV="$HERE/datasets.tsv"
BOX=/root/bench; CONN=4; ONLY=""; OPT=0; DRY=0; REH=0
while [ $# -gt 0 ]; do
  case "$1" in
    --box) BOX="$2"; shift 2 ;; --conn) CONN="$2"; shift 2 ;; --only) ONLY="$2"; shift 2 ;;
    --with-optional) OPT=1; shift ;; --dry-run) DRY=1; shift ;; --rehearsal) REH=1; shift ;;
    *) echo "unknown option $1" >&2; exit 2 ;;
  esac
done
# refuse to act on a machine that is not a box (the laptop): root, and the marker up.sh writes after the capsule check
require_box() { if [ "$(id -u)" != 0 ] || [ ! -f "$BOX/out/.box" ]; then
  echo "refused: not a box (needs root and $BOX/out/.box, which up.sh writes); use --dry-run here" >&2; exit 2; fi; }
[ "$DRY" = 1 ] || require_box
[ "$CONN" -le 4 ] || { echo "at most 4 connections (rules, item 11)" >&2; exit 2; }
if [ "$DRY" = 1 ]; then OUT="$(mktemp -d)/out"; else OUT="$BOX/out"; fi
D="$OUT/data"; mkdir -p "$D"
[ "$DRY" = 1 ] || { rm -f "$D/FETCH-DONE"; trap 'date -u +%FT%TZ > "$D/FETCH-DONE"' EXIT; }
FETCH_END=$(( $(date +%s) + ${FETCH_DEADLINE_S:-14400} ))
log() { echo "[fetch $(date -u +%FT%TZ)] $*" | tee -a "$OUT/fetch.log"; }
dest_of() { echo "${1/\/home\/zeyufu\/Desktop\/data\/datasets/$BOX/data}"; }    # harness path -> box path
want_id() { [ -z "$ONLY" ] || [[ ",$ONLY," == *",$1,"* ]]; }
want_how() { if [ "$REH" = 1 ]; then [ "$1" = rehearsal ]; return; fi
  case "$1" in box|box-record|box-extract|build) return 0 ;; optional|optional-extract) [ "$OPT" = 1 ] ;; *) return 1 ;; esac; }
is_tier2() { [[ "$1" == T[0-9]* ]]; }

# on a fresh box, python3, curl and unzip arrive with setup_box.sh's apt step, which runs beside this script
if [ "$DRY" = 0 ]; then
  for i in $(seq 1 90); do command -v python3 > /dev/null && command -v curl > /dev/null && command -v unzip > /dev/null && break; sleep 10; done
  command -v python3 > /dev/null && command -v curl > /dev/null && command -v unzip > /dev/null ||
    { log "python3, curl or unzip missing after 15 min (setup's apt step)"; exit 2; }
fi

# ---- the table, checked first (also in the dry run) -----------------------------------------------------------------
python3 - "$TSV" <<'PY' || { echo "datasets.tsv failed its checks" >&2; exit 2; }
import csv, re, sys
rows = list(csv.DictReader(open(sys.argv[1]), delimiter='\t'))
bad = []
for r in rows:
    h = r['how']
    fetched = h in ('box', 'optional', 'box-record', 'rehearsal')
    if h in ('box', 'optional') and not re.fullmatch(r'[0-9a-f]{64}', r['sha256']) and not re.fullmatch(r'[0-9a-f]{32}', r['md5']):
        bad.append((r['file'], 'a fetched file needs a recorded sha256 or MD5'))
    if r['sha256'] != '-' and not re.fullmatch(r'[0-9a-f]{64}', r['sha256']): bad.append((r['file'], 'sha256'))
    if r['md5'] not in ('-', 'n/a') and not re.fullmatch(r'[0-9a-f]{32}', r['md5']): bad.append((r['file'], 'md5'))
    if not (r['bytes'].isdigit() or (r['bytes'] == '-' and h in ('box-record', 'build'))): bad.append((r['file'], 'bytes'))
    if fetched and not r['url'].startswith(('https://', 'http://' if h == 'box-record' else 'https://')): bad.append((r['file'], 'url'))
    if h not in ('box', 'box-record', 'box-extract', 'build', 'optional', 'optional-extract', 'rehearsal'): bad.append((r['file'], 'how'))
    if h.endswith('extract') and r['from_zip'] == '-': bad.append((r['file'], 'from_zip'))
    if not r['harness_path'].startswith('/home/zeyufu/Desktop/data/datasets/'): bad.append((r['file'], 'path'))
print(f'datasets.tsv: {len(rows)} rows checked', 'problems: ' + str(bad) if bad else 'ok')
sys.exit(1 if bad else 0)
PY

check_file() {   # path bytes md5 sha256 -> 0 if everything recorded matches ('-' = not recorded)
  local f="$1" b="$2" m="$3" s="$4"
  [ -f "$f" ] && { [ "$b" = "-" ] || [ "$(stat -c %s "$f")" = "$b" ]; } &&
    { [ "$s" = "-" ] || [ "$(sha256sum "$f" | cut -d' ' -f1)" = "$s" ]; } &&
    { [ "$m" = "-" ] || [ "$m" = "n/a" ] || [ "$(md5sum "$f" | cut -d' ' -f1)" = "$m" ]; }
}

get_one() {   # id file bytes md5 sha256 url dest how: fetch and check one file (in the background, at most CONN)
  local id="$1" file="$2" b="$3" m="$4" s="$5" url="$6" f="$7" how="$8" t0 full i rc mt dl late=""
  t0=$(date +%s); mkdir -p "$(dirname "$f")"
  mt=$( [ "$b" != "-" ] && echo $(( 600 + b / 1000000 )) || echo 3600 )        # per attempt: 10 min + 1 s per MB
  dl=$(( t0 + ${FETCH_FILE_DEADLINE_S:-$(( 3 * mt ))} ))
  [ "$dl" -le "$FETCH_END" ] || dl=$FETCH_END
  for full in 1 2 3; do
    if [ -f "$f.done" ] && check_file "$f" "$b" "$m" "$s"; then break; fi
    rm -f "$f.done"
    for i in $(seq 1 8); do
      [ "$b" != "-" ] && [ "$(stat -c %s "$f" 2>/dev/null || echo 0)" -ge "$b" ] && break   # complete: a resume would get 416
      [ "$(date +%s)" -lt "$dl" ] || { late="not complete within its deadline ($(( dl - t0 )) s; stalled or below 1 MB/s)"; break 2; }
      curl -fsSL -C - --retry 2 --retry-delay 15 --connect-timeout 30 --speed-limit 102400 --speed-time 120 \
        --max-time "$mt" -o "$f" "$url" 2>> "$D/curl-$id.err"; rc=$?
      [ "$rc" = 0 ] && break
      [ "$rc" = 33 ] && rm -f "$f"                                           # the server refuses ranges: start again
      echo "[fetch $id $(date -u +%T)] $file: curl exit $rc$( [ "$rc" = 28 ] && echo ' (stalled, too slow, or past --max-time)'), attempt $i; resumed in 30 s" >> "$OUT/fetch.log"
      sleep "${FETCH_RETRY_S:-30}"
    done
    if check_file "$f" "$b" "$m" "$s"; then touch "$f.done"; break; fi
    echo "[fetch $id $(date -u +%T)] $file: size or checksum differs after pass $full; removed" >> "$OUT/fetch.log"; rm -f "$f"
  done
  if [ -f "$f.done" ]; then
    local sz sha; sz=$(stat -c %s "$f"); sha=$(sha256sum "$f" | cut -d' ' -f1)
    printf '%s\t%s\t%s\t%s\tok\t%s\t%s\n' "$id" "$file" "$sz" "$sha" "$(( $(date +%s) - t0 ))" "$url" >> "$D/fetch.tsv"
    [ "$how" = box-record ] || [ "$how" = rehearsal ] || [ "$s" = "-" ] && printf '%s\t%s\t%s\t%s\t%s\t%s\n' "$id" "$file" "$sz" "$sha" "$(date -u +%FT%TZ)" "$url" >> "$D/recorded-sums.tsv"
    return 0
  fi
  printf '%s\t%s\t%s\t%s\tFAILED\t%s\t%s\n' "$id" "$file" "$b" "$s" "$(( $(date +%s) - t0 ))" "$url" >> "$D/fetch.tsv"
  echo "$file: ${late:-no copy matched the recorded size and checksums after 3 downloads}" >> "$D/$id.failed"
  return 1
}

extract_one() {   # id member bytes md5 sha256 zip dest
  local id="$1" mem="$2" b="$3" m="$4" s="$5" zip="$6" f="$7"
  check_file "$f" "$b" "$m" "$s" && return 0
  mkdir -p "$(dirname "$f")"
  unzip -p "$zip" "$mem" > "$f.part" 2>> "$OUT/fetch.log" && mv "$f.part" "$f"
  if check_file "$f" "$b" "$m" "$s"; then
    printf '%s\t%s\t%s\t%s\tok (extracted)\t0\t%s\n' "$id" "$mem" "$b" "$s" "$zip" >> "$D/fetch.tsv"; return 0
  fi
  rm -f "$f" "$f.part"; echo "$mem: the extracted member differs from the laptop's" >> "$D/$id.failed"; return 1
}

# ---- plan ------------------------------------------------------------------------------------------------------------
mapfile -t ROWS < <(tail -n +2 "$TSV")
declare -A IDSEEN=()
n_get=0; b_get=0; n_rec=0
for row in "${ROWS[@]}"; do
  IFS=$'\t' read -r id tier how folder file b m s url zip hp src rec <<< "$row"
  want_id "$id" && want_how "$how" || continue
  IDSEEN[$id]=1
  case "$how" in
    box|optional) n_get=$((n_get + 1)); b_get=$((b_get + b)) ;;
    box-record|rehearsal) n_rec=$((n_rec + 1)); [ "$b" != "-" ] && b_get=$((b_get + b)) ;;
  esac
done
log "plan: $((n_get + n_rec)) files to fetch (about $((b_get / 1000000)) MB known; $n_rec without a published checksum, recorded at fetch), at most $CONN connections; tier 2 built from its records; datasets: ${!IDSEEN[*]}"
if [ "$DRY" = 1 ]; then
  for row in "${ROWS[@]}"; do
    IFS=$'\t' read -r id tier how folder file b m s url zip hp src rec <<< "$row"
    want_id "$id" && want_how "$how" || continue
    case "$how" in
      box|optional) echo "    would fetch $id $file ($b bytes) from $url -> $(dest_of "$hp"), check sha256 ${s:0:12} md5 ${m:0:12}; per attempt --max-time $(( 600 + b / 1000000 )) s, below 100 kB/s for 120 s ends it" ;;
      box-record|rehearsal) echo "    would fetch $id $file from $url -> $(dest_of "$hp"), check $([ "$b" = "-" ] && echo nothing || echo "$b bytes"), record size and sha256" ;;
      *extract) echo "    would extract $id $file from $zip -> $(dest_of "$hp"), check sha256 ${s:0:12}" ;;
      build) echo "    would build $id $(dest_of "$hp") with build_tier2.py, then check it against the protocol's section 14" ;;
    esac
  done
  log "dry run done: nothing fetched"; exit 0
fi
for id in "${!IDSEEN[@]}"; do rm -f "$D/$id.failed" "$D/$id.ok"; done

# ---- downloads, at most CONN at a time, each waited on by its PID ---------------------------------------------------
declare -A RUNNING=()
for row in "${ROWS[@]}"; do
  IFS=$'\t' read -r id tier how folder file b m s url zip hp src rec <<< "$row"
  want_id "$id" && want_how "$how" && { [ "$how" = box ] || [ "$how" = optional ] || [ "$how" = box-record ] || [ "$how" = rehearsal ]; } || continue
  while [ "${#RUNNING[@]}" -ge "$CONN" ]; do
    wait -n -p done_pid "${!RUNNING[@]}"; unset "RUNNING[$done_pid]"
  done
  log "fetch $id $file ($b bytes)"
  get_one "$id" "$file" "$b" "$m" "$s" "$url" "$(dest_of "$hp")" "$how" & RUNNING[$!]=1
done
for p in "${!RUNNING[@]}"; do wait "$p"; done

# ---- zip members ------------------------------------------------------------------------------------------------------
for row in "${ROWS[@]}"; do
  IFS=$'\t' read -r id tier how folder file b m s url zip hp src rec <<< "$row"
  want_id "$id" && want_how "$how" && [[ "$how" == *extract ]] || continue
  [ -f "$D/$id.failed" ] && continue
  extract_one "$id" "$file" "$b" "$m" "$s" "$BOX/data/LineageTraced/$zip" "$(dest_of "$hp")" &&
    log "extracted $id $file" || log "extract $id $file FAILED"
done

# ---- markers for the datasets used as fetched -----------------------------------------------------------------------
for id in "${!IDSEEN[@]}"; do
  is_tier2 "$id" && continue
  [ -f "$D/$id.failed" ] || date -u +%FT%TZ > "$D/$id.ok"
done

# ---- tier 2: built from the records once env/matrix exists --------------------------------------------------------
t2=$(for id in "${!IDSEEN[@]}"; do is_tier2 "$id" && echo "$id"; done | sort | tr '\n' ' ')
if [ -n "$t2" ]; then
  log "tier 2 ($t2): waiting for env/matrix (setup_box.sh) to build the datasets"
  for i in $(seq 1 360); do [ -f "$OUT/setup/matrix.ok" ] || [ -f "$OUT/setup/matrix.failed" ] && break; sleep 30; done
  if [ -f "$OUT/setup/matrix.ok" ]; then
    names=$(for id in $t2; do case "$id" in T1) echo setty ;; T2) echo pancreas ;; T3) echo dentate ;; T4) echo lung ;; T5) echo hemato ;; esac; done | tr '\n' ',')
    "$CAP/env/matrix/bin/python" -I "$HERE/build_tier2.py" --box "$BOX" --only "${names%,}" 2>&1 | tee -a "$OUT/fetch.log"
  else
    for id in $t2; do echo "env/matrix was not built: tier 2 cannot be built here" > "$D/$id.failed"; done
    log "env/matrix not built: tier 2 left out"
  fi
fi
( cd "$BOX/data" && find . -type f ! -name '*.part' ! -name '*.done' -print0 | sort -z | xargs -0 -r sha256sum ) > "$D/data-sha256.txt"
log "done: ok $(ls "$D"/*.ok 2>/dev/null | wc -l), failed $(ls "$D"/*.failed 2>/dev/null | wc -l)"
ls "$D"/*.failed > /dev/null 2>&1 && exit 1 || exit 0
