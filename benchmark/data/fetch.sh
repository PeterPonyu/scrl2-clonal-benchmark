#!/usr/bin/env bash
# Stage-A downloads of the benchmark (notes/benchmark/A3_DOWNLOADS.md), approved by the author on 2026-11-24 in the
# scrl2-paper session ("Yes, all 12.2 GB": priorities 1 and 2 of the list; the held-back files are not included).
#
#   bash benchmark/data/fetch.sh fetch  [ID ...]   download the manifest's rows one file at a time, resumable;
#                                                 each file is checked against the server's byte count
#   bash benchmark/data/fetch.sh verify [ID ...]   MD5 and SHA-256 of every file; MD5 compared with Zenodo's where
#                                                 the manifest has one (run once H2 has ended: it is computation)
#
# Files go to $DATA/<folder>/<file>, one new folder per dataset. Nothing is run from inside those folders.
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT="$(cd "$HERE/../.." && pwd)"
DATA=/home/zeyufu/Desktop/data/datasets/LineageTraced
MANIFEST="$HERE/manifest_stageA.tsv"
OUT="$ROOT/results/benchmark/downloads"
mkdir -p "$OUT"
mode="${1:-}"; shift || true
IDS=("$@")
want() { [ ${#IDS[@]} -eq 0 ] && return 0; local x; for x in "${IDS[@]}"; do [ "$x" = "$1" ] && return 0; done; return 1; }

case "$mode" in
fetch)
  log="$OUT/fetch_stageA.log"; status="$OUT/fetch_stageA_status.tsv"
  [ -f "$status" ] || printf "id\tfile\texpected_bytes\tlocal_bytes\tok\tfinished\n" > "$status"
  tail -n +2 "$MANIFEST" | while IFS=$'\t' read -r id pr folder file bytes md5 url; do
    want "$id" || continue
    [ -n "${MAXBYTES:-}" ] && [ "$bytes" -gt "$MAXBYTES" ] && continue   # MAXBYTES=N: only files up to N bytes
    dir="$DATA/$folder"; mkdir -p "$dir"; dest="$dir/$file"
    have=$( [ -f "$dest" ] && stat -c %s "$dest" || echo 0 )
    if [ "$have" != "$bytes" ]; then
      echo "[$(date '+%F %T')] fetch $id $file ($bytes bytes)" | tee -a "$log"
      curl -L --fail --retry 50 --retry-all-errors --retry-delay 10 -C - --silent --show-error \
           -o "$dest" "$url" 2>>"$log" </dev/null || echo "[$(date '+%F %T')] curl exit $? for $file" | tee -a "$log"
      have=$( [ -f "$dest" ] && stat -c %s "$dest" || echo 0 )
    fi
    ok=$( [ "$have" = "$bytes" ] && echo yes || echo NO )
    printf "%s\t%s\t%s\t%s\t%s\t%s\n" "$id" "$file" "$bytes" "$have" "$ok" "$(date '+%F %T')" >> "$status"
    echo "[$(date '+%F %T')] $id $file: $have of $bytes bytes, ok=$ok" | tee -a "$log"
  done
  echo "=== fetch finished $(date '+%F %T')" | tee -a "$log"
  ;;
verify)
  sums="$OUT/checksums_stageA.tsv"
  printf "id\tfile\tbytes\tmd5\tsha256\tmd5_expected\tmd5_ok\n" > "$sums"
  tail -n +2 "$MANIFEST" | while IFS=$'\t' read -r id pr folder file bytes md5 url; do
    want "$id" || continue
    dest="$DATA/$folder/$file"
    [ -f "$dest" ] || { printf "%s\t%s\tmissing\t\t\t%s\tNO\n" "$id" "$file" "$md5" >> "$sums"; continue; }
    m=$(md5sum "$dest" | cut -d' ' -f1); s=$(sha256sum "$dest" | cut -d' ' -f1)
    okm=$( [ "$md5" = "-" ] && echo "n/a" || { [ "$m" = "$md5" ] && echo yes || echo NO; } )
    printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\n" "$id" "$file" "$(stat -c %s "$dest")" "$m" "$s" "$md5" "$okm" >> "$sums"
  done
  column -t -s $'\t' "$sums"
  ;;
*) echo "usage: $0 fetch|verify [ID ...]"; exit 2 ;;
esac
