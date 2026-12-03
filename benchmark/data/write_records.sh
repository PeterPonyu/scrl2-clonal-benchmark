#!/usr/bin/env bash
# Writes DOWNLOAD_RECORD.md in each stage-A data folder from the manifest, the fetch status and (once computed) the
# checksums. Rerun after `fetch.sh verify` to fill in MD5 and SHA-256.
#   bash benchmark/data/write_records.sh
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT="$(cd "$HERE/../.." && pwd)"
DATA=/home/zeyufu/Desktop/data/datasets/LineageTraced
MANIFEST="$HERE/manifest_stageA.tsv"
DESC="$HERE/descriptions_stageA.tsv"
STATUS="$ROOT/results/benchmark/downloads/fetch_stageA_status.tsv"
SUMS="$ROOT/results/benchmark/downloads/checksums_stageA.tsv"
[ -f "$SUMS" ] || SUMS=/dev/null

for folder in $(tail -n +2 "$MANIFEST" | cut -f3 | awk '!seen[$0]++'); do
  dir="$DATA/$folder"; [ -d "$dir" ] || continue
  id=$(awk -F'\t' -v f="$folder" '$3==f{print $1; exit}' "$MANIFEST")
  lic=$(awk -F'\t' -v f="$folder" '$1==f{print $2}' "$DESC")
  con=$(awk -F'\t' -v f="$folder" '$1==f{print $3}' "$DESC")
  {
    echo "# Download record: $folder ($id)"
    echo
    echo "- Content: $con"
    echo "- Licence: $lic"
    echo "- Approved by the author on 2026-11-24 in the scrl2-paper session, with files, source and sizes stated before"
    echo "  the download (notes/benchmark/A3_DOWNLOADS.md)."
    echo "- Re-fetch: \`bash benchmark/data/fetch.sh fetch $id\` in the scrl2-paper repository (resumable)."
    echo "- Read so far: nothing (notes/benchmark/LEDGER.md records each read)."
    echo
    echo "| File | Bytes (server) | Bytes (local) | Fetched | MD5 | SHA-256 | MD5 against the source |"
    echo "|---|---|---|---|---|---|---|"
    awk -F'\t' -v f="$folder" '
      FILENAME==ARGV[1] && FNR>1 {st[$2]=$4 "\t" $6; next}
      FILENAME==ARGV[2] && FNR>1 {md[$2]=$4; sh[$2]=$5; ok[$2]=$7; next}
      FILENAME==ARGV[3] && FNR>1 && $3==f {
        split((($4 in st) ? st[$4] : "\t"), s, "\t")
        m = ($4 in md) ? md[$4] : "pending (after H2)"; h = ($4 in sh) ? sh[$4] : "pending (after H2)"
        o = ($4 in ok) ? ok[$4] : (($6=="-") ? "no source checksum (GEO); bytes compared" : "pending")
        printf "| `%s` | %s | %s | %s | %s | %s | %s |\n", $4, $5, s[1], s[2], m, h, o
        src[$4]=$7
      }
      END {print ""; for (k in src) printf "- Source of `%s`: %s\n", k, src[k]}
    ' "$STATUS" "$SUMS" "$MANIFEST"
  } > "$dir/DOWNLOAD_RECORD.md"
  echo "wrote $dir/DOWNLOAD_RECORD.md"
done
