#!/usr/bin/env bash
# Laptop: builds the capsule the box receives (rules, item 1 and 12): `git archive` of the code at one commit, plus the
# small frozen inputs the box needs, with CAPSULE-SHA256.txt over every file.
#   bash benchmark/box/capsule.sh [--commit HEAD] [--out DIR]          the capsule for a rental (the code committed)
#   bash benchmark/box/capsule.sh --dry-run [--out DIR]                from the working tree, for sizing only: marked
#                                                                      WORKTREE, refused by preflight.sh, create.sh, up.sh
# A rental's capsule comes from a commit, and the working tree must hold nothing uncommitted under benchmark/ (its
# dry-run outputs aside): otherwise the capsule would not be the code that was tested here. The capsule's
# run_capped.sh must read BENCH_TIME_LIMIT (section 24's limit, 1800 x r): otherwise the build is refused.
# Contents:
# - from the commit: benchmark/ (the harness, drivers, runners, wrapper, this kit and its pins), notes/benchmark/ (the
#   protocol's files, never the ledger of rentals: rule 18), the run lists (results/benchmark/box/**/*.tsv: the
#   matrix's, and the rehearsal's in rehearsal/), and of results/: every run record
#   (run_status.json, summary.json, time.txt: heavy.py and the drivers' rule 2 read them), the shared partition and dev
#   clones, the splits, the stage-C counts and hours, the structure records, and results/matrix/celltag_start.json;
# - box_ref/celltag/<tool>/: the references of crosscheck.sh (kept apart, since the box's reruns replace the copies
#   under results/): each entrant's CellTag dry-run records from the commit, and its shares (shares.npz or shares.csv,
#   not in git) from the working tree, each listed in FROZEN-INPUTS.tsv with its sha256; refused if an entrant's
#   shares are missing or its records in the working tree differ from the commit's;
# - frozen inputs from the working tree (not in git): the shared CellTag inputs the runners read
#   (results/benchmark/gate1b/inputs/celltag/ without celltag_gate1b.h5ad and X_hvg_stored.npz, which no entrant
#   reads), each listed in FROZEN-INPUTS.tsv with its sha256.
# Writes DIR/capsule-<commit12>.tar.gz and its .sha256 (DIR: the scratchpad by default, never the repository).
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT="$(cd "$HERE/../.." && pwd)"
REV=HEAD; OUT=""; DRY=0
while [ $# -gt 0 ]; do
  case "$1" in --commit) REV="$2"; shift 2 ;; --out) OUT="$2"; shift 2 ;; --dry-run) DRY=1; shift ;;
    *) echo "unknown option $1" >&2; exit 2 ;; esac
done
cd "$ROOT"
OUT="${OUT:-${TMPDIR:-/tmp}/capsule-out}"; mkdir -p "$OUT"
case "$(cd "$OUT" && pwd)/" in "$ROOT"/*) echo "--out must be outside the repository" >&2; exit 2 ;; esac
SHA=$(git rev-parse "$REV"); C12=${SHA:0:12}
if [ "$DRY" = 0 ]; then
  dirty=$(git status --porcelain --untracked-files=normal -- benchmark ':(exclude)benchmark/box/dryrun')
  [ -z "$dirty" ] || { echo "refused: uncommitted changes under benchmark/ (commit them first; rules, item 1):" >&2
                       echo "$dirty" | head -20 >&2; exit 2; }
fi
RL_PATHS=(); [ -n "$(git ls-tree -r --name-only "$SHA" -- results/benchmark/box 2>/dev/null | grep '\.tsv$')" ] && RL_PATHS=(':(glob)results/benchmark/box/**/*.tsv')
PATHS=(benchmark notes/benchmark results/matrix/celltag_start.json "${RL_PATHS[@]}"
       ':(glob)results/benchmark/**/run_status.json' ':(glob)results/benchmark/**/summary.json'
       ':(glob)results/benchmark/**/time.txt'
       results/benchmark/stageb/include/inputs results/benchmark/stagec/splits ':(glob)results/benchmark/stagec/*.json'
       results/benchmark/gate1b/structure ':(exclude)benchmark/box/dryrun'
       ':(exclude)notes/benchmark/VASTAI-LEDGER.md')            # rule 18: the ledger's ids and billing stay on the laptop
NEED=(benchmark/stageb/run_capped.sh benchmark/stageb/slots.sh benchmark/stageb/slot.sh benchmark/box/guard.sh
      benchmark/box/setup_box.sh benchmark/box/job.py benchmark/box/build_tier2.py benchmark/box/shim/taskset
      benchmark/box/pins/main/conda-explicit.txt benchmark/box/tolerances.tsv benchmark/box/finish_share_laptop.json
      benchmark/box/tier2_laptop_fingerprints.json)
FROZEN=(dpt.npy genes_hvg.txt knn15_connectivities.npz knn15_distances.npz manifest.json obs.csv pca50.npy umap2d.npy
        X_hvg_log1p.npz)
TOOLS=(cellrank palantir scrl statot moscot slingshot stemnet pba wot fatecompass lineageot prescient)
T="$(mktemp -d)"; trap 'rm -rf "$T"' EXIT
K="$T/capsule"; mkdir -p "$K"
if [ "$DRY" = 1 ]; then
  MODE="WORKTREE (not a commit: for sizing and the dry run only; a rental's capsule comes from a commit)"
  git ls-files -co --exclude-standard -- "${PATHS[@]}" | while read -r f; do
    [ -f "$f" ] && mkdir -p "$K/$(dirname "$f")" && cp -p "$f" "$K/$f"; done
else
  MODE="commit $SHA ($(git describe --always --tags "$SHA"))"
  for f in "${NEED[@]}"; do git cat-file -e "$SHA:$f" 2>/dev/null || { echo "$f is not in $REV: commit the code first (rules, item 1)" >&2; exit 2; }; done
  git archive --format=tar "$SHA" -- "${PATHS[@]}" | tar -x -C "$K"
fi
# section 24: every run's limit comes from BENCH_TIME_LIMIT (1800 x r on the box; the cross-check's own 7200 s)
grep -qE '^lim=.*BENCH_TIME_LIMIT' "$K/benchmark/stageb/run_capped.sh" ||
  { echo "refused: the capsule's run_capped.sh does not read BENCH_TIME_LIMIT (plan, section 24)" >&2; exit 2; }
printf 'path\tsha256\tsource\n' > "$K/FROZEN-INPUTS.tsv"
for t in "${TOOLS[@]}"; do
  src="results/benchmark/stageb/dryrun/celltag/$t"; dst="$K/box_ref/celltag/$t"; mkdir -p "$dst"
  for f in run_status.json summary.json time.txt; do                  # the records: from the commit
    [ -f "$K/$src/$f" ] && cp -p "$K/$src/$f" "$dst/$f"
  done
  if [ "$DRY" = 0 ] && ! git diff --quiet "$SHA" -- "$src/run_status.json" "$src/summary.json" "$src/time.txt"; then
    echo "refused: $src: the working tree's records differ from $REV's (the shares would not match them)" >&2; exit 2; fi
  n=0
  for f in shares.npz shares.csv; do                                    # the shares: frozen from the working tree
    [ -f "$src/$f" ] || continue
    cp -p "$src/$f" "$dst/$f"; n=$((n + 1))
    printf 'box_ref/celltag/%s/%s\t%s\tthe working tree (%s/%s; not in git: the laptop CellTag dry run)\n' \
      "$t" "$f" "$(sha256sum "$src/$f" | cut -d' ' -f1)" "$src" "$f" >> "$K/FROZEN-INPUTS.tsv"
  done
  [ "$n" -gt 0 ] || { echo "refused: no shares for $t in $src (the cross-check's reference)" >&2; exit 2; }
done
mkdir -p "$K/results/benchmark/gate1b/inputs/celltag"
for f in "${FROZEN[@]}"; do
  p="results/benchmark/gate1b/inputs/celltag/$f"
  cp -p "$p" "$K/$p"
  printf '%s\t%s\tthe working tree (untracked: written by benchmark/gate1b/prepare_celltag.py on 2026-11-24)\n' "$p" "$(sha256sum "$p" | cut -d' ' -f1)" >> "$K/FROZEN-INPUTS.tsv"
done
{ echo "# capsule of scrl2-paper: $MODE; built $(date -u +%FT%TZ) by benchmark/box/capsule.sh"
  echo "# frozen inputs from the working tree: FROZEN-INPUTS.tsv; check on the box: grep -v '^#' CAPSULE-SHA256.txt | sha256sum -c --quiet"
  (cd "$K" && find . -type f ! -name CAPSULE-SHA256.txt -print0 | sort -z | xargs -0 sha256sum); } > "$T/CAPSULE-SHA256.txt"
mv "$T/CAPSULE-SHA256.txt" "$K/CAPSULE-SHA256.txt"
NAME="capsule-$C12$( [ "$DRY" = 1 ] && echo -worktree || true ).tar.gz"
tar -czf "$OUT/$NAME" -C "$K" .
(cd "$OUT" && sha256sum "$NAME" > "$NAME.sha256")
# check it as the box will
V="$T/verify"; mkdir -p "$V"; tar -xzf "$OUT/$NAME" -C "$V"
(cd "$V" && grep -v '^#' CAPSULE-SHA256.txt | sha256sum -c --quiet) || { echo "capsule self-check FAILED" >&2; exit 1; }
n=$(grep -vc '^#' "$K/CAPSULE-SHA256.txt"); sz=$(stat -c %s "$OUT/$NAME"); raw=$(du -sb "$K" | cut -f1)
fz=$(cd "$K" && du -cb "${FROZEN[@]/#/results/benchmark/gate1b/inputs/celltag/}" | tail -1 | cut -f1)
echo "capsule: $OUT/$NAME"
echo "  $MODE"
echo "  $n files, $((raw / 1000)) kB unpacked, $((sz / 1000)) kB compressed (frozen CellTag inputs $((fz / 1000)) kB unpacked)"
echo "  sha256 $(cut -d' ' -f1 "$OUT/$NAME.sha256"); self-check against CAPSULE-SHA256.txt: ok"
echo "  run_capped.sh reads BENCH_TIME_LIMIT: $(grep -m1 -E '^lim=' "$K/benchmark/stageb/run_capped.sh")"
echo "  run lists: $(cd "$K" && find results/benchmark/box -name '*.tsv' 2>/dev/null | sort | tr '\n' ' ' || true)"
echo "  upload at the laptop's ~0.45 MB/s: about $(( sz / 450000 + 1 )) s"
