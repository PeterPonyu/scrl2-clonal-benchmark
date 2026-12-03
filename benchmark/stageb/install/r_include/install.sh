#!/usr/bin/env bash
# Stage B: the R include tools (FateID, Slingshot). A new conda-forge R 4.6 with compilers (as for STEMNET in gate 1b),
# then install.R builds a new project-local library from CRAN and Bioconductor 3.23.
#   bash benchmark/stageb/install/r_include/install.sh <attempt>
# Log: results/benchmark/stageb/install/r_include/install_attempt<attempt>.log
set -uo pipefail
ROOT=/home/zeyufu/Desktop/labs/active/scrl2-paper
CONDA=/home/zeyufu/miniconda3/bin/conda
ATT=$1
P=$ROOT/env/bench-r-conda/include
REC=$ROOT/benchmark/stageb/install/r_include
OUT=$ROOT/results/benchmark/stageb/install/r_include
LOG=$OUT/install_attempt$ATT.log
mkdir -p "$OUT"
if [ -e "$P" ]; then echo "$P exists: a new attempt builds a new environment" >&2; exit 2; fi
# Attempt 1 failed in the build environment, not in a tool: the new R had no zlib headers or library (png and XVector
# did not compile), and igraph's configure found the base miniconda's xml2-config outside the environment, so igraph
# linked a libxml2 it could not load. From attempt 2 the C libraries the sources compile against come from conda-forge
# into the same environment, and the build runs with a PATH that holds only that environment and the system's bin.
SYSLIBS=()
[ "$ATT" -ge 2 ] && SYSLIBS=(zlib libpng libxml2 pkg-config)
start=$(date +%s)
(
  echo "attempt $ATT | R env $P | $(date -Is)"
  echo "conda packages: r-base=4.6 compilers make ${SYSLIBS[*]:-}"
  "$CONDA" create -y -q -p "$P" -c conda-forge --override-channels "r-base=4.6" compilers make "${SYSLIBS[@]}" || exit 10
  export PATH="$P/bin:/usr/local/bin:/usr/bin:/bin"
  [ "$ATT" -ge 2 ] && export PKG_CONFIG_PATH="$P/lib/pkgconfig"
  cd "$OUT" && Rscript --vanilla "$REC/install.R" "$ATT" || exit 12
) > "$LOG" 2>&1
rc=$?
echo "exit $rc | $(( ($(date +%s) - start) / 60 )) min | $(date -Is)" >> "$LOG"
[ $rc -eq 0 ] && "$CONDA" list -p "$P" --explicit > "$REC/conda-explicit.txt"
echo "r_include attempt $ATT: exit $rc"
exit $rc
