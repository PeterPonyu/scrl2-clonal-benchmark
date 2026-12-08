#!/usr/bin/env bash
# A5 Part 2: Build brand-new env/bench-via-scipy112 with pyVIA==0.2.4 and scipy<1.13.
# NEVER touches existing env/bench-via (scipy 1.15.3).
set -uo pipefail
ROOT=.
CONDA=~/miniconda3/bin/conda
P="$ROOT/env/bench-via-scipy112"
OUT="$ROOT/results/benchmark/beside/round7/via"
LOG="$OUT/install_bench_via_scipy112.log"
mkdir -p "$OUT"

if [ -e "$P" ]; then
  echo "$P already exists; refusing to overwrite." >&2
  exit 2
fi

ALIYUN_ARGS=(-i https://mirrors.aliyun.com/pypi/simple/ --trusted-host mirrors.aliyun.com)
PKGS=(pyVIA==0.2.4 s_gd2==1.8.1 "numpy<2" "scipy<1.13")

start=$(date +%s)
(
  echo "Building $P | $(date -Is)"
  echo "Core pinning: $(taskset -cp $$)"
  echo "Packages: ${PKGS[*]}"
  "$CONDA" create -y -q -p "$P" -c conda-forge --override-channels python=3.10 pip || exit 10
  echo "--- pip install via Aliyun mirror"
  if "$P/bin/python" -I -m pip install "${ALIYUN_ARGS[@]}" "${PKGS[@]}"; then
    echo "PIP_INDEX_USED=aliyun"
  else
    echo "--- Aliyun install failed; falling back to standard PyPI"
    "$P/bin/python" -I -m pip install "${PKGS[@]}" || exit 12
    echo "PIP_INDEX_USED=pypi_fallback"
  fi
  echo "--- pip check"
  "$P/bin/python" -I -m pip check || exit 13
  echo "--- import & version check"
  "$P/bin/python" -I -W ignore -c "
import pyVIA.core, scipy, numpy, pandas
print('ok pyVIA.core', 'scipy=', scipy.__version__, 'numpy=', numpy.__version__, 'pandas=', pandas.__version__)
parts = [int(x) for x in scipy.__version__.split('.')[:2]]
assert tuple(parts) < (1, 13), f'scipy must be < 1.13, got {scipy.__version__}'
" || exit 14
) > "$LOG" 2>&1
rc=$?
echo "exit $rc | $(( $(date +%s) - start )) s | $(date -Is)" >> "$LOG"
if [ $rc -eq 0 ]; then
  "$CONDA" list -p "$P" --explicit > "$OUT/conda-explicit.txt"
  "$P/bin/python" -I -m pip freeze > "$OUT/pip-freeze.txt"
fi
echo "build_via_env: exit $rc (log: $LOG)"
exit $rc
