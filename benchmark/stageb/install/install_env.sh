#!/usr/bin/env bash
# Stage B: one install attempt of an approved Python environment (notes/benchmark/B0_SOFTWARE.md).
# An attempt builds a new environment from conda-forge Python and pip, at the approved versions; it never reuses or
# changes an existing environment (env/matrix and the gate-1b environments are not touched).
#   bash benchmark/stageb/install/install_env.sh <main|moscot|cospar|via|lineageot> <attempt>
# Log:   results/benchmark/stageb/install/<env>/install_attempt<attempt>.log
# Locks: benchmark/stageb/install/<env>/conda-explicit.txt and pip-freeze.txt (written when the attempt succeeds)
set -uo pipefail
ROOT=/home/zeyufu/Desktop/labs/active/scrl2-paper
CONDA=/home/zeyufu/miniconda3/bin/conda
ENV=$1; ATT=$2
P=$ROOT/env/bench-$ENV
REC=$ROOT/benchmark/stageb/install/$ENV
OUT=$ROOT/results/benchmark/stageb/install/$ENV
LOG=$OUT/install_attempt$ATT.log
mkdir -p "$REC" "$OUT"
if [ -e "$P" ]; then echo "$P exists: a new attempt builds a new environment" >&2; exit 2; fi
PRE=()
# Fixes, each with its reason (allowed by B0_SOFTWARE.md: pins within declared ranges or to versions current at the
# tool's release; the tool's own declared requirements):
# - via, from attempt 2: s_gd2 1.8.1. pyVIA 0.2.4 imports it in utils_via.py at load but does not declare it; 1.8.1 was
#   the current release when pyVIA 0.2.4 came out (2024-09-30).
# - lineageot, from attempt 2: the requirements its README names, from the repository's pip_requirements.txt at tag
#   v0.2.0 (the PyPI package declares none).
# - statot (StationaryOT), its own environment: its package imports a CellRank 1.x wrapper (statot/cr.py), which
#   CellRank 2.4.0 in env/bench-main cannot serve. It declares no requirements, so the main packages are pinned to the
#   versions current at its release (2021-03-18); Python 3.8, the newest with wheels for POT 0.7.0.
case $ENV in
  main)      PY=3.12; PRE=(--index-url https://download.pytorch.org/whl/cpu torch)
             PKGS=(cellrank==2.4.0 palantir==1.4.6 scrl-fatedecision==2.0.0 statot==0.0.14 POT lineage-simulator==0.1.2
                   scanpy "anndata>=0.13")
             IMPORTS="cellrank palantir scRL ot scanpy torch lineagesim" ;;
  moscot)    PY=3.12; PKGS=(moscot==0.5.2 "scanpy<=1.12.6" "jax<0.9" ott-jax); IMPORTS="moscot cellrank" ;;
  cospar)    PY=3.10; PKGS=(cospar==0.6.0 "anndata<0.11")
             # attempt 2: attempt 1 installed and imported, but its run stopped in scanpy 1.11.5 (the newest scanpy
             # that CoSpar's anndata<0.11 allows): pynndescent 0.7.0 returns a csr_array, which scanpy 1.11.5 cannot
             # read (getnnz). Pins within scanpy's declared ranges (pynndescent>=0.5.13, umap-learn>=0.5.6);
             # umap-learn 0.6 requires pynndescent>=0.7.
             [ "$ATT" -ge 2 ] && PKGS+=("pynndescent<0.7" "umap-learn<0.6")
             IMPORTS="cospar" ;;
  via)       PY=3.10; PKGS=(pyVIA==0.2.4); [ "$ATT" -ge 2 ] && PKGS+=(s_gd2==1.8.1)
             # attempt 3: s_gd2 1.8.1's compiled layout module was built against NumPy 1.x and fails to import under
             # NumPy 2; pyVIA declares numpy>=1.17, so numpy<2 is a pin within the declared range.
             [ "$ATT" -ge 3 ] && PKGS+=("numpy<2")
             IMPORTS="pyVIA.core" ;;
  via_outside)
             # OUTSIDE THE STATED EFFORT (plan, section 18): VIA's third attempt ran out of attempts at the run
             # (scipy 1.15.3 rejects the zip that get_sparse_from_igraph passes to csr_matrix). This environment is
             # attempt 3's specification plus that one fix, a pin of scipy to 1.14.1, current at pyVIA 0.2.4's release
             # (2024-09-30). It is tabled apart and does not count toward the bar or the classes.
             PY=3.10; PKGS=(pyVIA==0.2.4 s_gd2==1.8.1 "numpy<2" scipy==1.14.1); IMPORTS="pyVIA.core" ;;
  lineageot) PY=3.10; PKGS=(lineageot==0.2.0)
             [ "$ATT" -ge 2 ] && PKGS+=("anndata>=0.7.4" "cvxopt>=1.2.0" "ete3>=3.1.1" "jupyter>=1.0.0" "matplotlib>=3.3.4"
                                     "networkx>=2.4" "newick>=1.3.1" "numpy>=1.19.1" "pot>=0.7.0")
             IMPORTS="lineageot" ;;
  statot)    PY=3.8; PKGS=(statot==0.0.14 cellrank==1.2.0 scvelo==0.2.3 scanpy==1.7.1 anndata==0.7.5 numpy==1.20.1
                           scipy==1.6.1 POT==0.7.0 pandas==1.2.3 scikit-learn==0.24.1 numba==0.53.0 matplotlib==3.3.4)
             # attempt 2: attempt 1 pinned the main packages only, and an unpinned dependency (Pillow) arrived at today's
             # version, which needs a newer NumPy. Every package of attempt 1's environment is now held to its newest
             # release on or before 2021-03-18 (constraints_before.py).
             [ "$ATT" -ge 2 ] && PKGS+=(-c "$REC/constraints_2021-03-18.txt")
             IMPORTS="statot" ;;
  *) echo "unknown environment $ENV" >&2; exit 2 ;;
esac
start=$(date +%s)
(
  echo "attempt $ATT | env $P | python $PY | $(date -Is)"
  echo "packages: ${PRE[*]:-} | ${PKGS[*]}"
  "$CONDA" create -y -q -p "$P" -c conda-forge --override-channels "python=$PY" pip || exit 10
  if [ ${#PRE[@]} -gt 0 ]; then "$P/bin/python" -I -m pip install "${PRE[@]}" || exit 11; fi
  "$P/bin/python" -I -m pip install "${PKGS[@]}" || exit 12
  echo "--- pip check"; "$P/bin/python" -I -m pip check
  if [ "$ENV" = moscot ]; then
    # CellRank joins moscot's environment only if installing it would change nothing already installed (B0).
    echo "--- CellRank 2.4.0 beside moscot: dry run"
    "$P/bin/python" -I -m pip install --dry-run --quiet --report "$OUT/cellrank_dry_run.json" cellrank==2.4.0
    if "$P/bin/python" -I - "$OUT/cellrank_dry_run.json" <<'EOF'
import json, sys
from importlib.metadata import distributions
have = {d.metadata['Name'].lower().replace('_', '-'): d.version for d in distributions()}
rep = json.load(open(sys.argv[1]))
chg = [(i['metadata']['name'], have[i['metadata']['name'].lower().replace('_', '-')], i['metadata']['version'])
       for i in rep['install'] if i['metadata']['name'].lower().replace('_', '-') in have]
print('would change:', chg if chg else 'nothing')
sys.exit(1 if chg else 0)
EOF
    then "$P/bin/python" -I -m pip install cellrank==2.4.0 && "$P/bin/python" -I -m pip check
    else echo "CellRank not installed here: it would change moscot's environment"; fi
  fi
  echo "--- import check"
  for m in $IMPORTS; do
    ( cd "$OUT" && "$P/bin/python" -I -W ignore -c "import $m; print('ok', '$m')" ) || { echo "FAIL import $m"; exit 13; }
  done
) > "$LOG" 2>&1
rc=$?
echo "exit $rc | $(( ($(date +%s) - start) / 60 )) min | $(date -Is)" >> "$LOG"
if [ $rc -eq 0 ]; then
  "$CONDA" list -p "$P" --explicit > "$REC/conda-explicit.txt"
  "$P/bin/python" -I -m pip freeze > "$REC/pip-freeze.txt"
fi
echo "$ENV attempt $ATT: exit $rc"
exit $rc
