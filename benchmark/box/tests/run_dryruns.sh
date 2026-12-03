#!/usr/bin/env bash
# Laptop: the dry run of every script of the kit, outputs saved in benchmark/box/dryrun/ (scratch paths shown as
# <scratch>). Touches no network and no box, rents nothing and runs no benchmark run, driver or wrapper; the scratch
# folder is $TMPDIR (set it to a scratch folder).
#   TMPDIR=<scratch> bash benchmark/box/tests/run_dryruns.sh
# The capsule is built by capsule.sh from a commit, as a rental's is. While the kit has uncommitted changes, that commit
# is made in a scratch clone of this working tree (sparse: benchmark/, notes/benchmark/, results/benchmark/box/ and
# the CellTag dry-run records, with the untracked frozen inputs and shares copied in as capsule.sh reads them), with a
# one-row test run list at results/benchmark/box/RUNLIST.tsv if the tree has none; the repository is not touched, and
# capsule.sh run here must refuse the uncommitted tree. The offer search runs through the real vastai CLI's own parser,
# offline (tests/vastai_replay.py). The one check that uses the network, the image tag (the rules' curl to Docker Hub),
# is preflight.sh without --dry-run; its saved output is dryrun/preflight.txt.
set -uo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
ROOT="$(cd "$HERE/../.." && pwd)"
D="$HERE/dryrun"; mkdir -p "$D"
export TMPDIR="${TMPDIR:-/tmp}"
scrub() { sed -e "s#$TMPDIR#<scratch>#g" -e "s#$HOME#~#g"; }
: > "$D/SUMMARY.txt"
step() {   # name, command...
  local name="$1"; shift
  ( cd "$ROOT" && "$@" ) > "$D/$name.txt.raw" 2>&1; local rc=$?
  scrub < "$D/$name.txt.raw" > "$D/$name.txt"; rm -f "$D/$name.txt.raw"
  printf '%-22s exit %s  %s\n' "$name" "$rc" "$(tail -1 "$D/$name.txt" | cut -c1-110)" | tee -a "$D/SUMMARY.txt"
}
syntax() {
  local bad=0 f P; P="$(mktemp -d)"
  for f in "$HERE"/*.sh "$HERE"/shim/systemd-run "$HERE"/shim/journalctl "$HERE"/shim/taskset "$HERE"/pins/make_pins.sh "$HERE"/tests/*.sh; do
    bash -n "$f" && echo "bash -n ok   ${f#$ROOT/}" || { echo "bash -n FAIL ${f#$ROOT/}"; bad=1; }
  done
  for f in "$HERE"/*.py "$HERE"/shim/*.py "$HERE"/tests/*.py; do
    PYTHONPYCACHEPREFIX="$P" python3 -m py_compile "$f" && echo "py_compile ok   ${f#$ROOT/}" || { echo "py_compile FAIL ${f#$ROOT/}"; bad=1; }
  done
  rm -rf "$P"; [ "$bad" = 0 ] && echo "syntax: every script passes" || { echo "syntax: FAILED"; return 1; }
}
capsule_commit() {   # the rental's capsule, from a commit; the refusal of an uncommitted tree
  local C O dirty
  O="$TMPDIR/capsule-commit"; mkdir -p "$O"
  dirty=$(git -C "$ROOT" status --porcelain --untracked-files=normal -- benchmark ':(exclude)benchmark/box/dryrun')
  if [ -n "$dirty" ]; then
    bash "$HERE/capsule.sh" --out "$TMPDIR/capsule-refused" > "$TMPDIR/refused.txt" 2>&1; local rc=$?
    head -1 "$TMPDIR/refused.txt"
    [ "$rc" = 2 ] && grep -q "uncommitted changes under benchmark/" "$TMPDIR/refused.txt" &&
      echo "capsule.sh refuses this working tree (uncommitted changes under benchmark/): ok" || { echo "capsule.sh did NOT refuse: FAIL"; return 1; }
    C="$(mktemp -d)/clone"
    git clone -q --shared --no-checkout "$ROOT" "$C" && git -C "$C" sparse-checkout set --no-cone /benchmark/ /notes/benchmark/ /results/benchmark/box/ /results/benchmark/stageb/dryrun/celltag/ &&
      git -C "$C" checkout -q HEAD || { echo "scratch clone failed"; return 1; }
    (cd "$ROOT" && git ls-files -m -o --exclude-standard -- benchmark notes/benchmark results/benchmark/box ':(exclude)benchmark/box/dryrun') |
      while read -r f; do [ -f "$ROOT/$f" ] && mkdir -p "$C/$(dirname "$f")" && cp -p "$ROOT/$f" "$C/$f"; done
    (cd "$ROOT" && git ls-files -d -- benchmark notes/benchmark) | while read -r f; do git -C "$C" rm -q --cached "$f"; rm -f "$C/$f"; done
  else
    C="$(mktemp -d)/clone"; git clone -q --shared --no-checkout "$ROOT" "$C" &&
      git -C "$C" sparse-checkout set --no-cone /benchmark/ /notes/benchmark/ /results/benchmark/box/ /results/benchmark/stageb/dryrun/celltag/ && git -C "$C" checkout -q HEAD
  fi
  if [ ! -f "$C/results/benchmark/box/RUNLIST.tsv" ]; then
    mkdir -p "$C/results/benchmark/box"
    printf '# a one-row test run list (the dry run only; the matrix run list is not built yet)\nrun_id\tdataset\ttool\theavy\talone\tneeds\tlock\trecord\tcommand\nt1\tcelltag\tcellrank\t0\t0\t-\t-\tresults/benchmark/stageb/dryrun/celltag/cellrank/run_status.json\tbash benchmark/stageb/dryrun.sh celltag cellrank\n' \
      > "$C/results/benchmark/box/RUNLIST.tsv"
  fi
  mkdir -p "$C/results/benchmark/gate1b/inputs"; cp -rp "$ROOT/results/benchmark/gate1b/inputs/celltag" "$C/results/benchmark/gate1b/inputs/"
  (cd "$ROOT" && ls results/benchmark/stageb/dryrun/celltag/*/shares.* 2>/dev/null) | while read -r f; do cp -p "$ROOT/$f" "$C/$f"; done
  git -C "$C" add -A benchmark notes/benchmark results/benchmark/box && \
    git -C "$C" -c user.name=box-dryrun -c user.email=dryrun@example.invalid commit -q -m "scratch commit of the working tree for the dry run" ||
    echo "nothing to commit: the working tree is committed"
  echo "scratch commit $(git -C "$C" rev-parse --short=12 HEAD) on top of $(git -C "$ROOT" rev-parse --short=12 HEAD) (the repository untouched)"
  bash "$C/benchmark/box/capsule.sh" --commit HEAD --out "$O"
}
query() {   # the kit's offer search through the real vastai CLI's parser, offline: the request body it would send
  local R; R="$(mktemp -d)"; echo '{"id": 1}' > "$R/record.json"
  local qr; qr=$(VASTAI_BIN="$HERE/tests/vastai_replay.py" bash "$HERE/create.sh" print-query --record "$R" --dry-run --rehearsal)
  echo "the rehearsal's query: $qr (--storage 40): offers $(VASTAI_BIN="$HERE/tests/vastai_replay.py" REPLAY_DIR="$R" python3 -I "$HERE/vast_api.py" offers "$qr" 40 | python3 -c "import json,sys; print([o['id'] for o in json.load(sys.stdin)])")"
  local q; q=$(VASTAI_BIN="$HERE/tests/vastai_replay.py" bash "$HERE/create.sh" print-query --record "$R" --dry-run)
  echo "query: $q (--storage 150)"
  echo "offers found among the synthetic ones: $(VASTAI_BIN="$HERE/tests/vastai_replay.py" REPLAY_DIR="$R" python3 -I "$HERE/vast_api.py" offers "$q" 150 | python3 -c "import json,sys; print([o['id'] for o in json.load(sys.stdin)])")"
  python3 - "$R/offers-query.json" <<'PY'
import json, sys
b = json.load(open(sys.argv[1]))
print('the real CLI 1.11.0 parser sends:', json.dumps({k: b[k] for k in ('cpu_ram', 'gpu_ram', 'cpu_arch', 'cpu_cores_effective', 'disk_space', 'datacenter', 'verified', 'reliability', 'allocated_storage', 'type', 'order')}))
ok = b['cpu_ram'] == {'gte': 240000.0} and b['gpu_ram'] == {'gte': 16000.0} and b['cpu_arch'] == {'eq': 'amd64'} and b['allocated_storage'] == 150.0
print('units: cpu_ram 240 GB -> 240,000 MB, gpu_ram 16 GB -> 16,000 MB, amd64, 150 GB priced:', 'ok' if ok else 'FAIL')
sys.exit(0 if ok else 1)
PY
}
shim() {   # the box's systemd stand-in on tiny commands (forced on: this laptop has a real user systemd)
  export BOX_FORCE_SHIM=1 BOX_JOURNAL_DIR="$(mktemp -d)"; local S="$HERE/shim" rc
  "$S/systemd-run" --user --scope --unit=t-ok -q -p MemoryMax=200M -p MemorySwapMax=0 python3 -c "print('hi')"; echo "small run: exit $?"
  "$S/journalctl" --user -u t-ok.scope --since now --no-pager -o cat
  "$S/systemd-run" --user --scope --unit=t-big -q -p MemoryMax=100M -p MemorySwapMax=0 python3 -c "
b = bytearray(400 * 1024 * 1024)
for i in range(0, len(b), 4096): b[i] = 1
print('survived')"; rc=$?; echo "400 MB under a 100M cap: exit $rc"
  "$S/journalctl" -u t-big.scope -o cat | tail -3
  BOX_CPUS=0-1 "$S/taskset" -c 5-9 bash -c 'taskset -pc $$' | grep -q "list: 0,1" && echo "taskset stand-in: the wrapper's cores replaced by BOX_CPUS (0-1)"
  "$S/systemd-run" --user --scope --unit=t-orphan -q -p MemoryMax=100M bash -c "sleep 33.3 & echo \$! > $BOX_JOURNAL_DIR/o.pid"
  sleep 0.3; kill -0 "$(cat "$BOX_JOURNAL_DIR/o.pid")" 2>/dev/null && { echo "orphan left running: FAIL"; return 1; } || echo "orphan stopped with its run"
  [ "$rc" = 137 ] && "$S/journalctl" -u t-big.scope -o cat | grep -q "OOM killer" && echo "shim: as the wrapper expects" || { echo "shim: FAILED"; return 1; }
}
compare_self() {   # crosscheck_compare.py on the laptop's own references: every tool must be PASS-EXACT
  local V; V="$(mktemp -d)"
  tar -xzf "$CAPSULE" -C "$V" ./box_ref
  "$ROOT/env/matrix/bin/python" -I -B "$HERE/crosscheck_compare.py" compare --ref "$V/box_ref/celltag" \
    --box "$ROOT/results/benchmark/stageb/dryrun/celltag" --out "$V/xcheck.json"
  rm -rf "$V"
}
step syntax syntax
step make_pins bash "$HERE/pins/make_pins.sh" --dry-run
step setup_box bash "$HERE/setup_box.sh" --dry-run
step setup_rehearsal bash "$HERE/setup_box.sh" --dry-run --rehearsal
step fetch_data bash "$HERE/fetch_data.sh" --dry-run
step fetch_rehearsal bash "$HERE/fetch_data.sh" --dry-run --rehearsal
step capsule capsule_commit
export CAPSULE; CAPSULE="$(ls "$TMPDIR"/capsule-commit/capsule-*.tar.gz 2>/dev/null | grep -v worktree | head -1)"
step crosscheck bash "$HERE/crosscheck.sh" --dry-run
step xcheck_rehearsal bash "$HERE/crosscheck.sh" --dry-run --tools fatecompass
step crosscheck_compare compare_self
step calibration "$ROOT/env/matrix/bin/python" -I -B "$HERE/crosscheck_compare.py" calibrate
step tier2 "$ROOT/env/matrix/bin/python" -I -B "$HERE/build_tier2.py" --dry-run
step query query
step survive bash "$HERE/tests/test_survive.sh"
step shim shim
step job bash "$HERE/tests/test_job.sh"
step guard bash "$HERE/guard.sh" --dry-run
step laptop bash "$HERE/tests/test_laptop.sh"
step preflight_dryrun bash "$HERE/preflight.sh" --dry-run --capsule "$CAPSULE" --out "$TMPDIR/preflight-dry.json"
echo "saved in benchmark/box/dryrun/ ($(date -u +%FT%TZ))" | tee -a "$D/SUMMARY.txt"
