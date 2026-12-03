#!/usr/bin/env bash
# Box: rebuilds every environment the matrix needs from benchmark/box/pins/, into the box's own paths, checks each one,
# and writes box_env.sh. Run as root on a fresh ubuntu:noble-20261024.1 box, from the unpacked capsule; guard.sh's
# pipeline calls it (or by hand, inside tmux):
#   bash benchmark/box/setup_box.sh [--box /root/bench] [--jobs 4] [--slots N] [--prescient-on-box 1|0] [--native-isa]
#        [--rehearsal]      (the rehearsal: env/matrix and FateCompass's environment only, its source only, no R and no
#                            PRESCIENT; a reserve of 4 GiB for a small host)
#   bash benchmark/box/setup_box.sh --dry-run      (laptop: prints every step and checks the pins; no network, no box)
# Layout on the box: the capsule at $BOX/capsule (the benchmark's ROOT, also reachable at the laptop path
# /home/zeyufu/Desktop/labs/active/scrl2-paper, which the R runners hard-code); environments in $BOX/capsule/env/ at the
# laptop's relative paths (the drivers call env/bench-*/bin/python); data under $BOX/data, linked at the laptop paths;
# tools (miniforge, uv, caches) in $BOX/tools.
# Per environment: conda from the explicit file (exact conda-forge URLs, MD5-checked), the pip layer with uv from the
# frozen versions (--no-deps), the repository's patch where one applies, then `pip check`, the pip freeze compared with
# the laptop's lock, and an import of its tools. env/matrix is a uv venv (uv's generic x86-64 build of CPython 3.13.7,
# requested by its full name) from its pin alone, checked as the others and, since it has no stored lock, with every
# pinned package imported by name (import_names.py). R: conda-forge R and
# compilers from the explicit file, then the library at the locked versions from source (pins/install_r_locked.R).
# An environment that fails to build is recorded as a fault of the machine (out/setup/<env>.failed), never as a verdict
# on a tool; the job then does not start that environment's tools and says why. PRESCIENT's CUDA environment is built
# when PRESCIENT_ON_BOX=1 (the default) and must see the box's GPU. The instance's own key is checked against the real
# API, for reading (the API returns this instance, with the label create.sh gave it) and for writing (a harmless write:
# the instance's label set to its own value, answered success: true and read back unchanged), since the box guard needs
# it to stop the box: absent, refused or read-only, the job does not start and the box is stopped and reported.
# box_env.sh carries the slots (8 cores each), the memory and the reserve of job.py's budget, PRESCIENT_ON_BOX, and
# unsets every key: no job, driver or run sees one.
# Logs: out/setup.log (a line per step), out/setup/<env>.log, out/setup/status.json, out/machine.txt, out/lscpu.txt,
# out/setup/<env>.pip-freeze.txt. The wrapper's own test (benchmark/tests/test_run_capped.sh) runs at the end against
# the box's systemd stand-in (benchmark/box/shim/).
set -uo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
CAP="$(cd "$HERE/../.." && pwd)"
BOX=/root/bench; JOBS=4; DRY=0; PRESCIENT="${PRESCIENT_ON_BOX:-1}"; NATIVE_ISA=0; SLOTS=""; RESERVE_GIB=40; REH=0
while [ $# -gt 0 ]; do
  case "$1" in
    --box) BOX="$2"; shift 2 ;; --jobs) JOBS="$2"; shift 2 ;; --slots) SLOTS="$2"; shift 2 ;;
    --dry-run) DRY=1; shift ;; --prescient-on-box) PRESCIENT="$2"; shift 2 ;; --native-isa) NATIVE_ISA=1; shift ;;
    --rehearsal) REH=1; shift ;;
    *) echo "unknown option $1" >&2; exit 2 ;;
  esac
done
# refuse to act on a machine that is not a box (the laptop): root, and the marker up.sh writes after the capsule check
require_box() { if [ "$(id -u)" != 0 ] || [ ! -f "$BOX/out/.box" ]; then
  echo "refused: not a box (needs root and $BOX/out/.box, which up.sh writes); use --dry-run here" >&2; exit 2; fi; }
[ "$DRY" = 1 ] || require_box
PINS="$HERE/pins"
MINIFORGE_VER=26.1.1-3
UV_VER=0.11.3
LAPTOP_ROOT=/home/zeyufu/Desktop/labs/active/scrl2-paper
LAPTOP_DATA=/home/zeyufu/Desktop/data/datasets
CONDA_ENVS="main pba fatecompass statot moscot wot lineageot"; R_ENVS="r-include r-stemnet"; SOURCES="pba fatecompass stemnet"
[ "$PRESCIENT" = 1 ] && CONDA_ENVS="$CONDA_ENVS prescient"
if [ "$REH" = 1 ]; then CONDA_ENVS="fatecompass"; R_ENVS=""; SOURCES="fatecompass"; RESERVE_GIB=4; PRESCIENT=0; fi
if [ "$DRY" = 1 ]; then OUT="$(mktemp -d)/out"; else OUT="$BOX/out"; fi
TOOLS="$BOX/tools"; S="$OUT/setup"; mkdir -p "$S"
log() { echo "[setup $(date -u +%FT%TZ)] $*" | tee -a "$OUT/setup.log"; }
run() { if [ "$DRY" = 1 ]; then echo "    would run: $*"; else "$@"; fi; }
kv() { grep "^$2=" "$PINS/$1/ENV.txt" | cut -d= -f2-; }

if [ "$DRY" = 1 ]; then
  log "DRY RUN on $(hostname): no network, nothing installed; plan for BOX=$BOX, capsule $CAP$([ "$REH" = 1 ] && echo '; the REHEARSAL: env/matrix and fatecompass only, reserve 4 GiB')"
  for e in $CONDA_ENVS matrix $R_ENVS; do
    [ -f "$PINS/$e/ENV.txt" ] || { log "pins/$e/ENV.txt missing"; exit 1; }
    case "$e" in
      matrix) log "env matrix: uv venv, CPython $(kv matrix python), $(grep -vc '^#' "$PINS/matrix/requirements.txt") pinned packages; imports: $(kv matrix imports)" ;;
      r-*) log "env $e: R $(kv "$e" r), $(kv "$e" conda_packages) conda packages, $(kv "$e" r_packages) R packages into $(kv "$e" library); loads: $(kv "$e" library_check)"
           Rscript --vanilla "$PINS/install_r_locked.R" --dry-run "$PINS/$e/r-lock.tsv" 2>/dev/null | sed 's/^/    /' ||
             echo "    (Rscript not on the laptop PATH: plan printed without the R side)" ;;
      *) log "env $e: python $(kv "$e" python), $(kv "$e" conda_packages) conda + $(kv "$e" pip_packages) pip packages; patch: $(kv "$e" patch); imports: $(kv "$e" imports)" ;;
    esac
    grep -q '^@EXPLICIT' "$PINS/$e/conda-explicit.txt" 2>/dev/null || [ "$e" = matrix ] || { log "pins/$e: no @EXPLICIT"; exit 1; }
    if [ "$e" != matrix ] && grep '^http' "$PINS/$e/conda-explicit.txt" | grep -vq '#[0-9a-f]\{32\}$'; then log "pins/$e: a URL without MD5"; exit 1; fi
  done
  tail -n +2 "$PINS/src/sources.tsv" | while IFS=$'\t' read -r n url c dest fetch patch; do
    [[ " $SOURCES " == *" $n "* ]] || continue
    log "source $n: $fetch at $c -> $dest ${patch:+(then $patch)}; $(wc -l < "$PINS/src/$n.sha256") files checked"
  done
fi

# ---------------------------------------------------------------------------------------------------------------------
log "1. machine record"
if [ "$DRY" = 0 ]; then
  lscpu > "$OUT/lscpu.txt" 2>&1
  quota=$( { read -r q p < /sys/fs/cgroup/cpu.max && [ "$q" != max ] && echo "$((q / p))"; } 2>/dev/null ||
           { q=$(cat /sys/fs/cgroup/cpu/cpu.cfs_quota_us 2>/dev/null) && p=$(cat /sys/fs/cgroup/cpu/cpu.cfs_period_us) &&
             [ "$q" -gt 0 ] 2>/dev/null && echo "$((q / p))"; } || echo none)
  onln=$(getconf _NPROCESSORS_ONLN); allowed=$(awk '/Cpus_allowed_list/ {print $2}' /proc/self/status)
  memkb=$(awk '/MemTotal/ {print $2}' /proc/meminfo)
  cgmem=$(cat /sys/fs/cgroup/memory.max 2>/dev/null || cat /sys/fs/cgroup/memory/memory.limit_in_bytes 2>/dev/null || echo none)
  tpc=$(lscpu | awk -F: '/Thread\(s\) per core/ {gsub(/ /, "", $2); print $2}')
  g0=$(awk -F: '$4 == 0 && $1 != "root" {print $1}' /etc/passwd | tr '\n' ' '); g0m=$(getent group 0 | cut -d: -f4)
  {
    echo "date_utc: $(date -u +%FT%TZ)"; uname -a; grep PRETTY_NAME /etc/os-release
    echo "cpu: $(lscpu | awk -F: '/Model name/ {gsub(/^ +/, "", $2); print $2; exit}')"
    echo "online_cpus: $onln; allowed: $allowed; threads_per_core: $tpc; cgroup_cpu_quota_cpus: $quota"
    echo "avx512f: $(grep -q avx512f /proc/cpuinfo && echo yes || echo no) (the laptop has none)"
    echo "mem_total_gib: $((memkb / 1048576)); cgroup_memory_max: $cgmem"; df -h "$BOX" | tail -1
    echo "users with primary group 0 other than root: ${g0:-none}; members of group 0: ${g0m:-none}"
    echo "instance self-stop available: CONTAINER_ID $([ -n "${CONTAINER_ID:-}" ] || grep -qa '^CONTAINER_ID=' /proc/1/environ 2>/dev/null && echo set || echo absent), CONTAINER_API_KEY $([ -n "${CONTAINER_API_KEY:-}" ] || grep -qa 'CONTAINER_API_KEY=' /proc/1/environ 2>/dev/null && echo set || echo absent) (values never printed)"
  } > "$OUT/machine.txt" 2>&1
  # Slots (job.py; plan, section 23): slot k is cores 8k to 8k+7, 8 threads; as many as the cores the box grants (its
  # CPU quota, else the allowed CPUs) hold, counted in physical cores; --slots caps it. Memory is job.py's budget:
  # BOX_RAM_GIB (MemTotal, or the cgroup limit if lower) less the reserve, with every running run at its cap.
  # BENCH_SLOTS = ONLN / 8 only sizes the wrapper's own record of its cores (a slot of 8): each slot has a lock folder
  # of its own, and the taskset stand-in pins the run to the slot's cores.
  bench_slots=$((onln / 8)); [ "$bench_slots" -ge 1 ] || bench_slots=1
  ram_gib=$(python3 -c "
m = int(open('/proc/meminfo').read().split('MemTotal:')[1].split()[0]) / 2 ** 20
try:
    v = open('/sys/fs/cgroup/memory.max').read().strip()
    m = min(m, int(v) / 2 ** 30) if v != 'max' else m
except (OSError, ValueError):
    pass
print(int(m))" 2>/dev/null || echo $((memkb / 1048576)))
  phys=$(lscpu -p=CORE 2>/dev/null | grep -v '^#' | sort -u | wc -l)
  usable=${quota/none/$onln}; [ "$phys" -gt 0 ] && [ "$phys" -lt "$usable" ] && usable=$phys
  n=$((usable / 8)); [ -n "$SLOTS" ] && [ "$SLOTS" -lt "$n" ] && n=$SLOTS
  ok_cpus=1
  for i in $(seq 0 $((n - 1))); do
    for c in $(seq $((8 * i)) $((8 * i + 7))); do
      taskset -c "$c" true 2>/dev/null || ok_cpus=0
    done
  done
  sib=$(for c in $(seq 0 $((8 * n - 1))); do cat /sys/devices/system/cpu/cpu$c/topology/core_id 2>/dev/null | sed "s/^/$(cat /sys/devices/system/cpu/cpu$c/topology/physical_package_id 2>/dev/null)-/"; done | sort -u | wc -l)
  heavy_max=$(( (ram_gib - RESERVE_GIB) / 32 )); [ "$heavy_max" -gt "$n" ] && heavy_max=$n
  echo "slots: $n of 8 cores (CPU quota $quota, physical cores $phys${SLOTS:+, asked $SLOTS}); slot cores usable: $ok_cpus; distinct physical cores under the slots: $sib of $((8 * n)); memory $ram_gib GiB, reserve $RESERVE_GIB GiB: at most $heavy_max heavy runs (32 GiB) at once, $(( (ram_gib - RESERVE_GIB) / 7 < n ? (ram_gib - RESERVE_GIB) / 7 : n )) light (7 GiB)" >> "$OUT/machine.txt"
  cat "$OUT/machine.txt" | tee -a "$OUT/setup.log"
  if [ "$ok_cpus" != 1 ] || [ "$n" -lt 1 ]; then
    log "MACHINE FAULT: slot cores 0..$((8 * n - 1)) are not all usable here (allowed: $allowed)"
    echo '{"ok": false, "reason": "slot cores not usable"}' > "$S/status.json"; exit 2
  fi
  [ "$sib" -lt "$((8 * n))" ] && log "WARNING: the slots' $((8 * n)) CPUs share physical cores ($sib distinct): runs will be slower"
  sib=8
fi

log "2. system packages"
export DEBIAN_FRONTEND=noninteractive
if [ "$DRY" = 0 ]; then
  # apt waits up to 10 min for its lock: the onstart's self-stop installs curl if the guard never started
  apt-get -o DPkg::Lock::Timeout=600 update -y > "$S/apt.log" 2>&1 &&
    apt-get -o DPkg::Lock::Timeout=600 install -y --no-install-recommends ca-certificates curl git rsync tmux \
    procps util-linux coreutils time build-essential locales tzdata bzip2 xz-utils zstd unzip patch file python3 \
    >> "$S/apt.log" 2>&1 || { log "apt-get failed (out/setup/apt.log)"; echo '{"ok": false, "reason": "apt"}' > "$S/status.json"; exit 2; }
  sed -i 's/^# *en_US.UTF-8/en_US.UTF-8/' /etc/locale.gen && locale-gen > /dev/null 2>&1
else
  run apt-get install -y ca-certificates curl git rsync tmux procps util-linux coreutils time build-essential locales \
    tzdata bzip2 xz-utils zstd unzip patch file python3
fi

log "2b. the instance's own key against the real API, read and write (the box guard stops the box with it; it never enters a job)"
key_ok=null
api_get() {   # the instance record reduced in memory to id, label, status; the key on stdin, never on a command line
  printf 'Authorization: Bearer %s\n' "$ikey" | curl -s --max-time 60 -H @- "https://console.vast.ai/api/v0/instances/$iid/?owner=me" |
    python3 -c "
import json, sys
try:
    d = json.load(sys.stdin).get('instances') or {}
    print(json.dumps(dict(container_id=str(d.get('id')), label=d.get('label'), actual_status=d.get('actual_status'))))
except Exception:
    print('')"
}
if [ "$DRY" = 0 ]; then
  iid="${CONTAINER_ID:-$(tr '\0' '\n' < /proc/1/environ 2>/dev/null | sed -n 's/^CONTAINER_ID=//p')}"
  ikey="${CONTAINER_API_KEY:-$(tr '\0' '\n' < /proc/1/environ 2>/dev/null | sed -n 's/^CONTAINER_API_KEY=//p')}"
  if [ -z "$iid" ] || [ -z "$ikey" ]; then
    key_ok=false; log "the instance's id or key is absent: the box cannot stop itself; the job will not start"
  else
    ident=$(api_get)
    want_label=$(sed -n 's/^label=//p' "$OUT/guard/guard.conf" 2>/dev/null)
    got_id=$(echo "$ident" | python3 -c "import json,sys; print(json.load(sys.stdin)['container_id'])" 2>/dev/null)
    got_label=$(echo "$ident" | python3 -c "import json,sys; print(json.load(sys.stdin)['label'] or '')" 2>/dev/null)
    if [ -z "$ident" ] || [ "$got_id" != "$iid" ]; then
      key_ok=false; why="the instance key was refused for reading, or the API returned another instance"
    elif [ -n "$want_label" ] && [ "$got_label" != "$want_label" ]; then
      key_ok=false; why="the API gives this box the label '$got_label', not the label create.sh gave it ('$want_label')"
    else
      # the harmless write: the label set to its own value; success: true required (HTTP 200 alone is not enough)
      body=$(python3 -c "import json,sys; print(json.dumps({'label': sys.argv[1]}))" "${got_label:-$want_label}")
      wr=$(printf 'Authorization: Bearer %s\n' "$ikey" | curl -s --max-time 60 -X PUT -H @- -H 'Content-Type: application/json' \
           --data "$body" "https://console.vast.ai/api/v0/instances/$iid/" |
           python3 -c "import json,sys
try: d = json.load(sys.stdin); print('ok' if isinstance(d, dict) and d.get('success') is True else 'refused: ' + str(d.get('msg') or d.get('error') or d)[:120])
except Exception: print('refused: unparsable answer')" 2>/dev/null)
      again=$(api_get | python3 -c "import json,sys; print(json.load(sys.stdin)['label'] or '')" 2>/dev/null)
      if [ "$wr" = ok ] && [ "$again" = "${got_label:-$want_label}" ]; then
        key_ok=true; echo "$ident" | python3 -c "
import json, sys, time
d = json.load(sys.stdin); d['checked_utc'] = time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()); d['write_test'] = 'label set to its own value: success'
json.dump(d, open(sys.argv[1], 'w'), indent=1)" "$OUT/instance-identity.json"
        log "the instance key reads and writes (the API returned this instance and accepted its label: $(tr -d '\n ' < "$OUT/instance-identity.json"))"
      else
        key_ok=false; why="the instance key cannot write (the label write: ${wr:-no answer}; read back: '$again')"
      fi
    fi
    unset ikey
    [ "$key_ok" = false ] && log "$why: the box cannot stop itself; the job will not start"
  fi
  if [ "$key_ok" = false ]; then
    mkdir -p "$OUT/guard"
    echo "the instance's own key is absent, refused or cannot write (${why:-absent}): the box cannot stop itself, so the job does not start; the laptop watchdog stops the box" > "$OUT/guard/STOP-REQUEST"
  fi
else
  run curl -H @- "https://console.vast.ai/api/v0/instances/\$CONTAINER_ID/?owner=me" "(key on stdin; the record reduced to id, label, status; the label must be guard.conf's)"
  run curl -X PUT -H @- --data '{"label": "<its own label>"}' "https://console.vast.ai/api/v0/instances/\$CONTAINER_ID/" "(the write test: success: true, and the label read back unchanged)"
fi

log "3. the laptop paths the code hard-codes"
run mkdir -p "$(dirname "$LAPTOP_ROOT")" "$LAPTOP_DATA" "$BOX/data/LineageTraced" "$BOX/data/DevelopmentDatasets"
[ "$CAP" = "$LAPTOP_ROOT" ] || run ln -sfn "$CAP" "$LAPTOP_ROOT"
run ln -sfn "$BOX/data/LineageTraced" "$LAPTOP_DATA/LineageTraced"
run ln -sfn "$BOX/data/DevelopmentDatasets" "$LAPTOP_DATA/DevelopmentDatasets"

log "4. miniforge $MINIFORGE_VER and uv $UV_VER (release files, sha256-checked)"
MF="Miniforge3-$MINIFORGE_VER-Linux-x86_64.sh"; MFU="https://github.com/conda-forge/miniforge/releases/download/$MINIFORGE_VER/$MF"
UVT="uv-x86_64-unknown-linux-gnu.tar.gz"; UVU="https://github.com/astral-sh/uv/releases/download/$UV_VER/$UVT"
run mkdir -p "$TOOLS"
if [ "$DRY" = 0 ]; then
  ( cd "$TOOLS" && curl -fsSL --retry 5 -o "$MF" "$MFU" && curl -fsSL --retry 5 -o "$MF.sha256" "$MFU.sha256" &&
    echo "$(cut -d' ' -f1 "$MF.sha256")  $MF" | sha256sum -c - && bash "$MF" -b -p "$TOOLS/miniforge" > "$S/miniforge.log" 2>&1 &&
    curl -fsSL --retry 5 -o "$UVT" "$UVU" && curl -fsSL --retry 5 -o "$UVT.sha256" "$UVU.sha256" &&
    echo "$(cut -d' ' -f1 "$UVT.sha256")  $UVT" | sha256sum -c - && mkdir -p uv && tar -xzf "$UVT" -C uv --strip-components=1 ) \
    >> "$OUT/setup.log" 2>&1 || { log "miniforge or uv failed"; echo '{"ok": false, "reason": "tools"}' > "$S/status.json"; exit 2; }
else
  run curl -fsSL -o "$TOOLS/$MF" "$MFU" "(+ .sha256, checked)"; run bash "$TOOLS/$MF" -b -p "$TOOLS/miniforge"
  run curl -fsSL -o "$TOOLS/$UVT" "$UVU" "(+ .sha256, checked)"
fi
CONDA="$TOOLS/miniforge/bin/conda"; UV="$TOOLS/uv/uv"
export CONDA_PKGS_DIRS="$TOOLS/conda-pkgs" UV_CACHE_DIR="$TOOLS/uv-cache" UV_PYTHON_INSTALL_DIR="$TOOLS/uv-python"
export CONDA_NUMBER_CHANNEL_NOTICES=0 PIP_DISABLE_PIP_VERSION_CHECK=1

log "5. code at fixed commits (env/bench-src), every file checked against the laptop's"
fetch_src() {   # name url commit dest fetch patch
  local n="$1" c="$3" dest="$CAP/$4" fetch="$5" patch="$6"
  [ -f "$S/src-$n.ok" ] && return 0
  if [ "$DRY" = 1 ]; then echo "    would fetch $fetch@$c into $dest${patch:+, apply $patch}, check pins/src/$n.sha256"; return 0; fi
  rm -rf "$dest"; mkdir -p "$dest"
  case "$fetch" in
    github:*) curl -fsSL --retry 5 "https://codeload.github.com/${fetch#github:}/tar.gz/$c" | tar -xz -C "$dest" --strip-components=1 ;;
    git:*) git clone -q "${fetch#git:}" "$dest" && git -C "$dest" checkout -q --detach "$c" &&
           [ "$(git -C "$dest" rev-parse HEAD)" = "$c" ] ;;
  esac || { echo "fetch failed" > "$S/src-$n.failed"; return 1; }
  if [ -n "$patch" ]; then (cd "$dest" && patch -p1 -s < "$CAP/$patch") || { echo "patch failed" > "$S/src-$n.failed"; return 1; }; fi
  (cd "$dest" && sha256sum --quiet -c "$PINS/src/$n.sha256") > "$S/src-$n.check" 2>&1 ||
    { echo "files differ from the laptop's commit" > "$S/src-$n.failed"; return 1; }
  touch "$S/src-$n.ok"
}
tail -n +2 "$PINS/src/sources.tsv" | while IFS=$'\t' read -r n url c dest fetch patch; do
  [[ " $SOURCES " == *" $n "* ]] || continue
  fetch_src "$n" "$url" "$c" "$dest" "$fetch" "$patch" && log "source $n at ${c:0:7}: $([ "$DRY" = 1 ] && echo planned || echo ok)" || log "source $n: FAILED ($(cat "$S/src-$n.failed" 2>/dev/null))"
done

# ---------------------------------------------------------------------------------------------------------------------
norm_freeze() { sed -E 's/ @ file:\/\/\/home\/conda\/feedstock_root.*/ @ conda/' | grep -v '^#' | grep -v '^$' | sort; }
conda_env() {   # one conda + pip environment, logged to out/setup/<name>.log; writes <name>.ok or <name>.failed
  local name="$1" P="$CAP/$(kv "$1" prefix)" L="$S/$1.log" t0 patch; t0=$(date +%s); patch="$(kv "$1" patch)"
  [ -f "$S/$name.ok" ] && { log "env $name: already built"; return 0; }
  fail() { echo "$*" > "$S/$name.failed"; log "env $name: FAILED: $* ($(( ($(date +%s) - t0) / 60 )) min; out/setup/$name.log)"; return 1; }
  if [ "$DRY" = 1 ]; then
    echo "    would run: conda create -p $P --file pins/$name/conda-explicit.txt; uv pip install --python $P/bin/python --no-deps -r pins/$name/pip.txt$([ -f "$PINS/$name/pip-torch-cpu.txt" ] && echo " (+ torch from https://download.pytorch.org/whl/cpu)")${patch:+; patch}; pip check; freeze == lock; import $(kv "$name" imports)"
    return 0
  fi
  rm -rf "$P"
  (
    echo "== $name -> $P | $(date -u +%FT%TZ)"
    export CONDA_PKGS_DIRS="$TOOLS/conda-pkgs-$name"          # one cache per environment: parallel creates never race
    "$CONDA" create -y -q -p "$P" --file "$PINS/$name/conda-explicit.txt" || exit 10
    if grep -vq '^#' "$PINS/$name/pip.txt"; then
      "$UV" pip install --python "$P/bin/python" --no-deps -r "$PINS/$name/pip.txt" || exit 11
    fi
    if [ -f "$PINS/$name/pip-torch-cpu.txt" ]; then
      "$UV" pip install --python "$P/bin/python" --no-deps --index-url https://download.pytorch.org/whl/cpu \
        -r "$PINS/$name/pip-torch-cpu.txt" || exit 12
    fi
    if [ -n "$patch" ]; then
      sp=$(ls -d "$P"/lib/python3*/site-packages | head -1)
      patch -p1 -d "$sp" < "$CAP/$patch" || exit 13
    fi
    echo "--- pip check"; "$P/bin/python" -I -m pip check || exit 14
  ) > "$L" 2>&1 || { fail "build step exit $?"; return 1; }
  "$P/bin/python" -I -m pip freeze > "$S/$name.pip-freeze.txt" 2>> "$L"
  "$CONDA" list -p "$P" --explicit --md5 > "$S/$name.conda-explicit.txt" 2>> "$L"
  diff <(norm_freeze < "$S/$name.pip-freeze.txt") <(norm_freeze < "$CAP/$(kv "$name" pip_lock)") >> "$L" 2>&1 ||
    { fail "pip freeze differs from $(kv "$name" pip_lock)"; return 1; }
  diff <(grep '^http' "$S/$name.conda-explicit.txt" | sort) <(grep '^http' "$PINS/$name/conda-explicit.txt" | sort) >> "$L" 2>&1 ||
    { fail "conda packages differ from pins/$name/conda-explicit.txt"; return 1; }
  local m pre=""
  [ "$name" = fatecompass ] && pre="import sys; sys.path.insert(0, '$CAP/env/bench-src/fatecompass'); import fatecompass; "
  for m in $(kv "$name" imports); do
    (cd "$S" && "$P/bin/python" -I -W ignore -c "${pre}import $m; print('import ok', '$m')") >> "$L" 2>&1 ||
      { fail "import $m"; return 1; }
  done
  [ "$name" = pba ] && { "$P/bin/python" -I -m py_compile "$CAP"/env/bench-src/pba/compute_*.py >> "$L" 2>&1 || { fail "PBA scripts do not compile"; return 1; }; }
  if [ "$name" = prescient ]; then           # its CUDA build needs a GPU and a driver that serves it
    nvidia-smi > "$OUT/nvidia-smi.txt" 2>&1 || { fail "no nvidia-smi: no GPU for PRESCIENT here"; return 1; }
    "$P/bin/python" -I -c "import torch; assert torch.cuda.is_available(), 'CUDA not available'; print('GPU', torch.cuda.get_device_name(0), torch.version.cuda)" >> "$L" 2>&1 ||
      { fail "torch $(grep -m1 '^torch==' "$PINS/prescient/pip.txt") sees no usable GPU (driver or CUDA)"; return 1; }
  fi
  echo "ok $(date -u +%FT%TZ) $(( ($(date +%s) - t0) / 60 )) min" > "$S/$name.ok"
  log "env $name: ok ($(( ($(date +%s) - t0) / 60 )) min; pip check passed; freeze equals the laptop's lock; imports $(kv "$name" imports))"
}

r_env() {   # name, then the git source folder for a git package (STEMNET)
  local name="$1" P="$CAP/$(kv "$1" prefix)" LIB="$CAP/$(kv "$1" library)" L="$S/$1.log" t0; t0=$(date +%s)
  [ -f "$S/$name.ok" ] && { log "env $name: already built"; return 0; }
  if [ "$DRY" = 1 ]; then
    echo "    would run: conda create -p $P --file pins/$name/conda-explicit.txt; PATH=$P/bin:/usr/bin:/bin Rscript pins/install_r_locked.R pins/$name/r-lock.tsv $LIB${2:+ $2}; library($(kv "$name" library_check))"
    return 0
  fi
  rm -rf "$P" "$LIB"
  (
    export CONDA_PKGS_DIRS="$TOOLS/conda-pkgs-$name"
    "$CONDA" create -y -q -p "$P" --file "$PINS/$name/conda-explicit.txt" || exit 10
    # the laptop's build environment: only the environment's bin and the system's (B0_SOFTWARE.md, r_include attempt 2)
    PATH="$P/bin:/usr/bin:/bin" PKG_CONFIG_PATH="$P/lib/pkgconfig" R_NCPUS=8 \
      "$P/bin/Rscript" --vanilla "$PINS/install_r_locked.R" "$PINS/$name/r-lock.tsv" "$LIB" "$TOOLS/rpkgs-$name" ${2:+"$2"} || exit 11
    for p in $(kv "$name" library_check); do
      PATH="$P/bin:/usr/bin:/bin" "$P/bin/Rscript" --vanilla -e \
        "suppressPackageStartupMessages(library($p, lib.loc = c('$LIB', .Library))); cat('library ok', '$p', as.character(packageVersion('$p', lib.loc = '$LIB')), '\n')" || exit 12
    done
  ) > "$L" 2>&1 || { echo "build step exit $?" > "$S/$name.failed"; log "env $name: FAILED (out/setup/$name.log)"; return 1; }
  "$CONDA" list -p "$P" --explicit --md5 > "$S/$name.conda-explicit.txt" 2>> "$L"
  echo "ok $(date -u +%FT%TZ)" > "$S/$name.ok"
  log "env $name: ok ($(( ($(date +%s) - t0) / 60 )) min; every R package at its locked version; loads $(kv "$name" library_check))"
}

matrix_env() {
  # the generic x86-64 build of python-build-standalone's CPython, named in full: uv $UV_VER picks it by default, and the
  # name keeps it whatever a CPU's microarchitecture level (no _v2/_v3/_v4 build)
  local P="$CAP/env/matrix" L="$S/matrix.log" t0 PYB; t0=$(date +%s); PYB="cpython-$(kv matrix python)-linux-x86_64-gnu"
  [ -f "$S/matrix.ok" ] && { log "env matrix: already built"; return 0; }
  if [ "$DRY" = 1 ]; then
    echo "    would run: uv python install $PYB; uv venv --managed-python --python $PYB $P; uv pip install --no-deps -r pins/matrix/requirements.txt; pip check; import $(kv matrix imports); every pinned package imported by name (import_names.py)"
    return 0
  fi
  rm -rf "$P"
  (
    "$UV" python install "$PYB" || exit 10
    "$UV" venv -q --managed-python --python "$PYB" "$P" || exit 11
    "$UV" pip install --python "$P/bin/python" --no-deps -r "$PINS/matrix/requirements.txt" || exit 12
    "$P/bin/python" -I -m pip check || exit 13
  ) > "$L" 2>&1 || { echo "build step exit $?" > "$S/matrix.failed"; log "env matrix: FAILED (out/setup/matrix.log)"; return 1; }
  "$P/bin/python" -I -m pip freeze > "$S/matrix.pip-freeze.txt"
  diff <(grep -v '^#' "$PINS/matrix/requirements.txt" | grep -viE '^(pip|setuptools|wheel)==' | tr 'A-Z_' 'a-z-' | sort) \
       <(tr 'A-Z_' 'a-z-' < "$S/matrix.pip-freeze.txt" | sort) >> "$L" 2>&1 ||
    { echo "freeze differs from pins/matrix/requirements.txt" > "$S/matrix.failed"; log "env matrix: FAILED (freeze)"; return 1; }
  for m in $(kv matrix imports); do
    (cd "$S" && "$P/bin/python" -I -W ignore -c "import $m") >> "$L" 2>&1 || { echo "import $m" > "$S/matrix.failed"; log "env matrix: FAILED import $m"; return 1; }
  done
  (cd "$S" && "$P/bin/python" -I "$HERE/import_names.py" "$PINS/matrix/requirements.txt") >> "$L" 2>&1 ||
    { echo "a pinned package does not import by name" > "$S/matrix.failed"; log "env matrix: FAILED an import by name (out/setup/matrix.log)"; return 1; }
  echo "ok $(date -u +%FT%TZ)" > "$S/matrix.ok"
  log "env matrix: ok ($(( ($(date +%s) - t0) / 60 )) min; $PYB; pip check passed; freeze equals the pin; imports $(kv matrix imports); every pinned package imports by name)"
}

log "6. environments, $JOBS at a time (each waited on by its PID)"
pids=()
start_env() {   # keep at most $JOBS builds going
  while [ "${#pids[@]}" -ge "$JOBS" ]; do
    local still=(); for p in "${pids[@]}"; do kill -0 "$p" 2>/dev/null && still+=("$p") || wait "$p"; done
    pids=("${still[@]}"); [ "${#pids[@]}" -ge "$JOBS" ] && sleep 5
  done
  if [ "$DRY" = 1 ]; then "$@"; else "$@" & pids+=($!); fi
}
start_env matrix_env
for e in $CONDA_ENVS; do start_env conda_env "$e"; done
[[ " $R_ENVS " == *" r-include "* ]] && start_env r_env r-include
[[ " $R_ENVS " == *" r-stemnet "* ]] && start_env r_env r-stemnet "$CAP/env/bench-src/stemnet/src"
for p in "${pids[@]}"; do wait "$p"; done

log "7. box_env.sh (PATH with the systemd stand-in first, locale and time zone as the laptop, run slots, CPU dispatch)"
ENVF="$BOX/box_env.sh"; [ "$DRY" = 1 ] && ENVF="$OUT/box_env.sh"
isa=""
if [ "$NATIVE_ISA" = 0 ]; then
  # The laptop (Core Ultra 9 275HX) has no AVX-512 and OpenBLAS picks its Haswell kernels there: the same kernels and no
  # AVX-512 numpy loops here, so floating-point paths match as closely as the hardware allows.
  isa="export OPENBLAS_CORETYPE=Haswell MKL_ENABLE_INSTRUCTIONS=AVX2 ONEDNN_MAX_CPU_ISA=AVX2"
  if grep -q avx512f /proc/cpuinfo 2>/dev/null; then
    npy='NPY_DISABLE_CPU_FEATURES="AVX512F AVX512CD AVX512_KNL AVX512_KNM AVX512_SKX AVX512_CLX AVX512_CNL AVX512_ICL AVX512_SPR"'
    probe=1
    for e in $CONDA_ENVS matrix; do
      py="$CAP/$( [ "$e" = matrix ] && echo env/matrix || kv "$e" prefix)/bin/python"
      [ -x "$py" ] && { env "${npy%%=*}=${npy#*=}" "$py" -I -c "import numpy" > /dev/null 2>&1 || probe=0; }
    done
    [ "$probe" = 1 ] && isa="$isa $npy" || log "NPY_DISABLE_CPU_FEATURES refused by a numpy here: left unset"
  fi
fi
cat > "$ENVF" <<EOF
# written by setup_box.sh $(date -u +%FT%TZ); sourced by guard.sh's pipeline, crosscheck.sh and job runs
export BOX=$BOX CAP=$CAP
export PATH="$CAP/benchmark/box/shim:/usr/local/sbin:/usr/local/bin:/usr/sbin:/usr/bin:/sbin:/bin"
export BOX_JOURNAL_DIR=$OUT/shim-journal
export LANG=en_US.UTF-8 LC_ALL=en_US.UTF-8 TZ=America/Los_Angeles
export BENCH_SLOTS=${bench_slots:-3} BOX_SLOTS=${n:-1} BOX_RAM_GIB=${ram_gib:-0} BOX_RESERVE_GIB=$RESERVE_GIB BOX_MIN_FREE_GIB=20
export PRESCIENT_ON_BOX=$PRESCIENT
unset CONTAINER_API_KEY VAST_API_KEY                    # no job, driver or run ever sees a key
$isa
EOF
cat "$ENVF" >> "$OUT/setup.log"

log "8. the wrapper's own known-answer test, against the stand-in (box only)"
wrapper_ok=null
if [ "$DRY" = 0 ] && [ -f "$S/matrix.ok" ]; then
  ( . "$ENVF"; unset BENCH_SLOTS; cd "$CAP" && bash benchmark/tests/test_run_capped.sh ) > "$S/wrapper_test.txt" 2>&1
  # Expected here, not faults: no desktop session's memory pressure file; "machine busy" needs < 68 GiB available.
  unexpected=$(grep '^FAIL' "$S/wrapper_test.txt" | grep -v 'session pressure recorded' |
               { [ "$(awk '/MemAvailable/ {print int($2/1048576)}' /proc/meminfo)" -ge 68 ] && grep -v 'machine busy' || cat; })
  if [ -z "$unexpected" ]; then wrapper_ok=true; log "wrapper test: as expected ($(grep -c '^ok' "$S/wrapper_test.txt") ok)"
  else wrapper_ok=false; log "wrapper test: UNEXPECTED failures: $unexpected"; fi
else
  run bash benchmark/tests/test_run_capped.sh "(with box_env.sh; expected FAILs: session pressure; machine busy on >= 68 GiB)"
fi

# status.json: what the job and the cross-check read
python3 - "$S" "$wrapper_ok" "$CONDA_ENVS matrix $R_ENVS" "$key_ok" > "$S/status.json" <<'PY'
import json, os, sys
s, wrapper, envs, key = sys.argv[1], sys.argv[2], sys.argv[3].split(), sys.argv[4]
out = {'envs': {}, 'wrapper_test_ok': json.loads(wrapper), 'instance_key_ok': json.loads(key)}
for e in envs:
    ok, failed = os.path.join(s, e + '.ok'), os.path.join(s, e + '.failed')
    out['envs'][e] = {'ok': True} if os.path.exists(ok) else \
        {'ok': False, 'why': open(failed).read().strip()} if os.path.exists(failed) else {'ok': None}
out['ok'] = bool(out['envs'].get('matrix', {}).get('ok')) and out['wrapper_test_ok'] is not False and \
    out['instance_key_ok'] is not False
print(json.dumps(out, indent=1))
PY
log "setup done: $(python3 -c "import json,sys; d=json.load(open(sys.argv[1])); print(', '.join(f\"{k} {'ok' if v['ok'] else ('FAILED' if v['ok'] is False else 'not built')}\" for k, v in d['envs'].items()))" "$S/status.json")"
if [ "$DRY" = 1 ]; then log "dry run done (outputs in $OUT; nothing installed)"; exit 0; fi
python3 -c "import json,sys; sys.exit(0 if json.load(open(sys.argv[1]))['ok'] else 2)" "$S/status.json"
