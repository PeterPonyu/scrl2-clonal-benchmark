#!/usr/bin/env bash
# Laptop, right before any create (rules, section A): the checks that cost nothing, with their result recorded.
#   bash benchmark/box/preflight.sh [--image ubuntu:noble-20261024.1] [--capsule FILE.tar.gz] [--out RECORD.json]
#   bash benchmark/box/preflight.sh --dry-run [...]      (no network: the image check is printed, not made)
# 1. The exact image:tag exists on Docker Hub: the rules' curl must return 200 (`latest` is refused); the amd64 digest
#    is recorded. Official images use the library/ namespace.
# 2. Every kit script passes `bash -n` or py_compile.
# 3. The capsule matches its .sha256 and its own CAPSULE-SHA256.txt, is built from a commit (not WORKTREE), and its
#    run_capped.sh reads BENCH_TIME_LIMIT (if --capsule is given).
# 4. The SSH key ~/.ssh/id_ed25519 and the vastai CLI are present (nothing is printed from either; no API call).
# 5. systemd-inhibit can hold sleep, idle and the lid switch for the watchdog (a 4-second inhibitor, then listed).
# Exit 0 only if every check passes; the record (JSON) goes to --out (default: the scratchpad's preflight.json).
set -uo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
IMAGE=ubuntu:noble-20261024.1; CAPSULE=""; OUT=""; DRY=0; CAPSULE_SHA=""
while [ $# -gt 0 ]; do
  case "$1" in --image) IMAGE="$2"; shift 2 ;; --capsule) CAPSULE="$2"; shift 2 ;; --out) OUT="$2"; shift 2 ;;
    --dry-run) DRY=1; shift ;; *) echo "unknown option $1" >&2; exit 2 ;; esac
done
OUT="${OUT:-${TMPDIR:-/tmp}/preflight.json}"
fail=0; declare -A R=()
check() { R[$1]="$2"; printf '%-34s %s\n' "$1" "$2"; case "$2" in ok*|skipped*) ;; *) fail=1 ;; esac; }

repo="${IMAGE%%:*}"; tag="${IMAGE#*:}"; [[ "$repo" == */* ]] || repo="library/$repo"
if [ "$tag" = latest ] || [ "$tag" = "$IMAGE" ]; then check image_tag "FAIL: an exact tag is required, never latest"
elif [ "$DRY" = 1 ]; then
  check image_tag "skipped (dry run): would run curl -s -o /dev/null -w \"%{http_code}\" https://hub.docker.com/v2/repositories/$repo/tags/$tag"
else
  code=$(curl -s -o /dev/null -w "%{http_code}" --max-time 60 "https://hub.docker.com/v2/repositories/$repo/tags/$tag")
  digest=$(curl -s --max-time 60 "https://hub.docker.com/v2/repositories/$repo/tags/$tag" |
           python3 -c "import json,sys; d=json.load(sys.stdin); print(d.get('digest') or '', next((i.get('digest') for i in d.get('images', []) if i.get('architecture') == 'amd64'), ''))" 2>/dev/null)
  [ "$code" = 200 ] && check image_tag "ok: $IMAGE -> HTTP 200 (index and amd64 digests: $digest) $(date -u +%FT%TZ)" ||
    check image_tag "FAIL: $IMAGE -> HTTP $code"
fi

bad=""
for f in "$HERE"/*.sh "$HERE"/shim/systemd-run "$HERE"/shim/journalctl "$HERE"/shim/taskset "$HERE"/pins/make_pins.sh "$HERE"/tests/*.sh; do
  [ -f "$f" ] && { bash -n "$f" 2> /dev/null || bad="$bad $(basename "$f")"; }
done
P="$(mktemp -d)"
for f in "$HERE"/*.py "$HERE"/shim/*.py "$HERE"/tests/*.py; do
  [ -f "$f" ] && { PYTHONPYCACHEPREFIX="$P" python3 -m py_compile "$f" 2> /dev/null || bad="$bad $(basename "$f")"; }
done
rm -rf "$P"
[ -z "$bad" ] && check scripts "ok: bash -n and py_compile pass for every script" || check scripts "FAIL:$bad"

if [ -n "$CAPSULE" ]; then
  T="$(mktemp -d)"
  if (cd "$(dirname "$CAPSULE")" && sha256sum -c --quiet "$(basename "$CAPSULE").sha256") && tar -xzf "$CAPSULE" -C "$T" &&
     (cd "$T" && grep -v '^#' CAPSULE-SHA256.txt | sha256sum -c --quiet); then
    if grep -q 'WORKTREE' <(head -1 "$T/CAPSULE-SHA256.txt") || ! grep -q 'capsule of scrl2-paper: commit ' <(head -1 "$T/CAPSULE-SHA256.txt"); then
      check capsule "FAIL: $(basename "$CAPSULE") is not built from a commit (capsule.sh without --dry-run)"
    elif ! grep -qE '^lim=.*BENCH_TIME_LIMIT' "$T/benchmark/stageb/run_capped.sh" 2>/dev/null; then
      check capsule "FAIL: the capsule's run_capped.sh does not read BENCH_TIME_LIMIT (plan, section 24)"
    else
      check capsule "ok: $(basename "$CAPSULE"), $(($(stat -c %s "$CAPSULE") / 1000)) kB, $(head -1 "$T/CAPSULE-SHA256.txt" | cut -c3-90)"
      CAPSULE_SHA=$(cut -d' ' -f1 "$CAPSULE.sha256")        # create.sh matches the capsule by this, not by its name
    fi
  else check capsule "FAIL: $CAPSULE does not match its checksums"; fi
  rm -rf "$T"
else check capsule "skipped (no --capsule)"; fi

[ -f "$HOME/.ssh/id_ed25519" ] && check ssh_key "ok: ~/.ssh/id_ed25519 present" || check ssh_key "FAIL: ~/.ssh/id_ed25519 missing"
[ -x "$HOME/.local/bin/vastai" ] && check vastai_cli "ok: $("$HOME/.local/bin/vastai" --version 2>/dev/null | head -1)" || check vastai_cli "FAIL: ~/.local/bin/vastai missing"

if command -v systemd-inhibit > /dev/null; then
  systemd-inhibit --what=sleep:idle:handle-lid-switch --who=box-preflight --why="preflight test" --mode=block sleep 4 &
  ip=$!; listed=1
  for _ in 1 2 3 4 5 6; do sleep 0.5; systemd-inhibit --list 2>/dev/null | grep -q box-preflight && { listed=0; break; }; done
  if [ "$listed" = 0 ]; then check inhibit "ok: sleep, idle and the lid switch can be held (logind lists the lock)"
  else check inhibit "FAIL: the inhibitor was not listed: the box guard alone holds the caps while the laptop sleeps"; fi
  wait "$ip"
else check inhibit "FAIL: no systemd-inhibit"; fi

python3 - "$OUT" <<PY
import json, sys
d = {$(for k in "${!R[@]}"; do printf '"%s": %s, ' "$k" "$(python3 -c 'import json,sys; print(json.dumps(sys.argv[1]))' "${R[$k]}")"; done)}
d['pass'] = $([ "$fail" = 0 ] && echo True || echo False)
d['capsule_sha256'] = "${CAPSULE_SHA:-}"
json.dump(d, open(sys.argv[1], 'w'), indent=1)
PY
echo "preflight: $([ "$fail" = 0 ] && echo PASS || echo FAIL) (record: $OUT)"
exit "$fail"
