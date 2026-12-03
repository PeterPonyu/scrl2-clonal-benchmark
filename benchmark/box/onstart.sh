#!/usr/bin/env bash
# Laptop: prints the create's onstart command, one line (create.sh passes it with --onstart-cmd; it runs at every start
# of the container):
#   bash benchmark/box/onstart.sh [--deadline-min 30] [--box /root/bench] [--parts ssh,hook,deadline]
#        (tests only: --deadline-s S --retry-s S --stamp FILE)
# 1. ssh: the rules' SSH fix (item 7): ownership and modes of /root/.ssh, for 3 minutes.
# 2. hook: the box guard's restart hook (guard.sh on-restart), once guard.conf exists: after a container restart it
#    writes STOP-REQUEST and starts the guard loop again.
# 3. deadline: a self-stop independent of guard.conf, for the minutes between the create and the guard's start, when
#    only the laptop guards the box. --deadline-min after the container starts, unless the box guard's loop is alive
#    (guard.conf, and loop.pid naming a live process with its recorded start time), the container asks for its own stop
#    with the instance's key (from the container's environment; on stdin, never on a command line), every 2 minutes
#    until it is stopped, each attempt stamped in /root/ONSTART-SELFSTOP. curl is installed first if the image lacks it
#    (setup's apt step has not run when the guard never started). The key is never printed or written.
set -euo pipefail
DL=30; DLS=""; BOX=/root/bench; PARTS=ssh,hook,deadline; RETRY=120; STAMP=/root/ONSTART-SELFSTOP
URL="https://console.vast.ai/api/v0/instances"
while [ $# -gt 0 ]; do
  case "$1" in --deadline-min) DL="$2"; shift 2 ;; --deadline-s) DLS="$2"; shift 2 ;; --box) BOX="$2"; shift 2 ;;
    --parts) PARTS="$2"; shift 2 ;; --retry-s) RETRY="$2"; shift 2 ;; --stamp) STAMP="$2"; shift 2 ;;
    *) echo "unknown option $1" >&2; exit 2 ;; esac
done
DLS="${DLS:-$(( DL * 60 ))}"
read -r -d '' SSHFIX <<'EOS' || true
(for i in $(seq 1 90); do chown root:root /root /root/.ssh /root/.ssh/authorized_keys; chmod go-w /root /root/.ssh /root/.ssh/authorized_keys; sleep 2; done) >/dev/null 2>&1 &
EOS
read -r -d '' HOOK <<'EOS' || true
(sleep 20; [ -f @BOX@/out/guard/guard.conf ] && bash @BOX@/capsule/benchmark/box/guard.sh on-restart --box @BOX@) >/dev/null 2>&1 &
EOS
read -r -d '' DEADLINE <<'EOS' || true
(sleep @DLS@; G=@BOX@/out/guard; read -r P T < $G/loop.pid 2>/dev/null; [ -f $G/guard.conf ] && [ -n "$P" ] && kill -0 $P 2>/dev/null && [ "$(awk '{print $22}' /proc/$P/stat 2>/dev/null)" = "$T" ] && exit 0; E=$(tr '\0' '\n' </proc/1/environ 2>/dev/null); K=${CONTAINER_API_KEY:-$(echo "$E" | sed -n 's/^CONTAINER_API_KEY=//p')}; I=${CONTAINER_ID:-$(echo "$E" | sed -n 's/^CONTAINER_ID=//p')}; command -v curl >/dev/null || { apt-get update -qq; DEBIAN_FRONTEND=noninteractive apt-get install -y -qq curl ca-certificates; }; while :; do printf 'Authorization: Bearer %s\n' "$K" | curl -s -o /dev/null --max-time 60 -X PUT -H @- -H 'Content-Type: application/json' --data '{"state": "stopped"}' @URL@/$I/; date -u +%FT%TZ >> @STAMP@; sleep @RETRY@; done) >/dev/null 2>&1 &
EOS
sub() { local x="$1"; x="${x//@BOX@/$BOX}"; x="${x//@DLS@/$DLS}"; x="${x//@URL@/$URL}"; x="${x//@STAMP@/$STAMP}"; x="${x//@RETRY@/$RETRY}"; printf '%s' "$x"; }
out=()
case ",$PARTS," in *,ssh,*) out+=("$SSHFIX") ;; esac
case ",$PARTS," in *,hook,*) out+=("$(sub "$HOOK")") ;; esac
case ",$PARTS," in *,deadline,*) out+=("$(sub "$DEADLINE")") ;; esac
printf '%s ' "${out[@]}"; echo
