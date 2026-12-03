#!/usr/bin/env bash
# Laptop: proves that the watchdog, started the way up.sh starts it (a transient systemd user unit wrapping
# systemd-inhibit), outlives the shell that started it, even when that shell is killed by a time limit, as a tool's
# limit in the parent session would kill it. The unit runs `sleep` instead of the watchdog; nothing else is started.
#   bash benchmark/box/tests/test_survive.sh
set -uo pipefail
UNIT="box-watchdog-survival-test-$$"
fail=0
check() { if [ "$2" -eq 0 ]; then echo "ok   $1"; else echo "FAIL $1"; fail=1; fi; }
# the parent shell starts the unit as up.sh does, then is killed by `timeout` while it waits
timeout -s KILL 3 bash -c "systemd-run --user --unit=$UNIT --collect --quiet -- systemd-inhibit \
  --what=sleep:idle:handle-lid-switch --who=box-watchdog-test --why='survival test' --mode=block sleep 30; sleep 60"
echo "the starting shell was killed by its time limit (exit $?)"
sleep 1
check "the unit is still active after its starting shell was killed" $(systemctl --user is-active --quiet "$UNIT"; echo $?)
check "logind lists its sleep and lid-switch lock" $(systemd-inhibit --list 2>/dev/null | grep -q box-watchdog-test; echo $?)
systemctl --user stop "$UNIT" 2>/dev/null
sleep 1
check "stopped cleanly afterwards (no unit left)" $(! systemctl --user is-active --quiet "$UNIT"; echo $?)
[ "$fail" = 0 ] && echo "survival test: all checks passed" || echo "survival test: FAILED"
exit "$fail"
