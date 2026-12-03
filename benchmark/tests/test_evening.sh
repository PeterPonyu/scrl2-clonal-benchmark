#!/usr/bin/env bash
# Tests of stage D's evening (benchmark/staged/evening.sh), each in a folder of its own (its test settings are honoured
# only there): the stop file written at the rest time and seen by the window; the wait while other drivers run; the
# window's command run without BENCH_WINDOW in a test; a part stopped with a run refused tried again, at most 8 times,
# and one ending otherwise not tried again; the stop file removed and the resume list's commands started after the part;
# a date the author did not name refused before anything is done.
#   bash benchmark/tests/test_evening.sh
set -uo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
cd "$ROOT"
fail=0
check() { if eval "$2"; then echo "ok    $1"; else echo "FAIL  $1"; fail=1; fi; }
T=$(mktemp -d)
trap 'rm -rf "$T"' EXIT
today=$(date +%F)
soon() { date -d "+$1 seconds" +%T; }
run() {                                 # run <folder> <window command> <drivers command> [env ...]
  local d="$1" w="$2" dr="$3"; shift 3
  mkdir -p "$d"
  printf '# resumed after the part\necho resumed > %s/resumed.txt\n' "$d" > "$d/resume.list"
  env "$@" EVENING_DIR="$d" EVENING_DATES="$today" EVENING_REST="$(soon 1)" EVENING_OPEN="$(soon 3)" EVENING_POLL_S=1 \
    EVENING_RETRY_S=0 EVENING_WINDOW="$w" EVENING_DRIVERS="$dr" \
    bash benchmark/staged/evening.sh "${EPART:-scale}" "$d/resume.list" > "$d/out.txt" 2>&1
  local rc=$?
  for _ in 1 2 3 4 5 6 7 8 9 10; do [ -f "$d/resumed.txt" ] && break; sleep 0.5; done
  return $rc
}

# 1. the whole evening: rest, wait for the drivers, the part, resume
A="$T/a"; mkdir -p "$A"; echo 0 > "$A/n"
run "$A" "test -e $A/STOP && echo window-saw-stop; [ -z \"\${BENCH_WINDOW:-}\" ] && echo no-bench-window; exit 0" \
  "n=\$(cat $A/n); echo \$((n + 1)) > $A/n; [ \$n -ge 2 ] || { echo 'bash benchmark/staged/sims.sh calibrated'; exit 1; }"
check "the evening ends" "[ \$? -eq 0 ]"
check "the window's command saw the stop file" "grep -q window-saw-stop $A/evening.log"
check "the window's command ran without BENCH_WINDOW in a test" "grep -q no-bench-window $A/evening.log"
check "it waited while another driver ran" "grep -q 'waiting for the outside runs' $A/evening.log && [ \$(cat $A/n) -ge 3 ]"
check "the stop file written before the drivers were waited for" \
  "[ \$(grep -n 'stop file written' $A/evening.log | cut -d: -f1) -lt \$(grep -n 'no driver of the benchmark' $A/evening.log | cut -d: -f1) ]"
check "one try" "[ \$(grep -c 'try ' $A/evening.log) -eq 1 ]"
check "the stop file removed after the part" "[ ! -e $A/STOP ]"
check "the resume list's command started (comments skipped)" "[ -f $A/resumed.txt ] && [ \$(grep -c '  started (pid' $A/evening.log) -eq 1 ]"

# 2. a part stopped with a run refused: tried again, at most 8 times, then the outside drivers resumed
B="$T/b"
run "$B" "exit 6" "true"
check "a refused part tried 8 times" "[ \$(grep -c 'try ' $B/evening.log) -eq 8 ] && grep -q 'not tried again: 8 tries' $B/evening.log"
check "resumed after the last try" "[ -f $B/resumed.txt ] && [ ! -e $B/STOP ]"

# 3. refused once, then the part runs: two tries
C="$T/c"; mkdir -p "$C"; echo 0 > "$C/n"
run "$C" "n=\$(cat $C/n); echo \$((n + 1)) > $C/n; [ \$n -ge 1 ] && exit 0; exit 4" "true"
check "refused once, then made: two tries" "[ \$(grep -c 'try ' $C/evening.log) -eq 2 ]"

# 4. a part that ends otherwise (a usage error): not tried again
D="$T/d"
run "$D" "exit 2" "true"
check "a usage error not tried again" "[ \$(grep -c 'try ' $D/evening.log) -eq 1 ] && grep -q 'not tried again (exit 2)' $D/evening.log"

# 5. a date the author did not name: refused before anything is done
E="$T/e"; mkdir -p "$E"; echo 'echo resumed > /dev/null' > "$E/resume.list"
EVENING_DIR="$E" EVENING_DATES="1999-01-01" EVENING_WINDOW="exit 0" EVENING_DRIVERS="true" \
  bash benchmark/staged/evening.sh scale "$E/resume.list" > "$E/out.txt" 2>&1
check "another date refused (exit 2)" "[ \$? -eq 2 ] && grep -q 'not an evening the author named' $E/out.txt && [ ! -e $E/evening.log ] && [ ! -e $E/STOP ]"
# 6. a wrong part or a missing resume list: refused
bash benchmark/staged/evening.sh nosuch "$E/resume.list" > /dev/null 2>&1
check "a wrong part refused" "[ \$? -eq 2 ]"
bash benchmark/staged/evening.sh scale "$E/none.list" > /dev/null 2>&1
check "a missing resume list refused" "[ \$? -eq 2 ]"

# 7. the further part (deviation 1 and correction C11): the whole evening in a test folder; its rest and opening; its
#    nights (in a test folder without EVENING_DATES, the planned nights: refused where today is not one)
F="$T/f"
EPART=further run "$F" "test -e $F/STOP && echo window-saw-stop; exit 0" "true"
check "the further part's evening ends" "[ \$? -eq 0 ] && grep -q 'evening (further): started' $F/evening.log && grep -q \"part 'further': try 1\" $F/evening.log && grep -q window-saw-stop $F/evening.log"
check "the further part's resume list started after it" "[ -f $F/resumed.txt ] && [ ! -e $F/STOP ]"
check "the further part rests at 16:00 and opens at 16:15" "grep -q '^case \"\$PART\" in further) REST=16:00; OPEN=16:15; DATES=\"\$FURTHER_DATES\" ;; esac' benchmark/staged/evening.sh"
G="$T/g"; mkdir -p "$G"; echo 'true' > "$G/resume.list"
planned=$(sed -n 's/^FURTHER_DATES="\([^"]*\)".*/\1/p' benchmark/staged/evening.sh)
case " $planned " in
  *" $today "*) echo "skip  today is a planned night of the further part ($planned)" ;;
  *) EVENING_DIR="$G" EVENING_REST="$(soon 1)" EVENING_OPEN="$(soon 2)" EVENING_WINDOW="exit 0" EVENING_DRIVERS="true" \
       bash benchmark/staged/evening.sh further "$G/resume.list" > "$G/out.txt" 2>&1
     check "the further part refused on a night not planned" "[ \$? -eq 2 ] && grep -q 'a night planned (further: ' $G/out.txt && [ ! -e $G/evening.log ] && [ ! -e $G/STOP ]" ;;
esac
exit $fail
