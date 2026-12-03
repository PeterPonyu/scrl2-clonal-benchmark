#!/usr/bin/env bash
# Box: the cross-machine check that comes before any confirmation run (plan, section 24). Each entrant reruns its CellTag
# dry run through the benchmark's own driver (benchmark/stageb/dryrun.sh celltag <tool>: the capped wrapper) on the
# frozen CellTag inputs in the capsule, alone on the box at the protocol's 8 threads, with a time limit of 1800 x 4 s:
#   bash benchmark/box/crosscheck.sh [--box /root/bench] [--tools a,b]
#   bash benchmark/box/crosscheck.sh --dry-run     (laptop: the run list and the commands; runs nothing)
# Then crosscheck_compare.py:
# - shares: each entrant's must reproduce the laptop's (the capsule's box_ref/celltag/<tool>/) within the tolerance
#   calibrated on the laptop (tolerances.tsv); an environment that failed to build is ENV-FAULT, a fault of the machine;
# - r: the median, over EVERY entrant whose laptop run took at least a minute, of box time over laptop time, written
#   once to out/xcheck/R-FIXED.json (never changed): every matrix run's limit is round(1800 x r);
# - memory: each entrant's box peak against the laptop's scope peak, with the ratio (out/xcheck/memory.tsv).
# Nothing starts, and out/guard/STOP-REQUEST makes the box guard stop the box and report, when any entrant fails the
# cross-check (FAIL or ENV-FAULT), when r is above 4 (a new quote), when r could not be measured (an entrant of the
# rule without a finished box run), or when PBA's peak differs from the laptop's 23.5 GiB by more than 10%.
# Each cross-check run gets its own limit, 1800 x 4 = 7200 s, passed as the matrix runs' is: BENCH_TIME_LIMIT in the
# run's environment (job.py --tag xcheck), which run_capped.sh reads. The guard's pipeline starts the cross-check only
# after the fetch, its checksums and tier 2's builds have ended, so nothing else runs beside the timed runs.
# PRESCIENT is included when PRESCIENT_ON_BOX=1 (the default): one GPU run, alone. LineageOT (the reference) is
# included because the matrix runs it. Outputs: out/xcheck/ (crosscheck.json, memory.tsv, R-FIXED.json, the log) and
# the job's receipts under out/job/xcheck/.
set -uo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
CAP="$(cd "$HERE/../.." && pwd)"
BOX=/root/bench; TOOLS="cellrank palantir scrl moscot slingshot stemnet wot fatecompass lineageot statot pba prescient"; DRY=0
while [ $# -gt 0 ]; do
  case "$1" in
    --box) BOX="$2"; shift 2 ;; --tools) TOOLS="${2//,/ }"; shift 2 ;; --dry-run) DRY=1; shift ;;
    *) echo "unknown option $1" >&2; exit 2 ;;
  esac
done
# refuse to act on a machine that is not a box (the laptop): root, and the marker up.sh writes after the capsule check
require_box() { if [ "$(id -u)" != 0 ] || [ ! -f "$BOX/out/.box" ]; then
  echo "refused: not a box (needs root and $BOX/out/.box, which up.sh writes); use --dry-run here" >&2; exit 2; fi; }
[ "$DRY" = 1 ] || require_box
if [ "$DRY" = 1 ]; then OUT="$(mktemp -d)/out"; else OUT="$BOX/out"; . "$BOX/box_env.sh"; fi
X="$OUT/xcheck"; mkdir -p "$X" "$OUT/guard"
log() { echo "[xcheck $(date -u +%FT%TZ)] $*" | tee -a "$X/xcheck.log"; }
stop_request() { echo "$*" > "$OUT/guard/STOP-REQUEST"; echo "$*" > "$X/NEEDS-DECISION"; log "STOP: $*"; exit 4; }
[ "$DRY" = 1 ] || python3 -c "import json,sys; sys.exit(0 if json.load(open(sys.argv[1]))['ok'] else 1)" "$OUT/setup/status.json" ||
  { log "setup did not pass (out/setup/status.json): no cross-check"; exit 2; }
[ "${PRESCIENT_ON_BOX:-1}" = 1 ] || TOOLS="${TOOLS//prescient/}"

RL="$X/RUNLIST.in.tsv"
printf 'run_id\tdataset\ttool\theavy\talone\tneeds\tlock\trecord\tcommand\n' > "$RL"
for t in $TOOLS; do
  [ -d "$CAP/box_ref/celltag/$t" ] || [ "$DRY" = 1 ] || { log "no laptop reference for $t in the capsule"; exit 2; }
  printf 'xcheck-%s\tcelltag\t%s\tauto\t1\t-\t-\tresults/benchmark/stageb/dryrun/celltag/%s/run_status.json\tbash benchmark/stageb/dryrun.sh celltag %s\n' \
    "$t" "$t" "$t" "$t" >> "$RL"
done
log "run list: $(($(wc -l < "$RL") - 1)) CellTag dry runs, each alone ($TOOLS); limit 7200 s (1800 x 4), as BENCH_TIME_LIMIT"
if [ "$DRY" = 1 ]; then
  column -t -s $'\t' "$RL" | sed 's/^/    /'
  echo "    would run: python3 -I benchmark/box/job.py run --runlist $RL --tag xcheck"
  echo "    would run: env/matrix/bin/python -I benchmark/box/crosscheck_compare.py compare --ref box_ref/celltag --box results/benchmark/stageb/dryrun/celltag --out out/xcheck/crosscheck.json"
  echo "    r over the entrants whose laptop run took at least a minute:"
  for t in $TOOLS; do
    e=$(python3 -c "import json,sys; d=json.load(open(sys.argv[1])); print(d.get('elapsed'))" "$CAP/results/benchmark/stageb/dryrun/celltag/$t/run_status.json" 2>/dev/null)
    echo "      $t: laptop $e"
  done
  echo "    tolerances (calibrated on the laptop):"; cut -f1,3-7 "$HERE/tolerances.tsv" | column -t | sed 's/^/      /'
  exit 0
fi
python3 -I "$HERE/job.py" run --runlist "$RL" --tag xcheck --box "$BOX" >> "$X/xcheck.log" 2>&1
log "job exit $?; comparing with the laptop's shares, times and memory"
"$CAP/env/matrix/bin/python" -I -B "$HERE/crosscheck_compare.py" compare --ref "$CAP/box_ref/celltag" \
  --box "$CAP/results/benchmark/stageb/dryrun/celltag" --out "$X/crosscheck.json" --setup "$OUT/setup/status.json" \
  --tools "$(echo $TOOLS | tr ' ' ',')" 2>&1 | tee -a "$X/xcheck.log"
[ -f "$X/crosscheck.json" ] || stop_request "the comparison did not run (no crosscheck.json)"
read -r r rok pok pmr < <(python3 -c "
import json, sys; d = json.load(open(sys.argv[1]))
print(d['r'], int(d['r_ok']), int(d['pba_memory_ok']), d['pba_memory_ratio'])" "$X/crosscheck.json")
if [ ! -f "$X/R-FIXED.json" ] && [ "$r" != None ]; then          # measured once, never changed
  python3 - "$X/crosscheck.json" "$X/R-FIXED.json" "$(grep -m1 '^cpu:' "$OUT/machine.txt" | cut -d' ' -f2-), instance ${CONTAINER_ID:-unknown}" <<'PY'
import json, sys, time
d = json.load(open(sys.argv[1]))
json.dump(dict(r=d['r'], entrants=d['r_entrants'], ratios=d['r_ratios'], machine=sys.argv[3],
               measured_utc=time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()), time_limit_s=int(round(1800 * d['r']))),
          open(sys.argv[2], 'w'), indent=1)
PY
fi
[ -f "$X/R-FIXED.json" ] || stop_request "r could not be measured: no finished box run for $(python3 -c "import json,sys; print(', '.join(json.load(open(sys.argv[1])).get('r_missing') or []) or 'any entrant')" "$X/crosscheck.json") (plan, section 24: every entrant whose laptop run took a minute counts)"
rfix=$(python3 -c "import json,sys; print(json.load(open(sys.argv[1]))['r'])" "$X/R-FIXED.json")
log "r measured now $r; r fixed (out/xcheck/R-FIXED.json, never changed): $rfix"
python3 -c "import sys; sys.exit(0 if float(sys.argv[1]) <= 4 else 1)" "$rfix" ||
  stop_request "r = $rfix is above 4: the machine is quoted again (plan, section 24)"
[ "$pok" = 1 ] || stop_request "PBA's memory peak differs from the laptop's by more than 10% (ratio $pmr): the memory cap would not mean the same here"
ok=$(python3 -c "import json,sys; print(int(json.load(open(sys.argv[1]))['ok']))" "$X/crosscheck.json")
[ "$ok" = 1 ] && { log "cross-check passed"; exit 0; }
stop_request "the cross-check failed for $(python3 -c "import json,sys; d=json.load(open(sys.argv[1])); print('; '.join(f\"{t} ({d['tools'][t]['verdict']})\" for t in d['failed'] + [t for t, v in d['tools'].items() if v['verdict'] == 'ENV-FAULT' and t not in d['failed']]))" "$X/crosscheck.json") (out/xcheck/crosscheck.json): no run starts"
