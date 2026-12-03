# Sourced by the drivers (benchmark/stageb/dryrun.sh, dryrun_perturbed.sh, benchmark/stagec/native.sh): one run under
# its scheduling cap (notes/benchmark/PROTOCOL.md, section 8.3), through the capped wrapper.
#   capped_run <tool> <cells> -- <command ...>      (prints the last run's record)
# The cap is the caller's BENCH_CAP_GIB where it gives one (the caller then repeats a run stopped at that cap itself),
# else the smallest of 4, 8 or 12 GiB that holds 1.2 times the expected peak (benchmark/stageb/cap_for.py); a run
# stopped at its cap is not a result and is made again under the next cap, up to 32 GiB, which starts only in a window.
capped_run() {
  local tool="$1" cells="$2" cap rec verdict
  shift 2; [ "${1:-}" = "--" ] && shift
  if [ -n "${BENCH_CAP_GIB:-}" ]; then
    bash benchmark/stageb/run_capped.sh "$tool" -- "$@"; return 0
  fi
  cap=$(env/matrix/bin/python -I benchmark/stageb/cap_for.py "$tool" "$cells")
  while :; do
    rec=$(BENCH_CAP_GIB=$cap bash benchmark/stageb/run_capped.sh "$tool" -- "$@")
    verdict=$(echo "$rec" | grep -o '"verdict": "[^"]*"' | tail -1 | cut -d'"' -f4)
    if [[ "$verdict" == "stopped at the scheduling cap"* ]] && [ "$cap" != 32 ]; then
      cap=$([ "$cap" = 4 ] && echo 8 || { [ "$cap" = 8 ] && echo 12 || echo 32; }); continue
    fi
    echo "$rec"; return 0
  done
}
