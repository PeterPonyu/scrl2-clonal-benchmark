# Each tool's width (notes/benchmark/PROTOCOL.md, section 8.3): the number of cores a run outside the window is pinned
# to. On real data, the width of the tool's reference run (CellTag limited to L, alone, at 8 threads) where its run at
# that width agreed with 8 cores (results/benchmark/stagec/width_check.json); on simulated data, the same but for
# Waddington-OT, which runs there on 2 cores (results/benchmark/stagec/sim_widths.json). Sourced by
# benchmark/stageb/run_capped.sh, which takes this width when BENCH_CORES is not set (8 in a window).
#   width_for <tool> <dataset>   tool: the name the wrapper gets (a variant, such as cellrank_remedy_direct,
#                                palantir_fallback or <tool>_seed<k>, takes its tool's width, and a wrapper test named
#                                wrapper_test_<tool> takes <tool>'s); dataset: BENCH_DATASET ("sim" on simulated data)
width_for() {
  local t="${1#wrapper_test_}" ds="${2:-}"
  case "$t" in
    cellrank*|stemnet*|slingshot*) echo 2 ;;
    palantir*|scrl*|prescient*) echo 4 ;;
    wot*) if [ "$ds" = sim ]; then echo 2; else echo 8; fi ;;
    *) echo 8 ;;                  # PBA, FateCompass, StationaryOT, moscot, and every other run
  esac
}
