# Stage B, include-tool check: Slingshot 2.20.0, start and end clusters on the shared PCs
# (notes/benchmark/B0_SOFTWARE.md). Feasibility only: no truth is read and no score is computed.
#   bash benchmark/stageb/run_capped.sh slingshot -- env/bench-r-conda/include/bin/Rscript --vanilla \
#        benchmark/stageb/include/slingshot/run.R
# The documented call (the package vignette): slingshot(data, clusterLabels, start.clus, end.clus), defaults otherwise,
# on the shared 50 PCs with the shared partition (start cells, the two end populations, Leiden groups of the others).
# Slingshot's output is lineage assignment weights, not fate probabilities. The rule here, to be fixed in stage C
# (STAGE_B_TODO.md, one rule per output that is not yet shares): each lineage is named by its last cluster, the curve
# weights of lineages that end in the same population are summed, and each row is renormalised over the two ends.
# Output: shares.csv and summary.json; the raw weights and pseudotimes in weights.csv.
# BENCH_SETTING=<id>: one setting of the grid (notes/benchmark/SETTINGS_GRID.md, Slingshot; SETTINGS below;
# benchmark/stageb/include/settings.R), into the folder the caller names (BENCH_OUT_DIR).
t0 <- proc.time()[["elapsed"]]
ROOT <- "/home/zeyufu/Desktop/labs/active/scrl2-paper"
LIB <- file.path(ROOT, "env", "bench-r", "library", "include")
OUT <- Sys.getenv("BENCH_OUT_DIR", file.path(ROOT, "results", "benchmark", "stageb", "include", "slingshot"))
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
.libPaths(c(LIB, .Library))
stamp <- function(...) cat(sprintf("[%7.1f s] ", proc.time()[["elapsed"]] - t0), ..., "\n", sep = "")
source(file.path(ROOT, "benchmark", "stageb", "include", "read_inputs.R"))
HERE <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[1])))
source(file.path(HERE, "..", "settings.R"))                  # beside this runner's own tree (include/settings.R)
# The settings grid (notes/benchmark/SETTINGS_GRID.md, Slingshot 2.20.0), copied from that file: setting 1, the
# defaults, then one argument of slingshot() changed at a time.
SETTINGS <- list(
  "SL-1" = list(),
  "SL-2" = list(slingshot = list(dist.method = "simple")),
  "SL-3" = list(slingshot = list(dist.method = "scaled.diag")),
  "SL-4" = list(slingshot = list(omega = TRUE)),
  "SL-5" = list(slingshot = list(reweight = FALSE)),
  "SL-6" = list(slingshot = list(reassign = FALSE)),
  "SL-7" = list(slingshot = list(shrink = FALSE)),
  "SL-8" = list(slingshot = list(extend = "n")),
  "SL-9" = list(slingshot = list(extend = "pc1")))
SET <- bench_setting(SETTINGS)
CALLS <- list(slingshot = bench_call(SET, "slingshot"))
bench_plan(SET, CALLS)
suppressPackageStartupMessages(library(slingshot))
FATES <- read_ends()
stamp("R ", R.version.string, "; slingshot ", as.character(packageVersion("slingshot")))

obs <- read_obs()
group <- read_partition()
pca <- read_pca()
# No native branch: Slingshot's vignette leaves normalisation and dimensionality reduction to the user, and its own
# choices (full-quantile normalisation, PCA) are made for its simulated example; under the order of plan section 22
# (lines 4 and 5) they take the shared inputs, so the native pipeline equals this one (notes/benchmark/NATIVE_STEPS.md).
stopifnot(nrow(pca) == nrow(obs), length(group) == nrow(obs))
rownames(pca) <- as.character(obs$cell)
sds <- if (length(CALLS$slingshot)) {
  do.call(slingshot, c(list(pca, clusterLabels = group, start.clus = "start", end.clus = FATES), CALLS$slingshot))
} else slingshot(pca, clusterLabels = group, start.clus = "start", end.clus = FATES)
stamp("setting ", SET$id, ": ", bench_json(CALLS$slingshot))
lin <- slingLineages(sds)
ends_of <- vapply(lin, function(l) l[length(l)], "")
stamp("lineages: ", paste(names(lin), vapply(lin, paste, "", collapse = ">"), sep = ": ", collapse = " | "))
W <- slingCurveWeights(sds)
PT <- slingPseudotime(sds)
# A fate that no lineage ends in stays NA, never 0 (gate-2 proposal, rule 3; independent review, finding 9); end.clus
# makes every given end a leaf, so this is not expected.
P <- matrix(NA_real_, nrow(obs), length(FATES), dimnames = list(NULL, FATES))
for (j in seq_along(FATES)) {
  cols <- which(ends_of[colnames(W)] == FATES[j])
  if (length(cols)) P[, j] <- rowSums(W[, cols, drop = FALSE])
}
no_lineage <- FATES[colSums(is.na(P)) == nrow(P)]
tot <- rowSums(P)
S <- P / ifelse(!is.na(tot) & tot > 0, tot, NA)
write.csv(data.frame(cell = obs$cell, S, check.names = FALSE), file.path(OUT, "shares.csv"), row.names = FALSE)
write.csv(data.frame(cell = obs$cell, W, PT, check.names = TRUE), file.path(OUT, "weights.csv"), row.names = FALSE)
ok <- stats::complete.cases(S)
rs <- if (any(ok)) rowSums(S[ok, , drop = FALSE]) else NA_real_
num <- function(x) if (is.finite(x)) sprintf("%.6f", x) else "null"   # JSON: no estimate at all gives null
cat(sprintf(paste0('{"tool": "slingshot", "cells": %d, "shape": [%d, %d], "cells_with_estimate": %d, ',
                   '"cells_without_estimate": %d, "row_sum_min": %s, "row_sum_max": %s, ',
                   '"note": "curve weights summed per end population and renormalised over the given ends", ',
                   '"versions": {"slingshot": "%s", "R": "%s"}, "settings": {"call": "slingshot(pca, group, ',
                   'start.clus = start, end.clus = the given ends), defaults otherwise", "lineages": "%s", ',
                   '"ends_without_a_lineage": "%s"}, "setting": "%s", "setting_changes": %s, "calls": %s, ',
                   '"seconds_in_script": %.1f}\n'),
            nrow(S), nrow(S), length(FATES), sum(ok), sum(!ok), num(min(rs)), num(max(rs)),
            as.character(packageVersion("slingshot")),
            R.version.string, paste(names(lin), vapply(lin, paste, "", collapse = ">"), sep = ": ", collapse = " | "),
            paste(no_lineage, collapse = ", "), SET$id, bench_json(SET$changes), bench_json(CALLS),
            proc.time()[["elapsed"]] - t0), file = file.path(OUT, "summary.json"))
stamp("saved: ", sum(ok), " cells with an estimate, ", sum(!ok), " without")
