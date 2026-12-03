# Stage B, include-tool check: FateID 0.2.2, the end populations as its targets (notes/benchmark/B0_SOFTWARE.md).
# Feasibility only: no truth is read and no score is computed.
#   bash benchmark/stageb/run_capped.sh fateid -- env/bench-r-conda/include/bin/Rscript --vanilla \
#        benchmark/stageb/include/fateid/run.R
# The documented call (the package vignette): fateBias(x, y, tar) with the function's defaults, and the vignette's seed
# (12345) for its random forests.
#   x: expression, genes x cells: the shared stored values of the 2,000 variable genes (normalised, not logged, as
#      the vignette's input is normalised expression);
#   y: the shared partition as integers (the start cells, each end population, and each Leiden group of the others);
#   tar: the cluster numbers of the two end populations.
# Output: fb$probs (cells x targets, rows summing to 1) as shares.csv, and summary.json.
t0 <- proc.time()[["elapsed"]]
ROOT <- "/home/zeyufu/Desktop/labs/active/scrl2-paper"
LIB <- file.path(ROOT, "env", "bench-r", "library", "include")
OUT <- file.path(ROOT, "results", "benchmark", "stageb", "include", "fateid")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
.libPaths(c(LIB, .Library))
stamp <- function(...) cat(sprintf("[%7.1f s] ", proc.time()[["elapsed"]] - t0), ..., "\n", sep = "")
source(file.path(ROOT, "benchmark", "stageb", "include", "read_inputs.R"))
suppressPackageStartupMessages(library(FateID))
FATES <- c("Reprogrammed", "Failed")
stamp("R ", R.version.string, "; FateID ", as.character(packageVersion("FateID")))

X <- read_npz_genes_by_cells(file.path(INPUTS, "X_hvg_stored.npz"))   # genes x cells
genes <- read_genes()
obs <- read_obs()
group <- read_partition()
stopifnot(ncol(X) == nrow(obs), nrow(X) == length(genes), length(group) == nrow(obs))
x <- as.data.frame(as.matrix(X)); rm(X)
rownames(x) <- genes
colnames(x) <- as.character(obs$cell)
lev <- c("start", FATES, sort(setdiff(unique(group), c("start", FATES))))
y <- match(group, lev)
names(y) <- colnames(x)
tar <- match(FATES, lev)
stamp("x ", nrow(x), " genes x ", ncol(x), " cells; clusters ", length(lev), "; targets ", paste(tar, collapse = ", "))

fb <- fateBias(x, y, tar, seed = 12345)
probs <- fb$probs
stamp("probs ", nrow(probs), " x ", ncol(probs), "; columns ", paste(colnames(probs), collapse = ", "))
P <- matrix(NA_real_, nrow(obs), 2, dimnames = list(NULL, FATES))
idx <- match(rownames(probs), colnames(x))
for (j in seq_along(FATES)) P[idx, j] <- probs[[paste0("t", tar[j])]]
write.csv(data.frame(cell = obs$cell, P, check.names = FALSE), file.path(OUT, "shares.csv"), row.names = FALSE)
ok <- stats::complete.cases(P)
rs <- rowSums(P[ok, , drop = FALSE])
cat(sprintf(paste0('{"tool": "fateid", "cells": %d, "shape": [%d, 2], "cells_with_estimate": %d, ',
                   '"cells_without_estimate": %d, "row_sum_min": %.6f, "row_sum_max": %.6f, ',
                   '"note": "FateID fate bias (fb$probs) over the two targets, rows as returned", ',
                   '"versions": {"FateID": "%s", "R": "%s"}, "settings": {"call": "fateBias(x, y, tar, seed = 12345), ',
                   'defaults otherwise", "x": "shared stored values, 2,000 variable genes", ',
                   '"y": "shared partition (%d clusters)"}, "seconds_in_script": %.1f}\n'),
            nrow(P), nrow(P), sum(ok), sum(!ok), min(rs), max(rs), as.character(packageVersion("FateID")),
            R.version.string, length(lev), proc.time()[["elapsed"]] - t0), file = file.path(OUT, "summary.json"))
stamp("saved: ", sum(ok), " cells with an estimate, ", sum(!ok), " without")
