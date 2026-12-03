# Stage B entrant: STEMNET, gate 1b's runner (benchmark/gate1b/stemnet/run.R) ported to any dataset's shared inputs
# (benchmark/stageb/include/read_inputs.R; the dataset's folder is named by BENCH_INPUTS, CellTag's by default).
#   BENCH_INPUTS=<inputs folder> BENCH_OUT_DIR=<output folder> bash benchmark/stageb/run_capped.sh stemnet -- \
#     env PATH="$PWD/env/bench-r-conda/stemnet/bin:/usr/bin:/bin" env/bench-r-conda/stemnet/bin/Rscript --vanilla \
#     benchmark/stageb/entrants/stemnet/run.R
# R and library as in gate 1b: env/bench-r-conda/stemnet (conda-forge R 4.5.3) with env/bench-r/library/stemnet.
# Inputs (shared, read-only): expression = X_hvg_log1p (cells x 2,000 genes); populations = the end label (one of the
# manifest's ends) for the end cells and NA for every other cell. The clone column is never read (read_obs drops it at
# read time). No truth is read and no score is computed.
# Call: runSTEMNET(data, populations) with its defaults (alpha = 0.1, lambda = NULL, i.e. cv.glmnet's lambda.1se),
# after set.seed(1234) as in the package vignette (cv.glmnet's folds are random).
# Output (BENCH_OUT_DIR): shares.csv = runSTEMNET()@posteriors (cell, then one column per end in the manifest's order);
# rows already sum to 1 (multinomial posteriors), so no normalisation is applied. summary.json (like the include
# runners'), run_info.txt and run_sessionInfo.txt (diagnostics).
# Changed from gate 1b's runner, and why:
# - The inputs are read by stage B's read_inputs.R from BENCH_INPUTS (gate 1b's reader had CellTag's folder fixed); the
#   reader is a copy of gate 1b's that also accepts Fortran-ordered .npy files, which STEMNET's inputs do not use.
# - The ends come from the manifest (read_ends; any number of at least two, runSTEMNET's own requirement) instead of
#   Reprogrammed and Failed, and shares.csv has one column per end in the manifest's order (CellTag's order is the one
#   gate 1b wrote).
# - The output folder comes from BENCH_OUT_DIR; summary.json is added, as the stage-B runners write it.
# - Run with --vanilla, as stage B runs its R runners (gate 1b ran without it; neither reads a site or user profile
#   that sets anything this runner uses). The inputs-only check is named BENCH_INPUTS_ONLY (gate 1b: GATE1B_DRYRUN).
t0 <- proc.time()[["elapsed"]]
ROOT <- "/home/zeyufu/Desktop/labs/active/scrl2-paper"
LIB <- file.path(ROOT, "env", "bench-r", "library", "stemnet")
OUT <- Sys.getenv("BENCH_OUT_DIR", file.path(ROOT, "results", "benchmark", "stageb", "include", "stemnet"))
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
.libPaths(c(LIB, .Library))
Sys.setenv(R_LIBS_USER = LIB)
stamp <- function(...) cat(sprintf("[%7.1f s] ", proc.time()[["elapsed"]] - t0), ..., "\n", sep = "")
stamp("R ", R.version.string, " at ", R.home(), "; libPaths: ", paste(.libPaths(), collapse = " | "))

source(file.path(ROOT, "benchmark", "stageb", "include", "read_inputs.R"))
HERE <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[1])))
source(file.path(HERE, "..", "..", "include", "settings.R"))  # in this runner's own tree (include/settings.R)
# The settings grid (notes/benchmark/SETTINGS_GRID.md, STEMNET 0.1), copied from that file: setting 1, the defaults,
# then runSTEMNET's alpha at glmnet's documented ends (ridge, lasso). BENCH_SETTING=<id>, into the folder the caller
# names (BENCH_OUT_DIR). STEMNET's native arm is chosen by its inputs (BENCH_X_NPZ, BENCH_GENES), not by a
# BENCH_*_NATIVE switch, so a setting refuses those too.
SETTINGS <- list(
  "STEM-1" = list(),
  "STEM-2" = list(runSTEMNET = list(alpha = 0)),
  "STEM-3" = list(runSTEMNET = list(alpha = 1)))
SET <- bench_setting(SETTINGS)
if (SET$id != names(SETTINGS)[1] && (nzchar(Sys.getenv("BENCH_X_NPZ")) || nzchar(Sys.getenv("BENCH_GENES"))))
  stop("BENCH_SETTING=", SET$id, " with the native arm's inputs (BENCH_X_NPZ, BENCH_GENES): every setting belongs to ",
       "the matched-input arm")
CALLS <- list(runSTEMNET = bench_call(SET, "runSTEMNET"))
bench_plan(SET, CALLS)
suppressPackageStartupMessages(library(STEMNET))
FATES <- read_ends()
stopifnot(length(FATES) >= 2, !anyDuplicated(FATES))
stamp("STEMNET ", as.character(packageVersion("STEMNET")), ", glmnet ", as.character(packageVersion("glmnet")),
      "; inputs ", INPUTS, "; ends: ", paste(FATES, collapse = ", "))

# The native arm sets BENCH_X_NPZ and BENCH_GENES to the dataset's expressed genes (log1p of the stored values;
# benchmark/stagec/native/export_genes.py): STEMNET's documentation feeds all genes of normalised expression.
X <- read_npz_genes_by_cells(Sys.getenv("BENCH_X_NPZ", file.path(INPUTS, "X_hvg_log1p.npz")))   # genes x cells
genes <- if (nzchar(Sys.getenv("BENCH_GENES"))) readLines(Sys.getenv("BENCH_GENES")) else read_genes()
obs <- read_obs()
stopifnot(ncol(X) == nrow(obs), nrow(X) == length(genes), all(obs$cell == seq_len(nrow(obs)) - 1L))
data <- as.matrix(Matrix::t(X)); rm(X)
dimnames(data) <- list(as.character(obs$cell), genes)
pop <- ifelse(obs$end %in% FATES, obs$end, NA_character_)
stamp("data ", nrow(data), " cells x ", ncol(data), " genes; populations: ",
      paste(names(table(pop, useNA = "ifany")), table(pop, useNA = "ifany"), sep = " = ", collapse = ", "))

if (nzchar(Sys.getenv("BENCH_INPUTS_ONLY"))) { stamp("check of the inputs only: runSTEMNET not called"); quit(save = "no") }

set.seed(as.integer(Sys.getenv("BENCH_SEED", "1234")))   # BENCH_SEED: a stability source, the method's own seed
res <- if (length(CALLS$runSTEMNET)) do.call(runSTEMNET, c(list(data, pop), CALLS$runSTEMNET)) else runSTEMNET(data, pop)
stamp("setting ", SET$id, ": ", bench_json(CALLS$runSTEMNET))
stamp("runSTEMNET done")
post <- res@posteriors
stopifnot(nrow(post) == nrow(obs), all(FATES %in% colnames(post)))

shares <- data.frame(cell = obs$cell, post[, FATES, drop = FALSE], check.names = FALSE, row.names = NULL)
stopifnot(identical(names(shares), c("cell", FATES)))
write.csv(shares, file.path(OUT, "shares.csv"), row.names = FALSE)
stamp("shares.csv written")

ok <- stats::complete.cases(shares[, FATES])
rs <- rowSums(shares[ok, FATES, drop = FALSE])
cv <- res@cvfit
q <- function(s) paste0('"', s, '"')
num <- function(x) if (length(x) && all(is.finite(x))) sprintf("%.6f", x) else "null"
means <- if (any(ok)) paste(sprintf('%s: %.6f', q(FATES), colMeans(shares[ok, FATES, drop = FALSE])), collapse = ", ")
writeLines(paste0(
  '{"tool": "stemnet", "inputs": ', q(INPUTS), ', "cells": ', nrow(shares),
  ', "shape": [', nrow(shares), ', ', length(FATES), '], "fates": [', paste(q(FATES), collapse = ", "), ']',
  ', "cells_with_estimate": ', sum(ok), ', "cells_without_estimate": ', sum(!ok),
  ', "row_sum_min": ', num(if (any(ok)) min(rs)), ', "row_sum_max": ', num(if (any(ok)) max(rs)),
  ', "mean_shares": ', if (any(ok)) paste0("{", means, "}") else "null",
  ', "note": "runSTEMNET posteriors over the ends, rows as returned (multinomial; rows sum to 1)"',
  ', "versions": {"STEMNET": ', q(as.character(packageVersion("STEMNET"))),
  ', "glmnet": ', q(as.character(packageVersion("glmnet"))), ', "R": ', q(R.version.string), '}',
  ', "settings": {"call": "runSTEMNET(data, populations), defaults (alpha 0.1, lambda NULL = cv.glmnet lambda.1se)"',
  ', "seed": ', q(paste0("set.seed(", Sys.getenv("BENCH_SEED", "1234"), ")")), ', "populations": "the end cells, labelled by end; NA elsewhere"',
  ', "lambda_1se": ', sprintf("%.6g", cv$lambda.1se), ', "lambda_min": ', sprintf("%.6g", cv$lambda.min), '}',
  ', "setting": ', q(SET$id), ', "setting_changes": ', bench_json(SET$changes), ', "calls": ', bench_json(CALLS),
  ', "seconds_in_script": ', sprintf("%.1f", proc.time()[["elapsed"]] - t0), '}'), file.path(OUT, "summary.json"))
stamp("summary.json written: ", sum(ok), " cells with an estimate, ", sum(!ok), " without")

# Diagnostics only (shape, missing estimates, the fitted lambda); a failure here does not change the run's verdict.
tryCatch({
info <- c(
  sprintf("posteriors: %d x %d (columns %s)", nrow(post), ncol(post), paste(colnames(post), collapse = ", ")),
  sprintf("cells without an estimate (NA in any end's column): %d", sum(!ok)),
  sprintf("row sums: min %.6f max %.6f", min(rs, na.rm = TRUE), max(rs, na.rm = TRUE)),
  sprintf("alpha 0.1 (default); lambda.1se %.6g (lambda.min %.6g); cv.glmnet path of %d lambdas, its default folds",
          cv$lambda.1se, cv$lambda.min, length(cv$lambda)),
  sprintf("genes with a non-zero coefficient (%s): %s", paste(names(coef(res)), collapse = " / "),
          paste(sapply(coef(res), function(v) sum(!names(v) %in% c("", "(Intercept)"))), collapse = " / ")),
  sprintf("elapsed in R: %.1f s", proc.time()[["elapsed"]] - t0))
writeLines(info, file.path(OUT, "run_info.txt"))
cat(info, sep = "\n")
writeLines(capture.output(sessionInfo()), file.path(OUT, "run_sessionInfo.txt"))
}, error = function(e) cat("diagnostics failed (shares.csv is already written):", conditionMessage(e), "\n"))
