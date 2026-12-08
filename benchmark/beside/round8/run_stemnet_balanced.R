# Round 8, beside claim 3 (post hoc; results/benchmark/beside/round8/stemnet_balanced/PLAN.md): STEMNET with balanced
# classes on one simulated member's shared inputs.
# runSTEMNET (STEMNET 0.1) has no weights argument. Its body is two glmnet calls on the end cells and a prediction:
#   classifier <- glmnet(data[endpoints, ], populations[endpoints], family = "multinomial", alpha = alpha)
#   cvfit <- cv.glmnet(data[endpoints, ], populations[endpoints], family = "multinomial", alpha = alpha,
#                      type.measure = "class")
#   posteriors <- predict(classifier, data, s = cvfit$lambda.1se, type = "response")[, , 1]
# This runner makes the same calls in the same order after the entrant runner's set.seed(1234), on the entrant runner's
# inputs (benchmark/stageb/entrants/stemnet/run.R: X_hvg_log1p, the end cells labelled by end, NA elsewhere), adding
# only glmnet's observation weights to both calls:
#   BENCH_WEIGHTS=balanced  w_i = n_end / (K * n_class(i)), each end's weights summing to n_end / K
#   BENCH_WEIGHTS=none      no weights argument: runSTEMNET's own calls, the check that this copy reproduces the
#                           entrant's shares
# Writes BENCH_OUT_DIR/shares.csv (cell, then one column per end in the manifest's order) and summary.json. The clone
# column is never read (read_obs drops it); no truth is read and no score is computed.
#   BENCH_INPUTS=<member folder> BENCH_OUT_DIR=<folder> BENCH_WEIGHTS=balanced \
#     env PATH="$PWD/env/bench-r-conda/stemnet/bin:/usr/bin:/bin" env/bench-r-conda/stemnet/bin/Rscript --vanilla \
#     benchmark/beside/round8/run_stemnet_balanced.R
t0 <- proc.time()[["elapsed"]]
ROOT <- "."
LIB <- file.path(ROOT, "env", "bench-r", "library", "stemnet")
OUT <- Sys.getenv("BENCH_OUT_DIR")
WEIGHTS <- Sys.getenv("BENCH_WEIGHTS")
stopifnot(nzchar(OUT), WEIGHTS %in% c("balanced", "none"))
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
.libPaths(c(LIB, .Library))
Sys.setenv(R_LIBS_USER = LIB)
source(file.path(ROOT, "benchmark", "stageb", "include", "read_inputs.R"))
suppressPackageStartupMessages(library(STEMNET))
FATES <- read_ends()
stopifnot(length(FATES) >= 2, !anyDuplicated(FATES))
X <- read_npz_genes_by_cells(file.path(INPUTS, "X_hvg_log1p.npz"))   # genes x cells
genes <- read_genes()
obs <- read_obs()
stopifnot(ncol(X) == nrow(obs), nrow(X) == length(genes), all(obs$cell == seq_len(nrow(obs)) - 1L))
data <- as.matrix(Matrix::t(X)); rm(X)
dimnames(data) <- list(as.character(obs$cell), genes)
pop <- ifelse(obs$end %in% FATES, obs$end, NA_character_)
endpoints <- !is.na(pop)
stopifnot(length(unique(pop[endpoints])) > 1)
counts <- table(pop[endpoints])
w <- if (WEIGHTS == "balanced") {
  as.numeric(sum(endpoints) / (length(counts) * counts[pop[endpoints]]))
} else NULL

set.seed(1234)                                          # the entrant runner's seed (cv.glmnet's folds are random)
args <- list(x = data[endpoints, ], y = pop[endpoints], family = "multinomial", alpha = 0.1)
if (!is.null(w)) args$weights <- w
classifier <- do.call(glmnet::glmnet, args)
cvfit <- do.call(glmnet::cv.glmnet, c(args, list(type.measure = "class")))
post <- as.matrix(predict(classifier, data, s = cvfit$lambda.1se, type = "response")[, , 1])
stopifnot(nrow(post) == nrow(obs), all(FATES %in% colnames(post)))
shares <- data.frame(cell = obs$cell, post[, FATES, drop = FALSE], check.names = FALSE, row.names = NULL)
write.csv(shares, file.path(OUT, "shares.csv"), row.names = FALSE)

q <- function(s) paste0('"', s, '"')
wsum <- if (is.null(w)) rep(NA_real_, length(counts)) else tapply(w, pop[endpoints], sum)[names(counts)]
writeLines(paste0(
  '{"tool": "stemnet_', WEIGHTS, '", "inputs": ', q(INPUTS), ', "cells": ', nrow(shares),
  ', "fates": [', paste(q(FATES), collapse = ", "), ']',
  ', "end_cells": {', paste(sprintf('%s: %d', q(names(counts)), as.integer(counts)), collapse = ", "), '}',
  ', "weights": ', q(WEIGHTS),
  ', "weight_sum_per_end": {', paste(sprintf('%s: %s', q(names(counts)),
                                             ifelse(is.na(wsum), "null", sprintf("%.6f", wsum))), collapse = ", "), '}',
  ', "lambda_1se": ', sprintf("%.6g", cvfit$lambda.1se), ', "lambda_min": ', sprintf("%.6g", cvfit$lambda.min),
  ', "mean_shares": {', paste(sprintf('%s: %.6f', q(FATES), colMeans(shares[, FATES, drop = FALSE])), collapse = ", "),
  '}, "versions": {"STEMNET": ', q(as.character(packageVersion("STEMNET"))),
  ', "glmnet": ', q(as.character(packageVersion("glmnet"))), ', "R": ', q(R.version.string), '}',
  ', "seconds_in_script": ', sprintf("%.1f", proc.time()[["elapsed"]] - t0), '}'), file.path(OUT, "summary.json"))
cat(sprintf("[%7.1f s] %s: %d cells, ends %s, lambda.1se %.4g\n", proc.time()[["elapsed"]] - t0, WEIGHTS,
            nrow(shares), paste(sprintf("%s=%d", names(counts), as.integer(counts)), collapse = " "), cvfit$lambda.1se))
