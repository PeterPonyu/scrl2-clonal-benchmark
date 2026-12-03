# Gate 1b, STEMNET: the single run at its documented defaults (notes/benchmark/GATE1B.md, section 1).
#   bash benchmark/gate1b/run_capped.sh stemnet 0 -- env/bench-r-conda/stemnet/bin/Rscript benchmark/gate1b/stemnet/run.R
# Inputs (shared, read-only): expression = X_hvg_log1p (cells x 2,000 genes); populations = the end label
# ('Reprogrammed' or 'Failed') for the end cells and NA for every other cell. The clone column is never read.
# Call: runSTEMNET(data, populations) with its defaults (alpha = 0.1, lambda = NULL, i.e. cv.glmnet's lambda.1se),
# after set.seed(1234) as in the package vignette (cv.glmnet's folds are random).
# Output: results/benchmark/gate1b/stemnet/shares.csv = runSTEMNET()@posteriors (cell, Reprogrammed, Failed); rows
# already sum to 1 (multinomial posteriors), so no normalisation is applied. No score against any truth is computed.
t0 <- proc.time()[["elapsed"]]
ROOT <- "/home/zeyufu/Desktop/labs/active/scrl2-paper"
LIB <- file.path(ROOT, "env", "bench-r", "library", "stemnet")
OUT <- file.path(ROOT, "results", "benchmark", "gate1b", "stemnet")
.libPaths(c(LIB, .Library))
Sys.setenv(R_LIBS_USER = LIB)
stamp <- function(...) cat(sprintf("[%7.1f s] ", proc.time()[["elapsed"]] - t0), ..., "\n", sep = "")
stamp("R ", R.version.string, " at ", R.home(), "; libPaths: ", paste(.libPaths(), collapse = " | "))

source(file.path(ROOT, "benchmark", "gate1b", "stemnet", "read_inputs.R"))
suppressPackageStartupMessages(library(STEMNET))
stamp("STEMNET ", as.character(packageVersion("STEMNET")), ", glmnet ", as.character(packageVersion("glmnet")))

X <- read_npz_genes_by_cells(file.path(INPUTS, "X_hvg_log1p.npz"))   # genes x cells
genes <- read_genes()
obs <- read_obs()
stopifnot(ncol(X) == nrow(obs), nrow(X) == length(genes), all(obs$cell == seq_len(nrow(obs)) - 1L))
data <- as.matrix(Matrix::t(X)); rm(X)
dimnames(data) <- list(as.character(obs$cell), genes)
FATES <- c("Reprogrammed", "Failed")
pop <- ifelse(obs$end %in% FATES, obs$end, NA_character_)
stamp("data ", nrow(data), " cells x ", ncol(data), " genes; populations: ",
      paste(names(table(pop, useNA = "ifany")), table(pop, useNA = "ifany"), sep = " = ", collapse = ", "))

if (nzchar(Sys.getenv("GATE1B_DRYRUN"))) { stamp("dry check of the inputs only: runSTEMNET not called"); quit(save = "no") }

set.seed(1234)
res <- runSTEMNET(data, pop)
stamp("runSTEMNET done")
post <- res@posteriors
stopifnot(nrow(post) == nrow(obs), all(FATES %in% colnames(post)))

shares <- data.frame(cell = obs$cell, Reprogrammed = post[, "Reprogrammed"], Failed = post[, "Failed"])
write.csv(shares, file.path(OUT, "shares.csv"), row.names = FALSE)

stamp("shares.csv written")
# Diagnostics only (shape, missing estimates, the fitted lambda); a failure here does not change the run's verdict.
tryCatch({
na_rows <- sum(!stats::complete.cases(shares[, FATES]))
rs <- rowSums(shares[, FATES])
cv <- res@cvfit
info <- c(
  sprintf("posteriors: %d x %d (columns %s)", nrow(post), ncol(post), paste(colnames(post), collapse = ", ")),
  sprintf("cells without an estimate (NA in either column): %d", na_rows),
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
