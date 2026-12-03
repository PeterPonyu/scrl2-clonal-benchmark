# Gate 1b, URD: the single run, following the steps of URD's own tutorial (Analyses/QuickStart/
# URD-QuickStart-AxialMesoderm.Rmd at the installed commit) up to the visitation frequencies, with the gate's inputs in
# place of the tutorial's data-specific choices (notes/benchmark/GATE1B.md, section 1).
#   bash benchmark/gate1b/run_capped.sh urd 0 -- Rscript benchmark/gate1b/urd/run.R
#
# Steps (tutorial call -> here):
#   createURD(count, meta, min.cells=3, min.counts=3)   -> same, on X_hvg_stored (genes x cells, dense as in the
#        tutorial), plus min.genes=0: the function's min.genes=500 is a whole-transcriptome cell filter, and on this
#        2,000-gene input (median 305 genes detected per cell) it would drop 18,519 of 18,803 cells, 1,691 of the 1,700
#        start cells among them. Every entrant gets the same cells, so no cell is filtered. (The one departure.)
#   findVariableGenes per stage group                    -> not run: the shared 2,000 variable genes are the genes
#        (var.genes left empty, so calcDM uses all genes kept by createURD).
#   calcPCA, calcTsne                                    -> not run (the tutorial: "not strictly required").
#   calcDM(knn=100, sigma=16), values the tutorial tuned to its own data -> calcDM() at the function's defaults
#        (knn=NULL, sigma.use=NULL: destiny's own choice of k and of a global sigma).
#   root.cells = the first stage                         -> the 1,700 start cells (is_start).
#   floodPseudotime(n=50, minimum.cells.flooded=2); floodPseudotimeProcess(floods.name="pseudotime") -> same.
#   tips = Louvain clusters of the last stage            -> the end cells by fate (tip.clusters = 'Reprogrammed' or
#        'Failed'); an end cell left without a pseudotime by floodPseudotimeProcess cannot start a walk (it has no row
#        in the biased matrix), so it is not used as a tip cell, and the count is reported.
#   pseudotimeDetermineLogistic(optimal.cells.forward=20, max.cells.back=40); as.matrix(pseudotimeWeightTransitionMatrix(
#        logistic.params)); simulateRandomWalksFromTips(n.per.tip=25000, root.visits=1, max.steps=5000);
#        processRandomWalksFromTips()                   -> same.
#   The verbose flags are switched on for floods and walks (printing only), so that a killed run shows how far it got.
# Output: results/benchmark/gate1b/urd/shares.csv = cell, Reprogrammed, Failed (visit frequencies normalised across the
# two tips per cell; NA where neither tip's walks visited the cell), raw_Reprogrammed, raw_Failed (visitfreq.raw.*).
# The clone column is never read; no score against any truth is computed.
t0 <- proc.time()[["elapsed"]]
ROOT <- "/home/zeyufu/Desktop/labs/active/scrl2-paper"
LIB <- file.path(ROOT, "env", "bench-r", "library", "urd")
OUT <- file.path(ROOT, "results", "benchmark", "gate1b", "urd")
.libPaths(c(LIB, .Library))
Sys.setenv(R_LIBS_USER = LIB)
stamp <- function(...) { cat(sprintf("[%7.1f s] ", proc.time()[["elapsed"]] - t0), ..., "\n", sep = ""); flush.console() }
stamp("R ", R.version.string, " at ", R.home(), "; libPaths: ", paste(.libPaths(), collapse = " | "))

source(file.path(ROOT, "benchmark", "gate1b", "urd", "read_inputs.R"))
suppressPackageStartupMessages(library(URD))
stamp("URD ", as.character(packageVersion("URD")), ", destiny ", as.character(packageVersion("destiny")),
      ", Matrix ", as.character(packageVersion("Matrix")))

S <- read_npz_genes_by_cells(file.path(INPUTS, "X_hvg_stored.npz"))   # genes x cells, values as stored
genes <- read_genes()
obs <- read_obs()
stopifnot(ncol(S) == nrow(obs), nrow(S) == length(genes), all(obs$cell == seq_len(nrow(obs)) - 1L))
cells <- paste0("c", obs$cell)
count <- as.matrix(S); rm(S)
dimnames(count) <- list(genes, cells)
meta <- data.frame(day = obs$day, start = obs$is_start, row.names = cells)
FATES <- c("Reprogrammed", "Failed")
stamp("expression ", nrow(count), " genes x ", ncol(count), " cells; start cells ", sum(obs$is_start),
      "; end cells ", paste(FATES, sapply(FATES, function(f) sum(obs$end == f)), sep = " = ", collapse = ", "))
if (nzchar(Sys.getenv("GATE1B_DRYRUN"))) { stamp("dry check of the inputs only: URD not called"); quit(save = "no") }

set.seed(0)
urd <- createURD(count.data = count, meta = meta, min.cells = 3, min.counts = 3, min.genes = 0)
rm(count); invisible(gc())
stamp("createURD: ", nrow(urd@logupx.data), " genes x ", ncol(urd@logupx.data), " cells kept")

urd <- calcDM(urd)
stamp("calcDM done: ", ncol(urd@dm@eigenvectors), " components stored")

root.cells <- cells[obs$is_start]
floods <- floodPseudotime(urd, root.cells = root.cells, n = 50, minimum.cells.flooded = 2, verbose = TRUE)
stamp("floodPseudotime done")
urd <- floodPseudotimeProcess(urd, floods, floods.name = "pseudotime")
pt <- urd@pseudotime[cells, "pseudotime"]
stamp("pseudotime: ", sum(!is.na(pt)), " of ", length(pt), " cells have one")

tip <- ifelse(obs$end %in% FATES & !is.na(pt), obs$end, NA_character_)
urd@group.ids[cells, "tip.clusters"] <- tip
stamp("tip cells used: ", paste(FATES, sapply(FATES, function(f) sum(tip %in% f)), sep = " = ", collapse = ", "),
      "; end cells without a pseudotime (not used as tip cells): ", sum(obs$end %in% FATES & is.na(pt)))

ptlogistic <- pseudotimeDetermineLogistic(urd, "pseudotime", optimal.cells.forward = 20, max.cells.back = 40,
                                          do.plot = FALSE)
biased.tm <- as.matrix(pseudotimeWeightTransitionMatrix(urd, "pseudotime", logistic.params = ptlogistic))
stamp("biased transition matrix: ", nrow(biased.tm), " x ", ncol(biased.tm))
walks <- simulateRandomWalksFromTips(urd, tip.group.id = "tip.clusters", root.cells = root.cells,
                                     transition.matrix = biased.tm, n.per.tip = 25000, root.visits = 1,
                                     max.steps = 5000, verbose = TRUE)
stamp("random walks done")
rm(biased.tm); invisible(gc())
urd <- processRandomWalksFromTips(urd, walks, verbose = FALSE)
stamp("processRandomWalksFromTips done")

vf <- urd@diff.data[cells, paste0("visitfreq.raw.", FATES)]
raw <- as.matrix(vf); raw[is.na(raw)] <- 0
tot <- rowSums(raw)
shares <- data.frame(cell = obs$cell,
                     Reprogrammed = ifelse(tot > 0, raw[, 1] / tot, NA_real_),
                     Failed = ifelse(tot > 0, raw[, 2] / tot, NA_real_),
                     raw_Reprogrammed = raw[, 1], raw_Failed = raw[, 2])
write.csv(shares, file.path(OUT, "shares.csv"), row.names = FALSE)
stamp("shares.csv written")

tryCatch({
  nwalk <- sapply(walks, function(w) c(walks = length(w), cut_at_max_steps = sum(vapply(w, is.null, TRUE))))
  info <- c(
    sprintf("shares: %d cells x 2 fates (+ 2 raw columns)", nrow(shares)),
    sprintf("cells without an estimate (no visit from either tip): %d", sum(tot == 0)),
    sprintf("cells without a pseudotime: %d", sum(is.na(pt))),
    sprintf("walks per tip (%s): %s; cut at max.steps: %s", paste(colnames(nwalk), collapse = " / "),
            paste(nwalk["walks", ], collapse = " / "), paste(nwalk["cut_at_max_steps", ], collapse = " / ")),
    sprintf("logistic x0 %.6g, k %.6g", ptlogistic$x0, ptlogistic$k),
    sprintf("elapsed in R: %.1f s", proc.time()[["elapsed"]] - t0))
  writeLines(info, file.path(OUT, "run_info.txt"))
  cat(info, sep = "\n")
  writeLines(capture.output(sessionInfo()), file.path(OUT, "run_sessionInfo.txt"))
}, error = function(e) cat("diagnostics failed (shares.csv is already written):", conditionMessage(e), "\n"))
