# Stage B: FateID 0.2.2 (CRAN) and Slingshot 2.20.0 (Bioconductor 3.23) into a new project-local library
# (notes/benchmark/B0_SOFTWARE.md). One attempt builds a new library; nothing in an existing library is changed.
#   PATH=env/bench-r-conda/include/bin:$PATH Rscript benchmark/stageb/install/r_include/install.R <attempt>
args <- commandArgs(trailingOnly = TRUE)
attempt <- as.integer(args[1])
ROOT <- "."
LIB <- file.path(ROOT, "env", "bench-r", "library", "include")
REC <- file.path(ROOT, "benchmark", "stageb", "install", "r_include")
if (dir.exists(LIB) && length(list.files(LIB))) stop("library ", LIB, " is not empty: a new attempt builds a new library")
dir.create(LIB, recursive = TRUE, showWarnings = FALSE)
.libPaths(c(LIB, .Library))
# CRAN as a dated snapshot (Posit Package Manager, 2026-11-24): it holds every CRAN version in library_lock.tsv,
# so a rebuild gets the same library. Live CRAN has moved on, and Bioconductor 3.23 refuses the newer versions.
# Set CRAN_REPO to use another repository.
options(repos = c(CRAN = Sys.getenv("CRAN_REPO", "https://packagemanager.posit.co/cran/2026-11-24")), Ncpus = 8L,
        timeout = 3600)
cat("attempt", attempt, "| R", R.version.string, "| R.home", R.home(), "| lib", LIB, "\n")

deps <- c("Depends", "Imports", "LinkingTo")
install.packages("FateID", lib = LIB, dependencies = deps)
install.packages("BiocManager", lib = LIB)
# Bioconductor 3.24 is now the release for R 4.6, so 3.23 has to be installed first; asking for 3.23 packages
# directly stops with "first downgrade ... packages".
BiocManager::install(version = "3.23", lib = LIB, update = FALSE, ask = FALSE)
BiocManager::install("slingshot", version = "3.23", lib = LIB, update = FALSE, ask = FALSE, dependencies = deps)
# Attempt 3: DelayedMatrixStats. Slingshot and TrajectoryUtils declare it under Suggests, which the default dependency
# set leaves out, but every run loads it: slingshot -> getLineages -> TrajectoryUtils::createClusterMST ->
# .rowstats_w -> loadNamespace("DelayedMatrixStats"). Attempt 2's run stopped there.
if (attempt >= 3) BiocManager::install("DelayedMatrixStats", version = "3.23", lib = LIB, update = FALSE, ask = FALSE,
                                      dependencies = deps)

ip <- installed.packages(LIB)
want <- c(FateID = "0.2.2", slingshot = "2.20.0")
if (attempt >= 3) want <- c(want, DelayedMatrixStats = as.character(packageVersion("DelayedMatrixStats", lib.loc = LIB)))
for (p in names(want)) {
  if (!p %in% rownames(ip)) stop(p, " did not install")
  if (ip[p, "Version"] != want[[p]]) stop(p, " is ", ip[p, "Version"], ", not ", want[[p]])
}
for (p in names(want)) suppressPackageStartupMessages(library(p, lib.loc = LIB, character.only = TRUE))
cat("loaded:", paste(names(want), sapply(names(want), function(p) as.character(packageVersion(p, lib.loc = LIB)))), "\n")
desc <- lapply(rownames(ip), function(p) packageDescription(p, lib.loc = LIB))
lock <- data.frame(package = rownames(ip), version = ip[, "Version"],
                   repository = vapply(desc, function(d) if (!is.null(d$Repository)) d$Repository else
                     if (!is.null(d$biocViews)) "Bioconductor 3.23" else "", ""), stringsAsFactors = FALSE)
write.table(lock, file.path(REC, "library_lock.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(REC, "library_lock_sessionInfo.txt"))
cat("done: attempt", attempt, "\n")
