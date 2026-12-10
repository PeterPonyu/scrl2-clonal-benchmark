# Gate 1b, STEMNET: one install attempt (notes/benchmark/GATE1B.md, fixed effort).
# A new library is built from STEMNET's declared requirements (DESCRIPTION: Depends, Imports, LinkingTo, each with its
# own Depends/Imports/LinkingTo, from CRAN at current versions), then STEMNET at its last commit from the EMBL archive
# clone. Patches listed in benchmark/gate1b/stemnet/patches/ (none unless a fix was needed) are applied to a copy first.
#   PATH=env/bench-r-conda/stemnet/bin:$PATH Rscript benchmark/gate1b/stemnet/install.R <attempt>
args <- commandArgs(trailingOnly = TRUE)
attempt <- as.integer(args[1])
ROOT <- "."
LIB <- file.path(ROOT, "env", "bench-r", "library", "stemnet")
SRC <- file.path(ROOT, "env", "bench-src", "stemnet", "src")
DL <- Sys.getenv("GATE1B_RPKG_CACHE", file.path(tempdir(), "rpkgs"))
if (dir.exists(LIB) && length(list.files(LIB))) stop("library ", LIB, " is not empty: a new attempt builds a new library")
dir.create(LIB, recursive = TRUE, showWarnings = FALSE); dir.create(DL, recursive = TRUE, showWarnings = FALSE)
.libPaths(c(LIB, .Library))
# CRAN as a dated snapshot (Posit Package Manager, 2026-11-24): it holds every CRAN version in library_lock.tsv,
# so a rebuild gets the same library. Live CRAN has moved on, and Bioconductor 3.23 refuses the newer versions.
# Set CRAN_REPO to use another repository.
options(repos = c(CRAN = Sys.getenv("CRAN_REPO", "https://packagemanager.posit.co/cran/2026-11-24")), Ncpus = 8L,
        timeout = 3600)
cat("attempt", attempt, "| R", R.version.string, "| R.home", R.home(), "| lib", LIB, "\n")
cat("STEMNET commit:", system2("git", c("-C", SRC, "rev-parse", "HEAD"), stdout = TRUE), "\n")

desc <- read.dcf(file.path(SRC, "DESCRIPTION"))
fields <- intersect(c("Depends", "Imports", "LinkingTo"), colnames(desc))
deps <- trimws(gsub("\\(.*?\\)", "", unlist(strsplit(desc[1, fields], ","))))
base <- rownames(installed.packages(.Library, priority = "base"))
deps <- setdiff(deps[nzchar(deps)], c("R", base))
cat("declared requirements:", paste(deps, collapse = ", "), "\n")

install.packages(deps, lib = LIB, dependencies = c("Depends", "Imports", "LinkingTo"), destdir = DL)
miss <- setdiff(deps, rownames(installed.packages(LIB)))
if (length(miss)) stop("declared requirements not installed: ", paste(miss, collapse = ", "))

# Patches (allowed fixes only), applied to a copy of the clone so the clone stays at the archive's commit.
pdir <- file.path(ROOT, "benchmark", "gate1b", "stemnet", "patches")
patches <- sort(list.files(pdir, pattern = "\\.patch$", full.names = TRUE))
build <- SRC
if (length(patches)) {
  build <- file.path(tempdir(), "STEMNET"); unlink(build, recursive = TRUE)
  stopifnot(system2("cp", c("-r", SRC, build)) == 0)
  for (p in patches) { cat("applying", basename(p), "\n"); stopifnot(system2("git", c("-C", build, "apply", p)) == 0) }
}
install.packages(build, repos = NULL, type = "source", lib = LIB)
if (!"STEMNET" %in% rownames(installed.packages(LIB))) stop("STEMNET did not install")
suppressPackageStartupMessages(library(STEMNET, lib.loc = LIB))
cat("STEMNET", as.character(packageVersion("STEMNET", lib.loc = LIB)), "installed and loads\n")
