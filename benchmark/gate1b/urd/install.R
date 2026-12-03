# Gate 1b, URD: one install attempt (notes/benchmark/GATE1B.md, fixed effort).
# A new library is built with the system R 4.5.2 from URD's declared requirements (DESCRIPTION Depends and Imports,
# each with its own Depends/Imports/LinkingTo; current CRAN and Bioconductor 3.22, the release for R 4.5), then URD at
# its last commit from the GitHub clone. Every system requirement of the tree is present on this machine (igraph's
# libxml2 and glpk are optional), so the system R is used, not the conda-forge one.
# One pin, needed before anything else (benchmark/gate1b/urd/fixes/01-smoother-cran-archive.txt): destiny imports
# smoother, which CRAN archived on 2025-12-19; its last release (1.3) is installed from CRAN's archive.
# Patches in benchmark/gate1b/urd/patches/*.patch (allowed fixes only) are applied to a copy of the clone.
# From attempt 2 on, the install runs in a clean environment (benchmark/gate1b/urd/fixes/02-clean-build-environment.txt):
#   env -i HOME=$HOME LANG=en_US.UTF-8 PATH=/usr/sbin:/usr/bin:/sbin:/bin GATE1B_LOCAL_CACHE=1 \
#     GATE1B_RPKG_CACHE=<tarball cache> /usr/bin/Rscript benchmark/gate1b/urd/install.R <attempt>
args <- commandArgs(trailingOnly = TRUE)
attempt <- as.integer(args[1])
ROOT <- "/home/zeyufu/Desktop/labs/active/scrl2-paper"
LIB <- file.path(ROOT, "env", "bench-r", "library", "urd")
SRC <- file.path(ROOT, "env", "bench-src", "urd", "src")
DL <- Sys.getenv("GATE1B_RPKG_CACHE", file.path(tempdir(), "rpkgs"))
if (dir.exists(LIB) && length(list.files(LIB))) stop("library ", LIB, " is not empty: a new attempt builds a new library")
dir.create(LIB, recursive = TRUE, showWarnings = FALSE); dir.create(DL, recursive = TRUE, showWarnings = FALSE)
.libPaths(c(LIB, .Library))
BIOC <- "3.22"
repos <- c(CRAN = "https://cloud.r-project.org",
           BioCsoft = sprintf("https://bioconductor.org/packages/%s/bioc", BIOC),
           BioCann = sprintf("https://bioconductor.org/packages/%s/data/annotation", BIOC),
           BioCexp = sprintf("https://bioconductor.org/packages/%s/data/experiment", BIOC))
# GATE1B_LOCAL_CACHE=1: the source tarballs an earlier attempt fetched from CRAN and Bioconductor 3.22 (kept in DL) are
# served as a local repository listed first, so the same files are not fetched again; anything else comes from the
# remote repositories as before.
if (nzchar(Sys.getenv("GATE1B_LOCAL_CACHE"))) {
  LR <- file.path(dirname(normalizePath(DL)), paste0(basename(DL), "_repo")); RC <- file.path(LR, "src", "contrib")
  unlink(LR, recursive = TRUE); dir.create(RC, recursive = TRUE)
  tb <- list.files(normalizePath(DL), pattern = "\\.tar\\.gz$", full.names = TRUE)
  stopifnot(all(file.symlink(tb, file.path(RC, basename(tb)))))
  tools::write_PACKAGES(RC, type = "source")
  repos <- c(cache = paste0("file://", LR), repos)
  cat("local cache of earlier downloads:", length(tb), "tarballs, served from", LR, "\n")
}
options(repos = repos, Ncpus = 6L, timeout = 3600)
Sys.setenv(MAKEFLAGS = "-j3")
DEPS <- c("Depends", "Imports", "LinkingTo")
cat("attempt", attempt, "| R", R.version.string, "| R.home", R.home(), "| lib", LIB, "| Bioconductor", BIOC, "\n")
cat("PATH:", Sys.getenv("PATH"), "\n")
cat("URD commit:", system2("git", c("-C", SRC, "rev-parse", "HEAD"), stdout = TRUE), "\n")

# The pin: smoother 1.3 (last CRAN release, from CRAN's archive) after its own requirement TTR.
install.packages("TTR", lib = LIB, dependencies = DEPS, destdir = DL)
sm <- file.path(DL, "smoother_1.3.tar.gz")
if (!file.exists(sm)) download.file("https://cloud.r-project.org/src/contrib/Archive/smoother/smoother_1.3.tar.gz", sm)
install.packages(sm, repos = NULL, type = "source", lib = LIB)
stopifnot("smoother" %in% rownames(installed.packages(LIB)))

desc <- read.dcf(file.path(SRC, "DESCRIPTION"))
fields <- intersect(c("Depends", "Imports", "LinkingTo"), colnames(desc))
deps <- trimws(gsub("\\(.*?\\)", "", unlist(strsplit(desc[1, fields], ","))))
base <- rownames(installed.packages(.Library, priority = "base"))
deps <- setdiff(deps[nzchar(deps)], c("R", base))
cat("declared requirements:", paste(deps, collapse = ", "), "\n")
install.packages(deps, lib = LIB, dependencies = DEPS, destdir = DL)
miss <- setdiff(deps, rownames(installed.packages(LIB)))
if (length(miss)) stop("declared requirements not installed: ", paste(miss, collapse = ", "))

pdir <- file.path(ROOT, "benchmark", "gate1b", "urd", "patches")
patches <- sort(list.files(pdir, pattern = "\\.patch$", full.names = TRUE))
build <- SRC
if (length(patches)) {
  build <- file.path(tempdir(), "URD"); unlink(build, recursive = TRUE)
  stopifnot(system2("cp", c("-r", SRC, build)) == 0)
  for (p in patches) { cat("applying", basename(p), "\n"); stopifnot(system2("git", c("-C", build, "apply", p)) == 0) }
}
install.packages(build, repos = NULL, type = "source", lib = LIB)
if (!"URD" %in% rownames(installed.packages(LIB))) stop("URD did not install")
suppressPackageStartupMessages(library(URD, lib.loc = LIB))
cat("URD", as.character(packageVersion("URD", lib.loc = LIB)), "installed and loads\n")
