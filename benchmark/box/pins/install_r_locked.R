# Box: installs an R library at exactly the versions of a lock (pins/<r-env>/r-lock.tsv), from source, as the laptop's
# libraries were built (conda-forge R and compilers, packages compiled from CRAN and Bioconductor 3.23 sources).
#   Rscript --vanilla install_r_locked.R <r-lock.tsv> <library> <download folder> [<source folder of the git package>]
#   Rscript --vanilla install_r_locked.R --dry-run <r-lock.tsv>      (prints the plan; no network, nothing written)
# Each tarball is fetched at its locked version: CRAN's current folder or its Archive; Bioconductor 3.23's software,
# annotation and experiment repositories, current or Archive. The tarballs form a local repository, so R's dependency
# resolution can only choose locked versions. A package locked from git (STEMNET) is installed from the given source
# folder, which setup_box.sh has checked file by file against the laptop's commit. The run ends with every installed
# version compared with the lock: a missing, extra or different package stops it with an error.
args <- commandArgs(trailingOnly = TRUE)
dry <- length(args) && args[1] == "--dry-run"
if (dry) args <- args[-1]
lockf <- args[1]
lock <- utils::read.delim(lockf, colClasses = "character")
stopifnot(identical(names(lock), c("package", "version", "source")))
cran <- "https://cloud.r-project.org/src/contrib"
bioc <- "https://bioconductor.org/packages/3.23"
urls_for <- function(p, v, src) {
  f <- sprintf("%s_%s.tar.gz", p, v)
  if (src == "CRAN") return(c(file.path(cran, f), file.path(cran, "Archive", p, f)))
  if (grepl("^Bioconductor", src))
    return(unlist(lapply(c("bioc", "data/annotation", "data/experiment"), function(r)
      c(file.path(bioc, r, "src/contrib", f), file.path(bioc, r, "src/contrib/Archive", p, f)))))
  character(0)
}
reg <- lock[!grepl("^git ", lock$source), ]
git <- lock[grepl("^git ", lock$source), ]
if (dry) {
  cat(sprintf("%s: %d packages (%s), %d from git (%s)\n", lockf, nrow(reg),
              paste(names(table(reg$source)), table(reg$source), sep = " ", collapse = ", "),
              nrow(git), paste(git$package, collapse = ", ")))
  for (i in seq_len(min(3, nrow(reg)))) cat("  e.g.", reg$package[i], reg$version[i], "->", urls_for(reg$package[i], reg$version[i], reg$source[i])[1], "\n")
  quit(save = "no", status = 0)
}
lib <- args[2]; dl <- args[3]; gitsrc <- if (length(args) >= 4) args[4] else NA
contrib <- file.path(dl, "src", "contrib")
dir.create(lib, recursive = TRUE, showWarnings = FALSE)
dir.create(contrib, recursive = TRUE, showWarnings = FALSE)
.libPaths(c(lib, .Library))
options(timeout = 3600)
cat("R", R.version.string, "| lib", lib, "| lock", lockf, "\n")
fetch <- function(p, v, src) {
  dest <- file.path(contrib, sprintf("%s_%s.tar.gz", p, v))
  if (file.exists(dest) && file.size(dest) > 0) return(TRUE)
  for (u in urls_for(p, v, src)) {
    ok <- tryCatch(utils::download.file(u, dest, mode = "wb", quiet = TRUE) == 0,
                   error = function(e) FALSE, warning = function(w) FALSE)
    if (ok && file.exists(dest) && file.size(dest) > 0) { cat("fetched", p, v, "from", u, "\n"); return(TRUE) }
    unlink(dest)
  }
  FALSE
}
miss <- character(0)
for (i in seq_len(nrow(reg))) if (!fetch(reg$package[i], reg$version[i], reg$source[i])) miss <- c(miss, reg$package[i])
if (length(miss)) stop("no source tarball at the locked version for: ", paste(miss, collapse = ", "))
tools::write_PACKAGES(contrib, type = "source")
repo <- paste0("file://", normalizePath(dl))
install.packages(reg$package, lib = lib, repos = repo, type = "source",
                 Ncpus = as.integer(Sys.getenv("R_NCPUS", "8")), dependencies = c("Depends", "Imports", "LinkingTo"))
for (i in seq_len(nrow(git))) {
  if (is.na(gitsrc) || !dir.exists(gitsrc)) stop("the git package ", git$package[i], " needs its checked source folder")
  install.packages(gitsrc, repos = NULL, type = "source", lib = lib)
}
ip <- installed.packages(lib)
have <- setNames(ip[, "Version"], rownames(ip))
bad <- lock$package[is.na(have[lock$package]) | have[lock$package] != lock$version]
extra <- setdiff(names(have), lock$package)
if (length(bad)) stop("not installed at the locked version: ",
                      paste(bad, have[bad], "!=", lock$version[match(bad, lock$package)], collapse = "; "))
if (length(extra)) stop("installed but not in the lock: ", paste(extra, collapse = ", "))
cat("library matches the lock:", nrow(lock), "packages\n")
