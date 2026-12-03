# Gate 1b: lock file of one tool's R library (package, version, source for every installed package) plus sessionInfo().
#   Rscript benchmark/gate1b/<tool>/lock.R <library> <out.tsv> <tool package> "<tool source: URL@commit>"
args <- commandArgs(trailingOnly = TRUE)
lib <- normalizePath(args[1]); out <- args[2]; pkg <- args[3]; pkg_src <- if (length(args) > 3) args[4] else NA
.libPaths(c(lib, .Library))
ip <- installed.packages(lib.loc = c(lib, .Library),
                         fields = c("Repository", "RemoteType", "RemoteUrl", "RemoteRef", "RemoteSha", "git_url",
                                    "git_last_commit", "Packaged", "Built"))
ip <- as.data.frame(ip, stringsAsFactors = FALSE)
src <- ifelse(!is.na(ip$RemoteType), paste0(ip$RemoteType, " ", ip$RemoteUrl, "@", ip$RemoteSha),
       ifelse(!is.na(ip$git_url), paste0("Bioconductor ", ip$git_url, "@", ip$git_last_commit),
       ifelse(!is.na(ip$Repository), ip$Repository,
       ifelse(ip$LibPath == .Library, "shipped with R", "local"))))
if (!is.na(pkg_src)) src[ip$Package == pkg & ip$LibPath == lib] <- pkg_src
lock <- data.frame(package = ip$Package, version = ip$Version, source = src,
                   library = ip$LibPath, built = ip$Built)
lock <- lock[order(lock$library != lib, tolower(lock$package)), ]
write.table(lock, out, sep = "\t", quote = FALSE, row.names = FALSE)
suppressPackageStartupMessages(library(pkg, character.only = TRUE))
si <- sub("\\.tsv$", "_sessionInfo.txt", out)
writeLines(c(capture.output(sessionInfo()), "", paste("R.home:", R.home()), paste("libPaths:", .libPaths())), si)
cat("wrote", out, "(", nrow(lock), "packages ) and", si, "\n")
