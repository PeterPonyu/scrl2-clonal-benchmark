# The R side of the pre-flight (benchmark/staged/preflight.py): the readers of benchmark/stageb/include/read_inputs.R
# that the R runners call (STEMNET's: read_ends, read_obs, read_npz_genes_by_cells, read_genes; Slingshot's: read_ends,
# read_obs, read_partition, read_pca), called on each folder of a list, with no tool loaded or run. One line per
# value: folder <TAB> key <TAB> value, a list's items separated by the unit separator (0x1F).
#   Rscript --vanilla benchmark/staged/preflight_reader.R <folder list> <stemnet|include>
# stemnet: also the expression matrix as STEMNET reads it (X_hvg_log1p.npz) and, where the folder's dataset has the
# native arm's exports (<native dir> on the list's line after a tab), X_expressed_log1p.npz and genes_expressed.txt as
# STEMNET's native pipeline reads them (BENCH_X_NPZ, BENCH_GENES).
args <- commandArgs(trailingOnly = TRUE)
ROOT <- "/home/zeyufu/Desktop/labs/active/scrl2-paper"
mode <- args[2]
# each runner's own library paths (STEMNET's run.R and Slingshot's run.R set these before reading anything)
LIB <- file.path(ROOT, "env", "bench-r", "library", if (mode == "stemnet") "stemnet" else "include")
.libPaths(c(LIB, .Library))
Sys.setenv(R_LIBS_USER = LIB)
US <- "\x1f"
out <- function(f, k, v) cat(f, "\t", k, "\t", paste(v, collapse = US), "\n", sep = "")
for (line in readLines(args[1])) {
  parts <- strsplit(line, "\t")[[1]]
  f <- parts[1]; native <- if (length(parts) > 1) parts[2] else ""
  Sys.setenv(BENCH_INPUTS = f, BENCH_PARTITION = file.path(f, "partition.csv"))
  res <- tryCatch({
    source(file.path(ROOT, "benchmark", "stageb", "include", "read_inputs.R"), local = TRUE)
    ends <- read_ends()
    obs <- read_obs()
    out(f, "ends", ends)
    out(f, "end_cells", vapply(ends, function(e) sum(obs$end == e), 0L))
    out(f, "cells", nrow(obs))
    out(f, "start", sum(obs$is_start))
    out(f, "root", which(obs$is_root) - 1L)
    tb <- table(obs$day)
    out(f, "days", paste0(names(tb), ":", as.integer(tb)))
    out(f, "genes", length(read_genes()))
    if (mode == "stemnet") {
      X <- read_npz_genes_by_cells(file.path(f, "X_hvg_log1p.npz"))
      out(f, "x_dims", dim(X))
      if (nzchar(native)) {
        N <- read_npz_genes_by_cells(file.path(native, "X_expressed_log1p.npz"))
        out(f, "native_dims", dim(N))
        out(f, "native_genes", length(readLines(file.path(native, "genes_expressed.txt"))))
      }
    } else {
      p <- read_partition()
      out(f, "partition", length(p))
      out(f, "partition_end_cells", vapply(ends, function(e) sum(p == e), 0L))
      out(f, "pca_dims", dim(read_pca()))
    }
    "ok"
  }, error = function(e) conditionMessage(e))
  if (!identical(res, "ok")) out(f, "error", gsub("[\t\n]", " ", res))
}
