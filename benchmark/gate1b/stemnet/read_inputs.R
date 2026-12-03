# Gate 1b, shared inputs read in base R (notes/benchmark/GATE1B.md): the scipy CSR .npz files are read directly
# (data, indices, indptr, shape), with no Python step and no derived copy on disk. obs.csv is read without its clone
# column, which is dropped at read time (colClasses "NULL") and never enters the session.

INPUTS <- file.path(ROOT, "results", "benchmark", "gate1b", "inputs", "celltag")

read_npy <- function(path) {
  con <- file(path, "rb"); on.exit(close(con))
  magic <- readBin(con, "raw", 6)
  stopifnot(identical(magic, as.raw(c(0x93, charToRaw("NUMPY")))))
  ver <- readBin(con, "integer", 2, size = 1, signed = FALSE)
  hlen <- if (ver[1] == 1) readBin(con, "integer", 1, size = 2, signed = FALSE, endian = "little") else
    readBin(con, "integer", 1, size = 4, endian = "little")
  hdr <- rawToChar(readBin(con, "raw", hlen))
  descr <- sub(".*'descr': *'([^']+)'.*", "\\1", hdr)
  stopifnot(grepl("'fortran_order': *False", hdr))
  dims <- as.numeric(strsplit(gsub(" ", "", sub(".*'shape': *\\(([^)]*)\\).*", "\\1", hdr)), ",")[[1]])
  n <- if (length(dims) == 0) 1 else prod(dims)
  switch(descr,
         "<f4" = readBin(con, "double", n, size = 4, endian = "little"),
         "<f8" = readBin(con, "double", n, size = 8, endian = "little"),
         "<i4" = readBin(con, "integer", n, size = 4, endian = "little"),
         "<i8" = readBin(con, "integer", n, size = 8, endian = "little"),
         "|S3" = rawToChar(readBin(con, "raw", 3)),
         stop("unhandled dtype ", descr))
}

# A cells x genes CSR matrix saved by scipy.sparse.save_npz, returned as a genes x cells dgCMatrix (CSR = CSC of the
# transpose, so no copy is reordered).
read_npz_genes_by_cells <- function(path) {
  td <- tempfile("npz"); dir.create(td); on.exit(unlink(td, recursive = TRUE))
  utils::unzip(path, exdir = td)
  stopifnot(read_npy(file.path(td, "format.npy")) == "csr")
  shape <- read_npy(file.path(td, "shape.npy"))
  Matrix::sparseMatrix(i = read_npy(file.path(td, "indices.npy")) + 1L, p = read_npy(file.path(td, "indptr.npy")),
                       x = read_npy(file.path(td, "data.npy")), dims = c(shape[2], shape[1]), index1 = TRUE)
}

read_obs <- function() {
  hdr <- names(utils::read.csv(file.path(INPUTS, "obs.csv"), nrows = 1))
  cls <- ifelse(hdr == "clone", "NULL", NA)   # the clone column is not read
  obs <- utils::read.csv(file.path(INPUTS, "obs.csv"), colClasses = cls, stringsAsFactors = FALSE)
  stopifnot(!("clone" %in% names(obs)))
  obs$is_start <- obs$is_start %in% c("True", "TRUE", TRUE)
  obs$is_root <- obs$is_root %in% c("True", "TRUE", TRUE)
  obs$end[is.na(obs$end)] <- ""
  obs
}

read_genes <- function() readLines(file.path(INPUTS, "genes_hvg.txt"))
