# A small deterministic 10x matrix with mixed feature types and repeated symbols.
with_10x_fixture <- function(fun, legacy = FALSE) {
  d <- tempfile("decant-10x-")
  dir.create(d)
  on.exit(unlink(d, recursive = TRUE), add = TRUE)
  ids <- c("ENSG1", "AB1", "ENSG2")
  bcs <- c("BC1", "BC2")
  raw <- Matrix::sparseMatrix(i = c(1, 3, 2), j = c(1, 1, 2), x = c(7, 2, 4),
                              dims = c(3, 2), dimnames = list(ids, bcs))
  Matrix::writeMM(raw, file.path(d, "matrix.mtx"))
  writeLines(bcs, file.path(d, "barcodes.tsv"))
  feats <- data.frame(ids, c("shared", "marker", "shared"),
                      c("Gene Expression", "Antibody Capture", "Gene Expression"))
  if (legacy) feats <- feats[, 1:2]
  utils::write.table(feats, file.path(d, if (legacy) "genes.tsv" else "features.tsv"),
                     sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
  fun(d, raw)
}
