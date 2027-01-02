test_that("read_10x_counts + split_droplets round-trip", {
  set.seed(1)
  G <- 50; cells <- 30; empt <- 200
  cellm <- matrix(rpois(G * cells, 20), G)
  emptm <- matrix(rpois(G * empt, 0.5), G)
  raw <- methods::as(methods::as(cbind(cellm, emptm), "CsparseMatrix"), "generalMatrix")
  d <- tempfile(); dir.create(d)
  Matrix::writeMM(raw, file.path(d, "matrix.mtx"))
  bcs <- paste0("BC", seq_len(ncol(raw)))
  writeLines(bcs, file.path(d, "barcodes.tsv"))
  utils::write.table(data.frame(paste0("ENSG", 1:G), paste0("G", 1:G), "Gene Expression"),
                     file.path(d, "features.tsv"), sep = "\t", quote = FALSE,
                     row.names = FALSE, col.names = FALSE)
  x <- read_10x_counts(d)
  expect_equal(dim(x), dim(raw))
  expect_equal(rownames(x)[1], "ENSG1")

  sp <- split_droplets(x, cells = bcs[1:cells])
  expect_equal(ncol(sp$cells), cells)
  expect_true(all(colSums(sp$empties) <= 100 & colSums(sp$empties) >= 1))
  expect_error(split_droplets(x, cells = "nope"), "not found")
})

test_that("read_10x_counts reads gzipped matrix, feature and barcode files", {
  with_10x_fixture(function(d, raw) {
    expected <- read_10x_counts(d, feature_type = NULL)
    expect_equal(expected, raw)
    for (f in list.files(d, full.names = TRUE)) {
      con <- gzfile(paste0(f, ".gz"), "wb")
      writeBin(readBin(f, "raw", n = file.info(f)$size), con)
      close(con)
      unlink(f)
    }
    expect_equal(read_10x_counts(d, feature_type = NULL), expected)
  })
})

test_that("read_10x_counts accepts legacy two-column genes.tsv", {
  with_10x_fixture(function(d, raw) {
    expect_equal(read_10x_counts(d), raw)
  }, legacy = TRUE)
})

test_that("read_10x_counts reports missing input files", {
  with_10x_fixture(function(d, raw) {
    unlink(file.path(d, "features.tsv"))
    expect_error(read_10x_counts(d), "none of features\\.tsv/genes\\.tsv found")
  })
})

test_that("read_10x_counts rejects mismatched barcode counts", {
  with_10x_fixture(function(d, raw) {
    writeLines("BC1", file.path(d, "barcodes.tsv"))
    expect_error(read_10x_counts(d), "matrix dimensions do not match")
  })
})

test_that("read_10x_counts rejects mismatched feature counts", {
  with_10x_fixture(function(d, raw) {
    f <- file.path(d, "features.tsv")
    writeLines(readLines(f)[-3], f)
    expect_error(read_10x_counts(d), "matrix dimensions do not match")
  })
})

test_that("read_10x_counts filters only the requested feature type", {
  with_10x_fixture(function(d, raw) {
    expect_equal(read_10x_counts(d), raw[c(1, 3), , drop = FALSE])
    expect_equal(read_10x_counts(d, feature_type = "Antibody Capture"),
                 raw[2, , drop = FALSE])
    expect_equal(read_10x_counts(d, feature_type = NULL), raw)
  })
})

test_that("read_10x_counts makes repeated gene symbols unique", {
  with_10x_fixture(function(d, raw) {
    rownames(raw) <- c("shared", "marker", "shared.1")
    expect_equal(read_10x_counts(d, gene_column = 2, feature_type = NULL), raw)
    expect_equal(read_10x_counts(d, gene_column = 2), raw[c(1, 3), , drop = FALSE])
  })
})
