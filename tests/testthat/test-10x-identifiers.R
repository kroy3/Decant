# Both readers should agree with the matrix and names written to the fixture.
expect_10x_identifiers <- function(d, expected, gene_column = 1, feature_type = NULL) {
  expect_equal(read_10x_counts(d, gene_column = gene_column, feature_type = feature_type),
               expected)
  expect_warning(st <- read_10x_streaming(d, cells = colnames(expected),
                                          gene_column = gene_column,
                                          feature_type = feature_type),
                 "only 0 empty droplets")
  expect_equal(st$cells, expected)
  expect_identical(st$soup$genes, rownames(expected))
}

test_that("10x readers retain numeric feature IDs as text", {
  with_10x_fixture(function(d, raw) {
    writeLines(c("07157\tTP53\tGene Expression", "672\tmarker\tAntibody Capture",
                 "675\tBRCA2\tGene Expression"), file.path(d, "features.tsv"))
    rownames(raw) <- c("07157", "672", "675")
    expect_10x_identifiers(d, raw)
  })
})

test_that("10x readers retain leading zeros in barcodes", {
  with_10x_fixture(function(d, raw) {
    colnames(raw) <- c("0101", "0102")
    writeLines(colnames(raw), file.path(d, "barcodes.tsv"))
    expect_10x_identifiers(d, raw)
  })
})

test_that("10x readers retain the literal name NA", {
  with_10x_fixture(function(d, raw) {
    writeLines(c("ENSG1\tTP53\tGene Expression", "AB1\tNA\tAntibody Capture",
                 "ENSG2\tBRCA2\tGene Expression"), file.path(d, "features.tsv"))
    rownames(raw) <- c("TP53", "NA", "BRCA2")
    colnames(raw) <- c("NA", "BC2")
    writeLines(colnames(raw), file.path(d, "barcodes.tsv"))
    expect_10x_identifiers(d, raw, gene_column = 2)
  })
})

test_that("10x readers retain literal double quotes in names", {
  with_10x_fixture(function(d, raw) {
    writeLines(c('ENSG1\tTP"53\tGene Expression', "AB1\tmarker\tAntibody Capture",
                 "ENSG2\tBRCA2\tGene Expression"), file.path(d, "features.tsv"))
    rownames(raw) <- c('TP"53', "marker", "BRCA2")
    colnames(raw) <- c('BC"1', "BC2")
    writeLines(colnames(raw), file.path(d, "barcodes.tsv"))
    expect_10x_identifiers(d, raw, gene_column = 2)
    for (f in file.path(d, c("features.tsv", "barcodes.tsv"))) {
      con <- gzfile(paste0(f, ".gz"), "wb")
      writeBin(readBin(f, "raw", n = file.info(f)$size), con)
      close(con)
      unlink(f)
    }
    expect_10x_identifiers(d, raw, gene_column = 2)
  })
})

test_that("10x readers make symbols unique before filtering feature types", {
  with_10x_fixture(function(d, raw) {
    writeLines(c("ENSG1\tother\tGene Expression", "AB1\tshared\tAntibody Capture",
                 "ENSG2\tshared\tGene Expression"), file.path(d, "features.tsv"))
    rownames(raw) <- c("other", "shared", "shared.1")
    expect_10x_identifiers(d, raw, gene_column = 2)
    expect_10x_identifiers(d, raw[c(1, 3), , drop = FALSE], gene_column = 2,
                          feature_type = "Gene Expression")
    expect_10x_identifiers(d, raw[2, , drop = FALSE], gene_column = 2,
                          feature_type = "Antibody Capture")
  })
})
