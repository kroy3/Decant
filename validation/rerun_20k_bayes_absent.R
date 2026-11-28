#!/usr/bin/env Rscript
## validation/rerun_20k_bayes_absent.R
## The 20k low-complexity mixture (1c) scored for the current default
## correction (bayes_absent) and bayes_cell, with the scorer and the cached
## inputs of benchmark_species_mixture.R (run that script first: it builds
## validation/data/species_mixture_20k/low_complexity_prep.rds).
if (requireNamespace("pkgload", quietly = TRUE)) pkgload::load_all(".", quiet = TRUE) else library(Decant)
suppressPackageStartupMessages(library(Matrix))
src <- readLines(file.path("validation", "benchmark_species_mixture.R"))
eval(parse(text = src[grep("^retain_removal_scores <- function|^genome_of <- function", src)[1]:(grep("^seurat_clusters <- function", src) - 1)]))
prep <- readRDS(file.path("validation", "data", "species_mixture_20k", "low_complexity_prep.rds"))
E1 <- Matrix::Matrix(Matrix::rowSums(prep$empties), ncol = 1, sparse = TRUE, dimnames = list(rownames(prep$cells), NULL))
rows <- lapply(c("bayes_absent", "bayes_cell"), function(m) {
  res <- suppressWarnings(decant(prep$cells, E1, clusters = prep$cl, correction = m))
  cm <- methods::as(res$corrected, "CsparseMatrix"); dimnames(cm) <- dimnames(prep$cells)
  sc <- retain_removal_scores(prep$cells, cm, prep$sp)
  data.frame(correction = m, retain = sc[["retain"]], removal = sc[["removal"]])
})
out <- do.call(rbind, rows); print(out, digits = 4, row.names = FALSE)
utils::write.csv(out, file.path("validation", "results", "species_mixture_20k_rerun.csv"), row.names = FALSE)
