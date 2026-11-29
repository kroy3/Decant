#!/usr/bin/env Rscript
## validation/de_pancreas_calibration.R
## The shuffled-label calibration of 3c (GSE273597 pancreas, acinar / ductal /
## alpha pseudobulks by donor) for ambient_de() and naive edgeR only: the same
## libraries, cell typing (marker_types), thresholds, donor pooling and
## shuffles (seed 7 per cell type) as validate_de_leakage_t1d.R, without the
## per-library Decant/SoupX/DecontX corrections, which these two tests do
## not use. Also writes the pseudobulks for diagnose_de_rho.R.
## Run from the repo root:
##   Rscript validation/de_pancreas_calibration.R [tag] [ambient_de args as name=value ...]
## Results: validation/results/de_pancreas_shuffles_<tag>.csv
if (requireNamespace("pkgload", quietly = TRUE)) pkgload::load_all(".", quiet = TRUE) else library(Decant)
suppressPackageStartupMessages({ library(Matrix); library(rhdf5) })
src <- readLines(file.path("validation", "validate_de_leakage_t1d.R"))
grab <- function(from, to) src[grep(from, src)[1]:(grep(to, src)[1] - 1)]
eval(parse(text = grab("^DIR <- file.path", "^## Optional argument")))
eval(parse(text = grab("^read_h5_gex <- function", "^process_lib <- function")))
eval(parse(text = grab("^edger_ql <- function", "^truth <- truth_sets")))
args <- commandArgs(TRUE); TAG <- if (length(args)) args[1] else "main"
EXTRA <- list(); for (a in args[-1]) { kv <- strsplit(a, "=")[[1]]; EXTRA[[kv[1]]] <- utils::type.convert(kv[2], as.is = TRUE) }

prep_lib <- function(lib) {
  cache <- file.path(DIR, paste0("pbraw_", lib, ".rds"))
  if (file.exists(cache)) return(readRDS(cache))
  d <- suppressWarnings(split_droplets(read_h5_gex(lib_file(lib)), cell_min_umi = 500))
  X <- d$cells[, Matrix::colSums(d$cells > 0) >= 300, drop = FALSE]; E <- d$empties; rm(d)
  ty <- marker_types(X)
  out <- list(raw = sapply(TYPES, function(t) Matrix::rowSums(X[, ty == t, drop = FALSE])),
              n = table(factor(ty, levels = c(names(MK), "unclear"))), soup = Matrix::rowSums(E))
  cat(lib, ": cells", ncol(X), "\n"); saveRDS(out, cache); invisible(gc()); out
}
libs <- LAB$library; P <- lapply(stats::setNames(libs, libs), prep_lib)
donors <- unique(LAB$donor)
pool <- function(field) lapply(stats::setNames(donors, donors), function(dn) {
  ls <- LAB$library[LAB$donor == dn]; x <- P[[ls[1]]][[field]]; for (l in ls[-1]) x <- x + P[[l]][[field]]; x })
D <- list(raw = pool("raw"), soup = pool("soup"), n = pool("n"))
cond <- stats::setNames(LAB$condition[match(donors, LAB$donor)], donors)
ctrl <- names(cond)[cond == "Control"]; case <- names(cond)[cond == "T1D"]
shuf <- list(); diag <- list(pb = list(), empties_by_type = list())
for (t in TYPES) {
  ds <- c(ctrl, case); ds <- ds[vapply(ds, function(dn) D$n[[dn]][t] >= MIN_CELLS, TRUE)]
  is_case <- ds %in% case
  Y <- sapply(ds, function(dn) D$raw[[dn]][, t])
  E <- lapply(ds, function(dn) Matrix::Matrix(D$soup[[dn]], ncol = 1, sparse = TRUE, dimnames = list(names(D$soup[[dn]]), NULL)))
  diag$pb[[t]] <- Y; diag$empties_by_type[[t]] <- E
  set.seed(7); n <- length(ds); k <- sum(is_case)
  for (j in 1:24) {
    g <- seq_len(n) %in% sample(n, k); dj <- cbind(1, as.numeric(g))
    rj <- suppressWarnings(do.call(ambient_de, c(list(Y, empties = E, design = dj, naive = FALSE), EXTRA)))
    nj <- edger_ql(Y, dj)
    shuf[[length(shuf) + 1]] <- data.frame(cell_type = t, shuffle = j, true_cases_in_arm = sum(is_case[g]),
      ambient_de_hits = sum(rj$FDR < 0.05), naive_hits = sum(nj < 0.05))
  }
}
S <- do.call(rbind, shuf)
saveRDS(diag, file.path(DIR, "pseudobulk_by_type.rds"))
utils::write.csv(S, file.path(OUT, sprintf("de_pancreas_shuffles_%s.csv", TAG)), row.names = FALSE)
print(stats::aggregate(cbind(ambient_de_shuffles_with_hit = ambient_de_hits > 0, ambient_de_max = ambient_de_hits,
                             naive_shuffles_with_hit = naive_hits > 0) ~ cell_type, S,
                       function(v) if (is.logical(v)) sum(v) else max(v)))
