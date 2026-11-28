#!/usr/bin/env Rscript
## validation/check_tiny_cluster_guard_brain.R
## Re-runs the brain test of BENCHMARK 1i (GSE272082, six PFC libraries, the
## fixed marker labels of preregistration/real_tissue_removal.md) with the
## current code, for the two Decant rules only, to check the tiny-cluster
## guards on the case they were written for: NIH28's 9-cell microglia
## cluster, where bayes_absent called 17,543 genes absent.
##
## Per library and cluster it records the absence call three ways:
##   before - no information guard, no degeneracy cap (the 1i code);
##   guard  - information guard only (>= 50 informative genes);
##   now    - guard and cap, as decant() applies them.
## and re-scores microglia / oligodendrocytes / astrocytes with the scorer of
## benchmark_removal_real_tissue.R. Nothing here is tuned on these data.
## Run from the repo root: Rscript validation/check_tiny_cluster_guard_brain.R
## Results: validation/results/tiny_cluster_guard_brain_*.csv

if (requireNamespace("pkgload", quietly = TRUE)) pkgload::load_all(".", quiet = TRUE) else library(Decant)
suppressPackageStartupMessages({ library(Matrix); library(rhdf5) })
source(file.path("validation", "comparators.R"))

## data access, labels, truth sets and scorer, taken verbatim from the 1i script
src <- readLines(file.path("validation", "validate_de_region_leakage.R"))
grab <- function(lines, from, to) lines[grep(from, lines)[1]:(grep(to, lines)[1] - 1)]
eval(parse(text = grab(src, "^DIR <- file.path", "^DONORS <- list")))
eval(parse(text = grab(src, "^MK <- list", "^REF_TYPE <- ")))
eval(parse(text = grab(src, "^geo_file <- function", "^process_lib <- function")))
b1i <- readLines(file.path("validation", "benchmark_removal_real_tissue.R"))
eval(parse(text = grab(b1i, "^LIBS <- ", "^METHODS <- ")))
dir.create(DIR, recursive = TRUE, showWarnings = FALSE); dir.create(REF, recursive = TRUE, showWarnings = FALSE)
## builds darmanis_adult.rds on first use (downloads GSE67835)
MIN_CELLS <- 20; OUT <- file.path("validation", "results")
REF_TYPE <- c(microglia = "microglia", oligodendrocyte = "oligodendrocytes")
eval(parse(text = grab(src, "^truth_sets <- function", "^## ---------- per library")))
invisible(truth_sets())
eval(parse(text = grab(b1i, "^ref <- readRDS", "^rows <- list")))

calls <- list(); rows <- list()
for (s in LIBS) {
  raw <- read_h5_gex(geo_file(s, "raw"))
  bc <- as.vector(h5read(geo_file(s, "filtered"), "matrix/barcodes")); H5close()
  d <- split_droplets(raw, cells = bc); rm(raw)
  X <- d$cells[, Matrix::colSums(d$cells > 0) >= 300, drop = FALSE]
  soup_c <- Matrix::rowSums(d$empties); rm(d); invisible(gc())
  E1 <- Matrix::Matrix(soup_c, ncol = 1, sparse = TRUE, dimnames = list(rownames(X), NULL))
  ty <- marker_types(X); T_c <- Matrix::colSums(X); soup_p <- soup_c / sum(soup_c)
  ks <- sort(unique(ty))
  for (m in c("bayes_absent", "bayes_cell")) {
    r <- run_decant(X, E1, ty, m)
    if (is.null(r$corrected)) stop(s, " ", m, ": ", r$error)
    Y <- methods::as(r$corrected, "CsparseMatrix"); dimnames(Y) <- dimnames(X)
    stopifnot(max(Y - X) <= 1e-6)
    sc <- score(X, Y, ty, soup_p, T_c)
    if (!is.null(sc)) rows[[length(rows) + 1]] <- cbind(library = s, method = m, sc)
    if (m == "bayes_absent") {
      Xk <- sapply(ks, function(k) Matrix::rowSums(X[, ty == k, drop = FALSE]))
      A <- sapply(ks, function(k) sum(r$rho[ty == k] * T_c[ty == k]))
      post <- function(mg) sapply(seq_along(ks), function(i)
        as.numeric(.absence_posterior(Xk[, i], soup_p, A[i], sum(soup_c), min_info_genes = mg)))
      W0 <- post(0); Wg <- post(50)
      info <- sapply(seq_along(ks), function(i)
        attr(.absence_posterior(Xk[, i], soup_p, A[i], sum(soup_c), min_info_genes = 1e9), "fit")[["n_info"]])
      Wn <- .absence_degeneracy_cap(Wg, Xk, 0.10)
      calls[[length(calls) + 1]] <- data.frame(library = s, cluster = ks, cells = as.vector(table(ty)[ks]),
        n_info = info, absent_before = colSums(W0 > 0.5), absent_guard = colSums(Wg > 0.5),
        absent_now = colSums(Wn > 0.5))
    }
    rm(r, Y); invisible(gc())
  }
  cat(s, "done\n"); rm(X, E1); invisible(gc())
}

cl <- do.call(rbind, calls); res <- do.call(rbind, rows)
utils::write.csv(cl, file.path("validation", "results", "tiny_cluster_guard_brain_calls.csv"), row.names = FALSE)
utils::write.csv(res, file.path("validation", "results", "tiny_cluster_guard_brain_by_library.csv"), row.names = FALSE)
cat("\n== clusters where the call applied in any version\n")
print(cl[cl$absent_before > 0 | cl$absent_now > 0, ], row.names = FALSE)
agg <- stats::aggregate(cbind(foreign_removed, native_removed, doublet_level_kept) ~ type + method, res, mean)
cat("\n== mean over libraries (current code)\n"); print(agg[order(agg$type, agg$method), ], digits = 3, row.names = FALSE)
