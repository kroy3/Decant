#!/usr/bin/env Rscript
## validation/trace_rho_fixed_point.R
## Diagnosis only (development data, hgmm 10k v3; inputs of
## benchmark_removal_heldout.R). Re-runs estimate_rho_cluster()'s pass-1
## fixed point per cluster, iteration by iteration, and records rho, the
## dispersion phi, the absent-set size, and how many genes each rule
## removes. Species labels are used ONLY to describe the genes the fixed
## point drops (truly absent = other-species genes); the estimator never
## sees them. Run: Rscript validation/trace_rho_fixed_point.R [dataset]
if (requireNamespace("pkgload", quietly = TRUE)) pkgload::load_all(".", quiet = TRUE) else library(Decant)
suppressPackageStartupMessages(library(Matrix)); options(width = 220)
## A second form traces the kidney development replicate on non-mitochondrial
## genes: Rscript validation/trace_rho_fixed_point.R kidney_rep1_nomito
## (needs validation/data/kidney/rep1_prep.rds; no gene-level truth there, so
## the species columns are NA).
ds <- commandArgs(TRUE)[1]; if (is.na(ds)) ds <- "hgmm_10k_v3"
if (ds == "kidney_rep1_nomito") {
  p <- readRDS(file.path("validation", "data", "kidney", "rep1_prep.rds"))
  mt <- grepl("^mt-", rownames(p$X), ignore.case = TRUE)
  x <- list(cells = p$X[!mt, ], empties = NULL, clusters = p$cl, gene_sp = NULL, cell_sp = NULL)
  soup <- p$soup_counts[!mt]
} else {
  x <- readRDS(file.path("validation", "data", ds, "removal_inputs.rds"))
  soup <- rowSums(x$empties)
}
soup <- soup / sum(soup); tot <- colSums(x$cells)
## same soup-only filter and defaults as estimate_rho_cluster()
alpha <- 0.01; min_expected <- 5; floor_rho <- 0.005; n_top <- 50; min_disp <- 50
ks <- sort(unique(x$clusters)); Xk <- .cluster_sums(x$cells, x$clusters, ks)
e_all <- soup * sum(tot)
so <- floor_rho * e_all >= min_expected & stats::ppois(rowSums(Xk), floor_rho * e_all) < alpha
if (any(so)) { soup[so] <- 0; soup <- soup / sum(soup) }
rows <- list()
for (i in seq_along(ks)) {
  j <- x$clusters == ks[i]; X <- Xk[, i]; e <- soup * sum(tot[j]); ok <- e > 0
  truly_absent <- if (is.null(x$gene_sp)) rep(NA, length(X)) else x$gene_sp != names(which.max(table(x$cell_sp[j])))
  r <- X / pmax(e, 1e-300); pw <- ok & e >= 4 * min_expected
  if (sum(pw) < 50) pw <- ok & e >= stats::quantile(e[ok], 0.5)
  lo <- pw & r <= stats::quantile(r[pw], 0.1); rho <- max(sum(X[lo]) / sum(e[lo]), floor_rho)
  top <- ok & e >= sort(e[ok], decreasing = TRUE)[min(n_top, sum(ok))]
  A <- rep(FALSE, length(X)); phi <- 0
  for (it in 1:100) {
    phi <- .lower_half_dispersion(X, e, A, rho, min_disp)
    n_disp <- sum(A & rho * e >= min_disp & X > 0)
    test_ok <- ok & (if (phi > 0) stats::pnbinom(X - 1, size = 1 / phi, mu = rho * e, lower.tail = FALSE) > alpha
                     else stats::ppois(X - 1, rho * e, lower.tail = FALSE) > alpha)
    covered <- rho * e >= min_expected
    new_A <- if (any(covered[ok])) test_ok & (covered | top) else test_ok
    if (!any(new_A)) new_A <- test_ok
    ta_cov <- truly_absent & ok & covered
    rows[[length(rows) + 1]] <- data.frame(cluster = ks[i], cells = sum(j), iter = it, rho = rho, phi = phi,
      genes_for_phi = n_disp, A = sum(new_A), A_truly_absent = sum(new_A & truly_absent),
      truly_absent_covered = sum(ta_cov), rejected_by_test = sum(ta_cov & !test_ok),
      not_covered_not_top = sum(truly_absent & ok & test_ok & !covered & !top))
    A <- new_A; new <- sum(X[A]) / sum(e[A])
    if (abs(new - rho) < 1e-8) break
    rho <- new
  }
}
tr <- do.call(rbind, rows)
dir.create(file.path("validation", "results"), showWarnings = FALSE)
utils::write.csv(tr, file.path("validation", "results", sprintf("trace_rho_fixed_point_%s.csv", ds)), row.names = FALSE)
for (k in ks) { t <- tr[tr$cluster == k, ]; print(t[unique(c(1:min(4, nrow(t)), nrow(t))), ], digits = 3, row.names = FALSE) }
