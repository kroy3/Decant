#!/usr/bin/env Rscript
## validation/diagnose_de_rho.R
## Objective D, step 1 (diagnosis only): what ambient_de() does with each
## sample's ambient fraction. For every cell type of a cached pseudobulk file
## (list with $pb = named list of genes x samples matrices and $empties = list
## of one-column soup totals, as written by validate_de_calibration.R and
## validate_de_leakage_t1d.R), records per sample: the single-sample fit and
## its identifiability diagnostics (estimate_rho_cluster, one cluster), the
## joint refinement and its variance, and whether the max_rho guard imputes it.
## Labels play no part (the soup is the condition-blind soup_eb()).
## Run: Rscript validation/diagnose_de_rho.R <pseudobulk.rds> <tag>
if (requireNamespace("pkgload", quietly = TRUE)) pkgload::load_all(".", quiet = TRUE) else library(Decant)
suppressPackageStartupMessages(library(Matrix)); options(width = 220)
args <- commandArgs(TRUE); P <- readRDS(args[1]); tag <- args[2]
rows <- list()
for (t in names(P$pb)) {
  Y <- as.matrix(P$pb[[t]]); storage.mode(Y) <- "double"
  EE <- if (!is.null(P$empties_by_type)) P$empties_by_type[[t]] else P$empties
  E <- lapply(EE, function(e) e[rownames(Y), , drop = FALSE])
  soup <- soup_eb(E)
  S <- ncol(Y)
  single <- lapply(seq_len(S), function(s) {
    r <- suppressWarnings(estimate_rho_cluster(Y[, s, drop = FALSE], soup$soup[, s], clusters = 1L))
    d <- attr(r, "clusters"); d$rho_single <- as.numeric(r)[1]; d })
  rho1 <- vapply(single, function(d) d$rho_single, 1)
  jr <- .joint_rho(Y, soup$soup, rho1)
  g <- .guard_rho(jr$rho, jr$var, 0.5)
  for (s in seq_len(S)) {
    d <- single[[s]]
    rows[[length(rows) + 1]] <- data.frame(tag = tag, cell_type = t, sample = colnames(Y)[s], umis = sum(Y[, s]),
      rho_single = rho1[s], single_ci_width = d$ci_width, single_rho_se = d$rho_se, single_n_absent = d$n_absent_genes,
      single_absent_soup = d$absent_soup_frac, single_cosine = d$cosine, single_low_power = d$low_power,
      single_implausible = d$implausible,
      rho_joint = jr$rho[s], var_joint = jr$var[s], sd_joint = sqrt(jr$var[s]),
      guard_imputed = g$imputed[s], rho_final = g$rho[s])
  }
}
res <- do.call(rbind, rows)
utils::write.csv(res, file.path("validation", "results", sprintf("de_rho_diagnosis_%s.csv", tag)), row.names = FALSE)
print(res[, c("cell_type", "sample", "rho_single", "single_ci_width", "single_cosine", "single_implausible",
              "rho_joint", "sd_joint", "guard_imputed", "rho_final")], digits = 3, row.names = FALSE)
