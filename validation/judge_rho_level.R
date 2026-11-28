#!/usr/bin/env Rscript
## validation/judge_rho_level.R
## Applies preregistration/rho_level_deep_start.md: rho against the
## cross-species truth for start = "low" (current) and "deep" (candidate) on
## the five judge mixtures (and hgmm_100, reported only). Inputs and Seurat
## clusters are those of benchmark_removal_heldout.R.
## Run from the repo root: Rscript validation/judge_rho_level.R
## Results: validation/results/rho_level_judges*.csv
if (requireNamespace("pkgload", quietly = TRUE)) pkgload::load_all(".", quiet = TRUE) else library(Decant)
suppressPackageStartupMessages(library(Matrix)); options(width = 220)
sm <- readLines(file.path("validation", "benchmark_species_mixture.R"))
eval(parse(text = sm[grep("^seurat_clusters <- function", sm):(grep("^run_tools <- function", sm) - 1)]))
ho <- readLines(file.path("validation", "benchmark_removal_heldout.R"))
grab <- function(from, to) ho[grep(from, ho)[1]:(grep(to, ho)[1] - 1)]
eval(parse(text = grab("^URLS <- c\\(", "^SET <- Sys.getenv")))
CACHE <- file.path("validation", "data"); OUT <- file.path("validation", "results")
eval(parse(text = grab("^mtx_dir <- function", "^## per-gene retain/removal")))
eval(parse(text = grab("^inputs <- function", "^rows <- list\\(\\)")))

JUDGES <- c("hgmm_1k", "hgmm_1k_v2", "hgmm_6k", "hgmm_12k", "10k_hgmm_3p_nextgem_Chromium_X")
REPORT <- "hgmm_100"
rows <- list(); clrows <- list()
for (ds in c(JUDGES, REPORT)) {
  x <- inputs(ds)
  soup <- Matrix::rowSums(x$empties); soup <- soup / sum(soup); tot <- Matrix::colSums(x$cells)
  own <- so <- numeric(ncol(x$cells))
  for (sp in unique(x$gene_sp)) {
    j <- x$cell_sp == sp
    own[j] <- Matrix::colSums(x$cells[x$gene_sp == sp, j, drop = FALSE]); so[j] <- 1 - sum(soup[x$gene_sp == sp])
  }
  truth <- pmin(1, (1 - own / tot) / so)
  for (st in c("low", "deep")) {
    r <- suppressWarnings(estimate_rho_cluster(x$cells, soup, x$clusters, start = st))
    d <- attr(r, "clusters"); v <- as.numeric(r)
    cl <- split(seq_along(v), x$clusters)[as.character(d$cluster)]
    est_w <- sapply(cl, function(j) sum(v[j] * tot[j]) / sum(tot[j]))
    tru_w <- sapply(cl, function(j) sum(truth[j] * tot[j]) / sum(tot[j]))
    rel <- (est_w - tru_w) / tru_w
    clrows[[length(clrows) + 1]] <- data.frame(dataset = ds, start = st, cluster = d$cluster, cells = d$n_cells,
      n_absent = d$n_absent_genes, low_power = d$low_power, borrowed = d$borrowed, rho = est_w, truth = tru_w, rel_err = rel)
    rows[[length(rows) + 1]] <- data.frame(dataset = ds, judge = ds %in% JUDGES, start = st, cells = ncol(x$cells),
      clusters = nrow(d), borrowed = sum(d$borrowed), collapsed_low = NA,
      mae = mean(abs(v - truth)), median_cluster_rel_err = stats::median(rel),
      median_rho = stats::median(v), median_truth = stats::median(truth), per_cell_sd = stats::sd(v),
      spearman = if (stats::sd(v) > 0) stats::cor(v, truth, method = "spearman") else NA)
  }
  cat("==", ds, "\n"); print(do.call(rbind, rows[(length(rows) - 1):length(rows)]), digits = 3, row.names = FALSE)
  rm(x); invisible(gc())
}
res <- do.call(rbind, rows); cls <- do.call(rbind, clrows)
utils::write.csv(res, file.path(OUT, "rho_level_judges.csv"), row.names = FALSE)
utils::write.csv(cls, file.path(OUT, "rho_level_judges_clusters.csv"), row.names = FALSE)
cat("\n== clusters\n"); print(cls, digits = 3, row.names = FALSE)

## decision rule, as pre-registered
J <- res[res$judge, ]; lo <- J[J$start == "low", ]; dp <- J[J$start == "deep", ]
stopifnot(identical(lo$dataset, dp$dataset))
collapsed <- sapply(JUDGES, function(ds) any(cls$dataset == ds & cls$start == "low" & cls$low_power))
cat("\njudges with a collapsed (low-power) cluster under the current code:", sum(collapsed), "of", length(JUDGES), "\n")
if (!any(collapsed)) {
  cat("=> NOT TESTED on held-out data: no judge has a collapsed cluster. Not adopted.\n")
} else {
  c1 <- mean(dp$mae) < mean(lo$mae)
  c2 <- all(dp$mae <= 1.10 * lo$mae)
  c3 <- mean(abs(dp$median_cluster_rel_err)) <= mean(abs(lo$median_cluster_rel_err))
  cat(sprintf("1. mean MAE: current %.5f, candidate %.5f => %s\n", mean(lo$mae), mean(dp$mae), if (c1) "pass" else "FAIL"))
  cat(sprintf("2. worst MAE ratio candidate / current: %.3f (bar 1.10) => %s\n", max(dp$mae / lo$mae), if (c2) "pass" else "FAIL"))
  cat(sprintf("3. mean |median cluster rel. err|: current %.3f, candidate %.3f => %s\n",
              mean(abs(lo$median_cluster_rel_err)), mean(abs(dp$median_cluster_rel_err)), if (c3) "pass" else "FAIL"))
  cat(if (c1 && c2 && c3) "=> ADOPT (pending the guards on the final code)\n" else "=> NOT ADOPTED\n")
}
