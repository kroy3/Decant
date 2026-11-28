#!/usr/bin/env Rscript
## validation/check_borrowed_percell_rho.R
## Measures what preregistration/borrowed_percell_rho.md fixes in advance:
## per-cell rho in clusters that borrow rho, against the cross-species truth,
## for the current code and the two candidates (rescale, flat), on hgmm 1k,
## 5k and 10k v3 (judge: 5k). Inputs and clusters are those of
## benchmark_removal_heldout.R (cached in validation/data/<ds>/removal_inputs.rds).
## Run from the repo root: Rscript validation/check_borrowed_percell_rho.R
## Results: validation/results/borrowed_percell_rho_*.csv

if (requireNamespace("pkgload", quietly = TRUE)) pkgload::load_all(".", quiet = TRUE) else library(Decant)
suppressPackageStartupMessages(library(Matrix))

## input builders, taken verbatim from benchmark_removal_heldout.R
sm <- readLines(file.path("validation", "benchmark_species_mixture.R"))
eval(parse(text = sm[grep("^seurat_clusters <- function", sm):(grep("^run_tools <- function", sm) - 1)]))
ho <- readLines(file.path("validation", "benchmark_removal_heldout.R"))
grab <- function(from, to) ho[grep(from, ho)[1]:(grep(to, ho)[1] - 1)]
eval(parse(text = grab("^URLS <- c\\(", "^SET <- Sys.getenv")))
CACHE <- file.path("validation", "data"); OUT <- file.path("validation", "results")
eval(parse(text = grab("^mtx_dir <- function", "^## per-gene retain/removal")))
eval(parse(text = grab("^inputs <- function", "^rows <- list\\(\\)")))
BASE <- "https://cf.10xgenomics.com/samples/cell-exp/3.0.0/%s/%s_%s_feature_bc_matrix.tar.gz"

DATASETS <- c("hgmm_1k_v3", "hgmm_5k_v3", "hgmm_10k_v3"); JUDGE <- "hgmm_5k_v3"
spearman <- function(a, b) if (length(a) > 2 && stats::sd(a) > 0 && stats::sd(b) > 0) stats::cor(a, b, method = "spearman") else NA_real_

per_cl <- list(); per_ds <- list()
for (ds in DATASETS) {
  dir.create(CACHE, recursive = TRUE, showWarnings = FALSE)
  for (k in c("raw", "filtered")) {
    tgz <- file.path(CACHE, sprintf("%s_%s_feature_bc_matrix.tar.gz", ds, k))
    if (!file.exists(file.path(CACHE, ds, "removal_inputs.rds")) && !file.exists(tgz))
      utils::download.file(sprintf(BASE, ds, ds, k), tgz, mode = "wb", quiet = TRUE)
  }
  x <- inputs(ds)
  soup_c <- Matrix::rowSums(x$empties)
  ## per-cell truth (benchmark_species_mixture_rho.R)
  ## for a cell of species s: other-species share of its UMIs over the
  ## other-species share of the soup
  sps <- sort(unique(x$gene_sp))
  tot <- Matrix::colSums(x$cells)
  own <- numeric(ncol(x$cells)); soup_other <- numeric(ncol(x$cells))
  for (sp in sps) {
    j <- x$cell_sp == sp
    own[j] <- Matrix::colSums(x$cells[x$gene_sp == sp, j, drop = FALSE])
    soup_other[j] <- 1 - sum(soup_c[x$gene_sp == sp]) / sum(soup_c)
  }
  truth <- pmin(1, (1 - own / tot) / soup_other)

  r <- estimate_rho_cluster(x$cells, soup_c / sum(soup_c), x$clusters)
  d <- attr(r, "clusters"); cur <- as.numeric(r)
  resc <- flat <- cur
  for (i in which(d$borrowed & !d$implausible)) {
    j <- x$clusters == d$cluster[i]
    m <- sum(cur[j] * tot[j]) / sum(tot[j])
    resc[j] <- pmin(cur[j] * d$rho[i] / m, 0.99)
    flat[j] <- d$rho[i]
  }
  bj <- x$clusters %in% d$cluster[d$borrowed]
  for (i in which(d$borrowed)) {
    j <- x$clusters == d$cluster[i]
    per_cl[[length(per_cl) + 1]] <- data.frame(dataset = ds, cluster = d$cluster[i], cells = sum(j),
      implausible = d$implausible[i], borrowed_rho = d$rho[i], truth_mean = mean(truth[j]),
      current_mean = mean(cur[j]), spearman_current = spearman(cur[j], truth[j]),
      mae_current = mean(abs(cur[j] - truth[j])), mae_rescale = mean(abs(resc[j] - truth[j])),
      mae_flat = mean(abs(flat[j] - truth[j])))
  }
  per_ds[[ds]] <- data.frame(dataset = ds, cells = ncol(x$cells), clusters = nrow(d), borrowed = sum(d$borrowed),
    truth_median = stats::median(truth), median_current = stats::median(cur),
    spearman_all_current = spearman(cur, truth), spearman_all_rescale = spearman(resc, truth),
    spearman_all_flat = spearman(flat, truth),
    mae_borrowed_current = if (any(bj)) mean(abs(cur[bj] - truth[bj])) else NA,
    mae_borrowed_rescale = if (any(bj)) mean(abs(resc[bj] - truth[bj])) else NA,
    mae_borrowed_flat = if (any(bj)) mean(abs(flat[bj] - truth[bj])) else NA)
  cat("==", ds, "\n"); print(per_ds[[ds]], digits = 3, row.names = FALSE)
  rm(x, r); invisible(gc())
}
cl <- do.call(rbind, per_cl); ds <- do.call(rbind, per_ds)
utils::write.csv(cl, file.path(OUT, "borrowed_percell_rho_clusters.csv"), row.names = FALSE)
utils::write.csv(ds, file.path(OUT, "borrowed_percell_rho_datasets.csv"), row.names = FALSE)
cat("\n== borrowed clusters\n"); print(cl, digits = 3, row.names = FALSE)

## decision rule, as pre-registered
judge <- if (any(cl$dataset == JUDGE & !cl$implausible)) JUDGE else "hgmm_10k_v3"
jc <- cl[cl$dataset == judge & !cl$implausible & !is.na(cl$spearman_current), ]
S <- if (nrow(jc)) sum(jc$spearman_current * jc$cells) / sum(jc$cells) else NA
cand <- if (is.na(S)) NA else if (S >= 0.3) "rescale" else "flat"
jd <- ds[ds$dataset == judge, ]
cat(sprintf("\njudge %s%s: S = %.3f => candidate %s\n", judge, if (judge != JUDGE) " (development data)" else "", S, cand))
if (!is.na(cand)) {
  mae_ok <- jd[[paste0("mae_borrowed_", cand)]] < jd$mae_borrowed_current
  sp_ok <- jd[[paste0("spearman_all_", cand)]] >= jd$spearman_all_current - 0.02
  cat(sprintf("  MAE over borrowed cells: current %.4f, %s %.4f => %s\n", jd$mae_borrowed_current, cand,
              jd[[paste0("mae_borrowed_", cand)]], if (mae_ok) "pass" else "FAIL"))
  cat(sprintf("  all-cell Spearman: current %.3f, %s %.3f => %s\n", jd$spearman_all_current, cand,
              jd[[paste0("spearman_all_", cand)]], if (sp_ok) "pass" else "FAIL"))
  cat("  remaining criteria (gate_rho, tests, PBMC median 0.05-0.08) are checked after the code change\n")
}
