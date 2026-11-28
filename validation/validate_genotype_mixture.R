#!/usr/bin/env Rscript
## validation/validate_genotype_mixture.R
## Per-cell rho validation against genotype ground truth.
##
## Data: Janssen et al. (2023) Genome Biology 24:140, Zenodo 10.5281/zenodo.15006097.
## Each 10x channel pools kidney cells from CAST/EiJ (M. m. castaneus) with
## BL6 and 129S1 (M. m. domesticus). In CAST cells, reads carrying domesticus
## alleles at ~32k homozygous SNPs must be background, so the per-cell
## background fraction is measured, not modelled. Decant never sees the SNPs.
##
## Caveat: their estimate counts ALL background (ambient + barcode swapping /
## chimeras), while Decant models ambient only. The paper finds ambient is the
## majority, so expect Decant slightly BELOW truth on average, not above.
##
## Protocol: preregistration/kidney_genotype_protocol.md. rep1 is development;
## rep2 and rep3 are judges and are refused unless DECANT_KIDNEY_JUDGE=1 (set
## only once a candidate and its rule are committed); nuc2 and nuc3 are a
## separate secondary report.
## Run from the repo root:
##   Rscript validation/validate_genotype_mixture.R <replicate> [start]
## `start` is passed to estimate_rho_cluster() ("low", the default, or "deep").
## Needs zenodo.org, or validation/data/kidney/<replicate>/ unpacked by hand.

if (requireNamespace("pkgload", quietly = TRUE)) pkgload::load_all(".", quiet = TRUE) else library(Decant)
suppressPackageStartupMessages(library(Matrix))

RECORD <- "15006097"
CACHE  <- file.path("validation", "data", "kidney")
OUT    <- file.path("validation", "results")

## ---- fetch one replicate (curl: R's download timeout truncates large files) ----
fetch_rep <- function(rep) {
  dir <- file.path(CACHE, rep)
  if (dir.exists(dir) && length(list.files(dir, pattern = "raw_feature_bc_matrix\\.h5$", recursive = TRUE))) return(dir)
  dir.create(CACHE, showWarnings = FALSE, recursive = TRUE)
  zip <- file.path(CACHE, paste0(rep, ".zip"))
  url <- sprintf("https://zenodo.org/api/records/%s/files/%s.zip/content", RECORD, rep)
  if (!file.exists(zip)) stopifnot(system2("curl", c("-sL", "--retry", "4", "-o", shQuote(zip), shQuote(url))) == 0)
  utils::unzip(zip, exdir = CACHE); unlink(zip)
  dir
}

find1 <- function(dir, pattern) {
  f <- list.files(dir, pattern = pattern, recursive = TRUE, full.names = TRUE)
  if (!length(f)) stop("no file matching '", pattern, "' under ", dir, call. = FALSE)
  f[1]
}

## barcodes differ between Cell Ranger, Seurat (prefixes/suffixes) and the
## truth table; match on the 16-nt 10x barcode core
core <- function(x) sub(".*([ACGT]{16}).*", "\\1", x)

read_truth <- function(path) {
  x <- as.data.frame(readRDS(path))
  stats::setNames(x$contPerCell_binom, core(x$cell))
}

read_clusters <- function(path) {
  obj <- readRDS(path)
  md <- obj@meta.data
  col <- intersect(c("celltype", "cell_type", "CellType", "seurat_clusters"), names(md))
  cl <- if (length(col)) md[[col[1]]] else as.character(SeuratObject::Idents(obj))
  message("    clusters from: ", if (length(col)) col[1] else "Idents", " (", length(unique(cl)), " groups)")
  stats::setNames(as.character(cl), core(colnames(obj)))
}

## ---- one replicate: pre-registered metrics ----
run_rep <- function(rep, start = "low") {
  dir <- fetch_rep(rep)
  message("== ", rep, " (start = ", start, ")")
  raw <- Seurat::Read10X_h5(find1(dir, "raw_feature_bc_matrix\\.h5$"))
  if (is.list(raw)) raw <- raw[["Gene Expression"]]
  colnames(raw) <- core(colnames(raw))
  truth <- read_truth(find1(dir, "perCell_noMito_CAST_binom\\.RDS$"))
  cl_all <- read_clusters(find1(dir, "^seurat\\.RDS$"))
  cells <- intersect(names(cl_all), colnames(raw))
  sp <- split_droplets(raw, cells = cells); rm(raw); invisible(gc())
  X <- sp$cells; cl <- cl_all[colnames(X)]
  soup <- ambient_global(sp$empties)
  r <- suppressWarnings(estimate_rho_cluster(X, soup, cl, start = start))
  d <- attr(r, "clusters"); est <- stats::setNames(as.numeric(r), colnames(X))
  ## on the truth's scale (share of non-mitochondrial reads; protocol, amendment 1)
  mt <- grepl("^mt-", rownames(X), ignore.case = TRUE)
  tot_all <- Matrix::colSums(X); tot <- Matrix::colSums(X[!mt, , drop = FALSE])
  est <- est * (1 - sum(soup[mt])) * tot_all / pmax(tot, 1)
  common <- intersect(names(truth), names(est)); common <- common[is.finite(truth[common])]
  t <- truth[common]; e <- est[common]; k <- cl[common]; w <- tot[common]
  per <- do.call(rbind, lapply(split(seq_along(t), k), function(j) data.frame(
    cluster = k[j[1]], scored_cells = length(j), rho = sum(e[j] * w[j]) / sum(w[j]),
    truth = sum(t[j] * w[j]) / sum(w[j]))))
  per$rel_err <- (per$rho - per$truth) / per$truth
  per <- merge(per, d[, c("cluster", "n_cells", "n_absent_genes", "low_power", "implausible", "borrowed")],
               by = "cluster", all.x = TRUE)
  per$replicate <- rep; per$start <- start
  summ <- data.frame(replicate = rep, start = start, scored_cells = length(t), clusters = nrow(d),
    borrowed = sum(d$borrowed), low_power = sum(d$low_power),
    mae = mean(abs(e - t)), median_err = (stats::median(e) - stats::median(t)) / stats::median(t),
    median_rho = stats::median(e), median_truth = stats::median(t),
    median_cluster_rel_err = stats::median(per$rel_err), worst_cluster_rel_err = per$rel_err[which.max(abs(per$rel_err))],
    share_cells_over_25pct = sum(per$scored_cells[abs(per$rel_err) > 0.25]) / length(t),
    per_cell_sd = stats::sd(e), spearman = suppressWarnings(stats::cor(e, t, method = "spearman")))
  list(summary = summ, clusters = per)
}

main <- function(args) {
  if (!length(args)) stop("name one replicate (rep1 is development; see the protocol)", call. = FALSE)
  rep <- args[1]; start <- if (length(args) >= 2) args[2] else "low"
  if (rep %in% c("rep2", "rep3") && Sys.getenv("DECANT_KIDNEY_JUDGE") != "1")
    stop(rep, " is a judge: set DECANT_KIDNEY_JUDGE=1 only after a candidate is pre-registered", call. = FALSE)
  out <- run_rep(rep, start)
  dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
  tag <- sprintf("%s_%s", rep, start)
  utils::write.csv(out$summary, file.path(OUT, sprintf("genotype_mixture_%s.csv", tag)), row.names = FALSE)
  utils::write.csv(out$clusters, file.path(OUT, sprintf("genotype_mixture_%s_clusters.csv", tag)), row.names = FALSE)
  print(out$summary, digits = 3, row.names = FALSE); print(out$clusters, digits = 3, row.names = FALSE)
  invisible(out)
}

if (sys.nframe() == 0L) main(commandArgs(trailingOnly = TRUE))
