#!/usr/bin/env Rscript
## validation/benchmark_medium_complexity.R
## The medium-complexity species mixture of Cargnelli et al. 2026 (GSE147203,
## sample MF179: human islets spiked with human Jurkat and mouse 32D cells),
## scored once as a report (preregistration/medium_complexity_report.md).
## Scored cells: the mouse 32D spike-ins. Run from the repo root:
##   Rscript validation/benchmark_medium_complexity.R
## Results: validation/results/medium_complexity_*.csv
if (requireNamespace("pkgload", quietly = TRUE)) pkgload::load_all(".", quiet = TRUE) else library(Decant)
suppressPackageStartupMessages(library(Matrix))
source(file.path("validation", "comparators.R"))
`%||%` <- function(a, b) if (is.null(a)) b else a
sm <- readLines(file.path("validation", "benchmark_species_mixture.R"))
eval(parse(text = sm[grep("^genome_of <- function", sm):(grep("^run_tools <- function", sm) - 1)]))

DIR <- file.path("validation", "data", "gse147203"); OUT <- file.path("validation", "results")
GEO <- "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM4228nnn/GSM4228200/suppl/"
h5 <- file.path(DIR, "GSM4228200_MF179_raw_gene_bc_matrices_h5.h5")
ann_f <- file.path(DIR, "MF179_annotation.tsv.gz")
dir.create(DIR, recursive = TRUE, showWarnings = FALSE)
if (!file.exists(h5)) utils::download.file(paste0(GEO, basename(h5)), h5, mode = "wb")
if (!file.exists(ann_f)) utils::download.file(paste0(GEO, "GSM4228200_MF179_CellAnnotation_final.tsv.gz"), ann_f, mode = "wb")

raw <- Seurat::Read10X_h5(h5)                     # Cell Ranger 2: one matrix per genome
if (is.list(raw)) raw <- do.call(rbind, raw[c("hg19", "mm10")])
colnames(raw) <- sub("-1$", "", colnames(raw))
## the shared scorer expects GRCh38_ / mm10_ prefixes; only the label changes
rownames(raw) <- sub("^hg19_", "GRCh38_", rownames(raw))
ann <- utils::read.delim(gzfile(ann_f))
cells_bc <- intersect(ann$barcode, colnames(raw))
tot_all <- Matrix::colSums(raw)
empt_bc <- setdiff(colnames(raw)[tot_all >= 1 & tot_all <= 100], cells_bc)
cells <- raw[, cells_bc]; empties <- raw[, empt_bc]; rm(raw); invisible(gc())
gsp <- ifelse(grepl("^GRCh38", rownames(cells)), "human", "mouse")
tr <- species_mix_truth(cells, empties, gsp)
keep <- !tr$doublet
cells <- cells[, keep]; tr <- tr[keep, ]
org <- stats::setNames(ann$org, ann$barcode)[colnames(cells)]
cat(sprintf("cells %d (annotated human %d, mouse %d; truth calls agree for %.3f), empties %d\n",
            ncol(cells), sum(org == "human"), sum(org == "mouse"), mean(tr$species == org), ncol(empties)))
cl <- seurat_clusters(cells, resolution = 0.1)
E1 <- Matrix::Matrix(Matrix::rowSums(empties), ncol = 1, sparse = TRUE, dimnames = list(rownames(cells), NULL))
mouse <- org == "mouse" & tr$species == "mouse"
tot <- Matrix::colSums(cells)

score_rho <- function(rho, label) {
  t <- tr$rho_true[mouse]; e <- rho[mouse]; w <- tot[mouse]; k <- cl[mouse]
  per <- do.call(rbind, lapply(split(seq_along(t), k), function(j) data.frame(cluster = k[j[1]], cells = length(j),
    rho = sum(e[j] * w[j]) / sum(w[j]), truth = sum(t[j] * w[j]) / sum(w[j]))))
  per$rel_err <- (per$rho - per$truth) / per$truth
  list(summary = data.frame(method = label, scored_cells = length(t), mae = mean(abs(e - t)),
    median_rho = stats::median(e), median_truth = stats::median(t),
    median_err = (stats::median(e) - stats::median(t)) / stats::median(t),
    median_cluster_rel_err = stats::median(per$rel_err), worst_cluster_rel_err = per$rel_err[which.max(abs(per$rel_err))],
    share_cells_over_25pct = sum(per$cells[abs(per$rel_err) > 0.25]) / length(t), per_cell_sd = stats::sd(e)),
    clusters = cbind(method = label, per))
}
rows <- list(); rhos <- list(); clus <- list()
for (m in c("Decant bayes_absent (default)", "Decant bayes_cell", "SoupX")) {
  t0 <- Sys.time()
  r <- switch(m, "Decant bayes_absent (default)" = run_decant(cells, E1, cl, "bayes_absent"),
              "Decant bayes_cell" = run_decant(cells, E1, cl, "bayes_cell"), SoupX = run_soupx(cells, empties, cl))
  secs <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  if (is.null(r$corrected)) { cat(m, ":", r$error %||% "not installed", "\n"); next }
  cm <- methods::as(methods::as(r$corrected, "CsparseMatrix"), "dgCMatrix"); dimnames(cm) <- dimnames(cells)
  sc <- retain_removal_scores(cells[, mouse], cm[, mouse], rep("mouse", sum(mouse)))
  rows[[m]] <- data.frame(method = m, retain = sc[["retain"]], removal = sc[["removal"]], seconds = secs)
  rr <- rep_len(as.numeric(r$rho), ncol(cells)); s <- score_rho(rr, m)
  rhos[[m]] <- s$summary; clus[[m]] <- s$clusters
}
res <- do.call(rbind, rows); rs <- do.call(rbind, rhos); cs <- do.call(rbind, clus)
dir.create(OUT, showWarnings = FALSE)
utils::write.csv(res, file.path(OUT, "medium_complexity_scores.csv"), row.names = FALSE)
utils::write.csv(rs, file.path(OUT, "medium_complexity_rho.csv"), row.names = FALSE)
utils::write.csv(cs, file.path(OUT, "medium_complexity_rho_clusters.csv"), row.names = FALSE)
print(res, digits = 4, row.names = FALSE); print(rs, digits = 3, row.names = FALSE); print(cs, digits = 3, row.names = FALSE)
