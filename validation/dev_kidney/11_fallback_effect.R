## Two-sided fallback vs current: kidney rep1 (truth's scale) and the 8 hgmm mixtures.
source("validation/dev_kidney/dev_load.R"); suppressPackageStartupMessages(library(Matrix)); options(width = 220)
p <- readRDS("validation/data/kidney/rep1_prep.rds"); cl <- p$cl
mt <- grepl("^mt-", rownames(p$X), ignore.case = TRUE); soup <- p$soup_counts / sum(p$soup_counts)
tot <- colSums(p$X); tot_nm <- colSums(p$X[!mt, ])
for (v in list(FALSE, "fallback")) {
  r <- suppressWarnings(estimate_rho_cluster(p$X, soup, cl, two_sided_fit = v)); d <- attr(r, "clusters")
  e_all <- setNames(as.numeric(r) * (1 - sum(soup[mt])) * tot / tot_nm, colnames(p$X))
  cj <- intersect(names(p$truth), names(e_all)); cj <- cj[is.finite(p$truth[cj])]; t <- p$truth[cj]; e <- e_all[cj]; k <- cl[cj]; w <- tot_nm[cj]
  per <- sapply(split(seq_along(t), k), function(j) c(rho = sum(e[j]*w[j])/sum(w[j]), truth = sum(t[j]*w[j])/sum(w[j]), n = length(j)))
  rel <- (per["rho",] - per["truth",]) / per["truth",]
  cat(sprintf("kidney rep1 %-9s borrowed %2d | median %.4f vs %.4f (%+.0f%%) | MAE %.4f | cl.err med %+.0f%% | >25%% off %.2f\n   %s\n",
    if (isFALSE(v)) "current" else v, sum(d$borrowed), median(e), median(t), 100*(median(e)-median(t))/median(t), mean(abs(e-t)), 100*median(rel),
    sum(per["n", abs(rel) > .25])/length(t), paste(sprintf("%s %.3f/%.3f", colnames(per), per["rho",], per["truth",]), collapse = "  ")))
}
for (ds in c("hgmm_1k_v3","hgmm_5k_v3","hgmm_10k_v3","hgmm_1k","hgmm_1k_v2","hgmm_6k","hgmm_12k","10k_hgmm_3p_nextgem_Chromium_X")) {
  x <- readRDS(file.path("validation/data", ds, "removal_inputs.rds")); s <- rowSums(x$empties); s <- s/sum(s); tt <- colSums(x$cells)
  own <- so <- numeric(ncol(x$cells))
  for (sp in unique(x$gene_sp)) { j <- x$cell_sp == sp; own[j] <- colSums(x$cells[x$gene_sp == sp, j, drop = FALSE]); so[j] <- 1 - sum(s[x$gene_sp == sp]) }
  truth <- pmin(1, (1 - own/tt)/so)
  out <- sapply(list(FALSE, "fallback"), function(v) { r <- as.numeric(suppressWarnings(estimate_rho_cluster(x$cells, s, x$clusters, two_sided_fit = v)))
    rel <- sapply(split(seq_along(r), x$clusters), function(j) (sum(r[j]*tt[j]) - sum(truth[j]*tt[j])) / sum(truth[j]*tt[j]))
    c(mae = mean(abs(r - truth)), med = (median(r) - median(truth))/median(truth), clmed = median(rel)) })
  cat(sprintf("%-31s MAE %.4f -> %.4f | per-cell median err %+.0f%% -> %+.0f%% | cluster err median %+.0f%% -> %+.0f%%\n", ds,
    out[1,1], out[1,2], 100*out[2,1], 100*out[2,2], 100*out[3,1], 100*out[3,2]))
}
