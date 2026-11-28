source("validation/dev_kidney/dev_load.R"); suppressPackageStartupMessages(library(Matrix)); options(width = 230)
p <- readRDS("validation/data/kidney/rep1_prep.rds"); cl <- p$cl
mt <- grepl("^mt-", rownames(p$X), ignore.case = TRUE)
ev <- function(X, soupc, lab, start = "low") {
  soup <- soupc / sum(soupc); tot <- colSums(X)
  r <- suppressWarnings(estimate_rho_cluster(X, soup, cl, start = start)); d <- attr(r, "clusters"); v <- setNames(as.numeric(r), colnames(X))
  cj <- intersect(names(p$truth), names(v)); cj <- cj[is.finite(p$truth[cj])]; t <- p$truth[cj]; e <- v[cj]; k <- cl[cj]; w <- tot[cj]
  per <- sapply(split(seq_along(t), k), function(j) c(rho = sum(e[j]*w[j])/sum(w[j]), truth = sum(t[j]*w[j])/sum(w[j]), n = length(j)))
  rel <- (per["rho",] - per["truth",]) / per["truth",]
  cat(sprintf("%-22s borrowed %2d | median rho %.4f truth %.4f (%+.0f%%) | MAE %.4f | median cluster err %+.0f%% worst %+.0f%% | >25%% off: %.2f\n",
    lab, sum(d$borrowed), median(e), median(t), 100*(median(e)-median(t))/median(t), mean(abs(e-t)), 100*median(rel), 100*rel[which.max(abs(rel))],
    sum(per["n", abs(rel) > 0.25]) / length(t)))
  d$truth <- per["truth", match(d$cluster, colnames(per))]
  print(d[, c("cluster","n_cells","rho","truth","n_absent_genes","absent_soup_frac","low_power","implausible","borrowed")], digits = 3, row.names = FALSE)
}
ev(p$X, p$soup_counts, "all genes (current)")
ev(p$X[!mt, ], p$soup_counts[!mt], "no mito genes")
ev(p$X[!mt, ], p$soup_counts[!mt], "no mito + deep", "deep")
