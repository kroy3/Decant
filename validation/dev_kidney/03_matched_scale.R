source("validation/dev_kidney/dev_load.R"); suppressPackageStartupMessages(library(Matrix)); options(width = 230)
p <- readRDS("validation/data/kidney/rep1_prep.rds"); cl <- p$cl; X <- p$X
mt <- grepl("^mt-", rownames(X), ignore.case = TRUE)
soup <- p$soup_counts / sum(p$soup_counts); tot <- colSums(X); tot_nm <- colSums(X[!mt, ])
r <- estimate_rho_cluster(X, soup, cl); v <- setNames(as.numeric(r), colnames(X))
v_nm <- v * (1 - sum(soup[mt])) * tot / tot_nm   # ambient non-mito UMIs / cell non-mito UMIs
cj <- intersect(names(p$truth), names(v)); cj <- cj[is.finite(p$truth[cj])]; t <- p$truth[cj]; w <- tot_nm[cj]; k <- cl[cj]
for (nm in c("v", "v_nm")) { e <- get(nm)[cj]
  per <- sapply(split(seq_along(t), k), function(j) c(rho = sum(e[j]*w[j])/sum(w[j]), truth = sum(t[j]*w[j])/sum(w[j]), n = length(j)))
  rel <- (per["rho",] - per["truth",]) / per["truth",]
  cat(sprintf("%-5s median %.4f vs truth %.4f (%+.0f%%) | MAE %.4f | cluster err median %+.0f%% | >25%% off %.2f\n", nm, median(e), median(t),
    100*(median(e)-median(t))/median(t), mean(abs(e-t)), 100*median(rel), sum(per["n", abs(rel) > .25])/length(t)))
  print(round(rbind(per[1:2,], rel = rel), 3))
}
cat("mito share of cells by cluster:\n"); print(round(tapply(1 - tot_nm/tot, cl, median), 2))
