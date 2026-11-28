source("validation/dev_kidney/dev_load.R"); suppressPackageStartupMessages(library(Matrix))
p <- readRDS("validation/data/kidney/rep1_prep.rds"); cl <- p$cl
mt <- grepl("^mt-", rownames(p$X), ignore.case = TRUE); tot_all <- colSums(p$X)
for (nomito in c(FALSE, TRUE)) for (pf in c(0, 0.05, 0.1, 0.2, 0.4)) {
  X <- if (nomito) p$X[!mt, ] else p$X; sc <- if (nomito) p$soup_counts[!mt] else p$soup_counts
  soup <- sc / sum(sc); tot <- colSums(X)
  r <- suppressWarnings(estimate_rho_cluster(X, soup, cl, phi_floor = pf)); d <- attr(r, "clusters"); v <- setNames(as.numeric(r), colnames(X))
  if (!nomito) v <- v * (1 - sum(soup[mt])) * tot_all / colSums(p$X[!mt, ])   # truth's scale
  cj <- intersect(names(p$truth), names(v)); cj <- cj[is.finite(p$truth[cj])]; t <- p$truth[cj]; e <- v[cj]; k <- cl[cj]; w <- colSums(p$X[!mt, cj])
  per <- sapply(split(seq_along(t), k), function(j) c(rho = sum(e[j]*w[j])/sum(w[j]), truth = sum(t[j]*w[j])/sum(w[j]), n = length(j)))
  rel <- (per["rho",] - per["truth",]) / per["truth",]
  cat(sprintf("nomito=%-5s floor=%.2f | borrowed %2d impl %d | median %.4f vs %.4f (%+4.0f%%) | MAE %.4f | cl.err med %+4.0f%% | >25%% off %.2f | %s\n",
    nomito, pf, sum(d$borrowed), sum(d$implausible), median(e), median(t), 100*(median(e)-median(t))/median(t), mean(abs(e-t)), 100*median(rel),
    sum(per["n", abs(rel) > .25])/length(t), paste(sprintf("%s%+.0f", substr(colnames(per),1,4), 100*rel), collapse=" ")))
}
