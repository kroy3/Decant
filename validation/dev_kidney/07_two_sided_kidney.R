source("validation/dev_kidney/dev_load.R"); suppressPackageStartupMessages(library(Matrix))
p <- readRDS("validation/data/kidney/rep1_prep.rds"); cl <- p$cl
mt <- grepl("^mt-", rownames(p$X), ignore.case = TRUE); tot_all <- colSums(p$X); tot_nm <- colSums(p$X[!mt, ])
for (nomito in c(FALSE, TRUE)) {
  X <- if (nomito) p$X[!mt, ] else p$X; sc <- if (nomito) p$soup_counts[!mt] else p$soup_counts; soup <- sc/sum(sc); tot <- colSums(X)
  d <- attr(suppressWarnings(estimate_rho_cluster(X, soup, cl)), "clusters")
  conv <- if (nomito) 1 else (1 - sum(soup[mt]))
  tr <- sapply(d$cluster, function(k) { j <- intersect(names(cl)[cl == k], names(p$truth)); if (length(j) < 20) NA else sum(p$truth[j]*tot_nm[j])/sum(tot_nm[j]) })
  ## two-sided cluster rho on the truth's scale (cluster-level conversion)
  sc_nm <- sapply(d$cluster, function(k) { j <- cl == k; sum(tot[j]) / sum(tot_nm[j]) })
  r2 <- d$rho_two_sided * conv * sc_nm
  rel <- (r2 - tr) / tr
  cat(sprintf("nomito=%s two-sided: %s | median |err| %.0f%%\n", nomito, paste(sprintf("%s %.3f/%.3f", substr(d$cluster,1,5), r2, tr), collapse = "  "), 100*median(abs(rel), na.rm=TRUE)))
}
