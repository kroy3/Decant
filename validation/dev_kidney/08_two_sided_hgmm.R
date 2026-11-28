source("validation/dev_kidney/dev_load.R"); suppressPackageStartupMessages(library(Matrix))
for (ds in c("hgmm_1k_v3","hgmm_5k_v3","hgmm_10k_v3","hgmm_1k","hgmm_1k_v2","hgmm_6k","hgmm_12k","10k_hgmm_3p_nextgem_Chromium_X")) {
  x <- readRDS(file.path("validation/data", ds, "removal_inputs.rds"))
  soup <- rowSums(x$empties); soup <- soup/sum(soup); tot <- colSums(x$cells)
  own <- so <- numeric(ncol(x$cells))
  for (sp in unique(x$gene_sp)) { j <- x$cell_sp == sp; own[j] <- colSums(x$cells[x$gene_sp == sp, j, drop = FALSE]); so[j] <- 1 - sum(soup[x$gene_sp == sp]) }
  truth <- pmin(1, (1 - own/tot)/so)
  d <- attr(suppressWarnings(estimate_rho_cluster(x$cells, soup, x$clusters)), "clusters")
  tr <- sapply(d$cluster, function(k) { j <- x$clusters == k; sum(truth[j]*tot[j])/sum(tot[j]) })
  cat(sprintf("%-31s one-sided err med %+4.0f%% | two-sided err med %+4.0f%% | two-sided per cluster: %s\n", ds,
    100*median((d$rho - tr)/tr), 100*median((d$rho_two_sided - tr)/tr),
    paste(sprintf("%.3f/%.3f", d$rho_two_sided, tr), collapse = " ")))
}
