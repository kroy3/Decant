source("validation/dev_kidney/dev_load.R"); options(width = 200)
for (rm in c(0, 0.02, 0.05)) for (s in 1:2) {
  sim <- .gate_sim("stress", rm, s); soup <- ambient_global(sim$empty); cl <- quick_labels(sim$observed, k = length(sim$lysis_true), seed = s)
  for (tsf in c(FALSE, TRUE)) { d <- attr(suppressWarnings(estimate_rho_cluster(sim$observed, soup, cl, two_sided_fit = tsf)), "clusters")
    tr <- tapply(sim$rho_true, cl, mean)[as.character(d$cluster)]
    cat(sprintf("rho %.2f seed %d %-9s %s\n", rm, s, if (tsf) "two-sided" else "one-sided",
      paste(sprintf("[n%d %.3f/%.3f A%d sf%.2f%s]", d$n_cells, d$rho, tr, d$n_absent_genes, d$absent_soup_frac, ifelse(d$borrowed, "b", "")), collapse = " "))) }
}
