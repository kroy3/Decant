source("validation/dev_kidney/dev_load.R"); suppressPackageStartupMessages(library(Matrix)); options(width = 230)
p <- readRDS("validation/data/kidney/rep1_prep.rds"); X <- p$X; cl <- p$cl
soup <- p$soup_counts / sum(p$soup_counts); tot <- colSums(X)
alpha <- 0.01; min_expected <- 5; floor_rho <- 0.005
ks <- sort(unique(cl)); Xk <- .cluster_sums(X, cl, ks)
e_all <- soup * sum(tot); so <- floor_rho * e_all >= min_expected & ppois(rowSums(Xk), floor_rho * e_all) < alpha
cat("soup-only genes dropped:", sum(so), "soup share", round(sum(soup[so]), 3), "\n")
if (any(so)) { soup[so] <- 0; soup <- soup / sum(soup) }
top <- order(soup, decreasing = TRUE)[1:200]
for (k in ks) {
  j <- cl == k; Xc <- Xk[, k]; e <- soup * sum(tot[j]); ok <- e > 0
  cj <- intersect(names(cl)[j], names(p$truth)); tr <- if (length(cj)) sum(p$truth[cj] * tot[cj]) / sum(tot[cj]) else NA
  r <- Xc / pmax(e, 1e-300)
  pw <- ok & e >= 20; if (sum(pw) < 50) pw <- ok & e >= quantile(e[ok], 0.5)
  rho0 <- max(sum(Xc[pw & r <= quantile(r[pw], 0.1)]) / sum(e[pw & r <= quantile(r[pw], 0.1)]), floor_rho)
  f <- .absent_fixed_point(Xc, e, ok, rho0, alpha, 100, FALSE, min_expected, overdispersed = TRUE)
  ## where do the soup's top-200 genes sit relative to the truth?
  rt <- r[top] / tr
  cat(sprintf("%-8s n=%5d truth %.3f | start %.4f -> own %.4f |A| %5d soupA %.3f phi %.2f | top200 soup genes: ratio/truth quartiles %.2f %.2f %.2f, share < 2x truth %.2f\n",
    k, sum(j), tr, rho0, f$rho, sum(f$A), sum(soup[f$A]), f$phi, quantile(rt, .25, na.rm=TRUE), median(rt, na.rm=TRUE), quantile(rt, .75, na.rm=TRUE), mean(rt < 2, na.rm=TRUE)))
}
