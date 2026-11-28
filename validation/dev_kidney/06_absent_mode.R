source("validation/dev_kidney/dev_load.R"); suppressPackageStartupMessages(library(Matrix))
p <- readRDS("validation/data/kidney/rep1_prep.rds"); cl <- p$cl
mt <- grepl("^mt-", rownames(p$X), ignore.case = TRUE); X <- p$X[!mt, ]; soup <- p$soup_counts[!mt]; soup <- soup/sum(soup); tot <- colSums(X)
ks <- sort(unique(cl)); Xk <- .cluster_sums(X, cl, ks)
cat("log2(count / (truth * soup expectation)) among genes expecting >= 10 counts at the truth; an absent group would pile up near 0\n")
br <- c(-Inf, -2, -1, -0.5, 0.5, 1, 2, 3, 5, Inf)
for (k in ks) {
  cj <- intersect(names(cl)[cl == k], names(p$truth)); if (length(cj) < 20) next
  tr <- sum(p$truth[cj] * tot[cj]) / sum(tot[cj]); e <- soup * sum(tot[cl == k]) * tr
  use <- e >= 10; lr <- log2(pmax(Xk[use, k], 0.5) / e[use])
  h <- table(cut(lr, br)); cat(sprintf("%-8s n_genes %4d | %s | soup share of genes within 2x: %.3f\n", k, sum(use),
    paste(sprintf("%s:%d", c("<-2","-2..-1","-1..-.5","±.5",".5..1","1..2","2..3","3..5",">5"), as.integer(h)), collapse = " "),
    sum(soup[use][abs(lr) <= 1]) ))
}
