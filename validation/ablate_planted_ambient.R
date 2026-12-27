#!/usr/bin/env Rscript
## validation/ablate_planted_ambient.R
## Exploratory follow-up to benchmark_planted_ambient.R (protocol, Amendment 2):
## which part of ambient_de() does the work, its ambient term or its test?
## Run after benchmark_planted_ambient.R, from the repo root, with the same
## DECANT_DATA / DECANT_CACHE.
Sys.setenv(DECANT_NO_MAIN = "1")
source(file.path("validation", "benchmark_planted_ambient.R"))
for (p in c("edgeR", "limma")) loadNamespace(p)

## ambient_de() with every sample's ambient fraction set to 0: the same filter,
## normalisation, weights, dispersion and F-test, and no ambient term
test_only <- ambient_de
environment(test_only) <- local({
  e <- new.env(parent = asNamespace("Decant"))
  zero <- function(n) list(rho = rep(0, n), var = rep(0, n), imputed = rep(FALSE, n))
  e$estimate_rho_cluster <- function(observed, ...) structure(0, clusters = data.frame(rho_se = 0))
  e$.joint_rho <- function(Y, ...) c(zero(ncol(Y)), list(weak = rep(FALSE, ncol(Y))))
  e$.guard_rho <- function(rho, ...) zero(length(rho))
  e
})
as_res <- function(a) data.frame(gene = a$gene, logFC = a$logFC, p = a$PValue, q = a$FDR)
one <- function(R, de, type, cond, armB) {
  S <- names(R); S <- S[vapply(R, function(x) x$n[[type]] >= 20, NA)]
  design <- cbind(Intercept = 1, B = as.numeric(S %in% armB))
  Yof <- function(m) vapply(S, function(s) R[[s]]$pb[[m]][[if (s %in% armB) paste0("B_", cond) else "A"]][, type], numeric(length(R[[1]]$soupM)))
  E <- lapply(R[S], function(x) matrix(x$soupM, ncol = 1, dimnames = list(names(x$soupM), NULL)))
  f <- function(fun, Y, ...) as_res(suppressWarnings(fun(Y, E, design, coef = 2, naive = FALSE, ...)))
  raw <- Yof("raw"); sx <- Yof("SoupX")
  res <- list(`full ambient_de` = f(ambient_de, raw),
              `ambient_de without outlier weights` = f(ambient_de, raw, robust = FALSE),
              `its test only, uncorrected counts` = f(test_only, raw),
              `its test only, SoupX counts` = f(test_only, round(sx)),   # its likelihood needs whole counts
              `edgeR, SoupX counts` = edger_ql(sx, design))
  cbind(type = type, condition = cond, do.call(rbind, lapply(names(res), function(m) cbind(method = m, score(res[[m]], de[[type]])))))
}
R <- lapply(stats::setNames(DONORS, DONORS), function(d) readRDS(file.path(CACHE, paste0("pb_", d, ".rds"))))
de <- readRDS(file.path(CACHE, "de_genes.rds")); sp <- splits()
jobs <- expand.grid(split = 1:24, cond = c("none", "high"), type = "Astrocyte", stringsAsFactors = FALSE)
jf <- file.path(CACHE, sprintf("ablate_%03d.rds", seq_len(nrow(jobs))))
for (round in 1:3) {
  todo <- which(!file.exists(jf)); if (!length(todo)) break
  parallel::mclapply(todo, function(i) {
    o <- cbind(split = jobs$split[i], one(R, de, jobs$type[i], jobs$cond[i], sp[[jobs$split[i]]]))
    saveRDS(o, paste0(jf[i], ".part")); file.rename(paste0(jf[i], ".part"), jf[i])
  }, mc.cores = CORES, mc.preschedule = FALSE)
}
if (!all(file.exists(jf))) stop(sum(!file.exists(jf)), " tests did not finish")
df <- do.call(rbind, lapply(jf, readRDS))
utils::write.csv(df, file.path(OUT, "planted_ambient_ablation_per_split.csv"), row.names = FALSE)
agg <- stats::aggregate(cbind(tested, hits, false_hits, fdp, power, null_p05) ~ method + condition + type, df, mean)
utils::write.csv(agg, file.path(OUT, "planted_ambient_ablation.csv"), row.names = FALSE)
print(agg, digits = 3)
