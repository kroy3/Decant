pkgload::load_all(".", quiet = TRUE)
f <- get("estimate_rho_cluster", envir = asNamespace("Decant")); formals(f)$collapse_fallback <- c("two_sided", "none")
assignInNamespace("estimate_rho_cluster", f, "Decant"); assign("estimate_rho_cluster", f, envir = globalenv()); suppressPackageStartupMessages(library(Matrix)); options(width = 200)
## dev numbers must match the dev copy
p <- readRDS("validation/data/kidney/rep1_prep.rds"); s <- p$soup_counts/sum(p$soup_counts)
d <- attr(suppressWarnings(estimate_rho_cluster(p$X, s, p$cl)), "clusters"); cat("rep1 borrowed:", sum(d$borrowed), " rho:", paste(round(d$rho, 4), collapse = " "), "\n")
g <- suppressWarnings(gate_rho(verbose = FALSE)); cat("gate_rho:", all(g$bias_ok & g$beats_legacy & (is.na(g$neg_ok) | g$neg_ok) & g$no_false_alarm), "\n")
r <- testthat::test_dir("tests/testthat", reporter = "silent", stop_on_failure = FALSE, load_package = "none"); df <- as.data.frame(r); cat("tests failed:", sum(df$failed), "errors:", sum(df$error), "\n")
e <- new.env(); utils::data(list = c("PBMC_sc", "PBMC_metaData"), package = "SoupX", envir = e)
md <- e$PBMC_metaData[colnames(e$PBMC_sc$toc), ]; ok <- md$Annotation != "?"
cells <- as(as(e$PBMC_sc$toc, "CsparseMatrix"), "dgCMatrix")[, ok]; md <- md[ok, ]; sc <- e$PBMC_sc$soupProfile$counts
for (v in c("none", "two_sided")) { r <- estimate_rho_cluster(cells, sc/sum(sc), md$Cluster, collapse_fallback = v); d <- attr(r, "clusters")
  cat("PBMC", v, "median", round(median(r), 4), "| cluster rho:", paste(round(d$rho, 3), collapse = " "), "\n") }
