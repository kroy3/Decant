#!/usr/bin/env Rscript
## validation/gates_objective_d.R
## gate_ambient_de() and gate_ambient_de_cohort() with one Objective D
## candidate switched on as ambient_de()'s default (preregistration/
## objective_d_ambient_de.md). Run: Rscript validation/gates_objective_d.R <config>
## config: current | d1_var_fallback | d2_eb | d3_ql_robust
if (requireNamespace("pkgload", quietly = TRUE)) pkgload::load_all(".", quiet = TRUE) else library(Decant)
cfg <- commandArgs(TRUE)[1]
args <- switch(cfg, current = list(), d1_var_fallback = list(rho_var_fallback = TRUE),
               d2_eb = list(rho_var_fallback = TRUE, rho_eb = TRUE), d3_ql_robust = list(ql_robust = TRUE))
f <- get("ambient_de", envir = asNamespace("Decant"))
for (a in names(args)) formals(f)[[a]] <- args[[a]]
utils::assignInNamespace("ambient_de", f, "Decant"); assign("ambient_de", f, envir = globalenv())
cat("== config:", cfg, "\n")
g1 <- gate_ambient_de(); g2 <- gate_ambient_de_cohort()
saveRDS(list(g1 = g1, g2 = g2), file.path("validation", "results", sprintf("gates_objective_d_%s.rds", cfg)))
