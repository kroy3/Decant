## Final bounded variant: two-sided fit as a fallback for collapsed clusters only.
source("validation/dev_kidney/dev_load.R")
f <- get("estimate_rho_cluster", envir = asNamespace("Decant")); formals(f)$two_sided_fit <- "fallback"
assignInNamespace("estimate_rho_cluster", f, "Decant"); assign("estimate_rho_cluster", f, envir = globalenv())
g <- suppressWarnings(gate_rho(verbose = FALSE))
ok <- g$bias_ok & g$beats_legacy & (is.na(g$neg_ok) | g$neg_ok) & g$no_false_alarm
print(cbind(g[, c("setting", "rho", "true_mean", "new_mean")], ok = ok), digits = 3)
cat("gate_rho with two-sided fallback:", if (all(ok)) "PASS" else "FAIL", "\n")
