source("validation/dev_kidney/dev_load.R"); pf <- as.numeric(commandArgs(TRUE)[1])
f <- get("estimate_rho_cluster", envir = asNamespace("Decant")); formals(f)$two_sided_fit <- TRUE
assignInNamespace("estimate_rho_cluster", f, "Decant"); assign("estimate_rho_cluster", f, envir = globalenv())
g <- suppressWarnings(gate_rho(verbose = FALSE))
ok <- g$bias_ok & g$beats_legacy & (is.na(g$neg_ok) | g$neg_ok) & g$no_false_alarm
cat(sprintf("gate two-sided%.0f: %s | stress: %s\n", pf, if (all(ok)) "PASS" else "FAIL",
  paste(sprintf("%.2f->%.3f%s", g$rho[g$setting=="stress"], g$new_mean[g$setting=="stress"], ifelse(ok[g$setting=="stress"], "", "!")), collapse = " ")))
