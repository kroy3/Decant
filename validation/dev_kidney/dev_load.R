## Load the package, then replace its estimator with the development copy.
pkgload::load_all(".", quiet = TRUE)
local({
  e <- new.env(parent = asNamespace("Decant"))
  sys.source("validation/dev_kidney/estimate_rho_cluster_dev.R", envir = e)
  for (nm in ls(e, all.names = TRUE)) if (is.function(e[[nm]])) {
    utils::assignInNamespace(nm, e[[nm]], "Decant"); assign(nm, e[[nm]], envir = globalenv())
  }
})
