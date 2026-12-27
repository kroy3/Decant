test_that("sparse and dense inputs give identical results", {
  sim  <- small_sim()
  sp   <- as_sparse(sim$observed)
  soup <- ambient_global(as_sparse(sim$empty))
  expect_equal(soup, ambient_global(sim$empty))
  cl <- quick_labels(sim$observed, k = 4)
  expect_equal(quick_labels(sp, k = 4), cl)
  r_d <- estimate_rho_cluster(sim$observed, soup, cl)
  r_s <- estimate_rho_cluster(sp, soup, cl)
  expect_equal(as.numeric(r_d), as.numeric(r_s))
  for (m in c("subtract", "redistribute", "bayes", "bayes_cell", "bayes_absent")) {
    cd <- correct_counts(sim$observed, soup, as.numeric(r_d), method = m, clusters = cl)
    cs <- correct_counts(sp, soup, as.numeric(r_d), method = m, clusters = cl)
    expect_s4_class(cs, "dgCMatrix")
    expect_equal(as.matrix(cs), cd, ignore_attr = TRUE, info = m)
  }
})

test_that("decant keeps sparse input sparse", {
  sim <- small_sim()
  res <- decant(as_sparse(sim$observed), as_sparse(sim$empty), k = 4)
  expect_s4_class(res$corrected, "dgCMatrix")
  res_d <- decant(sim$observed, sim$empty, k = 4)
  expect_equal(as.matrix(res$corrected), res_d$corrected, ignore_attr = TRUE)
})
