test_that("single-sample pipeline runs and reports modules", {
  sim <- small_sim()
  res <- decant(sim$observed, sim$empty, k = 4)
  expect_s3_class(res, "decant")
  expect_true(all(c("kmeans_clusters", "cluster_rho", "correction_bayes_absent") %in% res$modules))
  expect_equal(dim(res$corrected), dim(sim$observed))
  expect_length(res$rho, ncol(sim$observed))
  expect_output(print(res), "decant")
  ## correction actually improves on doing nothing
  none <- score_correction(sim$observed, sim$observed, sim$truth)$l1_error
  ours <- score_correction(sim$observed, res$corrected, sim$truth)$l1_error
  expect_lt(ours, none)
})

test_that("user-supplied clusters and rho are respected", {
  sim <- small_sim()
  res <- decant(sim$observed, sim$empty, clusters = sim$labels)
  expect_false("kmeans_clusters" %in% res$modules)
  res2 <- decant(sim$observed, sim$empty, rho = 0.1)
  expect_true("user_rho" %in% res2$modules)
  expect_equal(res2$rho, rep(0.1, ncol(sim$observed)))
})

test_that("each sample is corrected with its own soup", {
  sim <- simulate_multimodal(n_genes = 300, n_types = 4, n_cells = 300, n_samples = 3,
                             empty_per_sample = c(800, 800, 100), seed = 2)
  emp_tot <- lapply(sim$empties, function(e) e$unspliced + e$spliced)
  res <- decant(sim$obs_total, emp_tot, sample_of = sim$sample_of, k = 4)
  expect_true("per_sample_ambient" %in% res$modules)
  expect_equal(ncol(res$ambient), 3)
  expect_true(all(res$corrected <= sim$obs_total))
  one <- decant(sim$obs_total, emp_tot[[3]], rho = 0.1, clusters = sim$labels)
  expect_equal(unname(one$ambient[, 1]), rowSums(emp_tot[[3]]) / sum(emp_tot[[3]]), ignore_attr = TRUE)
})

test_that("parked modules are no longer reachable from decant()", {
  sim <- small_sim()
  expect_error(decant(sim$observed, sim$empty, allelic = list()), "unused argument")
  expect_false(any(c("correct_splice_aware", "pool_soup", "estimate_rho_allelic", "ambient_structured") %in%
                     getNamespaceExports("Decant")))
})

test_that("bad inputs fail loudly", {
  sim <- small_sim()
  expect_error(decant(sim$observed, list(sim$empty)), "sample_of")
  expect_error(decant(sim$observed, sim$empty[-1, ]), "genes")
  expect_error(decant(sim$observed, sim$empty, rho = 2), "rho")
  expect_error(decant(sim$observed, sim$empty, clusters = 1:3), "clusters")
})

test_that("decant() stops when the genes of cells and empties do not line up (#53)", {
  sim <- small_sim()
  o <- sim$observed; e <- sim$empty; cl <- sim$labels
  rownames(o) <- rownames(e) <- paste0("g", seq_len(nrow(o)))
  rev_e <- e[rev(seq_len(nrow(e))), ]
  other <- e; rownames(other)[3] <- "zz"
  ok <- decant(o, e, clusters = cl)

  ## same genes, different order: matrix, sparse matrix and soup summary
  expect_error(decant(o, rev_e, clusters = cl), "different order.*row 1 is 'g1'.*'g300'")
  expect_error(decant(o, as_sparse(rev_e), clusters = cl), "different order")
  expect_error(decant(o, soup_summary(rev_e), clusters = cl), "different order")
  expect_error(decant(o, rev_e, clusters = cl, rho = 0.1), "different order")
  ## different genes
  expect_error(decant(o, other, clusters = cl), "different gene names.*row 3 is 'g3'.*'zz'")
  ## one bad sample in a list is named
  s <- rep(c("A", "B"), length.out = ncol(o))
  expect_error(decant(o, list(A = e, B = rev_e), sample_of = s, clusters = cl), "sample 'B'.*different order")
  expect_error(decant(o, list(e, soup_summary(other)), sample_of = match(s, c("A", "B")), clusters = cl),
               "sample '2'.*different gene names")

  ## following the message's advice gives the right answer
  expect_equal(decant(o, rev_e[rownames(o), ], clusters = cl)$rho, ok$rho)
  ## without names on either side there is nothing to compare
  expect_equal(decant(unname(o), rev_e[rownames(o), ], clusters = cl)$rho, ok$rho)
  expect_equal(decant(o, unname(e), clusters = cl)$rho, ok$rho)
  expect_equal(decant(o, soup_summary(unname(e)), clusters = cl)$rho, ok$rho)
})
