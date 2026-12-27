## module_diagnose.R  (GAP 4)
## The structured-soup model FAILED as a corrector (proven earlier). Its honest
## residual value is diagnostic: recover per-program lysis weights so a user can
## see which populations are seeding the soup. Tested with an oracle basis to
## isolate the recovery mechanism from clustering error (which degrades it in
## practice -- stated, not hidden).

## Non-negative least squares via multiplicative updates.
## Solves  min_w ||A w - b||^2  s.t. w >= 0, for non-negative A, b.
## Chosen over Lawson-Hanson to keep the package dependency-free.
.nnls_mu <- function(A, b, iter = 500, eps = 1e-12) {
  w <- rep(1, ncol(A))
  AtA <- crossprod(A)            # K x K
  Atb <- as.numeric(crossprod(A, b))
  for (i in seq_len(iter)) {
    w <- w * (Atb / (as.numeric(AtA %*% w) + eps))
  }
  w[w < 0] <- 0
  w
}

#' Structured soup profile (lysis diagnostic).
#'
#' @param empty genes x droplets background matrix.
#' @param basis genes x K matrix of cell-state program profiles (columns need
#'   not be normalised; they are normalised internally). Supply cluster means
#'   from your filtered cells -- see [cluster_basis()].
#' @return list with $soup (length-G probability vector) and $lysis (length-K
#'   non-negative weights summing to 1; the interpretable output telling you
#'   which populations are contaminating the rest).
#' @export
ambient_structured <- function(empty, basis) {
  basis <- sweep(basis, 2, colSums(basis), "/")     # column-normalise programs
  b <- ambient_global(empty)                        # observed soup profile
  w <- .nnls_mu(basis, b)
  if (sum(w) == 0) w <- rep(1 / length(w), length(w))
  lysis <- w / sum(w)
  names(lysis) <- colnames(basis)
  soup <- as.numeric(basis %*% lysis)
  soup <- soup / sum(soup)
  list(soup = soup, lysis = lysis)
}

#' Derive a program basis (cluster mean profiles) from the observed cells.
#'
#' @param observed genes x cells counts.
#' @param k number of k-means clusters (ignored if `clusters` is given).
#' @param n_hvg top-variance genes used for clustering.
#' @param seed RNG seed.
#' @param clusters optional cluster labels (e.g. from Seurat / SCE); when given,
#'   no clustering is run.
#' @return genes x K matrix, columns are probability vectors.
#' @export
cluster_basis <- function(observed, k = 6, n_hvg = 200, seed = 1, clusters = NULL) {
  observed <- .as_counts(observed, "observed")
  if (is.null(clusters)) clusters <- quick_labels(observed, k = k, n_hvg = n_hvg, seed = seed)
  ks <- sort(unique(clusters))
  basis <- .cluster_sums(observed, clusters, ks)
  ## mean RAW profile per cluster, normalised to a probability vector
  basis <- sweep(basis, 2, pmax(colSums(basis), 1e-300), "/")
  colnames(basis) <- paste0("prog", ks)
  basis
}

#' GATE: with a clean (oracle) program basis, do recovered lysis weights track
#' the true lysis weights? Reported as rank correlation; clustering noise lowers
#' this in real use.
#' @param seeds replicate seeds.
#' @export
gate_diagnose <- function(seeds = 1:4) {
  rhos <- c()
  for (s in seeds) {
    sim <- simulate_experiment(soup_bias = 3, n_empty = 4000, seed = s)
    st <- ambient_structured(sim$empty, sim$profiles)     # oracle basis = true type means
    rhos <- c(rhos, suppressWarnings(cor(st$lysis, sim$lysis_true, method = "spearman")))
  }
  cat(sprintf("  lysis-weight recovery (oracle basis) | mean Spearman rho = %.3f  %s\n",
              mean(rhos), if (mean(rhos) > 0.6) "DIAGNOSTIC USABLE (as QC, not correction)"
                          else "weak"))
  cat("  note: with k-means basis instead of oracle, expect this to drop; it is a\n")
  cat("        QC signal, not a correction method.\n")
}
