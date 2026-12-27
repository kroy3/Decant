#!/usr/bin/env Rscript
## validation/benchmark_planted_ambient.R
## Contamination-aware DE against correct-then-test, on real nuclei that carry
## a known extra dose of their own donor's ambient RNA in one arm.
## Protocol, fixed beforehand: validation/preregistration/planted_ambient.md
##
## Run from the repo root:
##   Rscript validation/benchmark_planted_ambient.R
## Needs edgeR, limma, SoupX, decontX, DropletUtils, FastCAR, rhdf5. Raw
## matrices (GSE190015, nine files, about 500 MB) are downloaded once into
## DECANT_DATA (default validation/data/gse190015_ctrl). Two CPU cores and
## about 8 GB of memory.

if (requireNamespace("pkgload", quietly = TRUE)) pkgload::load_all(".", quiet = TRUE) else library(Decant)
suppressPackageStartupMessages(library(Matrix))
source(file.path("validation", "comparators.R"))

DATA <- Sys.getenv("DECANT_DATA", file.path("validation", "data", "gse190015_ctrl"))
CACHE <- Sys.getenv("DECANT_CACHE", file.path(DATA, "planted")); dir.create(CACHE, recursive = TRUE, showWarnings = FALSE)
OUT <- file.path("validation", "results"); CORES <- as.integer(Sys.getenv("DECANT_CORES", "2"))
DONORS <- paste0("JC", 1:9)
GSM <- stats::setNames(paste0("GSM67889", 32:40), DONORS)
## one linear-algebra thread per worker: more only fight over the cores
if (requireNamespace("RhpcBLASctl", quietly = TRUE)) { RhpcBLASctl::blas_set_num_threads(1); RhpcBLASctl::omp_set_num_threads(1) }
TESTED <- c("Microglia", "Astrocyte", "Oligodendrocyte")
MARKERS <- list(Microglia = c("P2RY12", "CSF1R", "CX3CR1"), Oligodendrocyte = c("MBP", "PLP1", "MOBP"),
                Astrocyte = c("GFAP", "AQP4", "SLC1A2"), OPC = c("PDGFRA", "VCAN"),
                Excitatory = c("SLC17A7", "SATB2"), Inhibitory = c("GAD1", "GAD2"))
## arm B's conditions; arm A is the same in all of them
CONDITIONS <- list(none = c(dose = 0, neuron = 0), low = c(dose = 0.05, neuron = 0),
                   high = c(dose = 0.15, neuron = 0), mismatch = c(dose = 0.15, neuron = 0.3))
N_DE <- 200; ALPHA <- 0.05; MAX_NUCLEI <- 4000    # Amendment 1

read_raw <- function(d) {
  f <- file.path(DATA, sprintf("%s_TWCC-%s-%s-lib1_raw_feature_bc_matrix.h5", GSM[[d]], d, d))
  if (!file.exists(f))
    utils::download.file(sprintf("https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM6788nnn/%s/suppl/%s", GSM[[d]], basename(f)),
                         f, mode = "wb", quiet = TRUE)
  g <- function(p) as.vector(rhdf5::h5read(f, p))
  m <- sparseMatrix(i = g("matrix/indices") + 1, p = g("matrix/indptr"), x = as.numeric(g("matrix/data")),
                    dims = g("matrix/shape"), dimnames = list(NULL, g("matrix/barcodes")))
  rownames(m) <- make.unique(g("matrix/features/name")); rhdf5::h5closeAll(); m
}

## per-cell marker rule of preregistration/region_leakage.md
marker_types <- function(X) {
  lt <- Matrix::colSums(X)
  sc <- vapply(MARKERS, function(g) Matrix::colMeans(log1p(X[g, , drop = FALSE] %*% Diagonal(x = 1e4 / lt))), numeric(ncol(X)))
  o <- t(apply(sc, 1, sort, decreasing = TRUE))
  ifelse(o[, 1] - o[, 2] > 1, colnames(sc)[max.col(sc, "first")], "Unassigned")
}

## ---- 1. cells, cell types, the two halves of the empty droplets ----
prep <- function(d) {
  f <- file.path(CACHE, paste0("prep_", d, ".rds")); if (file.exists(f)) return(f)
  raw <- read_raw(d); u <- Matrix::colSums(raw)
  cells <- raw[, u >= 500]; cells <- cells[, Matrix::colSums(cells > 0) >= 300]
  emp <- raw[, u >= 1 & u <= 100]; rm(raw)
  set.seed(1000 + match(d, DONORS))
  if (ncol(cells) > MAX_NUCLEI) cells <- cells[, sort(sample(ncol(cells), MAX_NUCLEI))]
  h <- sample(rep(c(TRUE, FALSE), length.out = ncol(emp)))
  saveRDS(list(cells = cells, type = marker_types(cells), empM = emp[, !h],
               soupP = Matrix::rowSums(emp[, h]), soupM = Matrix::rowSums(emp[, !h])), f, compress = FALSE)
  f
}

## ---- 2. genes to be made truly DE, per tested type ----
pick_de <- function(files) {
  f <- file.path(CACHE, "de_genes.rds"); if (file.exists(f)) return(readRDS(f))
  P <- lapply(files, function(x) { r <- readRDS(x)
    list(pb = vapply(TESTED, function(t) Matrix::rowSums(r$cells[, r$type == t, drop = FALSE]), numeric(nrow(r$cells))),
         soup = r$soupM) })
  cpm <- function(x) x / sum(x) * 1e6
  soup <- cpm(Reduce(`+`, lapply(P, `[[`, "soup")))
  set.seed(77)
  out <- lapply(stats::setNames(TESTED, TESTED), function(t) {
    e <- cpm(Reduce(`+`, lapply(P, function(p) p$pb[, t])))
    g <- sample(names(e)[e >= 30 & e >= soup], N_DE)
    list(A = g[seq_len(N_DE / 2)], B = g[N_DE / 2 + seq_len(N_DE / 2)])   # thinned in arm A / in arm B
  })
  saveRDS(out, f); out
}

## ---- 3. one donor in one arm and condition ----
thin <- function(X, type, de, arm) {
  X <- methods::as(X, "TsparseMatrix")
  for (t in TESTED) {
    k <- (rownames(X) %in% de[[t]][[arm]])[X@i + 1] & (type == t)[X@j + 1]
    X@x[k] <- stats::rbinom(sum(k), X@x[k], 0.5)
  }
  drop0(methods::as(X, "CsparseMatrix"))
}
make_state <- function(r, d, de, arm, cond) {
  set.seed(10 * match(d, DONORS) + (arm == "B"))
  X <- thin(r$cells, r$type, de, arm)
  cn <- CONDITIONS[[cond]]
  if (arm == "A" || cn[["dose"]] == 0) return(X)
  set.seed(5000 + 10 * match(d, DONORS) + match(cond, names(CONDITIONS)))
  p <- r$soupP / sum(r$soupP)
  if (cn[["neuron"]] > 0) {
    n <- Matrix::rowSums(r$cells[, r$type %in% c("Excitatory", "Inhibitory")])
    p <- (1 - cn[["neuron"]]) * p + cn[["neuron"]] * n / sum(n)
  }
  dose <- cn[["dose"]] * stats::runif(1, 0.7, 1.3)
  add <- stats::rpois(ncol(X), Matrix::colSums(X) * dose / (1 - dose) * stats::rgamma(ncol(X), 1 / 0.3^2, 1 / 0.3^2))
  g <- sample.int(length(p), sum(add), TRUE, p)
  X + sparseMatrix(i = g, j = rep(seq_along(add), add), x = 1, dims = dim(X), dimnames = dimnames(X))
}

METHODS <- list(
  raw = function(X, E, cl) list(corrected = X),
  Decant = function(X, E, cl) run_decant(X, E, cl, correction = "bayes_absent"),
  SoupX = run_soupx, DecontX = run_decontx, FastCAR = run_fastcar)

## pseudobulks of the tested types after each method, for every arm x condition
correct_donor <- function(d, de) {
  f <- file.path(CACHE, paste0("pb_", d, ".rds")); if (file.exists(f)) return(readRDS(f))
  r <- readRDS(file.path(CACHE, paste0("prep_", d, ".rds")))
  st <- c(list(A = c("A", "none")), stats::setNames(lapply(names(CONDITIONS), function(k) c("B", k)), paste0("B_", names(CONDITIONS))))
  pb <- list(); info <- list()
  for (s in names(st)) {
    X <- make_state(r, d, de, st[[s]][1], st[[s]][2])
    for (m in names(METHODS)) {
      t0 <- proc.time()[[3]]
      set.seed(1); o <- METHODS[[m]](X, r$empM, r$type)
      if (is.null(o)) stop(m, " is not installed"); if (!is.null(o$error)) stop(d, " ", s, " ", m, ": ", o$error)
      pb[[m]][[s]] <- vapply(TESTED, function(t) Matrix::rowSums(o$corrected[, r$type == t, drop = FALSE]), numeric(nrow(X)))
      info[[length(info) + 1]] <- data.frame(donor = d, state = s, method = m, seconds = proc.time()[[3]] - t0,
        median_rho = if (is.null(o$rho)) NA_real_ else stats::median(o$rho),
        umis_in = sum(X), umis_out = sum(o$corrected), note = if (is.null(o$note)) "" else o$note)
      rm(o); invisible(gc(FALSE))
    }
    cat(d, s, "done\n")
  }
  out <- list(pb = pb, info = do.call(rbind, info), n = table(factor(r$type, c(names(MARKERS), "Unassigned"))), soupM = r$soupM)
  saveRDS(out, f); out
}

## ---- 4. tests ----
norm_lib <- utils::getFromNamespace(".norm_lib_sizes", "Decant")
edger_ql <- function(Y, design) {
  k <- edgeR::filterByExpr(edgeR::DGEList(Y), design)
  d <- edgeR::estimateDisp(norm_lib(edgeR::DGEList(Y[k, , drop = FALSE])), design)
  t <- edgeR::glmQLFTest(edgeR::glmQLFit(d, design), coef = 2)$table
  data.frame(gene = rownames(Y)[k], logFC = t$logFC, p = t$PValue, q = stats::p.adjust(t$PValue, "BH"))
}
score <- function(r, de) {
  hit <- r[r$q < ALPHA, ]
  ## thinned in A: higher in B, so logFC > 0
  ok <- (hit$gene %in% de$A & hit$logFC > 0) | (hit$gene %in% de$B & hit$logFC < 0)
  planted <- hit$gene %in% unlist(de)
  null <- !(r$gene %in% unlist(de))
  data.frame(tested = nrow(r), hits = nrow(hit), false_hits = sum(!planted), false_up = sum(!planted & hit$logFC > 0),
             fdp = if (nrow(hit)) mean(!planted) else 0,
             power = sum(ok) / N_DE, null_p05 = mean(r$p[null] < 0.05))
}
## largest possible ambient share of each gene, per donor, arm and condition
## (a property of one pseudobulk column and its soup, so computed once)
max_ambient <- function(R) {
  k <- expand.grid(st = names(R[[1]]$pb$raw), d = names(R), t = TESTED, stringsAsFactors = FALSE)
  v <- parallel::mclapply(seq_len(nrow(k)), function(i) {
    y <- R[[k$d[i]]]$pb$raw[[k$st[i]]][, k$t[i], drop = FALSE]; a <- R[[k$d[i]]]$soupM
    out <- stats::setNames(rep(NA_real_, nrow(y)), rownames(y)); u <- y[, 1] > 0 | a > 0
    if (sum(y) > 0) out[u] <- DropletUtils::ambientContribMaximum(y[u, , drop = FALSE], a[u], mode = "proportion")[, 1]
    out
  }, mc.cores = CORES)
  stats::setNames(v, paste(k$t, k$d, k$st))
}
test_split <- function(R, de, type, cond, armB, MA) {
  S <- names(R); keep <- vapply(R, function(x) x$n[[type]] >= 20, NA)
  S <- S[keep]; B <- S %in% armB; design <- cbind(Intercept = 1, B = as.numeric(B))
  Yof <- function(m, cnd = cond) vapply(S, function(s) R[[s]]$pb[[m]][[if (s %in% armB) paste0("B_", cnd) else "A"]][, type],
                                        numeric(length(R[[1]]$soupM)))
  E <- lapply(R[S], function(x) matrix(x$soupM, ncol = 1, dimnames = list(names(x$soupM), NULL)))
  Y <- Yof("raw")
  raw <- edger_ql(Y, design)
  w <- character(0)
  ad <- withCallingHandlers(ambient_de(Y, E, design, coef = 2, naive = FALSE),
                            warning = function(x) { w <<- c(w, conditionMessage(x)); invokeRestart("muffleWarning") })
  smp <- attr(ad, "samples")
  share <- rowMeans(vapply(S, function(s) MA[[paste(type, s, if (s %in% armB) paste0("B_", cond) else "A")]], numeric(nrow(Y))), na.rm = TRUE)
  res <- c(list(`edgeR, uncorrected` = raw,
                ambient_de = data.frame(gene = ad$gene, logFC = ad$logFC, p = ad$PValue, q = ad$FDR),
                `ambient filter (OSCA)` = raw[raw$gene %in% names(share)[which(share <= 0.1)], ],
                `reference: nothing planted` = edger_ql(Yof("raw", "none"), design)),
           lapply(stats::setNames(setdiff(names(METHODS), "raw"), paste(setdiff(names(METHODS), "raw"), "+ edgeR")),
                  function(m) edger_ql(Yof(m), design)))
  out <- do.call(rbind, lapply(names(res), function(m) cbind(method = m, score(res[[m]], de[[type]]))))
  out$rho_A <- out$rho_B <- out$imputed <- NA_real_
  i <- out$method == "ambient_de"
  out$rho_A[i] <- mean(smp$ambient_frac[!B]); out$rho_B[i] <- mean(smp$ambient_frac[B]); out$imputed[i] <- sum(smp$ambient_frac_imputed)
  cbind(type = type, condition = cond, arm_B = paste(armB, collapse = ","), n_A = sum(!B), n_B = sum(B), out)
}

splits <- function() {      # the 24 assignments of validate_de_calibration.R
  combos <- utils::combn(9, 4); set.seed(7); pick <- sample(seq_len(ncol(combos)), 24)
  lapply(pick, function(j) DONORS[combos[, j]])
}

main <- function() {
  ## loaded before forking: two workers loading HDF5Array at once collide
  for (p in c("edgeR", "limma", "DropletUtils")) loadNamespace(p)
  files <- stats::setNames(unlist(parallel::mclapply(DONORS, prep, mc.cores = CORES)), DONORS)
  de <- pick_de(files)
  R <- parallel::mclapply(DONORS, correct_donor, de = de, mc.cores = CORES, mc.preschedule = FALSE)
  bad <- vapply(R, inherits, NA, "try-error"); if (any(bad)) stop(paste(unlist(R[bad]), collapse = "\n"))
  names(R) <- DONORS
  utils::write.csv(do.call(rbind, lapply(R, `[[`, "info")), file.path(OUT, "planted_ambient_corrections.csv"), row.names = FALSE)
  utils::write.csv(do.call(rbind, lapply(R, `[[`, "n")), file.path(OUT, "planted_ambient_nuclei.csv"))
  jobs <- expand.grid(split = 1:24, cond = names(CONDITIONS), type = TESTED, stringsAsFactors = FALSE)
  sp <- splits()
  mf <- file.path(CACHE, "max_ambient.rds")
  if (!file.exists(mf)) saveRDS(max_ambient(R), mf)
  MA <- readRDS(mf); if (any(vapply(MA, function(x) is.null(x) || inherits(x, "try-error"), NA))) stop("max_ambient failed")
  ## one file per test, so that a lost worker or a restart costs one test
  jf <- file.path(CACHE, sprintf("test_%03d.rds", seq_len(nrow(jobs))))
  for (round in 1:3) {
    todo <- which(!file.exists(jf)); if (!length(todo)) break
    parallel::mclapply(todo, function(i) {
      o <- cbind(split = jobs$split[i], test_split(R, de, jobs$type[i], jobs$cond[i], sp[[jobs$split[i]]], MA))
      saveRDS(o, paste0(jf[i], ".part")); file.rename(paste0(jf[i], ".part"), jf[i])
    }, mc.cores = CORES, mc.preschedule = FALSE)
  }
  if (!all(file.exists(jf))) stop(sum(!file.exists(jf)), " tests did not finish")
  rows <- lapply(jf, readRDS)
  df <- do.call(rbind, rows)
  utils::write.csv(df, file.path(OUT, "planted_ambient_per_split.csv"), row.names = FALSE)
  agg <- stats::aggregate(cbind(tested, hits, false_hits, false_up, fdp, power, null_p05) ~ method + condition + type, df, mean)
  utils::write.csv(agg, file.path(OUT, "planted_ambient_summary.csv"), row.names = FALSE)
  agg
}

if (!interactive() && !nzchar(Sys.getenv("DECANT_NO_MAIN"))) print(main(), digits = 3)
