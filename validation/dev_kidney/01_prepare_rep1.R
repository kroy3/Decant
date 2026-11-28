source("validation/dev_kidney/dev_load.R"); suppressPackageStartupMessages(library(Matrix))
src <- readLines("validation/validate_genotype_mixture.R")
eval(parse(text = src[grep("^RECORD <- ", src):(grep("^## ---- one replicate", src) - 1)]))
dir <- fetch_rep("rep1")
raw <- Seurat::Read10X_h5(find1(dir, "raw_feature_bc_matrix\\.h5$")); if (is.list(raw)) raw <- raw[["Gene Expression"]]
colnames(raw) <- core(colnames(raw))
truth <- read_truth(find1(dir, "perCell_noMito_CAST_binom\\.RDS$"))
cl_all <- read_clusters(find1(dir, "^seurat\\.RDS$"))
cells <- intersect(names(cl_all), colnames(raw)); sp <- split_droplets(raw, cells = cells)
saveRDS(list(X = sp$cells, soup_counts = Matrix::rowSums(sp$empties), n_empty = ncol(sp$empties),
             cl = cl_all[colnames(sp$cells)], truth = truth), "validation/data/kidney/rep1_prep.rds")
cat("saved; cells", ncol(sp$cells), "empties", ncol(sp$empties), "\n")
