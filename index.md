# Decant

[![R-CMD-check](https://github.com/kroy3/Decant/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/kroy3/Decant/actions/workflows/R-CMD-check.yaml)
[![Documentation
Status](https://readthedocs.org/projects/decant/badge/?version=latest)](https://decant.readthedocs.io/en/latest/)

**Which differentially expressed genes are real, and which are ambient
RNA?**

Lysed cells release RNA that ends up in every droplet. When one group of
samples carries more of it, the genes of abundant cell types look
differentially expressed in every other cell type. Most pipelines
subtract the ambient RNA and then test. Decant keeps the raw counts and
puts each sample’s measured ambient RNA inside the test:

    counts ~ negative binomial( native expression + ambient RNA )

[`ambient_de()`](https://kroy3.github.io/Decant/reference/ambient_de.md)
tests the native part.
[`DecantDE()`](https://kroy3.github.io/Decant/reference/DecantDE.md)
does the same from a Seurat object. Both are **experimental**; see
[Limits](#limits).

## What changed (December 2026)

| Change | What it means for you |
|----|----|
| **Decant now focuses on differential expression** | [`ambient_de()`](https://kroy3.github.io/Decant/reference/ambient_de.md) and [`DecantDE()`](https://kroy3.github.io/Decant/reference/DecantDE.md) are the main functions |
| **First test on real nuclei** with a known ambient dose | Results [below](#does-it-work), including where it only ties |
| **Do not run DE on [`decant()`](https://kroy3.github.io/Decant/reference/decant.md)’s corrected counts** | They gave many false calls in that test; use [`ambient_de()`](https://kroy3.github.io/Decant/reference/ambient_de.md) on raw counts |
| **Four modules parked** | Moved to [`parked/`](https://kroy3.github.io/Decant/parked), no longer exported |
| **[`decant()`](https://kroy3.github.io/Decant/reference/decant.md) lost six arguments (breaking)** | See the next table |
| **Several samples in [`decant()`](https://kroy3.github.io/Decant/reference/decant.md)** | Each sample now uses its own soup, not one shrunk towards the average |

| Removed from [`decant()`](https://kroy3.github.io/Decant/reference/decant.md) | Module | Instead |
|----|----|----|
| `obs_unspliced`, `obs_spliced`, `empties_unspliced`, `empties_spliced` | splice-aware correction | no replacement in the package |
| `allelic` | genotype-based contamination | estimate it elsewhere and pass it as `rho` |
| `basis` | lysis diagnostic | no replacement in the package |

The fourth parked module is hierarchical soup pooling (`pool_soup()`).
All changes are in [`NEWS.md`](https://kroy3.github.io/Decant/NEWS.md).

## Does it work?

Nuclei from nine control donors (GSE190015, human brain) were split into
two arms, 24 ways. One arm gained about 15% extra RNA from each donor’s
own empty droplets, and 200 genes per cell type were halved in one arm.
Every other call is false. The protocol was fixed before the test was
run.

![False calls and true changes found by eight methods in three cell
types](reference/figures/planted_ambient.png)

False calls and true changes found by eight methods in three cell types

| False calls among all calls / true changes found | astrocytes | oligodendrocytes | microglia (primary) |
|----|----|----|----|
| **`ambient_de`** | 6% / **26%** | 4% / **57%** | 7% / 1% |
| SoupX, then edgeR | 2% / 13% | 4% / 43% | 4% / 0% |
| DecontX, then edgeR | 14% / 17% | 6% / 53% | 65% / 2% |
| Decant’s own correction, then edgeR | 14% / 11% | 14% / 31% | 16% / 1% |
| edgeR + Bioconductor’s ambient filter | 21% / 8% | 8% / 14% | 15% / 2% |
| FastCAR, then edgeR | 39% / 26% | 19% / 43% | 81% / 4% |
| edgeR, uncorrected | 39% / 26% | 20% / 44% | 80% / 4% |

- **Microglia, the primary test, came out level** with SoupX then edgeR.
  There were too few microglia for any method to find the true changes.
- In astrocytes and oligodendrocytes `ambient_de` found more true
  changes than SoupX then edgeR in all 24 splits. Its lead over DecontX
  in oligodendrocytes is small.
- Over four ambient conditions and three cell types it stayed under 10%
  false calls in 12 of 12 settings. SoupX did in 10 and DecontX in 7.
- **The dose was added by us, in one tissue.** No real case/control
  study has yet shown the same gain. CellBender was not run.

In simulated studies `ambient_de` leaks no genes, but correcting with
DecontX or Decant and then running edgeR does about as well. All
results:
[`validation/BENCHMARK.md`](https://kroy3.github.io/Decant/validation/BENCHMARK.md),
sections 3 to 3f.

## Install

``` r

# install.packages("remotes")
remotes::install_github("kroy3/Decant")
BiocManager::install(c("edgeR", "limma"))   # needed for ambient_de()
```

## Quick start

You need the **raw (unfiltered)** matrix of every sample: its empty
droplets measure the ambient RNA.

From a Seurat object with several donors:

``` r

library(Decant)

res <- DecantDE(obj, cell_type = "Microglia", sample_col = "donor",
                formula = ~ diagnosis,
                raw = list(donor1 = "donor1/outs/raw_feature_bc_matrix",
                           donor2 = "donor2/outs/raw_feature_bc_matrix"))  # one per donor

subset(res, FDR < 0.05)       # hits after accounting for ambient RNA
subset(res, ambient_driven)   # standard edgeR hits that ambient RNA explains
attr(res, "samples")          # estimated ambient fraction per donor
```

From pseudobulk counts of one cell type (genes x samples):

``` r

res <- ambient_de(Y, empties, design = model.matrix(~ condition))
# empties: one matrix of empty droplets per sample, in the order of Y's columns
```

Use raw counts, not corrected ones. `naive_FDR` in the result is
standard edgeR on the same data, so you can always compare the two.

A worked example with a known answer is in the [Differential Expression
chapter](https://decant.readthedocs.io/en/latest/guide/09-Differential-Expression/).

## Corrected counts

For plots, clustering and marker genes,
[`decant()`](https://kroy3.github.io/Decant/reference/decant.md) and
[`RunDecant()`](https://kroy3.github.io/Decant/reference/RunDecant.md)
also remove ambient RNA from the count matrix. Corrected counts never
exceed the observed ones.

``` r

obj <- RunDecant(obj, raw = "sample/outs/raw_feature_bc_matrix")  # adds a "Decant" assay
```

| 10x human/mouse mixtures never used in its design (mean of 2) | Decant (default) | DecontX | SoupX |
|----|----|----|----|
| ambient RNA removed | **0.891** | 0.655 | 0.529 |
| native signal kept | 0.9918 | 0.9920 | 0.9931 |

This gain is shown on species mixtures only. In brain and blood the
default did no better than Decant’s simpler rule
(`correction = "bayes_cell"`), and in the brain data above its
contamination estimate was unstable. Full comparisons, including
CellBender, scAR and AmbiDose:
[`validation/BENCHMARK.md`](https://kroy3.github.io/Decant/validation/BENCHMARK.md),
sections 1a to 1p.

[`chirp()`](https://kroy3.github.io/Decant/reference/chirp.md) makes
ligand-receptor calls that discount ambient RNA. It is experimental and
tested only in simulation.

## Limits

**Differential expression**

- **No natural case yet.** Two real-data tests (type 1 diabetes
  pancreas, brain regions) could not show a gain, because standard edgeR
  found no ambient-driven hits to remove. Report `ambient_de` hits next
  to a standard pseudobulk test.
- **Small cell types.** With 34 to 121 nuclei per donor, no method had
  power, and 7 to 9% of `ambient_de`’s calls were false at a nominal 5%.
- **Slightly liberal.** With shuffled labels on three datasets it
  reported a hit in 20 of 168 tests, never more than 9 genes; standard
  edgeR in 8.
- **Cell types that resemble the soup** cannot measure their own ambient
  fraction.
  [`ambient_de()`](https://kroy3.github.io/Decant/reference/ambient_de.md)
  then borrows it from the other samples and warns. If most samples are
  flagged, do not trust the result.
- Rerun any results from versions before mid-November 2026, which were
  not calibrated on real data.

**Corrected counts**

- In kidney, the one tissue with a per-cell truth, the contamination
  estimate was 89% too high at the median. Supply `rho` yourself if you
  have it.
- With a single cell type, contamination cannot be estimated from
  expression. Decant warns and asks for `rho`.
- Empty droplets that over-represent genes the cells also express are
  not detected, and make the estimate too low.
- Memory: about 9.5 GB for 11,000 cells and 1.9 million empty droplets.

## Documentation

|  |  |
|----|----|
| [User guide](https://decant.readthedocs.io/en/latest/) | Installation to troubleshooting; also on the [wiki](https://github.com/kroy3/Decant/wiki) |
| [Differential Expression](https://decant.readthedocs.io/en/latest/guide/09-Differential-Expression/) | [`ambient_de()`](https://kroy3.github.io/Decant/reference/ambient_de.md) and [`DecantDE()`](https://kroy3.github.io/Decant/reference/DecantDE.md) step by step |
| [`validation/BENCHMARK.md`](https://kroy3.github.io/Decant/validation/BENCHMARK.md) | Every benchmark, including those that went against Decant |
| [`validation/preregistration/`](https://kroy3.github.io/Decant/validation/preregistration) | Test protocols, written before the results |
| [`NEWS.md`](https://kroy3.github.io/Decant/NEWS.md) | All changes |

## Development

``` r
devtools::test()                              # unit tests
Rscript scripts/run_falsification_gates.R     # falsification gates (also run in CI)
Rscript scripts/check_user_guide.R            # run every example in the user guide
Rscript scripts/build_user_guide.R            # copy wiki/ into the website articles
```

A default changes only if it passes a test against known truth, decided
beforehand. The wiki and Read the Docs are built from `wiki/` and `rtd/`
on `main`.

Bug reports and pull requests are welcome: see the [contributing
guide](https://kroy3.github.io/Decant/CONTRIBUTING.md).

## License

MIT.
