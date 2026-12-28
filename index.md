# Decant

[![R-CMD-check](https://github.com/kroy3/Decant/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/kroy3/Decant/actions/workflows/R-CMD-check.yaml)
[![Documentation
Status](https://readthedocs.org/projects/decant/badge/?version=latest)](https://decant.readthedocs.io/en/latest/)

**Which differentially expressed genes are real, and which are ambient
RNA?**

Broken cells release RNA that ends up in every droplet. If one group of
samples has more of this *ambient RNA*, genes from the most common cell
types look differentially expressed (DE) in every other cell type. Most
pipelines subtract the ambient RNA and then test. Decant measures it in
each sample’s empty droplets and includes it in the test itself.

Decant is an R package and works with Seurat. The DE test is
**experimental**.

## Install

``` r

remotes::install_github("kroy3/Decant")
BiocManager::install(c("edgeR", "limma"))
```

## Use

You need the raw (unfiltered) matrix of every sample, because the empty
droplets are in it.

``` r

library(Decant)

res <- DecantDE(obj, cell_type = "Microglia", sample_col = "donor",
                formula = ~ diagnosis, raw = raw_paths_by_donor)

subset(res, FDR < 0.05)       # DE genes after accounting for ambient RNA
subset(res, ambient_driven)   # genes standard edgeR reports that ambient RNA explains
```

`raw_paths_by_donor` is a named list with one raw matrix path per donor.
Without Seurat, use
[`ambient_de()`](https://kroy3.github.io/Decant/reference/ambient_de.md)
on pseudobulk counts
([guide](https://decant.readthedocs.io/en/latest/guide/09-Differential-Expression/)).

## How well does it work?

In real data nobody knows which DE genes are true, so we built a test
where the answer is known:

1.  **Start with no difference.** Take brain nuclei from nine control
    donors and split the donors into two groups.
2.  **Add real changes.** For each cell type, halve the counts of 200
    genes, each in one of the two groups.
3.  **Add contamination.** Give every nucleus in one group about 15%
    extra RNA, drawn from its own donor’s empty droplets.
4.  **Run every method** at a 5% false discovery rate, on 24 different
    splits of the donors, and average.

A perfect method would report the 200 changed genes and nothing else.
Any other gene it reports is false.

![Bar chart of real and false genes reported by each method in
astrocytes, oligodendrocytes and
microglia](reference/figures/planted_ambient.png)

Bar chart of real and false genes reported by each method in astrocytes,
oligodendrocytes and microglia

**How to read it.** Long blue and short orange is good. In astrocytes,
ignoring ambient RNA gives 51 real genes buried among 146 false ones.
SoupX removes the false genes but also loses half of the real ones.
`ambient_de` keeps the 51 and reports 4 false.

**Why does no method find all 200?** A two-fold change is hard to detect
with four or five donors per group. The bottom row shows this: even with
no RNA added, edgeR finds only 28 in astrocytes. `ambient_de` can beat
that row because the nuclei already carried some ambient RNA, which it
also models, and because it gives less weight to outlying samples.

**What the test shows**

- **Astrocytes and oligodendrocytes:** `ambient_de` found the most real
  genes of the methods that kept false ones low. Its lead over DecontX
  in oligodendrocytes is small.
- **Microglia, chosen beforehand as the main test: a tie with SoupX.**
  With 34 to 121 nuclei per donor, no method could find the real
  changes.
- **Do not test counts corrected by
  [`decant()`](https://kroy3.github.io/Decant/reference/decant.md).**
  They gave many false genes. Give
  [`ambient_de()`](https://kroy3.github.io/Decant/reference/ambient_de.md)
  the raw counts.

**What it does not show.** We added the contamination ourselves, in one
tissue. In two real comparisons (pancreas, brain regions) edgeR reported
no ambient-driven genes, so there was nothing to remove. In simulated
data, DecontX followed by edgeR did about as well as `ambient_de`.
CellBender was not run.

The methods, other doses, spread between splits and every other
benchmark are in
[`validation/BENCHMARK.md`](https://kroy3.github.io/Decant/validation/BENCHMARK.md)
(this test: section 3f).

## Correcting counts

For plots and clustering,
[`RunDecant()`](https://kroy3.github.io/Decant/reference/RunDecant.md)
removes ambient RNA from the count matrix and never adds counts. In
mixtures of human and mouse cells, where RNA from the other species must
be ambient, it removed 89% of it (DecontX 66%, SoupX 53%), and all three
kept about 99% of the cells’ own signal. That advantage has not carried
over to brain or blood.

## Limits

- Report `ambient_de` results next to a standard pseudobulk test. The
  output has both (`FDR` and `naive_FDR`).
- It is slightly liberal. With group labels shuffled, so that nothing is
  real, it reported at least one gene in 20 of 168 tests; edgeR did in
  8.
- If a cell type looks like the ambient RNA itself, its contamination
  cannot be measured. Decant warns and borrows the value from the other
  samples.
- Contamination estimates can be wrong. In kidney the typical estimate
  was 89% too high.

## Changed in December 2026

- Decant now focuses on DE. Splice-aware correction, soup pooling,
  genotype-based estimates and the lysis diagnostic moved to
  [`parked/`](https://kroy3.github.io/Decant/parked).
- **Breaking:**
  [`decant()`](https://kroy3.github.io/Decant/reference/decant.md) no
  longer takes `obs_unspliced`, `obs_spliced`, `empties_unspliced`,
  `empties_spliced`, `allelic` or `basis`.

Everything else is in
[`NEWS.md`](https://kroy3.github.io/Decant/NEWS.md).

## More

[User guide](https://decant.readthedocs.io/en/latest/) \|
[Benchmarks](https://kroy3.github.io/Decant/validation/BENCHMARK.md) \|
[Test protocols, written before the
results](https://kroy3.github.io/Decant/validation/preregistration) \|
[Contributing](https://kroy3.github.io/Decant/CONTRIBUTING.md) \| MIT
license
