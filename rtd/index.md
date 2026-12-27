# Decant

**Which differentially expressed genes are real, and which are ambient RNA?**

Every droplet experiment captures RNA that did not come from the cell in the
droplet: transcripts released by lysed cells float in the suspension and end
up in every droplet. When one group of samples carries more of this *ambient
RNA*, or *soup*, the genes of abundant cell types look differentially
expressed in every other cell type. Decant measures the soup from your own
empty droplets and puts it inside the differential expression test, instead of
subtracting it first. It can also remove the soup from the count matrix, for
plots and clustering.

[![Documentation Status](https://readthedocs.org/projects/decant/badge/?version=latest)](https://decant.readthedocs.io/en/latest/)

Source code: [github.com/kroy3/Decant](https://github.com/kroy3/Decant) ·
Changes: [NEWS](https://github.com/kroy3/Decant/blob/main/NEWS.md) ·
Issues: [GitHub issues](https://github.com/kroy3/Decant/issues)

---

## Install

```r
# install.packages("remotes")
remotes::install_github("kroy3/Decant")
```

Decant is an R package. Seurat is optional; edgeR is used for differential
expression. See [Installation](guide/01-Installation.md).

## Quick start

You need the **raw (unfiltered)** matrix: its empty droplets measure the
ambient RNA.

```r
library(Decant)
res <- DecantDE(obj, cell_type = "Microglia", sample_col = "donor",
                formula = ~ diagnosis, raw = raw_paths_by_donor)

subset(res, FDR < 0.05)       # hits after accounting for ambient RNA
subset(res, ambient_driven)   # standard edgeR hits that ambient RNA explains
```

`obj` is a Seurat object with raw counts, and `raw_paths_by_donor` a named list
with one raw matrix path per donor. Without Seurat, use `ambient_de()` on
pseudobulk counts ([Differential Expression](guide/09-Differential-Expression.md)).

To correct a count matrix for plots and clustering:

```r
obj <- RunDecant(obj, raw = "sample/outs/raw_feature_bc_matrix")   # adds a "Decant" assay
```

The full walk-through is in [Quick Start](guide/03-Quick-Start.md).

## What Decant does

| Function | Purpose | Status |
|---|---|---|
| `ambient_de()`, `DecantDE()` | Differential expression with each sample's ambient RNA inside the negative binomial model: `mu = native + ambient` | experimental |
| `decant()`, `RunDecant()` | Estimate contamination per cell and correct counts | stable |
| `correct_counts(method = "bayes_absent")` | Default correction: decides per gene and cluster whether a gene is expressed at all, and removes all counts of genes that are not; keeps counts too high to be ambient (doublets, rare expressers). Removes the most ambient RNA on species mixtures, at a small cost in retained native signal; no gain shown yet in real tissue | default |
| `correct_counts(method = "bayes_cell")` | Removes each count's expected ambient share only; keeps the most native signal | stable, previous default |
| `chirp()` | Ligand-receptor calls that do not mistake soup for signalling | experimental, simulation only |

Three rules hold throughout:

1. **The soup is measured, not guessed.** It comes from your empty droplets.
2. **Counts are never added.** Every corrected count lies between zero and
   the observed count, which is checked on every run.
3. **Every default is tested.** A default is enabled only after it passes a
   test against data with a known answer. Tests that went against Decant
   are published with the rest.

## How it compares

### Differential expression

To know the right answer, we took nuclei from nine control donors, split the
donors into two groups, halved 200 genes per cell type in one group or the
other, and gave every nucleus in one group about 15% extra ambient RNA. A
perfect method would report those 200 genes and nothing else.

| Genes reported: real / false | astrocytes | oligodendrocytes | microglia |
|---|---|---|---|
| **`ambient_de`** | **51 / 4** | **114 / 5** | 2 / 2 |
| SoupX, then edgeR | 25 / 1 | 86 / 4 | &lt;1 / &lt;1 |
| DecontX, then edgeR | 33 / 13 | 106 / 9 | 3 / 16 |
| `decant()`, then edgeR | 22 / 29 | 62 / 64 | 1 / 1 |
| edgeR, ambient RNA ignored | 51 / 146 | 88 / 65 | 8 / 52 |
| reference: edgeR, no RNA added | 28 / 2 | 89 / 6 | &lt;1 / &lt;1 |

In astrocytes, ignoring ambient RNA gives 51 real genes among 146 false ones.
SoupX removes the false genes but loses half of the real ones; `ambient_de()`
keeps the 51 and reports 4 false. Microglia, the main test, is a tie with SoupX:
there were too few for any method. **Give `ambient_de()` raw counts, not counts
corrected by `decant()`.** The full explanation is in
[Validation and Benchmarks](guide/12-Validation-and-Benchmarks.md).

### Corrected counts

All numbers are per-gene scores from the benchmark of Cargnelli et al.
(2026): **retain** is the share of a cell's own signal kept and **removal**
the share of ambient signal removed (1 is best). They are measured on 10x
human/mouse mixtures, where cross-species counts give the truth. All tools
were run on the same inputs.

| | Decant default (`bayes_absent`) | Decant `bayes_cell` | DecontX | SoupX |
|---|---|---|---|---|
| Removal, two mixtures never used in design | **0.891** | 0.531 | 0.655 | 0.529 |
| Retain, same mixtures | 0.9918 | **0.9945** | 0.9920 | 0.9931 |
| Retain, hardest mixture seen (hgmm 10k) | 0.961 | **0.986** | not run here | not run here |
| Retain, Smart-seq2 control with no ambient RNA | **0.990–0.998**¹ | **0.998**² | 0.952 | 0.989 |

¹ 0.998 in the original environment; 0.990 to 0.994 when re-measured in a
second one, with the old and new code alike, and 0.998 to 0.999 in a
third: the clustering packages' versions change it, not Decant. ² Not re-measured.

**What this means in practice:**

- **On species mixtures, the default removes the most of any tool run here.** It keeps about as
  much as DecontX: 0.02 points less on the pre-registered test. That missed
  the pre-stated bar; it was made the default by the maintainer's decision,
  and the record says so.
- **It costs native signal on hard data.** Against `bayes_cell` it keeps
  0.3 to 0.6 points less on most mixtures and 2.5 points less on the
  hardest. If keeping every native count matters most, use the previous
  default:

  ```r
  res <- decant(d$cells, d$empties, clusters = my_clusters, correction = "bayes_cell")
  ```

- **Its gain is shown only on species mixtures.** In real tissue its
  gene-level call almost never applies, and it then behaves as `bayes_cell`.
  On PBMC 4k it never applied and the output matched. In brain (six GSE272082
  libraries, pre-registered) it applied in 1 of 42 clusters, and microglia
  lost the same share of genes foreign to them as with `bayes_cell` (0.092
  against 0.091). Oligodendrocytes and astrocytes lost 2.7 points more
  foreign signal, from its cap rule, not its gene-level call; part of that is
  counts too high to be ambient.
- **Tiny clusters:** the one brain cluster where it applied had 9 cells, and
  it called 17,543 genes absent there, a degenerate fit. An information
  guard (at least 50 genes with 5 or more expected ambient counts) now sends
  such clusters back to the `bayes_cell` rule. Re-run on that cluster, it had
  9 such genes and the call no longer applies; nothing else in the six
  brain libraries changed (`validation/BENCHMARK.md`, 1k).

- **Neither rule removes counts that cannot be ambient.** On real PBMC data
  both keep counts far above what ambient RNA could produce, which DecontX,
  AmbiDose and scAR remove.

## Limits

Read these before relying on the output.

- **Contamination estimates can run low.** On one of four mixtures (hgmm
  10k) Decant underestimates contamination and ranks cells poorly; DecontX
  does better there.
- **A single cell type gives no estimate.** When the soup looks like the
  cells, contamination cannot be estimated from expression. Decant warns
  and asks for `rho`; the number it reports then is not reliable.
- **Skewed empty droplets are not detected.** Empty droplets that
  over-represent genes the cells also express make the estimate too low.
- **`ambient_de()` is experimental.** It removed ambient-driven false hits in
  simulation and on real nuclei with an added dose of ambient RNA. It has not
  yet been shown on differences that arise naturally: two such tests were
  null, because standard edgeR found no hits to remove. With shuffled labels
  it reports hits a little more often than standard edgeR. Report its hits
  together with a standard pseudobulk test.
- **`chirp()` is untested on real data.**
- **Ground truth comes from cell lines.** It is human/mouse mixtures and one
  negative control. The paper's genotype mixture and medium- and
  high-complexity datasets have not been run.

## User guide

1. [Installation](guide/01-Installation.md)
2. [Key Concepts](guide/02-Key-Concepts.md)
3. [Quick Start](guide/03-Quick-Start.md)
4. [Preparing Your Data](guide/04-Preparing-Your-Data.md)
5. [Running Decant](guide/05-Running-Decant.md)
6. [Seurat Integration](guide/06-Seurat-Integration.md)
7. [Estimation and Correction](guide/07-Estimation-and-Correction.md)
8. [Multi-Sample Experiments](guide/08-Multi-Sample-Experiments.md)
9. [Differential Expression](guide/09-Differential-Expression.md)
10. [Parked Modules](guide/10-Splice-Aware-and-Genotype-Modules.md)
11. [Diagnostics and Troubleshooting](guide/11-Diagnostics-and-Troubleshooting.md)
12. [Validation and Benchmarks](guide/12-Validation-and-Benchmarks.md)
13. [Function Reference](guide/13-Function-Reference.md)
14. [Cell-Cell Communication](guide/14-Cell-Cell-Communication.md)

## Validation

The validation is published in full in the source repository:

- [`validation/BENCHMARK.md`](https://github.com/kroy3/Decant/blob/main/validation/BENCHMARK.md):
  every benchmark and the changes that failed.
- [`validation/preregistration/`](https://github.com/kroy3/Decant/tree/main/validation/preregistration):
  tests whose criteria were committed before their data were seen.
- [`validation/SCORECARD.md`](https://github.com/kroy3/Decant/blob/main/validation/SCORECARD.md):
  where Decant is ahead, level or behind.

## Citation and license

Benchmark metrics follow Cargnelli et al. (2026). License: see
[LICENSE](https://github.com/kroy3/Decant/blob/main/LICENSE).
