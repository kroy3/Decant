# Decant

[![Documentation
Status](https://readthedocs.org/projects/decant/badge/?version=latest)](https://decant.readthedocs.io/en/latest/)

Contamination-aware differential expression for single-cell and
single-nucleus RNA-seq: which hits are real, and which come from ambient
RNA? Decant models ambient RNA inside the test instead of subtracting it
first. No other ambient RNA tool we found offers this.

## Documentation

Full documentation:
**[decant.readthedocs.io](https://decant.readthedocs.io/en/latest/)**

| Start here |  |
|----|----|
| [Installation](https://decant.readthedocs.io/en/latest/guide/01-Installation/) | Install Decant and its optional dependencies |
| [Quick Start](https://decant.readthedocs.io/en/latest/guide/03-Quick-Start/) | A complete run on simulated data with a known answer |
| [Running Decant](https://decant.readthedocs.io/en/latest/guide/05-Running-Decant/) | Arguments, the result object, your own data |
| [Seurat Integration](https://decant.readthedocs.io/en/latest/guide/06-Seurat-Integration/) | [`RunDecant()`](https://kroy3.github.io/Decant/reference/RunDecant.md) and [`DecantDE()`](https://kroy3.github.io/Decant/reference/DecantDE.md) on Seurat objects |
| [Estimation and Correction](https://decant.readthedocs.io/en/latest/guide/07-Estimation-and-Correction/) | How contamination is estimated; the correction rules and when to use each |
| [Differential Expression](https://decant.readthedocs.io/en/latest/guide/09-Differential-Expression/) | Contamination-aware DE with [`ambient_de()`](https://kroy3.github.io/Decant/reference/ambient_de.md) |
| [Diagnostics and Troubleshooting](https://decant.readthedocs.io/en/latest/guide/11-Diagnostics-and-Troubleshooting/) | Warnings, checks and what to do about them |
| [Validation and Benchmarks](https://decant.readthedocs.io/en/latest/guide/12-Validation-and-Benchmarks/) | Ground-truth results, including where Decant is behind |

The same user guide is on the [GitHub
wiki](https://github.com/kroy3/Decant/wiki).

## What is new

1.  **Contamination-aware differential expression**
    ([`ambient_de()`](https://kroy3.github.io/Decant/reference/ambient_de.md),
    [`DecantDE()`](https://kroy3.github.io/Decant/reference/DecantDE.md)).
    When disease tissue releases more ambient RNA than controls, an
    abundant cell type’s disease genes leak into every other cell type
    and are reported as differentially expressed. Existing tools correct
    counts and then test. Decant puts each sample’s measured ambient
    RNA, and its uncertainty, inside the negative binomial model:
    `mu = native expression + ambient`. It supports covariates and is
    robust to outlier samples in large cohorts. **Status:
    experimental.** On real nuclei given a known extra dose of their own
    ambient RNA, it was the only one of seven methods that kept false
    calls under 10% in every setting (see [How it
    compares](#how-it-compares)). It has not yet been shown to remove
    ambient-driven hits that arise naturally in a case/control study
    (see [Limits](#limits)).
2.  **Correction that decides whether a gene is expressed at all**
    (`bayes_absent`, the default). For each gene in each cluster it
    computes the probability that the cluster does not express the gene,
    from the gene’s count in the cluster against its count in the empty
    droplets, and removes all counts of genes it does not express.
    Counts far above what ambient RNA could produce in a cell (doublets,
    rare expressers) keep their molecules. On two 10x mixtures never
    used in its design it removed the most ambient RNA of every tool run
    here on species mixtures; in real tissue it has not yet shown a gain
    (see How it compares).
3.  **Never adds counts.** Corrected counts are bounded by the observed
    counts, checked on every run.
4.  **Ambient-aware ligand-receptor calls**
    ([`chirp()`](https://kroy3.github.io/Decant/reference/chirp.md)). A
    ligand made by the cell type that dominates the soup is detected in
    every cluster, so the usual detection rule makes every cluster look
    like a sender.
    [`chirp()`](https://kroy3.github.io/Decant/reference/chirp.md) calls
    a gene in a cluster only when its count is well above what ambient
    RNA would put there, and scores pairs on the excess. **Status:
    experimental, simulation only** (see [Limits](#limits)).
5.  **Every default is gated.** Each component must pass a falsification
    test against ground truth in CI. Components that failed are kept off
    and documented.

## How it compares

### Correction against experimental ground truth

Two datasets from the benchmark of Cargnelli et al. (2026), scored with
the paper’s metrics. Retain is the share of the cell’s own signal that
is kept, and removal the share of ambient signal removed, both per gene,
1 is best. Decant, SoupX and DecontX were run on the same inputs.
CellBender’s numbers are the paper’s own, not a run here.

|  | Decant `bayes_absent` (default) | Decant `bayes_cell` | SoupX | DecontX | CellBender (published) |
|----|----|----|----|----|----|
| 2 mixtures never used in design (hgmm 1k): retain | 0.9918 | **0.9945** | 0.9931 | 0.9920 | not run |
| 2 mixtures never used in design (hgmm 1k): **removal** | **0.891** | 0.531 | 0.529 | 0.655 | not run |
| mixtures 1k, 5k, 10k v3 (seen in design): retain | 0.982 | **0.992** | 0.982 | 0.984 | not run |
| mixtures 1k, 5k, 10k v3 (seen in design): **removal** | **0.862** | 0.444 | 0.679 | 0.637 | not run |
| mixture 20k (used in developing the estimate): retain / removal | 0.979 / **0.873** | 0.989 / 0.616 | 0.992 / 0.345 | 0.983 / 0.722 | **0.996** / 0.729 |
| medium complexity: human islets + mouse spike-ins, 1 sample (report): retain / removal | 0.968 / **0.713** | 0.977 / 0.656 | **0.977** / 0.509 | not run | not run |
| Smart-seq2, no ambient RNA: retain | 0.990–0.998† | 0.998‡ | 0.989 | 0.952 | 0.797 |

† 0.998 in the original environment; 0.990 (PCA clusters) and 0.994
(Harmony clusters) when re-measured in a second one, with the old and
new code alike; 0.998 to 0.999 again in a third run (harmony 2.0.5). The
difference comes from the clustering packages’ versions, not from Decant
(`validation/BENCHMARK.md`, 1j and 1l). ‡ Not re-measured in the second
environment.

**The mixture rows reproduce exactly.** Re-run in a second environment
with both the code that produced them (db6f672) and the current code,
every held-out mixture number above matched the record to the printed
digits, as did `bayes_cell` on the 20k mixture
(`validation/BENCHMARK.md`, 1o). Only the Smart-seq2 control moved. The
default’s 20k row is new in that re-run.

**On human/mouse mixtures the default removes the most ambient RNA of
every tool run here, at a small cost in the cells’ own signal. In real
tissue (brain, blood) it has not shown a gain over `bayes_cell`; see
below.** On the two mixtures that judged it (downloaded only after the
method was frozen and the criteria were committed) it removed 0.891 of
ambient signal against DecontX’s 0.655, and kept 0.9918 against
DecontX’s 0.9920. That missed the pre-stated bar of keeping at least as
much as DecontX by 0.02 points; it was made the default by the
maintainer’s decision anyway (`validation/BENCHMARK.md`, 1h).

What it costs, against the previous default `bayes_cell`:

- 0.3 to 0.6 points of native signal on most mixtures, and 2.5 points on
  the hardest (hgmm 10k: 0.961 against 0.986).
- **Its gain is shown only on species mixtures.** In real tissue its
  gene-level call almost never applies, and it then behaves as
  `bayes_cell`. On PBMC 4k it never applied and the output matched. In
  brain (six GSE272082 libraries, pre-registered) it applied in 1 of 42
  clusters, and microglia lost the same share of genes foreign to them
  as with `bayes_cell` (0.092 against 0.091). Oligodendrocytes and
  astrocytes lost 2.7 points more foreign signal, from its cap rule, not
  its gene-level call; part of that is counts too high to be ambient.
- **Tiny clusters:** the one brain cluster where it applied had 9 cells,
  and it called 17,543 genes absent there, a degenerate fit. An
  information guard (at least 50 genes with 5 or more expected ambient
  counts) now sends such clusters back to the `bayes_cell` rule. Re-run
  on that cluster, it had 9 such genes and the call no longer applies;
  nothing else in the six brain libraries changed
  (`validation/BENCHMARK.md`, 1k).

Use `correction = "bayes_cell"` when keeping every native count matters
more than removing the soup. Results on further mixtures and the history
of the contamination estimate are in
[`validation/BENCHMARK.md`](https://kroy3.github.io/Decant/validation/BENCHMARK.md),
sections 1c to 1h.

### Correction: six tools on real 10x PBMC 4k data

Same cells, soup and clusters for every tool. “Ambient-compatible”
foreign counts are marker counts in cell types that do not express the
marker, at a level ambient RNA could explain; “not ambient” are those
too high to be ambient, mostly B-cell doublets. A good tool removes the
first and keeps the second.

|  | Decant² | SoupX | DecontX | CellBender¹ | AmbiDose | scAR |
|----|----|----|----|----|----|----|
| ambient-compatible foreign counts removed | 88–95% | 76–94% | 97–100% | 54–98% | 67–79% | 99–100% |
| counts that are not ambient removed (lower is better) | 14–37% | 12–31% | 96–100% | 4–68% | 82–100% | 58–82% |
| native marker signal lost | 1–4% | 1–2% | 2–6% | 0–1% | 0–6% | 18–26% |
| counts added | 0 | 0 | 0 | 0 | 0 | 727,390 |
| run time (4 CPU cores) | 11 s | 12 s | 34 s | 55 min | 73 s | 15 min |

¹ Reduced CPU configuration; CellBender is designed for a GPU.

² Decant’s column was measured with an earlier version, before
`bayes_absent` became the default. The current default on the same data
and scorer removes 94.3 / 95.3 / 86.6% of ambient-compatible foreign
counts (immunoglobulin / monocyte / NK), 12.0 / 16.1 / 25.4% of counts
that are not ambient, and 1.3 / 4.5 / 2.1% of native marker signal,
adding 0 counts (`validation/BENCHMARK.md`, 1l).

Decant removes more ambient-compatible counts than SoupX and AmbiDose on
all three marker sets and than CellBender (as run here) on two of three.
It keeps the counts that are not ambient, which DecontX, AmbiDose and
scAR remove, and it is as fast as the fastest tool. DecontX removes 5 to
9 points more of the ambient-compatible counts. Details and caveats:
[`validation/BENCHMARK.md`](https://kroy3.github.io/Decant/validation/BENCHMARK.md).

### Differential expression: real nuclei, known ambient dose

Nuclei from nine control donors (GSE190015, brain), split into two arms
24 ways. One arm gained about 15% extra RNA drawn from each donor’s own
empty droplets, and 200 genes per cell type were halved in one arm, so
every other call is false. The protocol was fixed before the test was
run. Each cell shows **false calls among all calls / true changes
found**, at FDR \< 0.05.

|  | astrocytes | oligodendrocytes | microglia (primary) |
|----|----|----|----|
| **`ambient_de`** | 6% / **26%** | 4% / **57%** | 7% / 1% |
| SoupX, then edgeR | 2% / 13% | 4% / 43% | 4% / 0% |
| DecontX, then edgeR | 14% / 17% | 6% / 53% | 65% / 2% |
| Decant’s own correction, then edgeR | 14% / 11% | 14% / 31% | 16% / 1% |
| edgeR + Bioconductor’s ambient filter | 21% / 8% | 8% / 14% | 15% / 2% |
| FastCAR, then edgeR | 39% / 26% | 19% / 43% | 81% / 4% |
| edgeR, uncorrected | 39% / 26% | 20% / 44% | 80% / 4% |

- **The primary test, microglia, came out level with SoupX then edgeR.**
  There were too few microglia for any method to find the true changes.
- In the two larger cell types `ambient_de` found more true changes than
  SoupX then edgeR in every split. Its lead over DecontX in
  oligodendrocytes is small.
- Across four conditions and three cell types, `ambient_de` stayed under
  10% false calls in 12 of 12, SoupX in 10, DecontX in 7.
- **For differential expression, use
  [`ambient_de()`](https://kroy3.github.io/Decant/reference/ambient_de.md),
  not Decant’s corrected counts:** those gave 28 and 64 false calls per
  split in the two larger types.
- CellBender was not run. The dose was planted, in one tissue. Details:
  [`validation/BENCHMARK.md`](https://kroy3.github.io/Decant/validation/BENCHMARK.md),
  section 3f.

### Differential expression (simulated case/control studies)

|  | leaked genes called (of 80), 6 vs 6 | null false-positive rate, 6 vs 6 | null false-positive rate, 50 vs 50, confounding batch |
|----|----|----|----|
| **`ambient_de`** | **0** | **0.05** | **0.05** |
| DecontX, then edgeR | 1 | 0.05 | not run |
| SoupX, then edgeR | 2.5 | 0.04 | not run |
| naive edgeR | 53 | 0.22 | 0.45 |
| naive Wilcoxon | not run | not run | 0.46 |
| subtract ambient, then Wilcoxon | not run | not run | 0.14 |

Nominal false-positive rate 0.05. In the 6 vs 6 study, correcting with
Decant and then running edgeR was as good as `ambient_de`; on real
nuclei it was not (above).

**Calibration on real data.** Condition labels shuffled between donors
so that there is nothing to find, 24 shuffles per cell type. A
calibrated test reports a hit in a few shuffles, and few genes when it
does.

| data, cell types | `ambient_de`: shuffles with a hit | most hits in one shuffle | naive edgeR: shuffles with a hit |
|----|----|----|----|
| GSE272082 brain, AD vs control; microglia, oligodendrocytes | 4 of 48 | 9 | 1 of 48 |
| GSE190015 brain, nine controls; microglia, oligodendrocytes | 5 of 48 | 1 | 3 of 48 |
| GSE273597 pancreas, T1D vs control; acinar | 1 of 24 | 1 | 0 of 24 |
| GSE273597 pancreas; ductal | 4 of 24 (before this release: 5, up to **2,300** genes) | 1 | 0 of 24 |
| GSE273597 pancreas; alpha | 6 of 24 | 5 | 4 of 24 |

On the pancreas data, for 6 of 23 donors the ductal ambient fraction
came out at 0.86 to 0.96 (the others 0.02 to 0.16): a single cell type’s
pseudobulk cannot always identify its own ambient fraction. The model
treated most of those donors’ counts as soup, and splits that separated
them gave over a thousand false hits. `ambient_de` now replaces a value
above `max_rho` (0.5) with the median of the other samples, adds their
spread to its uncertainty, and warns. That removed the false hits; it
changed nothing on the two brain datasets. The pancreas data were used
to find the problem, so they do not show the guard works elsewhere.
`ambient_de` is slightly more liberal than naive edgeR overall (hits in
20 of 168 shuffles against 8, never more than 9 genes). Details:
[`validation/BENCHMARK.md`](https://kroy3.github.io/Decant/validation/BENCHMARK.md),
sections 3b and 3c.

An earlier problem, the cause of hits in most shuffles on the brain data
(82 of 96 tests, up to 574 genes), was fixed by using edgeR’s trended
dispersion (section 3b).

## Install

``` r

remotes::install_github("kroy3/Decant")
```

## Quick start

The raw (unfiltered) matrix is required: its empty droplets measure the
ambient RNA.

``` r

library(Decant)
raw <- read_10x_counts("sample/outs/raw_feature_bc_matrix")
cells <- colnames(read_10x_counts("sample/outs/filtered_feature_bc_matrix"))
d <- split_droplets(raw, cells = cells)
res <- decant(d$cells, d$empties, clusters = my_clusters)
res$corrected   # corrected counts, sparse
res$rho         # per-cell contamination
```

From Seurat:

``` r

obj <- RunDecant(obj, raw = "sample/outs/raw_feature_bc_matrix")  # new "Decant" assay

res <- DecantDE(obj, cell_type = "Microglia", sample_col = "donor",
                formula = ~ diagnosis, raw = raw_paths_by_donor)
subset(res, ambient_driven)   # hits a standard pipeline reports that the soup explains
```

## Limits

- **The contamination estimate is far off in kidney**, the one tissue
  with a per-cell truth so far (a genotype mixture, one development
  replicate; `validation/BENCHMARK.md` 1n): the median is 89% too high,
  most cell types borrow rho from one cluster, and low-mitochondria
  types come out too low. A fix that brought the median to the truth
  there raised rho on a sample with no ambient RNA and was not adopted.
  In tissue like this, supply `rho` from another method (CellBender
  estimated it best in the dataset’s own paper) or treat the estimate
  with caution.
- Other ground truth is human/mouse cell-line mixtures and one negative
  control. On five held-out mixtures the estimate is within 4 to 15% at
  the median, but on hgmm 12k half the cells sit in two clusters 60 to
  70% low, and on hgmm 10k most clusters collapse and borrow a value 29
  to 43% low (BENCHMARK 1m). On the paper’s medium-complexity sample
  (mouse spike-ins in human islet soup, a cell line in tissue soup) the
  estimate was within 1.4% at the median and SoupX’s 38% low (1p); its
  high-complexity dataset has no empty droplets on GEO and is not run.
- When the soup resembles the cells (a single cell type), contamination
  cannot be estimated from expression. Decant then warns and asks for
  `rho`; the number it reports in that case is not reliable.
- Memory: about 9.5 GB for 11,000 cells and 1.9 million empty droplets.
- **[`ambient_de()`](https://kroy3.github.io/Decant/reference/ambient_de.md)
  is experimental.** Before this release it was not calibrated in
  pancreas ductal cells; in microglia, 7 to 9% of its calls were false
  at a nominal 5%. That it removes ambient-driven hits a standard test
  reports is shown in simulation and on real nuclei with a planted dose,
  not yet on differences that arise naturally. Two pre-registered
  real-data tests (pancreas, T1D vs control; brain regions within
  donors) could not show it: the standard test found no ambient-driven
  hits to remove (`validation/BENCHMARK.md`, 3c and 3d). Until there is
  real-data evidence, report `ambient_de` hits together with a standard
  pseudobulk test. Analyses made with earlier versions should be rerun.
- **[`chirp()`](https://kroy3.github.io/Decant/reference/chirp.md) is
  experimental and untested on real data.** On simulated data it made no
  false sender calls where the 10% detection rule made 608-944 and
  correcting with `bayes_cell` first still left 70-388. The simulator
  matches its model, CellChat and CellPhoneDB were not run, and it
  misses most pairs expressed at 5-20 per 10k. It relies on `rho`; with
  `rho` at half its true value it made up to 100 false calls.
- Empty droplets that over-represent genes the cells also express are
  not detected and make the contamination estimate too low.

Four modules outside this focus (splice-aware correction, hierarchical
soup pooling, genotype-based contamination, lysis diagnostic) are in
[`parked/`](https://kroy3.github.io/Decant/parked) and are no longer
part of the package.

The full scorecard, design notes and history are in
[`validation/SCORECARD.md`](https://kroy3.github.io/Decant/validation/SCORECARD.md);
changes are in [`NEWS.md`](https://kroy3.github.io/Decant/NEWS.md).

## Development

``` r
devtools::test()                              # unit tests
Rscript scripts/run_falsification_gates.R     # falsification gates (also run in CI)
Rscript scripts/check_user_guide.R            # run every example in the user guide
Rscript scripts/build_user_guide.R            # copy wiki/ into the website articles
# the GitHub wiki is updated from wiki/ by .github/workflows/wiki.yaml;
# Read the Docs rebuilds from main (.readthedocs.yaml, mkdocs.yml, rtd/)
```

## Contributing

Bug reports and pull requests are welcome. See the [contributing
guide](https://kroy3.github.io/Decant/CONTRIBUTING.md) for setup and
places to start.

## License

MIT.
