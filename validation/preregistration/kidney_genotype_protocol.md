# Pre-registration: how the kidney genotype mixture is used

Written before Decant was run on any replicate of these data. Only rep1 has
been downloaded, and only its file layout and the truth table's column
names were looked at. The commit that adds this file is the timestamp.
Amendments go at the end, each made before the result it could affect.

## Why this file exists

This is likely the last clean per-cell truth available for the
contamination estimate: BENCHMARK 1m used up the human/mouse mixtures (no
unused 10x mixture is left, 1h; stop rule of 1m). Each replicate scored is
spent, so the split is fixed here, before any score.

## Data

Janssen et al. (2023), Genome Biology 24:140; Zenodo 10.5281/zenodo.15006097.
Mouse kidney, CAST/EiJ cells pooled with BL6 and 129S1 cells in each 10x
channel. Replicates: rep1, rep2, rep3 (whole cells), nuc2, nuc3 (nuclei).

- **Truth:** `perCell_noMito_CAST_binom.RDS`, column `contPerCell_binom`
  (with `CI_low`, `CI_high`, `nSNP`): the share of each CAST cell's reads
  that carry domesticus alleles. It counts **all** background (ambient RNA
  plus barcode swapping and chimeras); the record has no ambient-only
  estimate. Decant models ambient RNA only, so it is expected to sit
  somewhat below this truth.
- Decant never sees the SNPs or the strain labels.
- **Cells and clusters:** every called cell of the authors' `seurat.RDS`
  (all strains), clustered by its cell-type column; empty droplets from
  `raw_feature_bc_matrix.h5` by `split_droplets()` defaults. Using the
  authors' labels avoids the Seurat-version sensitivity found in 1j.
- **Scored cells:** CAST cells with a finite truth.

## Split (fixed by rule, not by size or by results)

- **Development: rep1.** Measuring the current code, diagnosis, and any
  candidate's design happen here only.
- **Judges: rep2 and rep3** (whole cells). Not scored by any code until a
  candidate and its rule are committed in a separate pre-registration.
- **Secondary report: nuc2 and nuc3** (nuclei; a different ambient
  profile). Reported separately, never averaged with the whole-cell judges,
  and not part of any decision rule.

## Metrics (per replicate)

- per-cell MAE of rho against the truth;
- per-cell median error, (median rho - median truth) / median truth;
- cluster relative error: each cluster's UMI-weighted rho against its
  UMI-weighted truth, summarised by the median over clusters **and** the
  worst cluster;
- the share of scored cells in clusters more than 25% off;
- number of clusters that borrow, and that are low-power.

Spearman is reported only next to the per-cell spread of rho it rests on.

## Rules any later candidate's decision rule must include

Because the truth includes non-ambient background, a candidate that raises
rho everywhere would look closer to it. So:
- the decision is relative to the current code on the judges;
- on the judges, the candidate may not raise rho in a cluster where the
  current code is already at or above that cluster's truth;
- the existing guards are binding: `gate_rho()`, the test suite and CI's
  falsification gates; Smart-seq2 mean rho no higher than the current
  code's and not NA; the hidden-species tests still warn; PBMC 4k median
  in 0.05 to 0.08.

## If rep1 shows no problem

If on rep1 the current code has no borrowing or collapsed cluster and the
level is within the truth's reach (no cluster more than 25% below it), no
candidate is designed on these data; the result is recorded and the judges
stay unspent.

## Amendments

1. *Before any judge was scored.* **Scale.** The truth is a share of
   non-mitochondrial reads (`noMito`), while rho is a share of all UMIs;
   here mitochondrial transcripts are 54% of the soup and 44% of the cells'
   UMIs. All metrics are computed on the truth's scale, per cell:
   rho_nm = rho x (1 - mitochondrial share of the soup) x UMIs / non-mito
   UMIs, and clusters are weighted by non-mito UMIs. `validate_genotype_mixture.R`
   does this. **Target.** Janssen et al. 2023 (Europe PMC PMC10278251)
   state that "the median contribution of barcode swapping to background
   noise is lower than 10% for all replicates" and that the majority of
   background molecules originates from ambient RNA. So the truth is scored
   directly; a correct ambient estimator should sit at most about 10%
   below it.
