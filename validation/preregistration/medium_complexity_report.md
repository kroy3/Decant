# Pre-registration: the medium-complexity species mixture, as a report

Written before Decant or any tool was run on these data. Only the file
layout and the annotation's species counts were looked at. The commit that
adds this file is the timestamp.

## Data

GSE147203 / GSE142465, sample GSM4228200 (MF179), the medium-complexity
dataset of Cargnelli et al. 2026 (Frontiers in Bioinformatics; Europe PMC
PMC13533975): human islets of Langerhans spiked with human Jurkat and mouse
32D cells (Marquina-Sanchez et al.). Cell Ranger 2 raw matrices for hg19 and
mm10 (empty droplets included) and the authors' per-barcode species call
(`MF179_CellAnnotation_final.tsv.gz`: 4,817 human, 1,405 mouse). It is the
only sample of the series with matrices on GEO. The high-complexity dataset
(GSE207393) has only a filtered count table on GEO and cannot be used
without realignment.

## Use

**A report, not a judge.** It is scored once with the current default and
with `bayes_cell`, beside SoupX; nothing is designed, tuned or chosen on it,
and any later candidate may not cite it as held-out evidence.

- Cells: the annotated barcodes; empties: raw barcodes with 1 to 100 UMIs
  (the held-out benchmark's rule); clusters: the Seurat recipe of
  `benchmark_removal_heldout.R` (resolution 0.1).
- Scored cells: the mouse 32D spike-ins, the species opposite to the islets,
  as in the paper.
- Metrics: the paper's retain and removal scores on the scored cells; rho
  against the cross-species per-cell truth (per-cell MAE, per-cell median
  error, cluster relative error with the median and worst cluster, share of
  cells in clusters more than 25% off).

## Amendments

None.
