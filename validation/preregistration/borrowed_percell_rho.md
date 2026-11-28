# Pre-registration: per-cell rho in clusters that borrow rho

Written before any hgmm data were downloaded or looked at for this question.
The commit that adds this file is the timestamp. Amendments go at the end,
each made before the result it could affect, with its reason.

## Problem

A cluster with almost no absent genes borrows its rho from the other
clusters (`estimate_rho_cluster()`), but its cells are then shrunk toward
that value using the cluster's own few "absent" genes. In the simulation of
`test-identifiability.R` (one type dominates the soup; seeds 3 to 12,
measured before this file was written):

| per-cell rho in the borrowed cluster | mean abs. error vs truth |
|---|---|
| current (shrinkage on own absent genes) | 0.119 |
| rescaled to the borrowed level (UMI-weighted mean = borrowed rho) | 0.071 |
| flat (every cell = borrowed rho) | 0.046 |

Within-cluster Spearman with the truth: 0.02 in borrowed clusters (range
-0.06 to 0.05) against 0.99 in the same simulation's other clusters. So in
simulation a borrowed cluster's per-cell ranking is noise. BENCHMARK 1j
warned that flattening would erase the only within-cluster ranking on hgmm
10k, so the decision is made on real data with a per-cell truth.

## Candidates

- **rescale:** multiply a borrowed cluster's per-cell posteriors so their
  UMI-weighted mean equals the borrowed rho (ranking kept).
- **flat:** every cell of a borrowed cluster gets the borrowed rho.
- Implausible clusters already get the flat value; unchanged.

## Data and truth

hgmm 1k, 5k and 10k v3 (10x), inputs and Seurat clusters exactly as
`benchmark_removal_heldout.R` builds them. Per-cell truth from cross-species
reads, as `benchmark_species_mixture_rho.R`: for a human cell,
rho_true = (mouse share of its UMIs) / (mouse share of the soup), and the
reverse for mouse cells.

**Judge: hgmm 5k.** hgmm 10k (development data: diagnosed in 1f) and 1k
are reported, not judged. If hgmm 5k has no borrowed cluster, 10k is the
judge and the result is labelled as resting on development data.

## Decision rule

1. Compute, for each borrowed cluster of the judge, the within-cluster
   Spearman of the CURRENT per-cell rho against rho_true. Let S be its
   cell-weighted mean over borrowed clusters.
2. If S >= 0.3, the ranking carries signal: the candidate is **rescale**.
   Otherwise it is **flat**.
3. The candidate is adopted only if all of these hold:
   - on the judge, its mean absolute error against rho_true over borrowed
     clusters' cells is lower than the current code's;
   - on the judge, the per-cell Spearman over all cells is not lower than
     the current code's by more than 0.02;
   - `gate_rho()` passes and the test suite passes;
   - PBMC 4k median rho stays within 0.05 to 0.08.
4. Otherwise the code is not changed, and the result is recorded.

The 0.3 threshold and the rule are fixed here and not tuned afterwards.

## Known weaknesses

- The cross-species truth assumes the soup is the empty-droplet profile and
  that within-species ambient RNA follows the same rho; it is an estimate.
- The hgmm v3 mixtures were seen while `bayes_absent` was designed, but not
  for this question.
- Clusters depend on the Seurat version (1j); the borrowed set may differ
  from the original environment.

## Amendments

None.
