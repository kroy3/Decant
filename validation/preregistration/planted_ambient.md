# Protocol: a known dose of real ambient RNA planted in real nuclei

Written before any cell typing, correction or differential expression was run
for this test (26 December 2026). Amendments go at the end, each with its
reason and what had been seen when it was made.

## Question

`ambient_de()` had only been shown to remove ambient-driven hits in a
simulator built on its own model, where correcting the counts and then
running edgeR did as well (BENCHMARK 3). On real data the standard test found
nothing to remove (3c, 3d). Here real nuclei are given a known extra dose of
their own donor's ambient RNA in one arm. **Does `ambient_de()` beat
correct-then-test when the cells, the donors' variability and the soup are
real?**

## Data

GSE190015, nine control donors (TWCC-JC1 to JC9, occipital cortex, one
batch). No disease in either arm. These donors were used before for
shuffled-label calibration (3b), never for this question.

- Nuclei: barcodes with >= 500 UMIs and >= 300 genes.
- Empty droplets: 1 to 100 UMIs, split at random into two halves. Half P is
  only used for planting; every method measures the soup on half M.
- Cell types: the per-cell marker rule of `region_leakage.md`.
- Tested types: microglia (**primary**); astrocytes and oligodendrocytes
  (secondary). A donor needs >= 20 nuclei of the type.

## What is planted

Arm A keeps its counts. Arm B gets extra ambient RNA in **every** nucleus:
each nucleus with T counts gains Poisson(T * d/(1-d) * h) molecules drawn from
the pooled UMIs of its own donor's half P; h is gamma with mean 1 and CV 0.3;
d is the donor's dose, uniform within +/-30% of the nominal one.

| condition | nominal dose | source of the planted RNA |
|---|---|---|
| none | 0 | nothing (calibration and power without leakage) |
| low | 0.05 | half P |
| **high (primary)** | 0.15 | half P |
| mismatch (stress) | 0.15 | 70% half P, 30% the donor's own neuronal nuclei: soup the empty droplets do not fully describe |

Known differential expression: for each tested type, 200 genes that the type
expresses (>= 30 CPM pooled over donors, and at least as high as in the
soup), chosen at random. 100 are binomially thinned to half in arm A's nuclei
of that type, 100 in arm B's. This happens before planting. **Every other
gene is null, so any call on it is false.**

Split: the 24 arm assignments (4 donors in arm B, 5 in arm A) of
`validate_de_calibration.R`, seed 7, for every method.

## Methods (all at FDR < 0.05)

Every correction runs per donor on all its nuclei with the marker cell types
as clusters, then pseudobulk and edgeR quasi-likelihood (filterByExpr, TMM,
estimateDisp, glmQLFit, glmQLFTest).

1. edgeR on uncorrected counts
2. `ambient_de()`, defaults
3. Decant correction (`decant()`, defaults), then edgeR
4. SoupX, then edgeR
5. DecontX (with empty droplets), then edgeR
6. FastCAR, then edgeR
7. edgeR on uncorrected counts, dropping genes whose maximum ambient share
   averages above 10% (`DropletUtils::ambientContribMaximum`, the rule in the
   Bioconductor OSCA book)
8. Reference, not a competitor: edgeR on the same nuclei without the planted
   RNA. This is what a perfect correction of the planted dose would give.

CellBender is not run: nine donors by five versions on a CPU is out of reach
here.

## Measures, averaged over the 24 splits

False hits (calls on null genes), false discovery proportion (0 if no
calls), power (planted genes called in the right direction, of 200).

## Pre-stated outcome (microglia, high dose)

- **Precondition:** edgeR on uncorrected counts makes >= 5 false hits on
  average. Otherwise the test is null.
- A method is **usable** if its mean false discovery proportion is <= 0.10.
- **Advantage:** `ambient_de` is usable and its power is >= 0.05 above every
  other usable method.
- **Level:** usable, and within 0.05 of the best usable method either way.
- **Behind:** not usable, or >= 0.05 below another usable method.

The same labels are reported for the secondary types and conditions, marked
secondary. No default is changed on the basis of this test.

## Known weaknesses

- The dose is planted. The mechanism (adding molecules) is the physical one,
  but how large such differences are in real case/control studies is not
  tested here.
- 24 splits of nine donors overlap, so they are not independent. No p-value is
  attached to the comparison of methods.
- Nuclei already carry their own, unknown ambient RNA.
- The planted share is proportional to a nucleus's counts, as every method
  here assumes. The mismatch condition is the only one that breaks a shared
  assumption.
- The author of `ambient_de()` designed the test.

## Amendments

**1 (before any test was run).** Each donor is capped at 4,000 nuclei, drawn at
random from all its nuclei (seed fixed per donor), for every method alike.
Reason: run time. On one version of donor JC1 (2,276 nuclei) the four
corrections took 77 s together, 46 s of it DecontX; all nuclei would have taken
well over an hour. Seen when this was made: droplet and UMI counts per donor,
JC1's cell-type counts (40 microglia), and those timings. No pseudobulk had
been tested. The DE genes are picked again from the capped data. The FastCAR
wrapper was fixed at the same time (FastCAR does not import
`qlcMatrix::rowMax`) and checked on a case with a known answer.

**2 (after the microglia results and most astrocyte results were seen;
exploratory, no pass criterion).** `ambient_de` had about twice the power of
SoupX then edgeR in astrocytes, but it had the same advantage when nothing was
planted, and it beat edgeR on nuclei without the planted dose. That cannot come
from handling the planted RNA. `ablate_planted_ambient.R` separates the two
parts of `ambient_de()`: its ambient term, and its test (Huber weights, trended
dispersion, moderated quasi-likelihood F-test).

**3 (engineering, no change of method).** The first run was stopped twice: the
linear-algebra library oversubscribed the two cores, and two workers collided
while loading a package. Corrections already saved were kept; the ambient share
of method 7 is now computed once per sample, over all genes with a count in the
cells or the soup.
