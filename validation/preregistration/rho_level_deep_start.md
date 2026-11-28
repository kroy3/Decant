# Pre-registration: the contamination level when the absent set collapses

Written after development on hgmm 1k/5k/10k v3, PBMC 4k, Smart-seq2 and
simulation, and before any of the judge mixtures below were downloaded for
this question. The commit that adds this file is the timestamp. Amendments
go at the end, each made before the result it could affect.

Two earlier candidates for this problem failed (BENCHMARK 1f: a high start,
failed the held-out 5k checks; 1j: refitting rho from the absence mixture,
overshot hgmm 10k 1.5-2x). This is the third. **If it fails, the result is
recorded and no further candidate is tuned on these data.**

## Mechanism (development data, hgmm 10k v3; `trace_rho_fixed_point.R`)

Per cluster, the pass-1 fixed point of `estimate_rho_cluster()` starts at
the low decile of count / soup-expectation ratios over genes with
`e >= 4 * min_expected`. At realistic rho those genes expect less than one
count, so the decile is zeros and the start lands on `floor_rho` (0.005,
truth 0.04 to 0.09). The overdispersion term needs 20 absent genes with 50
or more expected counts and so stays 0: the test is Poisson. At rho = 0.005
it rejects 97% of the truly absent, well-covered genes (6,362 of 6,547 in
the largest cluster); the fixed point, which can only drop genes above the
current rho, falls to about 0.0005 with 1 to 6 genes left. Four of five
clusters are then low-power and borrow 0.027 from a 104-cell cluster.

## Candidate: `start = "deep"` as the default

A cluster whose pass-1 absent set collapsed (absent soup share below
`min_absent_soup`, i.e. it would be low-power) is re-run from the low
decile of ratios over "deep" genes: those that expect `min_expected` counts
even at `floor_rho` and have a count. The re-run is kept only if its absent
set is not collapsed and its rho is <= `max_rho`. Every other cluster is
unchanged. No species information is used.

## Development record (all variants tried, in order)

| variant | gate_rho | hgmm 10k median cluster error / per-cell MAE | other |
|---|---|---|---|
| current (`low`) | pass | -43% / 0.0371 | |
| deep start for every cluster + deep genes' dispersion | **fail** (stress, rho 0 to 0.05 run high) | -3.6% / 0.0040 | |
| deep start for every cluster only | pass | -3.6% / 0.0040 | PBMC: 6 of 11 clusters above max_rho, borrowed; a test fails |
| dispersion only | **fail** (stress) | -2.4% / 0.0043 | |
| **deep start as fallback (candidate)** | pass | -3.6% / 0.0040 | PBMC, Smart-seq2, hidden-species tests identical to current; tests pass |

Candidate on development data: hgmm 5k median cluster error -28% -> -9%,
MAE 0.0175 -> 0.0130; hgmm 1k v3 unchanged (no cluster collapses). Its
known limit: a cluster whose fixed point settles low without collapsing
(hgmm 5k cluster 0: 0.017 against 0.030) is not touched.

## Judges (never compared with a rho truth before)

`hgmm_1k`, `hgmm_1k_v2`, `hgmm_6k`, `hgmm_12k`,
`10k_hgmm_3p_nextgem_Chromium_X`: used before only for ambient removal
scores (BENCHMARK 1g, 1h). Inputs and Seurat clusters exactly as
`benchmark_removal_heldout.R` builds them. hgmm 5k is no longer held out
(it judged 1f and 1l and was used in this development); this amends 1j's
list. hgmm_100 is reported, not judged.

Truth per cell from cross-species reads (as `benchmark_species_mixture_rho.R`).

## Metrics

Per judge dataset:
- **per-cell MAE** of rho against the truth;
- **cluster relative error**: each cluster's UMI-weighted rho against its
  UMI-weighted truth, summarised by the median over clusters;
- the number of clusters that borrow.

All-cell Spearman is reported only next to the per-cell spread it rests on
(1l showed it can rest on differences of 1e-5); it is not a criterion.

## Decision rule

Adopted as the default only if all hold:
1. mean per-cell MAE over the five judges is lower than the current code's;
2. no judge's MAE is more than 10% (relative) above the current code's;
3. the mean over judges of |median cluster relative error| is not higher
   than the current code's.

If no judge has a cluster whose absent set collapses, the candidate cannot
change anything there: the result is "not tested on held-out data", it is
not adopted, and that is recorded.

Guards, checked on the final code (all already pass in development):
`gate_rho()`, the test suite and CI's falsification gates; Smart-seq2 mean
rho no higher than the current code's and not NA; the hidden-species tests
still warn that rho is not identifiable; PBMC 4k median rho in 0.05 to
0.08; hgmm 1k v3 MAE within 5% of the current code's.

## Known weaknesses

- The truth assumes the empty droplets' profile is the ambient profile.
- Five mixtures, all cell lines (HEK293T / NIH3T3), clustered by one Seurat
  recipe whose output depends on package versions (1j).
- A gain on species mixtures does not show a gain in tissue, where the
  absent set rarely collapses (PBMC: unchanged).

## Amendments

None.
