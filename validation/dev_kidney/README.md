# Kidney development scripts (rep1 only; BENCHMARK 1n)

Run from the repo root, in order; `01` caches rep1's inputs. Scripts from
`05` on load `estimate_rho_cluster_dev.R`, a development copy of the
estimator with two arguments that were tried and never adopted:
`phi_floor` (dispersion used when the absent set cannot estimate its own)
and `two_sided_fit` (use the two-sided fixed point as the estimate). None of
these touches rep2, rep3, nuc2 or nuc3.

`10` to `12` test the one bounded candidate, `collapse_fallback =
"two_sided"` (now an opt-in in `R/`). The Smart-seq2 and hidden-species
guards were run with `benchmark_negative_control.R` and
`validate_species_mixture.R hgmm_1k_v3 hgmm_5k_v3 hgmm_10k_v3` after
temporarily making `"two_sided"` the default in `R/estimate_rho_cluster.R`;
Smart-seq2 mean rho rose from 0.00174 to 0.00619, failing the guard.
