# Pre-registration: Objective D, the ambient fraction inside `ambient_de()`

Written after the step-1 diagnosis (BENCHMARK 3e, `diagnose_de_rho.R`) and
before any of the code below was written or run. The commit that adds this
file is the timestamp. Amendments go at the end, each made before the result
it could affect.

## What step 1 found

- Current code reproduces 3b (GSE272082, GSE190015) and the 3c pancreas
  shuffles exactly.
- `max_rho` fires only in pancreas: 5 ductal donors (single-sample rho 0.86
  to 0.96, unchanged by the joint step) and 1 acinar donor. In brain the
  joint step corrects every runaway single-sample fit.
- Runaway single-sample fits are flagged by their own identifiability
  diagnostic: 95% interval width 0.06 to 0.33, against 0.002 to 0.03 for
  the others. But their intervals are centred on the wrong value.
- **Defect:** when the joint step cannot refine a sample (fewer than 50
  counts on the pooled absent set), it keeps the sample's start value and
  returns variance **0**. In pancreas ductal cells that is 21 of 23 donors.

## No clean judge

Every real DE dataset available here has shaped `ambient_de` (GSE272082:
3b diagnosis, 3d; GSE190015: 3b; GSE273597: 3c and `max_rho`). So the
evidence is the simulation gates plus "no worse" on these spent datasets.
That can show a change is more principled and harmless; it cannot show it
is better on new data, nor that `ambient_de` beats a standard test.

## Candidates (each an argument, default unchanged until adopted)

1. **`rho_var_fallback`** (bug fix). Where the joint step falls back to the
   start value, its variance is the single-sample fit's `rho_se^2` instead
   of 0.
2. **`rho_eb`** (replaces `max_rho`). After the joint step, a robust
   donor-level empirical Bayes:
   - centre m = median of the samples' rho, scale s = 1.4826 x MAD (at
     least 0.005);
   - a sample with |rho - m| > 3 sqrt(s^2 + v) is an outlier: it takes m,
     with variance s^2 + v_m (v_m: the median of the others' variances), and
     is named in the warning;
   - every other sample is shrunk: tau^2 = max(s^2 - median(v), 0),
     w = tau^2 / (tau^2 + v), rho = w rho + (1 - w) m, variance w v;
   - `max_rho` is not used. Stop as now if fewer than 2 samples are not
     outliers.
   The threshold 3 and the MAD scale are fixed here.
3. **`ql_robust`**: `limma::squeezeVar(..., robust = TRUE)` for the residual
   variances (as edgeR's `glmQLFit(robust = TRUE)`). Named so as not to
   clash with `robust`, the Huber weights.

Candidate 2 is tested with candidate 1 on (it uses the variances); 1 and 3
are each tested alone against the current code.

## Binding guards, per candidate

- `gate_ambient_de()` and `gate_ambient_de_cohort()` pass, false-positive
  rate and power within 0.01 of the current code's;
- the test suite and CI's falsification gates pass;
- 3b: for each dataset and cell type, shuffles with a hit and the maximum
  hits are no higher than the current code's (24 shuffles each);
- pancreas: for each cell type, shuffles with a hit and the maximum hits
  are no higher than the current code's (24 shuffles each);
- true-label hits are reported, not gated.

A candidate that passes all guards is adopted as the default; one that
fails any is left as an opt-in labelled not adopted, or removed, and the
result is recorded either way. No candidate is tuned after its result.

## Amendments

None.
