# Parked modules

Decant concentrates on contamination-aware differential expression
(`ambient_de()`, `DecantDE()`) and the contamination estimate and correction
it is compared with. These four modules do not serve that and are no longer
part of the package. The code is unchanged and none of it is exported, built
or run in CI.

| file | module | gate, when it was last part of the package |
|---|---|---|
| `R/module_splice.R` | splice-aware layer correction | pass (simulation) |
| `R/module_hier.R` | hierarchical multi-sample soup pooling | pass (simulation) |
| `R/module_allelic.R` | genotype-aware contamination estimate | pass (simulation) |
| `R/module_diagnose.R`, `R/benchmark.R` | structured-soup lysis diagnostic and its benchmark | pass as a diagnostic only; failed as a corrector |

To run one, from the repository root:

```r
pkgload::load_all(".")
e <- new.env(parent = asNamespace("Decant"))
for (f in list.files("parked/R", full.names = TRUE)) sys.source(f, envir = e)
e$gate_splice()
```

The arguments of `decant()` that switched them on (`obs_unspliced`,
`obs_spliced`, `empties_unspliced`, `empties_spliced`, `allelic`, `basis`) are
gone. To bring a module back, move its file to `R/`, restore its call in
`decant()` and its gate in `scripts/run_falsification_gates.R`.
