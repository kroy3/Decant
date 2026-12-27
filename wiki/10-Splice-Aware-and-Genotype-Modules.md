# Chapter 10. Parked Modules

Decant now concentrates on one question: which differential expression hits
are real, and which come from ambient RNA? Four modules that do not serve
that question have been moved out of the package. They are kept, with their
tests against simulated truth, in the repository's
[`parked/`](https://github.com/kroy3/Decant/tree/main/parked) folder.

| Parked module | What it did | Use instead |
|---|---|---|
| Splice-aware correction | Corrected spliced and unspliced layers separately | |
| Hierarchical soup pooling | Shrank a sample's soup towards the average of all samples | `decant()` uses each sample's own soup; `ambient_de()` has its own shrinkage (`soup_eb()`) |
| Genotype-based contamination | Estimated rho from foreign alleles in pooled donors | Estimate rho outside Decant and pass it as `rho` |
| Structured-soup lysis diagnostic | Estimated which cell types the soup came from | |

`parked/README.md` explains how to load a parked module.

---

**Previous:** [Chapter 9, Differential Expression](09-Differential-Expression) | **Next:** [Chapter 11, Diagnostics and Troubleshooting](11-Diagnostics-and-Troubleshooting)
