# Contributing to Decant

Bug reports and pull requests are welcome. For a new method or a changed
default, open an issue first, because it will need evidence (see below).

## Setup

You need R 4.1 or newer. From a clone of the repository:

``` r

install.packages("devtools")
devtools::install_deps(dependencies = TRUE)
devtools::test()
```

`edgeR` and `limma` come from Bioconductor:
`BiocManager::install(c("edgeR", "limma"))`.

## Reporting a bug

Include the code you ran, the full error or warning, and
[`sessionInfo()`](https://rdrr.io/r/utils/sessionInfo.html). A small
simulated example helps most. Don’t post patient data or unpublished
counts.

## Pull requests

- Keep each one to a single change, and say why it’s needed.
- Add tests in `tests/testthat/` for new behavior.
- Function documentation is written as roxygen comments in `R/`. Run
  `devtools::document()` rather than editing `man/`.
- Edit the user guide in `wiki/`, then run
  `Rscript scripts/build_user_guide.R`.
  `Rscript scripts/check_user_guide.R` runs every example in it.
- Note changes users will see in `NEWS.md`.
- Run `devtools::check()` and
  `Rscript scripts/run_falsification_gates.R`. Both kinds of check run
  on the pull request.

## Changing a method or default

A component is on by default only if it passes its test against ground
truth. Decide what counts as success before you run the comparison, and
report the result even if it’s negative. Records are in
[`validation/`](https://kroy3.github.io/validation).

## Where to start

- [`read_10x_counts()`](https://kroy3.github.io/Decant/reference/read_10x_counts.md)
  reads matrix folders only. Support for 10x `.h5` files would help.
- [`chirp()`](https://kroy3.github.io/Decant/reference/chirp.md) has
  only been tested on simulated data. A test on real data is needed.

By contributing, you agree that your work is released under the
project’s MIT license.
