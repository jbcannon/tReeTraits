## Update to 0.1.4

This is an update to the version currently on CRAN (0.1.3, published 2026-09-24).

* Fixes an off-by-one in the cylinder pointers of QSMs read from PyTLidar
  (`parent_ID` and `extension_ID` now point at `cyl_ID`). This corrects
  `get_primary_branches()`, `internode_distances()` and
  `qsm_volume_distribution()`, which counted a branch's own continuation cylinder
  as an extra primary branch.
* `run_treeqsm()` gains a `seed` argument (default 1) so QSM fits are reproducible,
  and returns the PyTLidar version and seed in `qsm_pars`.
* The optional Python backend now requires PyTLidar >= 1.1. It is only used by
  `setup_pytlidar()` and `run_treeqsm()`; neither is run in examples (`\dontrun`),
  and the one test that fits a QSM is skipped on CRAN and when no PyTLidar
  environment is found, so checks on CRAN machines do not need Python.
* Adds a testthat test suite (`testthat` in Suggests).

## R CMD check results

0 errors | 0 warnings | 0 notes

Checked with `R CMD check --as-cran --no-manual` on:

* Windows 11, R 4.5.1 (local): the only NOTE was that README.md and NEWS.md
  could not be checked because pandoc is not installed on this machine
* GitHub Actions: ubuntu-latest (R release, R devel, R oldrel-1) and
  windows-latest (R release): OK

## Downstream dependencies

There are currently no downstream dependencies for this package.
