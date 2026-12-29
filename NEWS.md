# tReeTraits 0.1.4

* `full_diagnostic_plot()` no longer stretches the QSM panel; it now keeps true proportions.
* Fixed `get_stem_tilt()` and `get_stem_sweep()`, which used `startZ` as the X coordinate of the bottom
  of the stem (#6). Tilt and sweep values differ from earlier versions, so recompute them.
* `run_treeqsm()` gains a `seed` argument (default `1`; `NULL` for an unseeded fit). It seeds
  both NumPy and numba before fitting, so the same tree, settings, seed and PyTLidar version
  return the same QSM. `qsm_pars` now also reports `pytlidar_version` and `seed`. Fits are not
  expected to match across PyTLidar versions.
* Fixed an off-by-one in QSM cylinder IDs: `cyl_ID` is 1-based but `parent_ID` and
  `extension_ID` copied PyTLidar's 0-based row indices, so `get_primary_branches()`,
  `internode_distances()` and `qsm_volume_distribution()` counted a branch's own
  continuation cylinder as an extra primary branch. `parent_ID` and `extension_ID` now
  point at `cyl_ID` (`0` = none). Recompute
  and re-cache any traits derived from earlier QSMs.
* `setup_pytlidar()` now installs `PyTLidar >= 1.1` (tested with 1.1.2) and upgrades an
  older install; `run_treeqsm()` stops with a clear message if PyTLidar is too old.

# tReeTraits 0.1.3

* Resubmission to CRAN. tReeTraits was archived on 2026-06-09 after its
  dependency `lidR` was archived; `lidR`, `spanner`, and `CrownScorchTLS`
  (previously GitHub-only) are all back on CRAN, restoring the full
  dependency chain.
* Regenerated stale `Rd` documentation for `fit_taper_Kozak()` and
  `plot_qsm3d()` so documented arguments match the function signatures.

# tReeTraits 0.1.2

* Initial CRAN release.
