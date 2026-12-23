test_that("run_treeqsm() validates seed", {
  expect_error(run_treeqsm("x.laz", seed = "a"), "seed must be")
  expect_error(run_treeqsm("x.laz", seed = c(1, 2)), "seed must be")
  expect_error(run_treeqsm("x.laz", seed = -1), "seed must be")
  expect_error(run_treeqsm("x.laz", seed = 1.5), "seed must be")
})

test_that("the same seed gives the same QSM", {
  skip_on_cran()
  skip_if_not(isTRUE(tryCatch(.check_pytlidar(), error = function(e) FALSE)),
              "PyTLidar environment not available")
  f <- system.file("extdata", "tree_0744.laz", package = "tReeTraits")
  fit <- function(seed) suppressMessages(run_treeqsm(
    f, patch_diam1 = 0.1, patch_diam2min = 0.05, patch_diam2max = 0.14,
    verbose = FALSE, seed = seed))
  a <- fit(42); b <- fit(42)
  expect_equal(a$qsm, b$qsm)
  expect_equal(a$qsm_pars$seed, 42)
  expect_true(nzchar(a$qsm_pars$pytlidar_version))
})
