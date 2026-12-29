qsm_file = system.file("extdata", "tree_0744_qsm.txt", package = "tReeTraits")

test_that("stem tilt and sweep do not change when a tree is moved", {
  qsm = load_qsm(qsm_file)
  moved = qsm
  moved$startX = moved$startX + 100
  moved$endX = moved$endX + 100
  expect_equal(get_stem_tilt(moved), get_stem_tilt(qsm))
  expect_equal(get_stem_sweep(moved, plot = FALSE), get_stem_sweep(qsm, plot = FALSE))
})
