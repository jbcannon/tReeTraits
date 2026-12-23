qsm_path <- system.file("extdata", "tree_0744_qsm.txt", package = "tReeTraits")

test_that("parent_ID and extension_ID point at cyl_ID (0 = none)", {
  qsm <- load_qsm(qsm_path)
  expect_equal(min(qsm$cyl_ID), 1)
  expect_true(all(qsm$parent_ID == 0 | qsm$parent_ID %in% qsm$cyl_ID))
  expect_true(all(qsm$extension_ID == 0 | qsm$extension_ID %in% qsm$cyl_ID))
  expect_equal(qsm$parent_ID[1], 0)
})

test_that("a continuation cylinder starts near the end of its parent", {
  qsm <- load_qsm(qsm_path)
  kids <- qsm[qsm$parent_ID > 0, ]
  par  <- qsm[match(kids$parent_ID, qsm$cyl_ID), ]
  same_order <- kids$branching_order == par$branching_order
  gap <- sqrt((kids$startX - par$endX)^2 + (kids$startY - par$endY)^2 + (kids$startZ - par$endZ)^2)
  expect_lt(stats::median(gap[same_order]), 0.05)
})

test_that("primary branches are only branches attached to the trunk", {
  qsm <- load_qsm(qsm_path)
  pb <- get_primary_branches(qsm)
  # 14 with the old off-by-one (a continuation cylinder was counted as a branch), 13 after the fix
  expect_equal(nrow(pb), 13)
})
