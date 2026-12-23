test_that("find_conserved_blocks returns empty data frame for empty input", {
  conserved_regions <- data.frame(
    group_id = character(),
    region_id = integer()
  )

  res <- find_conserved_blocks(
    conserved_regions,
    n_grid = 3,
    max_block_size = 2
  )

  expect_s3_class(res, "data.frame")
  expect_equal(nrow(res), 0)
})

test_that("find_conserved_blocks detects a 2x2 block", {
  conserved_regions <- data.frame(
    group_id = c("G1", "G1", "G1", "G1"),
    region_id = c(1, 2, 4, 5)
  )

  res <- find_conserved_blocks(
    conserved_regions,
    n_grid = 3,
    max_block_size = 2
  )

  expect_equal(nrow(res), 1)
  expect_equal(res$group_id, "G1")
  expect_equal(res$block_size, 2)
  expect_equal(res$start_region, 1)
  expect_equal(res$n_regions, 4)
  expect_equal(res$regions, "1,2,4,5")
})

test_that("find_conserved_blocks detects multiple groups independently", {
  conserved_regions <- data.frame(
    group_id = c(rep("G1", 4), rep("G2", 4)),
    region_id = c(1, 2, 4, 5, 5, 6, 8, 9)
  )

  res <- find_conserved_blocks(
    conserved_regions,
    n_grid = 3,
    max_block_size = 2
  )

  expect_equal(nrow(res), 2)
  expect_setequal(res$group_id, c("G1", "G2"))
  expect_setequal(res$start_region, c(1, 5))
  expect_true(all(res$block_size == 2))
  expect_true(all(res$n_regions == 4))
})

test_that("find_conserved_blocks returns no rows when no complete block exists", {
  conserved_regions <- data.frame(
    group_id = c("G1", "G1", "G1"),
    region_id = c(1, 2, 4)
  )

  res <- find_conserved_blocks(
    conserved_regions,
    n_grid = 3,
    max_block_size = 2
  )

  expect_s3_class(res, "data.frame")
  expect_equal(nrow(res), 0)
})

test_that("find_conserved_blocks detects larger blocks", {
  conserved_regions <- data.frame(
    group_id = rep("G1", 9),
    region_id = 1:9
  )

  res <- find_conserved_blocks(
    conserved_regions,
    n_grid = 3,
    max_block_size = 3
  )

  expect_true(any(res$block_size == 3))
  block3 <- res[res$block_size == 3, ]

  expect_equal(nrow(block3), 1)
  expect_equal(block3$start_region, 1)
  expect_equal(block3$n_regions, 9)
  expect_equal(block3$regions, paste(1:9, collapse = ","))
})

test_that("find_conserved_blocks detects all possible 2x2 blocks in full grid", {
  conserved_regions <- data.frame(
    group_id = rep("G1", 9),
    region_id = 1:9
  )

  res <- find_conserved_blocks(
    conserved_regions,
    n_grid = 3,
    max_block_size = 2
  )

  expect_equal(nrow(res), 4)
  expect_setequal(res$start_region, c(1, 2, 4, 5))
  expect_true(all(res$block_size == 2))
})

test_that("find_conserved_blocks handles duplicated conserved regions", {
  conserved_regions <- data.frame(
    group_id = c("G1", "G1", "G1", "G1", "G1"),
    region_id = c(1, 1, 2, 4, 5)
  )

  res <- find_conserved_blocks(
    conserved_regions,
    n_grid = 3,
    max_block_size = 2
  )

  expect_equal(nrow(res), 1)
  expect_equal(res$regions, "1,2,4,5")
})

test_that("find_conserved_blocks returns expected columns when blocks are found", {
  conserved_regions <- data.frame(
    group_id = c("G1", "G1", "G1", "G1"),
    region_id = c(1, 2, 4, 5)
  )

  res <- find_conserved_blocks(
    conserved_regions,
    n_grid = 3,
    max_block_size = 2
  )

  expect_named(
    res,
    c("group_id", "block_size", "start_region", "n_regions", "regions")
  )
})
