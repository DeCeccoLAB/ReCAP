test_that("get_region_boxes returns a data frame with expected columns", {
  res <- get_region_boxes(
    region_ids = c(1, 2, 5),
    n_grid = 3,
    x_range = c(0, 9),
    y_range = c(0, 9)
  )

  expect_s3_class(res, "data.frame")
  expect_named(res, c("region_id", "xmin", "xmax", "ymin", "ymax"))
  expect_equal(nrow(res), 3)
})

test_that("get_region_boxes computes boxes for first row regions", {
  res <- get_region_boxes(
    region_ids = c(1, 2, 3),
    n_grid = 3,
    x_range = c(0, 9),
    y_range = c(0, 9)
  )

  expect_equal(res$xmin, c(0, 3, 6))
  expect_equal(res$xmax, c(3, 6, 9))
  expect_equal(res$ymin, c(0, 0, 0))
  expect_equal(res$ymax, c(3, 3, 3))
})

test_that("get_region_boxes computes boxes across rows", {
  res <- get_region_boxes(
    region_ids = c(1, 4, 5, 9),
    n_grid = 3,
    x_range = c(0, 9),
    y_range = c(0, 9)
  )

  expect_equal(res$region_id, c(1, 4, 5, 9))

  expect_equal(res$xmin, c(0, 0, 3, 6))
  expect_equal(res$xmax, c(3, 3, 6, 9))
  expect_equal(res$ymin, c(0, 3, 3, 6))
  expect_equal(res$ymax, c(3, 6, 6, 9))
})

test_that("get_region_boxes works with non-zero coordinate ranges", {
  res <- get_region_boxes(
    region_ids = c(1, 4),
    n_grid = 2,
    x_range = c(10, 20),
    y_range = c(100, 200)
  )

  expect_equal(res$xmin, c(10, 15))
  expect_equal(res$xmax, c(15, 20))
  expect_equal(res$ymin, c(100, 150))
  expect_equal(res$ymax, c(150, 200))
})

test_that("get_region_boxes preserves duplicated region ids", {
  res <- get_region_boxes(
    region_ids = c(1, 1, 2),
    n_grid = 2,
    x_range = c(0, 2),
    y_range = c(0, 2)
  )

  expect_equal(res$region_id, c(1, 1, 2))
  expect_equal(nrow(res), 3)
})

test_that("get_region_boxes returns empty data frame for empty region_ids", {
  res <- get_region_boxes(
    region_ids = numeric(),
    n_grid = 3,
    x_range = c(0, 9),
    y_range = c(0, 9)
  )

  expect_s3_class(res, "data.frame")
  expect_equal(nrow(res), 0)
})
