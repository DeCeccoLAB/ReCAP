test_that("build_region_vectors returns expected list elements", {
  samples <- list(
    sample1 = data.frame(
      region_id = c(1, 1, 2, 2),
      Cell_type = c("T_cell", "B_cell", "T_cell", "Macrophage")
    ),
    sample2 = data.frame(
      region_id = c(1, 1, 2, 2),
      Cell_type = c("T_cell", "T_cell", "B_cell", "Macrophage")
    )
  )

  res <- build_region_vectors(samples, value_col = "Cell_type")

  expect_type(res, "list")
  expect_named(res, c("region_vectors", "region_table"))
  expect_s3_class(res$region_vectors, "data.frame")
  expect_s3_class(res$region_table, "data.frame")
})

test_that("build_region_vectors creates one row per sample-region combination", {
  samples <- list(
    sample1 = data.frame(
      region_id = c(1, 1, 2, 2),
      Cell_type = c("A", "B", "A", "C")
    ),
    sample2 = data.frame(
      region_id = c(1, 1, 2, 2),
      Cell_type = c("A", "A", "B", "C")
    )
  )

  res <- build_region_vectors(samples, value_col = "Cell_type")

  expect_equal(nrow(res$region_vectors), 4)
  expect_true(all(c("sample", "region_id") %in% colnames(res$region_vectors)))
  expect_equal(res$region_vectors$sample, c("sample1", "sample1", "sample2", "sample2"))
  expect_equal(res$region_vectors$region_id, c(1, 2, 1, 2))
})

test_that("build_region_vectors contains all category columns", {
  samples <- list(
    sample1 = data.frame(
      region_id = c(1, 1, 2, 2),
      Cell_type = c("A", "B", "A", "C")
    ),
    sample2 = data.frame(
      region_id = c(1, 1, 2, 2),
      Cell_type = c("A", "A", "D", "D")
    )
  )

  res <- build_region_vectors(samples, value_col = "Cell_type")

  expect_true(all(c("A", "B", "C", "D") %in% colnames(res$region_vectors)))
})

test_that("build_region_vectors proportions sum to one", {
  samples <- list(
    sample1 = data.frame(
      region_id = c(1, 1, 2, 2, 2),
      Cell_type = c("A", "B", "A", "A", "C")
    ),
    sample2 = data.frame(
      region_id = c(1, 1, 1, 2),
      Cell_type = c("B", "B", "C", "A")
    )
  )

  res <- build_region_vectors(samples, value_col = "Cell_type")

  comp_cols <- setdiff(colnames(res$region_vectors), c("sample", "region_id"))
  row_sums <- rowSums(res$region_vectors[, comp_cols, drop = FALSE])

  expect_equal(row_sums, rep(1, length(row_sums)), tolerance = 1e-8)
})

test_that("build_region_vectors computes expected proportions", {
  samples <- list(
    sample1 = data.frame(
      region_id = c(1, 1, 1, 2),
      Cell_type = c("A", "A", "B", "C")
    )
  )

  res <- build_region_vectors(samples, value_col = "Cell_type")
  rv <- res$region_vectors

  row_region1 <- rv[rv$sample == "sample1" & rv$region_id == 1, ]
  row_region2 <- rv[rv$sample == "sample1" & rv$region_id == 2, ]

  expect_equal(row_region1$A, 2 / 3)
  expect_equal(row_region1$B, 1 / 3)
  expect_equal(row_region1$C, 0)

  expect_equal(row_region2$A, 0)
  expect_equal(row_region2$B, 0)
  expect_equal(row_region2$C, 1)
})

test_that("build_region_vectors supports value_col other than Cell_type", {
  samples <- list(
    sample1 = data.frame(
      region_id = c(1, 1, 2, 2),
      niche = c(1, 1, 2, 3)
    ),
    sample2 = data.frame(
      region_id = c(1, 2, 2, 2),
      niche = c(2, 2, 3, 3)
    )
  )

  res <- build_region_vectors(samples, value_col = "niche")

  expect_true(all(c("1", "2", "3") %in% colnames(res$region_vectors)))

  comp_cols <- setdiff(colnames(res$region_vectors), c("sample", "region_id"))
  row_sums <- rowSums(res$region_vectors[, comp_cols, drop = FALSE])

  expect_equal(row_sums, rep(1, length(row_sums)), tolerance = 1e-8)
})

test_that("build_region_vectors returns long region table with counts and proportions", {
  samples <- list(
    sample1 = data.frame(
      region_id = c(1, 1, 1, 2),
      Cell_type = c("A", "A", "B", "C")
    )
  )

  res <- build_region_vectors(samples, value_col = "Cell_type")

  expect_true(all(c("region_id", "Cell_type", "n", "prop", "sample") %in% colnames(res$region_table)))
  expect_equal(sum(res$region_table$n), 4)
  expect_true(all(res$region_table$prop >= 0))
  expect_true(all(res$region_table$prop <= 1))
})

test_that("build_region_vectors requires non-empty samples", {
  expect_error(
    build_region_vectors(NULL, value_col = "Cell_type"),
    "samples must be a non-empty named list"
  )

  expect_error(
    build_region_vectors(list(), value_col = "Cell_type"),
    "samples must be a non-empty named list"
  )
})

test_that("build_region_vectors requires named samples", {
  samples <- list(
    data.frame(
      region_id = c(1, 1),
      Cell_type = c("A", "B")
    )
  )

  expect_error(
    build_region_vectors(samples, value_col = "Cell_type"),
    "samples must be a named list"
  )
})

test_that("build_region_vectors errors when region_id is missing", {
  samples <- list(
    sample1 = data.frame(
      Cell_type = c("A", "B")
    )
  )

  expect_error(
    build_region_vectors(samples, value_col = "Cell_type"),
    "Missing column: region_id in sample sample1"
  )
})

test_that("build_region_vectors errors when value_col is missing", {
  samples <- list(
    sample1 = data.frame(
      region_id = c(1, 1),
      Cell_type = c("A", "B")
    )
  )

  expect_error(
    build_region_vectors(samples, value_col = "niche"),
    "Missing column: niche in sample sample1"
  )
})
