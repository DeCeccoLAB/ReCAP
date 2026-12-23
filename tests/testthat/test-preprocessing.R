test_that("filter_spatial_columns keeps and converts required columns", {
  samples <- list(
    S1 = data.frame(
      Cell = c("C1", "C2"),
      Cell_type = c("T_cell", "B_cell"),
      Cell_xcoord = c("1", "2"),
      Cell_ycoord = c("3", "4"),
      extra = c("x", "y")
    )
  )

  res <- filter_spatial_columns(samples)

  expect_true(is.list(res))
  expect_named(res, "S1")
  expect_equal(
    names(res$S1),
    c("Cell", "Cell_type", "Cell_xcoord", "Cell_ycoord")
  )
  expect_type(res$S1$Cell_xcoord, "double")
  expect_type(res$S1$Cell_ycoord, "double")
})

test_that("filter_spatial_columns errors on empty or invalid input", {
  expect_error(filter_spatial_columns(NULL), "samples list is empty")
  expect_error(filter_spatial_columns(list()), "samples list is empty")
})

test_that("filter_spatial_columns errors when required columns are missing", {
  samples <- list(
    S1 = data.frame(
      Cell = "C1",
      Cell_xcoord = 1,
      Cell_ycoord = 2
    )
  )

  expect_error(filter_spatial_columns(samples), "Missing columns")
})

test_that("assign_region assigns expected grid coordinates and region ids", {
  df <- data.frame(
    Cell_xcoord = c(1, 5, 9),
    Cell_ycoord = c(1, 5, 9)
  )

  res <- assign_region(
    df,
    n_grid = 3,
    x_range = c(0, 10),
    y_range = c(0, 10)
  )

  expect_true(all(c("x_id", "y_id", "region_id") %in% names(res)))
  expect_equal(res$x_id, c(1, 2, 3))
  expect_equal(res$y_id, c(1, 2, 3))
  expect_equal(res$region_id, c(1, 5, 9))
})

test_that("assign_region requires coordinate ranges", {
  df <- data.frame(
    Cell_xcoord = 1,
    Cell_ycoord = 1
  )

  expect_error(assign_region(df, n_grid = 3), "x_range and y_range")
})

test_that("get_global_ranges computes coordinate ranges across samples", {
  samples <- list(
    S1 = data.frame(
      Cell_xcoord = c(1, 2),
      Cell_ycoord = c(3, 4)
    ),
    S2 = data.frame(
      Cell_xcoord = c(5, 6),
      Cell_ycoord = c(7, 8)
    )
  )

  ranges <- get_global_ranges(samples)

  expect_equal(ranges$x_range, c(1, 6))
  expect_equal(ranges$y_range, c(3, 8))
})

test_that("get_global_ranges errors on invalid input", {
  expect_error(get_global_ranges(NULL), "samples list is empty")
  expect_error(get_global_ranges(list()), "samples list is empty")
  expect_error(get_global_ranges(data.frame()), "samples list is empty")
})

test_that("get_global_ranges errors when coordinate columns are missing", {
  samples <- list(
    S1 = data.frame(
      Cell_xcoord = 1
    )
  )

  expect_error(get_global_ranges(samples), "Missing columns")
})

test_that("load_bulk_results finds and names Bulk2Space output files", {
  out_dir <- tempfile()
  dir.create(out_dir)

  sample_id <- "sampleA"

  file.create(file.path(out_dir, paste0(sample_id, "_df_meta.csv")))
  file.create(file.path(out_dir, paste0(sample_id, "_df_data.csv")))
  file.create(file.path(out_dir, paste0(sample_id, "_generate_sc_meta.csv")))
  file.create(file.path(out_dir, paste0(sample_id, "_generate_sc_data.csv")))

  res <- load_bulk_results(out_dir)

  expect_true(all(c("df_meta", "df_data", "gen_meta", "gen_data") %in% names(res)))

  expect_named(res$df_meta, sample_id)
  expect_named(res$df_data, sample_id)
  expect_named(res$gen_meta, sample_id)
  expect_named(res$gen_data, sample_id)

  expect_true(file.exists(res$df_meta[[sample_id]]))
  expect_true(file.exists(res$df_data[[sample_id]]))
  expect_true(file.exists(res$gen_meta[[sample_id]]))
  expect_true(file.exists(res$gen_data[[sample_id]]))
})

test_that("load_bulk_results works recursively", {
  out_dir <- tempfile()
  nested_dir <- file.path(out_dir, "nested")
  dir.create(nested_dir, recursive = TRUE)

  file.create(file.path(nested_dir, "sampleB_df_meta.csv"))

  res <- load_bulk_results(out_dir)

  expect_named(res$df_meta, "sampleB")
  expect_true(file.exists(res$df_meta[["sampleB"]]))
})
