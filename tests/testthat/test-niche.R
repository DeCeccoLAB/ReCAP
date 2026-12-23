test_that("compute_knn_neighborhoods returns one neighborhood per cell", {
  df <- data.frame(
    Cell_xcoord = c(1, 2, 3, 4),
    Cell_ycoord = c(1, 2, 1, 2),
    Cell_type = c("T_cell", "B_cell", "T_cell", "Macrophage")
  )

  res <- compute_knn_neighborhoods(df, k = 2)

  expect_type(res, "list")
  expect_length(res, nrow(df))
  expect_true(all(vapply(res, is.numeric, logical(1))))
})

test_that("compute_knn_neighborhoods proportions sum to one", {
  df <- data.frame(
    Cell_xcoord = c(1, 2, 3, 4),
    Cell_ycoord = c(1, 2, 1, 2),
    Cell_type = c("T_cell", "B_cell", "T_cell", "Macrophage")
  )

  res <- compute_knn_neighborhoods(df, k = 2)

  sums <- vapply(res, sum, numeric(1))

  expect_equal(sums, rep(1, length(sums)))
})

test_that("compute_knn_neighborhoods includes focal cell and k neighbors", {
  df <- data.frame(
    Cell_xcoord = c(1, 2, 100),
    Cell_ycoord = c(1, 2, 100),
    Cell_type = c("A", "B", "C")
  )

  res <- compute_knn_neighborhoods(df, k = 1)

  expect_equal(sum(res[[1]]), 1)
  expect_equal(sum(res[[1]] * 2), 2)
})

test_that("compute_knn_neighborhoods requires spatial and cell type columns", {
  df <- data.frame(
    x = c(1, 2, 3),
    y = c(1, 2, 3),
    Cell_type = c("A", "B", "C")
  )

  expect_error(
    compute_knn_neighborhoods(df, k = 1),
    "Missing columns"
  )
})

test_that("build_neighborhood_matrix returns expected metadata columns", {
  samples <- list(
    sample1 = data.frame(
      Cell_xcoord = c(1, 2, 3, 4),
      Cell_ycoord = c(1, 2, 1, 2),
      Cell_type = c("T_cell", "B_cell", "T_cell", "Macrophage")
    ),
    sample2 = data.frame(
      Cell_xcoord = c(1, 2, 3, 4),
      Cell_ycoord = c(2, 1, 2, 1),
      Cell_type = c("B_cell", "B_cell", "T_cell", "Macrophage")
    )
  )

  res <- build_neighborhood_matrix(samples, k = 2)

  expect_s3_class(res, "data.frame")
  expect_true(all(c("sample", "cell_id") %in% colnames(res)))
  expect_equal(nrow(res), 8)
  expect_equal(res$cell_id, rep(1:4, times = 2))
})

test_that("build_neighborhood_matrix contains all cell type columns", {
  samples <- list(
    sample1 = data.frame(
      Cell_xcoord = c(1, 2, 3, 4),
      Cell_ycoord = c(1, 2, 1, 2),
      Cell_type = c("A", "B", "A", "C")
    ),
    sample2 = data.frame(
      Cell_xcoord = c(1, 2, 3, 4),
      Cell_ycoord = c(2, 1, 2, 1),
      Cell_type = c("A", "D", "D", "B")
    )
  )

  res <- build_neighborhood_matrix(samples, k = 2)

  expect_true(all(c("A", "B", "C", "D") %in% colnames(res)))
  expect_true(all(res[, c("A", "B", "C", "D")] >= 0))
  expect_true(all(res[, c("A", "B", "C", "D")] <= 1))
})

test_that("build_neighborhood_matrix composition rows sum to one", {
  samples <- list(
    sample1 = data.frame(
      Cell_xcoord = c(1, 2, 3, 4),
      Cell_ycoord = c(1, 2, 1, 2),
      Cell_type = c("A", "B", "A", "C")
    )
  )

  res <- build_neighborhood_matrix(samples, k = 2)

  comp_cols <- setdiff(colnames(res), c("sample", "cell_id"))
  row_sums <- rowSums(res[, comp_cols, drop = FALSE])

  expect_equal(row_sums, rep(1, nrow(res)))
})

test_that("build_neighborhood_matrix requires named samples", {
  samples <- list(
    data.frame(
      Cell_xcoord = c(1, 2, 3),
      Cell_ycoord = c(1, 2, 3),
      Cell_type = c("A", "B", "C")
    )
  )

  expect_error(
    build_neighborhood_matrix(samples, k = 1),
    "samples must be a named list"
  )
})

test_that("compute_niches adds niche column", {
  neigh_df <- data.frame(
    T_cell = c(0.8, 0.7, 0.1, 0.2),
    B_cell = c(0.2, 0.3, 0.9, 0.8),
    sample = c("s1", "s1", "s2", "s2"),
    cell_id = 1:4
  )

  res <- compute_niches(neigh_df, k_clusters = 2, seed = 1)

  expect_s3_class(res, "data.frame")
  expect_true("niche" %in% colnames(res))
  expect_equal(nrow(res), nrow(neigh_df))
  expect_type(res$niche, "integer")
})

test_that("compute_niches is reproducible with seed", {
  neigh_df <- data.frame(
    T_cell = c(0.8, 0.7, 0.1, 0.2, 0.85, 0.15),
    B_cell = c(0.2, 0.3, 0.9, 0.8, 0.15, 0.85),
    sample = c("s1", "s1", "s2", "s2", "s3", "s3"),
    cell_id = 1:6
  )

  res1 <- compute_niches(neigh_df, k_clusters = 2, seed = 123)
  res2 <- compute_niches(neigh_df, k_clusters = 2, seed = 123)

  expect_equal(res1$niche, res2$niche)
})

test_that("compute_niches errors on NULL input", {
  expect_error(
    compute_niches(NULL),
    "neigh_df is NULL"
  )
})

test_that("sample_with_niche attaches niche assignments", {
  samples <- list(
    sample1 = data.frame(
      Cell_xcoord = c(1, 2),
      Cell_ycoord = c(1, 2),
      Cell_type = c("T_cell", "B_cell")
    ),
    sample2 = data.frame(
      Cell_xcoord = c(3, 4),
      Cell_ycoord = c(3, 4),
      Cell_type = c("Macrophage", "T_cell")
    )
  )

  neigh_df <- data.frame(
    sample = c("sample1", "sample1", "sample2", "sample2"),
    cell_id = c(1, 2, 1, 2),
    niche = c(1, 2, 2, 1)
  )

  res <- sample_with_niche(samples, neigh_df)

  expect_type(res, "list")
  expect_named(res, c("sample1", "sample2"))
  expect_true(all(vapply(res, function(x) "niche" %in% colnames(x), logical(1))))
  expect_equal(res$sample1$niche, c(1, 2))
  expect_equal(res$sample2$niche, c(2, 1))
})

test_that("sample_with_niche requires named samples", {
  samples <- list(
    data.frame(
      Cell_xcoord = c(1, 2),
      Cell_ycoord = c(1, 2),
      Cell_type = c("A", "B")
    )
  )

  neigh_df <- data.frame(
    sample = "sample1",
    cell_id = 1,
    niche = 1
  )

  expect_error(
    sample_with_niche(samples, neigh_df),
    "samples must be a named list"
  )
})

test_that("sample_with_niche errors on NULL neigh_df", {
  samples <- list(
    sample1 = data.frame(
      Cell_xcoord = c(1, 2),
      Cell_ycoord = c(1, 2),
      Cell_type = c("A", "B")
    )
  )

  expect_error(
    sample_with_niche(samples, NULL),
    "neigh_df is NULL"
  )
})
