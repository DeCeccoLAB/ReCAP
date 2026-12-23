test_that("find_sample_groups returns expected list elements", {
  sim_mat <- matrix(
    c(
      1.0, 0.8, 0.2,
      0.8, 1.0, 0.3,
      0.2, 0.3, 1.0
    ),
    nrow = 3,
    byrow = TRUE,
    dimnames = list(c("S1", "S2", "S3"), c("S1", "S2", "S3"))
  )

  res <- find_sample_groups(sim_mat, threshold = 0.7)

  expect_type(res, "list")
  expect_named(res, c("graph", "edge_table", "connected_groups", "cliques"))
  expect_s3_class(res$graph, "igraph")
  expect_s3_class(res$edge_table, "data.frame")
  expect_s3_class(res$connected_groups, "data.frame")
  expect_s3_class(res$cliques, "data.frame")
})

test_that("find_sample_groups creates edges using inclusive threshold", {
  sim_mat <- matrix(
    c(
      1.0, 0.7, 0.69,
      0.7, 1.0, 0.2,
      0.69, 0.2, 1.0
    ),
    nrow = 3,
    byrow = TRUE,
    dimnames = list(c("S1", "S2", "S3"), c("S1", "S2", "S3"))
  )

  res <- find_sample_groups(sim_mat, threshold = 0.7)

  expect_equal(nrow(res$edge_table), 1)
  expect_equal(res$edge_table$sample1, "S1")
  expect_equal(res$edge_table$sample2, "S2")
  expect_equal(res$edge_table$similarity, 0.7)
})

test_that("find_sample_groups returns empty outputs when no edges pass threshold", {
  sim_mat <- matrix(
    c(
      1.0, 0.2, 0.3,
      0.2, 1.0, 0.4,
      0.3, 0.4, 1.0
    ),
    nrow = 3,
    byrow = TRUE,
    dimnames = list(c("S1", "S2", "S3"), c("S1", "S2", "S3"))
  )

  res <- find_sample_groups(sim_mat, threshold = 0.7)

  expect_s3_class(res$graph, "igraph")
  expect_equal(igraph::vcount(res$graph), 3)
  expect_equal(igraph::ecount(res$graph), 0)

  expect_s3_class(res$edge_table, "data.frame")
  expect_equal(nrow(res$edge_table), 0)
  expect_equal(nrow(res$connected_groups), 0)
  expect_equal(nrow(res$cliques), 0)
})

test_that("find_sample_groups detects connected components", {
  sim_mat <- matrix(
    c(
      1.0, 0.8, 0.8, 0.1,
      0.8, 1.0, 0.2, 0.1,
      0.8, 0.2, 1.0, 0.1,
      0.1, 0.1, 0.1, 1.0
    ),
    nrow = 4,
    byrow = TRUE,
    dimnames = list(c("S1", "S2", "S3", "S4"), c("S1", "S2", "S3", "S4"))
  )

  res <- find_sample_groups(sim_mat, threshold = 0.7, min_group_size = 2)

  expect_equal(nrow(res$connected_groups), 1)
  expect_equal(res$connected_groups$size, 3)
  expect_equal(res$connected_groups$samples, "S1,S2,S3")
})

test_that("find_sample_groups detects maximal cliques", {
  sim_mat <- matrix(
    c(
      1.0, 0.8, 0.8, 0.1,
      0.8, 1.0, 0.8, 0.1,
      0.8, 0.8, 1.0, 0.1,
      0.1, 0.1, 0.1, 1.0
    ),
    nrow = 4,
    byrow = TRUE,
    dimnames = list(c("S1", "S2", "S3", "S4"), c("S1", "S2", "S3", "S4"))
  )

  res <- find_sample_groups(sim_mat, threshold = 0.7, min_group_size = 2)

  expect_equal(nrow(res$cliques), 1)
  expect_equal(res$cliques$size, 3)
  expect_equal(res$cliques$samples, "S1,S2,S3")
})

test_that("find_sample_groups distinguishes connected groups from cliques", {
  sim_mat <- matrix(
    c(
      1.0, 0.8, 0.8, 0.1,
      0.8, 1.0, 0.2, 0.1,
      0.8, 0.2, 1.0, 0.1,
      0.1, 0.1, 0.1, 1.0
    ),
    nrow = 4,
    byrow = TRUE,
    dimnames = list(c("S1", "S2", "S3", "S4"), c("S1", "S2", "S3", "S4"))
  )

  res <- find_sample_groups(sim_mat, threshold = 0.7, min_group_size = 2)

  expect_equal(res$connected_groups$size, 3)
  expect_equal(nrow(res$cliques), 2)
  expect_setequal(res$cliques$samples, c("S1,S2", "S1,S3"))
})

test_that("find_sample_groups respects min_group_size", {
  sim_mat <- matrix(
    c(
      1.0, 0.8, 0.1,
      0.8, 1.0, 0.1,
      0.1, 0.1, 1.0
    ),
    nrow = 3,
    byrow = TRUE,
    dimnames = list(c("S1", "S2", "S3"), c("S1", "S2", "S3"))
  )

  res <- find_sample_groups(sim_mat, threshold = 0.7, min_group_size = 3)

  expect_equal(nrow(res$connected_groups), 0)
  expect_equal(nrow(res$cliques), 0)
})

test_that("find_sample_groups computes group similarity summaries", {
  sim_mat <- matrix(
    c(
      1.0, 0.8, 0.9,
      0.8, 1.0, 0.7,
      0.9, 0.7, 1.0
    ),
    nrow = 3,
    byrow = TRUE,
    dimnames = list(c("S1", "S2", "S3"), c("S1", "S2", "S3"))
  )

  res <- find_sample_groups(sim_mat, threshold = 0.7, min_group_size = 2)

  expect_equal(res$connected_groups$mean_similarity, mean(c(0.8, 0.9, 0.7)))
  expect_equal(res$connected_groups$min_similarity, 0.7)

  expect_equal(res$cliques$mean_similarity, mean(c(0.8, 0.9, 0.7)))
  expect_equal(res$cliques$min_similarity, 0.7)
})
