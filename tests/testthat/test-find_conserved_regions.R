test_that("find_conserved_regions returns conserved regions for connected groups", {
  region_similarity <- data.frame(
    region_id = c(1, 1, 2, 2),
    sample1 = c("S1", "S1", "S1", "S1"),
    sample2 = c("S2", "S3", "S2", "S3"),
    similarity = c(0.9, 0.85, 0.6, 0.7)
  )

  sample_groups <- list(
    connected_groups = data.frame(
      group_id = "G1",
      samples = "S1,S2,S3"
    ),
    cliques = data.frame()
  )

  res <- find_conserved_regions(
    region_similarity,
    sample_groups,
    group_type = "connected_groups",
    similarity_threshold = 0.8
  )

  expect_s3_class(res, "data.frame")
  expect_equal(nrow(res), 1)
  expect_equal(res$region_id, 1)
  expect_equal(res$group_id, "G1")
  expect_equal(res$mean_similarity, mean(c(0.9, 0.85)))
  expect_equal(res$min_similarity, 0.85)
  expect_equal(res$n_pairs, 2)
})

test_that("find_conserved_regions uses inclusive similarity threshold", {
  region_similarity <- data.frame(
    region_id = c(1, 1),
    sample1 = c("S1", "S1"),
    sample2 = c("S2", "S3"),
    similarity = c(0.8, 0.9)
  )

  sample_groups <- list(
    connected_groups = data.frame(
      group_id = "G1",
      samples = "S1,S2,S3"
    ),
    cliques = data.frame()
  )

  res <- find_conserved_regions(
    region_similarity,
    sample_groups,
    similarity_threshold = 0.8
  )

  expect_equal(nrow(res), 1)
  expect_equal(res$region_id, 1)
  expect_equal(res$min_similarity, 0.8)
})

test_that("find_conserved_regions returns empty data frame for empty region_similarity", {
  region_similarity <- data.frame(
    region_id = integer(),
    sample1 = character(),
    sample2 = character(),
    similarity = numeric()
  )

  sample_groups <- list(
    connected_groups = data.frame(
      group_id = "G1",
      samples = "S1,S2"
    ),
    cliques = data.frame()
  )

  res <- find_conserved_regions(
    region_similarity,
    sample_groups,
    similarity_threshold = 0.8
  )

  expect_s3_class(res, "data.frame")
  expect_equal(nrow(res), 0)
})

test_that("find_conserved_regions returns empty data frame for empty groups", {
  region_similarity <- data.frame(
    region_id = c(1, 1),
    sample1 = c("S1", "S1"),
    sample2 = c("S2", "S3"),
    similarity = c(0.9, 0.9)
  )

  sample_groups <- list(
    connected_groups = data.frame(),
    cliques = data.frame()
  )

  res <- find_conserved_regions(
    region_similarity,
    sample_groups,
    group_type = "connected_groups",
    similarity_threshold = 0.8
  )

  expect_s3_class(res, "data.frame")
  expect_equal(nrow(res), 0)
})

test_that("find_conserved_regions returns empty data frame when no conserved region passes threshold", {
  region_similarity <- data.frame(
    region_id = c(1, 1, 2, 2),
    sample1 = c("S1", "S1", "S1", "S1"),
    sample2 = c("S2", "S3", "S2", "S3"),
    similarity = c(0.7, 0.75, 0.6, 0.7)
  )

  sample_groups <- list(
    connected_groups = data.frame(
      group_id = "G1",
      samples = "S1,S2,S3"
    ),
    cliques = data.frame()
  )

  res <- find_conserved_regions(
    region_similarity,
    sample_groups,
    similarity_threshold = 0.8
  )

  expect_s3_class(res, "data.frame")
  expect_equal(nrow(res), 0)
})

test_that("find_conserved_regions supports clique groups", {
  region_similarity <- data.frame(
    region_id = c(1, 1, 2, 2),
    sample1 = c("S1", "S1", "S1", "S1"),
    sample2 = c("S2", "S3", "S2", "S3"),
    similarity = c(0.9, 0.85, 0.4, 0.95)
  )

  sample_groups <- list(
    connected_groups = data.frame(),
    cliques = data.frame(
      group_id = "C1",
      samples = "S1,S2,S3"
    )
  )

  res <- find_conserved_regions(
    region_similarity,
    sample_groups,
    group_type = "cliques",
    similarity_threshold = 0.8
  )

  expect_equal(nrow(res), 1)
  expect_equal(res$group_id, "C1")
  expect_equal(res$region_id, 1)
})

test_that("find_conserved_regions handles multiple groups", {
  region_similarity <- data.frame(
    region_id = c(1, 1, 2, 2),
    sample1 = c("S1", "S3", "S1", "S3"),
    sample2 = c("S2", "S4", "S2", "S4"),
    similarity = c(0.9, 0.85, 0.7, 0.95)
  )

  sample_groups <- list(
    connected_groups = data.frame(
      group_id = c("G1", "G2"),
      samples = c("S1,S2", "S3,S4")
    ),
    cliques = data.frame()
  )

  res <- find_conserved_regions(
    region_similarity,
    sample_groups,
    similarity_threshold = 0.8
  )

  expect_equal(nrow(res), 3)
  expect_setequal(res$group_id, c("G1", "G2"))
  expect_setequal(
    paste(res$group_id, res$region_id, sep = "_"),
    c("G1_1", "G2_1", "G2_2")
  )
})

test_that("find_conserved_regions trims spaces in sample group strings", {
  region_similarity <- data.frame(
    region_id = c(1, 1),
    sample1 = c("S1", "S1"),
    sample2 = c("S2", "S3"),
    similarity = c(0.9, 0.85)
  )

  sample_groups <- list(
    connected_groups = data.frame(
      group_id = "G1",
      samples = "S1, S2, S3"
    ),
    cliques = data.frame()
  )

  res <- find_conserved_regions(
    region_similarity,
    sample_groups,
    similarity_threshold = 0.8
  )

  expect_equal(nrow(res), 1)
  expect_equal(res$region_id, 1)
})

test_that("find_conserved_regions rejects invalid group_type", {
  region_similarity <- data.frame(
    region_id = c(1, 1),
    sample1 = c("S1", "S1"),
    sample2 = c("S2", "S3"),
    similarity = c(0.9, 0.85)
  )

  sample_groups <- list(
    connected_groups = data.frame(
      group_id = "G1",
      samples = "S1,S2,S3"
    ),
    cliques = data.frame()
  )

  expect_error(
    find_conserved_regions(
      region_similarity,
      sample_groups,
      group_type = "invalid"
    )
  )
})
