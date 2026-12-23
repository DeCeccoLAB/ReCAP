test_that("compute_sample_similarity returns expected list elements", {
  region_similarity <- data.frame(
    region_id = c(1, 2, 1, 2),
    sample1 = c("S1", "S1", "S1", "S1"),
    sample2 = c("S2", "S2", "S3", "S3"),
    similarity = c(0.9, 0.7, 0.85, 0.4)
  )

  res <- compute_sample_similarity(region_similarity, threshold = 0.8)

  expect_type(res, "list")
  expect_named(res, c("pairwise", "sample_similarity_matrix"))
  expect_s3_class(res$pairwise, "data.frame")
  expect_true(is.matrix(res$sample_similarity_matrix))
})

test_that("compute_sample_similarity computes pairwise summaries", {
  region_similarity <- data.frame(
    region_id = c(1, 2, 1, 2),
    sample1 = c("S1", "S1", "S1", "S1"),
    sample2 = c("S2", "S2", "S3", "S3"),
    similarity = c(0.9, 0.7, 0.85, 0.4)
  )

  res <- compute_sample_similarity(region_similarity, threshold = 0.8)
  pairwise <- res$pairwise

  expect_equal(nrow(pairwise), 2)
  expect_true(all(c(
    "sample1",
    "sample2",
    "shared_regions",
    "total_regions",
    "fraction_shared",
    "mean_similarity"
  ) %in% colnames(pairwise)))

  s1_s2 <- pairwise[pairwise$sample1 == "S1" & pairwise$sample2 == "S2", ]
  s1_s3 <- pairwise[pairwise$sample1 == "S1" & pairwise$sample2 == "S3", ]

  expect_equal(s1_s2$shared_regions, 1)
  expect_equal(s1_s2$total_regions, 2)
  expect_equal(s1_s2$fraction_shared, 0.5)
  expect_equal(s1_s2$mean_similarity, mean(c(0.9, 0.7)))

  expect_equal(s1_s3$shared_regions, 1)
  expect_equal(s1_s3$total_regions, 2)
  expect_equal(s1_s3$fraction_shared, 0.5)
  expect_equal(s1_s3$mean_similarity, mean(c(0.85, 0.4)))
})

test_that("compute_sample_similarity builds symmetric matrix", {
  region_similarity <- data.frame(
    region_id = c(1, 2, 1, 2),
    sample1 = c("S1", "S1", "S2", "S2"),
    sample2 = c("S2", "S2", "S3", "S3"),
    similarity = c(0.9, 0.7, 0.95, 0.2)
  )

  res <- compute_sample_similarity(region_similarity, threshold = 0.8)
  mat <- res$sample_similarity_matrix

  expect_true(isSymmetric(mat))
  expect_equal(unname(diag(mat)), rep(1, nrow(mat)))
  expect_equal(mat["S1", "S2"], 0.5)
  expect_equal(mat["S2", "S1"], 0.5)
  expect_equal(mat["S2", "S3"], 0.5)
  expect_equal(mat["S3", "S2"], 0.5)
})

test_that("compute_sample_similarity includes all samples in matrix", {
  region_similarity <- data.frame(
    region_id = c(1, 1, 1),
    sample1 = c("S1", "S1", "S2"),
    sample2 = c("S2", "S3", "S3"),
    similarity = c(0.9, 0.7, 0.8)
  )

  res <- compute_sample_similarity(region_similarity, threshold = 0.8)
  mat <- res$sample_similarity_matrix

  expect_setequal(rownames(mat), c("S1", "S2", "S3"))
  expect_setequal(colnames(mat), c("S1", "S2", "S3"))
})

test_that("compute_sample_similarity uses threshold inclusively", {
  region_similarity <- data.frame(
    region_id = c(1, 2),
    sample1 = c("S1", "S1"),
    sample2 = c("S2", "S2"),
    similarity = c(0.8, 0.79)
  )

  res <- compute_sample_similarity(region_similarity, threshold = 0.8)

  expect_equal(res$pairwise$shared_regions, 1)
  expect_equal(res$pairwise$fraction_shared, 0.5)
})

test_that("compute_sample_similarity gives zero fraction when no regions pass threshold", {
  region_similarity <- data.frame(
    region_id = c(1, 2),
    sample1 = c("S1", "S1"),
    sample2 = c("S2", "S2"),
    similarity = c(0.1, 0.2)
  )

  res <- compute_sample_similarity(region_similarity, threshold = 0.8)

  expect_equal(res$pairwise$shared_regions, 0)
  expect_equal(res$pairwise$fraction_shared, 0)
  expect_equal(res$sample_similarity_matrix["S1", "S2"], 0)
})

test_that("compute_sample_similarity gives one fraction when all regions pass threshold", {
  region_similarity <- data.frame(
    region_id = c(1, 2),
    sample1 = c("S1", "S1"),
    sample2 = c("S2", "S2"),
    similarity = c(0.9, 0.95)
  )

  res <- compute_sample_similarity(region_similarity, threshold = 0.8)

  expect_equal(res$pairwise$shared_regions, 2)
  expect_equal(res$pairwise$fraction_shared, 1)
  expect_equal(res$sample_similarity_matrix["S1", "S2"], 1)
})
