test_that("compute_region_similarity_flexible works in cell mode", {
  cell_vectors <- data.frame(
    sample = c("S1", "S2", "S1", "S2"),
    region_id = c(1, 1, 2, 2),
    A = c(0.7, 0.6, 0.2, 0.3),
    B = c(0.3, 0.4, 0.8, 0.7)
  )

  res <- compute_region_similarity_flexible(
    cell_region_vectors = cell_vectors,
    mode = "cell"
  )

  expect_s3_class(res, "data.frame")
  expect_named(res, c("region_id", "sample1", "sample2", "similarity"))
  expect_equal(nrow(res), 2)
  expect_equal(res$region_id, c(1, 2))
  expect_equal(res$sample1, c("S1", "S1"))
  expect_equal(res$sample2, c("S2", "S2"))
  expect_true(all(res$similarity >= 0))
  expect_true(all(res$similarity <= 1))
})

test_that("compute_region_similarity_flexible works in niche mode", {
  cell_vectors <- data.frame(
    sample = c("S1", "S2", "S1", "S2"),
    region_id = c(1, 1, 2, 2),
    A = c(0.7, 0.6, 0.2, 0.3),
    B = c(0.3, 0.4, 0.8, 0.7)
  )

  niche_vectors <- data.frame(
    sample = c("S1", "S2", "S1", "S2"),
    region_id = c(1, 1, 2, 2),
    niche_1 = c(0.5, 0.4, 0.8, 0.7),
    niche_2 = c(0.5, 0.6, 0.2, 0.3)
  )

  res <- compute_region_similarity_flexible(
    cell_region_vectors = cell_vectors,
    niche_region_vectors = niche_vectors,
    mode = "niche"
  )

  expect_s3_class(res, "data.frame")
  expect_equal(nrow(res), 2)
  expect_equal(res$region_id, c(1, 2))
  expect_true(all(res$similarity >= 0))
  expect_true(all(res$similarity <= 1))
})

test_that("compute_region_similarity_flexible works in combined mode", {
  cell_vectors <- data.frame(
    sample = c("S1", "S2"),
    region_id = c(1, 1),
    A = c(0.8, 0.6),
    B = c(0.2, 0.4)
  )

  niche_vectors <- data.frame(
    sample = c("S1", "S2"),
    region_id = c(1, 1),
    niche_1 = c(0.3, 0.7),
    niche_2 = c(0.7, 0.3)
  )

  res <- compute_region_similarity_flexible(
    cell_region_vectors = cell_vectors,
    niche_region_vectors = niche_vectors,
    mode = "combined",
    w_cell = 0.25,
    w_niche = 0.75
  )

  expected <- 0.25 * js_similarity(
    c(A = 0.8, B = 0.2),
    c(A = 0.6, B = 0.4)
  ) +
    0.75 * js_similarity(
      c(niche_1 = 0.3, niche_2 = 0.7),
      c(niche_1 = 0.7, niche_2 = 0.3)
    )

  expect_equal(nrow(res), 1)
  expect_equal(res$region_id, 1)
  expect_equal(res$similarity, expected, tolerance = 1e-12)
})

test_that("compute_region_similarity_flexible computes all sample pairs", {
  cell_vectors <- data.frame(
    sample = c("S1", "S2", "S3"),
    region_id = c(1, 1, 1),
    A = c(0.7, 0.6, 0.2),
    B = c(0.3, 0.4, 0.8)
  )

  res <- compute_region_similarity_flexible(
    cell_region_vectors = cell_vectors,
    mode = "cell"
  )

  expect_equal(nrow(res), 3)
  expect_setequal(
    paste(res$sample1, res$sample2, sep = "-"),
    c("S1-S2", "S1-S3", "S2-S3")
  )
})

test_that("compute_region_similarity_flexible skips regions with one sample", {
  cell_vectors <- data.frame(
    sample = c("S1", "S1", "S2"),
    region_id = c(1, 2, 2),
    A = c(1, 0.7, 0.6),
    B = c(0, 0.3, 0.4)
  )

  res <- compute_region_similarity_flexible(
    cell_region_vectors = cell_vectors,
    mode = "cell"
  )

  expect_equal(nrow(res), 1)
  expect_equal(res$region_id, 2)
})

test_that("compute_region_similarity_flexible uses custom js_fun", {
  cell_vectors <- data.frame(
    sample = c("S1", "S2"),
    region_id = c(1, 1),
    A = c(0.8, 0.6),
    B = c(0.2, 0.4)
  )

  fake_similarity <- function(p, q) {
    0.42
  }

  res <- compute_region_similarity_flexible(
    cell_region_vectors = cell_vectors,
    mode = "cell",
    js_fun = fake_similarity
  )

  expect_equal(res$similarity, 0.42)
})

test_that("compute_region_similarity_flexible uses only common samples in niche mode", {
  cell_vectors <- data.frame(
    sample = c("S1", "S2", "S3"),
    region_id = c(1, 1, 1),
    A = c(0.7, 0.6, 0.2),
    B = c(0.3, 0.4, 0.8)
  )

  niche_vectors <- data.frame(
    sample = c("S1", "S2"),
    region_id = c(1, 1),
    niche_1 = c(0.5, 0.4),
    niche_2 = c(0.5, 0.6)
  )

  res <- compute_region_similarity_flexible(
    cell_region_vectors = cell_vectors,
    niche_region_vectors = niche_vectors,
    mode = "niche"
  )

  expect_equal(nrow(res), 1)
  expect_equal(res$sample1, "S1")
  expect_equal(res$sample2, "S2")
})

test_that("compute_region_similarity_flexible returns empty data frame when no pair exists", {
  cell_vectors <- data.frame(
    sample = c("S1", "S2"),
    region_id = c(1, 2),
    A = c(1, 1),
    B = c(0, 0)
  )

  res <- compute_region_similarity_flexible(
    cell_region_vectors = cell_vectors,
    mode = "cell"
  )

  expect_s3_class(res, "data.frame")
  expect_equal(nrow(res), 0)
})

test_that("compute_region_similarity_flexible rejects invalid mode", {
  cell_vectors <- data.frame(
    sample = c("S1", "S2"),
    region_id = c(1, 1),
    A = c(0.8, 0.6),
    B = c(0.2, 0.4)
  )

  expect_error(
    compute_region_similarity_flexible(
      cell_region_vectors = cell_vectors,
      mode = "invalid"
    )
  )
})
