test_that("compute_region_conservation works in cell mode", {
  cell_vectors <- data.frame(
    sample = c("S1", "S2", "S3", "S4"),
    region_id = c(1, 1, 1, 1),
    A = c(0.7, 0.6, 0.2, 0.3),
    B = c(0.3, 0.4, 0.8, 0.7)
  )

  sample_labels <- c(
    S1 = "tumor",
    S2 = "tumor",
    S3 = "metastasis",
    S4 = "metastasis"
  )

  res <- compute_region_conservation(
    cell_region_vectors = cell_vectors,
    mode = "cell",
    sample_labels = sample_labels
  )

  expect_s3_class(res, "data.frame")
  expect_named(res, c("region_id", "group_id", "conservation_score", "n_samples"))
  expect_equal(nrow(res), 2)
  expect_setequal(res$group_id, c("tumor", "metastasis"))
  expect_true(all(res$conservation_score >= 0))
  expect_true(all(res$conservation_score <= 1))
  expect_true(all(res$n_samples == 2))
})

test_that("compute_region_conservation works in niche mode", {
  cell_vectors <- data.frame(
    sample = c("S1", "S2", "S3", "S4"),
    region_id = c(1, 1, 1, 1),
    A = c(0.7, 0.6, 0.2, 0.3),
    B = c(0.3, 0.4, 0.8, 0.7)
  )

  niche_vectors <- data.frame(
    sample = c("S1", "S2", "S3", "S4"),
    region_id = c(1, 1, 1, 1),
    niche_1 = c(0.5, 0.4, 0.8, 0.7),
    niche_2 = c(0.5, 0.6, 0.2, 0.3)
  )

  sample_labels <- c(
    S1 = "tumor",
    S2 = "tumor",
    S3 = "metastasis",
    S4 = "metastasis"
  )

  res <- compute_region_conservation(
    cell_region_vectors = cell_vectors,
    niche_region_vectors = niche_vectors,
    mode = "niche",
    sample_labels = sample_labels
  )

  expect_s3_class(res, "data.frame")
  expect_equal(nrow(res), 2)
  expect_true(all(res$conservation_score >= 0))
  expect_true(all(res$conservation_score <= 1))
})

test_that("compute_region_conservation works in combined mode", {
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

  sample_labels <- c(
    S1 = "tumor",
    S2 = "tumor"
  )

  res <- compute_region_conservation(
    cell_region_vectors = cell_vectors,
    niche_region_vectors = niche_vectors,
    mode = "combined",
    sample_labels = sample_labels,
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
  expect_equal(res$group_id, "tumor")
  expect_equal(res$conservation_score, expected, tolerance = 1e-12)
  expect_equal(res$n_samples, 2)
})

test_that("compute_region_conservation handles multiple regions", {
  cell_vectors <- data.frame(
    sample = c("S1", "S2", "S1", "S2"),
    region_id = c(1, 1, 2, 2),
    A = c(0.8, 0.7, 0.2, 0.3),
    B = c(0.2, 0.3, 0.8, 0.7)
  )

  sample_labels <- c(
    S1 = "tumor",
    S2 = "tumor"
  )

  res <- compute_region_conservation(
    cell_region_vectors = cell_vectors,
    mode = "cell",
    sample_labels = sample_labels
  )

  expect_equal(nrow(res), 2)
  expect_equal(res$region_id, c(1, 2))
  expect_true(all(res$group_id == "tumor"))
})

test_that("compute_region_conservation skips groups with fewer than two samples", {
  cell_vectors <- data.frame(
    sample = c("S1", "S2", "S3"),
    region_id = c(1, 1, 1),
    A = c(0.8, 0.7, 0.2),
    B = c(0.2, 0.3, 0.8)
  )

  sample_labels <- c(
    S1 = "tumor",
    S2 = "tumor",
    S3 = "metastasis"
  )

  res <- compute_region_conservation(
    cell_region_vectors = cell_vectors,
    mode = "cell",
    sample_labels = sample_labels
  )

  expect_equal(nrow(res), 1)
  expect_equal(res$group_id, "tumor")
})

test_that("compute_region_conservation errors when niche vectors are missing in niche mode", {
  cell_vectors <- data.frame(
    sample = c("S1", "S2"),
    region_id = c(1, 1),
    A = c(0.8, 0.7),
    B = c(0.2, 0.3)
  )

  sample_labels <- c(
    S1 = "tumor",
    S2 = "tumor"
  )

  expect_error(
    compute_region_conservation(
      cell_region_vectors = cell_vectors,
      niche_region_vectors = NULL,
      mode = "niche",
      sample_labels = sample_labels
    ),
    "niche_region_vectors must be provided"
  )
})

test_that("compute_region_conservation uses only samples present in vectors", {
  cell_vectors <- data.frame(
    sample = c("S1", "S2"),
    region_id = c(1, 1),
    A = c(0.8, 0.7),
    B = c(0.2, 0.3)
  )

  sample_labels <- c(
    S1 = "tumor",
    S2 = "tumor",
    S3 = "tumor"
  )

  res <- compute_region_conservation(
    cell_region_vectors = cell_vectors,
    mode = "cell",
    sample_labels = sample_labels
  )

  expect_equal(nrow(res), 1)
  expect_equal(res$n_samples, 2)
})

test_that("compute_region_conservation supports custom js_fun", {
  cell_vectors <- data.frame(
    sample = c("S1", "S2"),
    region_id = c(1, 1),
    A = c(0.8, 0.7),
    B = c(0.2, 0.3)
  )

  sample_labels <- c(
    S1 = "tumor",
    S2 = "tumor"
  )

  fake_similarity <- function(p, q) {
    0.42
  }

  res <- compute_region_conservation(
    cell_region_vectors = cell_vectors,
    mode = "cell",
    sample_labels = sample_labels,
    js_fun = fake_similarity
  )

  expect_equal(res$conservation_score, 0.42)
})

test_that("compute_region_conservation requires sample_labels", {
  cell_vectors <- data.frame(
    sample = c("S1", "S2"),
    region_id = c(1, 1),
    A = c(0.8, 0.7),
    B = c(0.2, 0.3)
  )

  expect_error(
    compute_region_conservation(
      cell_region_vectors = cell_vectors,
      mode = "cell",
      sample_labels = NULL
    ),
    "sample_labels must be provided"
  )
})

test_that("compute_region_conservation rejects invalid mode", {
  cell_vectors <- data.frame(
    sample = c("S1", "S2"),
    region_id = c(1, 1),
    A = c(0.8, 0.7),
    B = c(0.2, 0.3)
  )

  sample_labels <- c(
    S1 = "tumor",
    S2 = "tumor"
  )

  expect_error(
    compute_region_conservation(
      cell_region_vectors = cell_vectors,
      mode = "invalid",
      sample_labels = sample_labels
    )
  )
})
