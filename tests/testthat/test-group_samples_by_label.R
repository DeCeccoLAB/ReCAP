test_that("group_samples_by_label groups samples correctly", {

  sample_names <- c("S1", "S2", "S3", "S4")

  sample_labels <- c(
    S1 = "tumor",
    S2 = "tumor",
    S3 = "metastasis",
    S4 = "metastasis"
  )

  res <- group_samples_by_label(sample_names, sample_labels)

  expect_type(res, "list")
  expect_named(res, c("metastasis", "tumor"))
  expect_equal(res$tumor, c("S1", "S2"))
  expect_equal(res$metastasis, c("S3", "S4"))
})

test_that("group_samples_by_label preserves sample order", {

  sample_names <- c("S3", "S1", "S4", "S2")

  sample_labels <- c(
    S1 = "A",
    S2 = "B",
    S3 = "A",
    S4 = "B"
  )

  res <- group_samples_by_label(sample_names, sample_labels)

  expect_equal(res$A, c("S3", "S1"))
  expect_equal(res$B, c("S4", "S2"))
})

test_that("group_samples_by_label requires named labels", {

  sample_names <- c("S1", "S2")

  sample_labels <- c("tumor", "tumor")

  expect_error(
    group_samples_by_label(sample_names, sample_labels),
    "sample_labels must be a named vector"
  )
})

test_that("group_samples_by_label detects missing labels", {

  sample_names <- c("S1", "S2", "S3")

  sample_labels <- c(
    S1 = "tumor",
    S2 = "tumor"
  )

  expect_error(
    group_samples_by_label(sample_names, sample_labels),
    "Missing labels for: S3"
  )
})

test_that("group_samples_by_label ignores extra labels", {

  sample_names <- c("S1", "S2")

  sample_labels <- c(
    S1 = "tumor",
    S2 = "tumor",
    S3 = "normal"
  )

  res <- group_samples_by_label(sample_names, sample_labels)

  expect_equal(length(res), 1)
  expect_equal(res$tumor, c("S1", "S2"))
})

test_that("group_samples_by_label handles single group", {

  sample_names <- c("S1", "S2", "S3")

  sample_labels <- c(
    S1 = "group1",
    S2 = "group1",
    S3 = "group1"
  )

  res <- group_samples_by_label(sample_names, sample_labels)

  expect_named(res, "group1")
  expect_equal(res$group1, sample_names)
})
