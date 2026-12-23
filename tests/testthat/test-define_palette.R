test_that("make_feature_palette returns a named character vector", {
  features <- c("T cell", "B cell", "Macrophage")

  res <- make_feature_palette(features)

  expect_type(res, "character")
  expect_named(res, sort(features))
  expect_equal(length(res), length(features))
})

test_that("make_feature_palette removes duplicates and missing values", {
  features <- c("B cell", "T cell", "B cell", NA)

  res <- make_feature_palette(features)

  expect_named(res, c("B cell", "T cell"))
  expect_equal(length(res), 2)
})

test_that("make_feature_palette is reproducible", {
  features <- c("T cell", "B cell", "Macrophage")

  res1 <- make_feature_palette(features)
  res2 <- make_feature_palette(rev(features))

  expect_equal(res1, res2)
})

test_that("make_feature_palette supports custom HCL palette", {
  features <- c("A", "B", "C")

  res <- make_feature_palette(features, palette = "Set 2")

  expect_type(res, "character")
  expect_named(res, features)
  expect_equal(length(res), 3)
})

test_that("make_feature_palette handles empty input", {
  res <- make_feature_palette(character())

  expect_type(res, "character")
  expect_equal(length(res), 0)
})

test_that("get_celltype_palette extracts cell types across samples", {
  samples <- list(
    S1 = data.frame(
      Cell_type = c("T cell", "B cell")
    ),
    S2 = data.frame(
      Cell_type = c("Macrophage", "T cell")
    )
  )

  res <- get_celltype_palette(samples)

  expect_type(res, "character")
  expect_named(res, c("B cell", "Macrophage", "T cell"))
  expect_equal(length(res), 3)
})

test_that("get_celltype_palette removes duplicated and missing cell types", {
  samples <- list(
    S1 = data.frame(
      Cell_type = c("T cell", "T cell", NA)
    ),
    S2 = data.frame(
      Cell_type = c("B cell", "T cell")
    )
  )

  res <- get_celltype_palette(samples)

  expect_named(res, c("B cell", "T cell"))
  expect_equal(length(res), 2)
})

test_that("get_niche_palette extracts niches across samples", {
  samples <- list(
    S1 = data.frame(
      niche = c(1, 2, 2)
    ),
    S2 = data.frame(
      niche = c(2, 3)
    )
  )

  res <- get_niche_palette(samples)

  expect_type(res, "character")
  expect_named(res, c("1", "2", "3"))
  expect_equal(length(res), 3)
})

test_that("get_niche_palette removes duplicated and missing niches", {
  samples <- list(
    S1 = data.frame(
      niche = c(1, 1, NA)
    ),
    S2 = data.frame(
      niche = c(2, 1)
    )
  )

  res <- get_niche_palette(samples)

  expect_named(res, c("1", "2"))
  expect_equal(length(res), 2)
})
