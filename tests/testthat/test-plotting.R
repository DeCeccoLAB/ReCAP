test_that("plot_spatial returns a ggplot object", {
  df <- data.frame(
    Cell_xcoord = c(1, 2, 3),
    Cell_ycoord = c(1, 3, 2),
    Cell_type = c("T_cell", "B_cell", "T_cell")
  )

  p <- plot_spatial(df, title = "Sample A")

  expect_s3_class(p, "ggplot")
})

test_that("plot_spatial requires required columns", {
  df <- data.frame(
    x = c(1, 2),
    y = c(1, 2),
    Cell_type = c("A", "B")
  )

  expect_error(
    plot_spatial(df),
    "is not TRUE"
  )
})

test_that("plot_spatial works with supplied coordinate ranges", {
  df <- data.frame(
    Cell_xcoord = c(1, 2, 3),
    Cell_ycoord = c(4, 5, 6),
    Cell_type = c("A", "B", "A")
  )

  pal <- c(A = "#1b9e77", B = "#d95f02")

  p <- plot_spatial(
    df,
    x_range = c(0, 10),
    y_range = c(0, 10),
    celltype_palette = pal
  )

  expect_s3_class(p, "ggplot")
})

test_that("plot_spatial works with grid overlay", {
  df <- data.frame(
    Cell_xcoord = c(1, 2, 3),
    Cell_ycoord = c(1, 2, 3),
    Cell_type = c("A", "B", "A")
  )

  pal <- c(A = "#1b9e77", B = "#d95f02")

  p <- plot_spatial(
    df,
    add_grid = TRUE,
    grid_n = 5,
    celltype_palette = pal
  )

  expect_s3_class(p, "ggplot")
  expect_gte(length(p$layers), 3)
})

test_that("plot_spatial respects supplied cell type palette", {
  df <- data.frame(
    Cell_xcoord = c(1, 2),
    Cell_ycoord = c(1, 2),
    Cell_type = c("A", "B")
  )

  pal <- c(A = "#000000", B = "#FFFFFF")

  p <- plot_spatial(df, celltype_palette = pal)

  expect_s3_class(p, "ggplot")

  built <- ggplot2::ggplot_build(p)
  used_colours <- unique(built$data[[1]]$colour)

  expect_setequal(used_colours, unname(pal))
})

test_that("plot_spatial_samples returns invisible named list of plots", {
  samples <- list(
    sample1 = data.frame(
      Cell_xcoord = c(1, 2),
      Cell_ycoord = c(1, 2),
      Cell_type = c("A", "B")
    ),
    sample2 = data.frame(
      Cell_xcoord = c(2, 3),
      Cell_ycoord = c(2, 3),
      Cell_type = c("A", "C")
    )
  )

  plots <- plot_spatial_samples(samples, show = FALSE)

  expect_type(plots, "list")
  expect_named(plots, c("sample1", "sample2"))
  expect_true(all(vapply(plots, inherits, logical(1), "ggplot")))
})

test_that("plot_spatial_samples supports subset mode", {
  samples <- list(
    sample1 = data.frame(
      Cell_xcoord = c(1, 2),
      Cell_ycoord = c(1, 2),
      Cell_type = c("A", "B")
    ),
    sample2 = data.frame(
      Cell_xcoord = c(2, 3),
      Cell_ycoord = c(2, 3),
      Cell_type = c("A", "C")
    )
  )

  plots <- plot_spatial_samples(
    samples,
    mode = "subset",
    sample_names = "sample2",
    show = FALSE
  )

  expect_named(plots, "sample2")
  expect_s3_class(plots$sample2, "ggplot")
})

test_that("plot_spatial_samples mode none returns invisible NULL", {
  samples <- list(
    sample1 = data.frame(
      Cell_xcoord = c(1, 2),
      Cell_ycoord = c(1, 2),
      Cell_type = c("A", "B")
    )
  )

  res <- plot_spatial_samples(samples, mode = "none", show = FALSE)

  expect_null(res)
})

test_that("plot_spatial_samples validates input samples", {
  expect_error(
    plot_spatial_samples(list(), show = FALSE),
    "samples list is empty"
  )

  unnamed_samples <- list(
    data.frame(
      Cell_xcoord = c(1, 2),
      Cell_ycoord = c(1, 2),
      Cell_type = c("A", "B")
    )
  )

  expect_error(
    plot_spatial_samples(unnamed_samples, show = FALSE),
    "samples must be a named list"
  )
})

test_that("plot_spatial_samples errors for missing subset samples", {
  samples <- list(
    sample1 = data.frame(
      Cell_xcoord = c(1, 2),
      Cell_ycoord = c(1, 2),
      Cell_type = c("A", "B")
    )
  )

  expect_error(
    plot_spatial_samples(
      samples,
      mode = "subset",
      sample_names = "sample2",
      show = FALSE
    ),
    "These samples are missing"
  )
})

test_that("plot_spatial_samples requires out_dir when saving", {
  samples <- list(
    sample1 = data.frame(
      Cell_xcoord = c(1, 2),
      Cell_ycoord = c(1, 2),
      Cell_type = c("A", "B")
    )
  )

  expect_error(
    plot_spatial_samples(samples, show = FALSE, save = TRUE),
    "out_dir must be provided"
  )
})

test_that("plot_spatial_samples can save PDF files", {
  samples <- list(
    sample1 = data.frame(
      Cell_xcoord = c(1, 2),
      Cell_ycoord = c(1, 2),
      Cell_type = c("A", "B")
    )
  )

  out_dir <- tempfile("spatial-test-")
  dir.create(out_dir)

  plot_spatial_samples(
    samples,
    show = FALSE,
    save = TRUE,
    out_dir = out_dir,
    prefix = "test_plot"
  )

  expect_true(file.exists(file.path(out_dir, "test_plot_sample1.pdf")))
})
