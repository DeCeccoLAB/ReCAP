test_that("plot_conserved_region_heatmap_supervised returns a ggplot object", {
  samples <- list(
    S1 = data.frame(
      Cell_xcoord = c(1, 2),
      Cell_ycoord = c(1, 2)
    ),
    S2 = data.frame(
      Cell_xcoord = c(2, 3),
      Cell_ycoord = c(2, 3)
    )
  )

  conserved_regions <- data.frame(
    group_id = "G1",
    region_id = c(1, 4),
    conservation_score = c(0.8, 0.95)
  )

  p <- plot_conserved_region_heatmap_supervised(
    samples = samples,
    conserved_regions = conserved_regions,
    group_id = "G1",
    n_grid = 2,
    x_range = c(0, 4),
    y_range = c(0, 4)
  )

  expect_s3_class(p, "ggplot")
})

test_that("plot_conserved_region_heatmap_supervised has expected layers", {
  samples <- list(
    S1 = data.frame(
      Cell_xcoord = c(1, 2),
      Cell_ycoord = c(1, 2)
    )
  )

  conserved_regions <- data.frame(
    group_id = "G1",
    region_id = c(1, 4),
    conservation_score = c(0.8, 0.95)
  )

  p <- plot_conserved_region_heatmap_supervised(
    samples = samples,
    conserved_regions = conserved_regions,
    group_id = "G1",
    n_grid = 2,
    x_range = c(0, 4),
    y_range = c(0, 4)
  )

  expect_equal(length(p$layers), 3)
})

test_that("plot_conserved_region_heatmap_supervised filters selected group", {
  samples <- list(
    S1 = data.frame(
      Cell_xcoord = c(1),
      Cell_ycoord = c(1)
    )
  )

  conserved_regions <- data.frame(
    group_id = c("G1", "G1", "G2"),
    region_id = c(1, 4, 2),
    conservation_score = c(0.8, 0.95, 0.1)
  )

  p <- plot_conserved_region_heatmap_supervised(
    samples = samples,
    conserved_regions = conserved_regions,
    group_id = "G1",
    n_grid = 2,
    x_range = c(0, 4),
    y_range = c(0, 4)
  )

  built <- ggplot2::ggplot_build(p)
  rect_data <- built$data[[2]]

  expect_equal(nrow(rect_data), 2)
})

test_that("plot_conserved_region_heatmap_supervised builds correct region boxes", {
  samples <- list(
    S1 = data.frame(
      Cell_xcoord = c(1),
      Cell_ycoord = c(1)
    )
  )

  conserved_regions <- data.frame(
    group_id = "G1",
    region_id = c(1, 4),
    conservation_score = c(0.8, 0.95)
  )

  p <- plot_conserved_region_heatmap_supervised(
    samples = samples,
    conserved_regions = conserved_regions,
    group_id = "G1",
    n_grid = 2,
    x_range = c(0, 4),
    y_range = c(0, 4)
  )

  built <- ggplot2::ggplot_build(p)
  rect_data <- built$data[[2]]

  expect_true(any(
    rect_data$xmin == 0 &
      rect_data$xmax == 2 &
      rect_data$ymin == 0 &
      rect_data$ymax == 2
  ))

  expect_true(any(
    rect_data$xmin == 2 &
      rect_data$xmax == 4 &
      rect_data$ymin == 2 &
      rect_data$ymax == 4
  ))
})

test_that("plot_conserved_region_heatmap_supervised includes background cells", {
  samples <- list(
    S1 = data.frame(
      Cell_xcoord = c(1, 2),
      Cell_ycoord = c(1, 2)
    ),
    S2 = data.frame(
      Cell_xcoord = c(3, 4, 5),
      Cell_ycoord = c(3, 4, 5)
    )
  )

  conserved_regions <- data.frame(
    group_id = "G1",
    region_id = c(1),
    conservation_score = c(0.8)
  )

  p <- plot_conserved_region_heatmap_supervised(
    samples = samples,
    conserved_regions = conserved_regions,
    group_id = "G1",
    n_grid = 2,
    x_range = c(0, 6),
    y_range = c(0, 6)
  )

  built <- ggplot2::ggplot_build(p)
  point_data <- built$data[[1]]

  expect_equal(nrow(point_data), 5)
})

test_that("plot_conserved_region_heatmap_supervised adds score labels", {
  samples <- list(
    S1 = data.frame(
      Cell_xcoord = c(1),
      Cell_ycoord = c(1)
    )
  )

  conserved_regions <- data.frame(
    group_id = "G1",
    region_id = c(1, 4),
    conservation_score = c(0.8123, 0.9543)
  )

  p <- plot_conserved_region_heatmap_supervised(
    samples = samples,
    conserved_regions = conserved_regions,
    group_id = "G1",
    n_grid = 2,
    x_range = c(0, 4),
    y_range = c(0, 4)
  )

  built <- ggplot2::ggplot_build(p)
  text_data <- built$data[[3]]

  expect_equal(nrow(text_data), 2)
  expect_setequal(text_data$label, c("0.81", "0.95"))
})

test_that("plot_conserved_region_heatmap_supervised errors for missing group_id", {
  samples <- list(
    S1 = data.frame(
      Cell_xcoord = c(1),
      Cell_ycoord = c(1)
    )
  )

  conserved_regions <- data.frame(
    group_id = "G1",
    region_id = c(1),
    conservation_score = c(0.8)
  )

  expect_error(
    plot_conserved_region_heatmap_supervised(
      samples = samples,
      conserved_regions = conserved_regions,
      group_id = "G2",
      n_grid = 2,
      x_range = c(0, 4),
      y_range = c(0, 4)
    ),
    "No data found for the selected group_id"
  )
})
