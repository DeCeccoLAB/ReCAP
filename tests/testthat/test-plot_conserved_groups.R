test_that("plot_conserved_group returns a ggplot object", {
  samples <- list(
    S1 = data.frame(
      Cell_xcoord = c(1, 2),
      Cell_ycoord = c(1, 2),
      region_id = c(1, 2)
    ),
    S2 = data.frame(
      Cell_xcoord = c(1.5, 2.5),
      Cell_ycoord = c(1.5, 2.5),
      region_id = c(1, 2)
    )
  )

  conserved_regions <- data.frame(
    group_id = "G1",
    region_id = c(1, 2)
  )

  sample_groups <- list(
    connected_groups = data.frame(
      group_id = "G1",
      samples = "S1,S2"
    )
  )

  p <- plot_conserved_group(
    samples = samples,
    conserved_regions = conserved_regions,
    sample_groups = sample_groups,
    group_id = "G1",
    n_grid = 2,
    x_range = c(0, 3),
    y_range = c(0, 3)
  )

  expect_s3_class(p, "ggplot")
})

test_that("plot_conserved_group has point and rectangle layers", {
  samples <- list(
    S1 = data.frame(
      Cell_xcoord = c(1, 2),
      Cell_ycoord = c(1, 2),
      region_id = c(1, 2)
    ),
    S2 = data.frame(
      Cell_xcoord = c(1.5, 2.5),
      Cell_ycoord = c(1.5, 2.5),
      region_id = c(1, 2)
    )
  )

  conserved_regions <- data.frame(
    group_id = "G1",
    region_id = c(1, 2)
  )

  sample_groups <- list(
    connected_groups = data.frame(
      group_id = "G1",
      samples = "S1,S2"
    )
  )

  p <- plot_conserved_group(
    samples = samples,
    conserved_regions = conserved_regions,
    sample_groups = sample_groups,
    group_id = "G1",
    n_grid = 2,
    x_range = c(0, 3),
    y_range = c(0, 3)
  )

  expect_equal(length(p$layers), 2)
})

test_that("plot_conserved_group builds expected region boxes", {
  samples <- list(
    S1 = data.frame(
      Cell_xcoord = c(1, 2),
      Cell_ycoord = c(1, 2),
      region_id = c(1, 2)
    )
  )

  conserved_regions <- data.frame(
    group_id = "G1",
    region_id = c(1, 4)
  )

  sample_groups <- list(
    connected_groups = data.frame(
      group_id = "G1",
      samples = "S1"
    )
  )

  p <- plot_conserved_group(
    samples = samples,
    conserved_regions = conserved_regions,
    sample_groups = sample_groups,
    group_id = "G1",
    n_grid = 2,
    x_range = c(0, 4),
    y_range = c(0, 4)
  )

  built <- ggplot2::ggplot_build(p)
  rect_data <- built$data[[2]]

  expect_equal(nrow(rect_data), 2)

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

test_that("plot_conserved_group includes all cells from group samples", {
  samples <- list(
    S1 = data.frame(
      Cell_xcoord = c(1, 2),
      Cell_ycoord = c(1, 2),
      region_id = c(1, 2)
    ),
    S2 = data.frame(
      Cell_xcoord = c(3, 4, 5),
      Cell_ycoord = c(3, 4, 5),
      region_id = c(1, 2, 3)
    ),
    S3 = data.frame(
      Cell_xcoord = c(10),
      Cell_ycoord = c(10),
      region_id = c(4)
    )
  )

  conserved_regions <- data.frame(
    group_id = "G1",
    region_id = c(1, 2)
  )

  sample_groups <- list(
    connected_groups = data.frame(
      group_id = "G1",
      samples = "S1,S2"
    )
  )

  p <- plot_conserved_group(
    samples = samples,
    conserved_regions = conserved_regions,
    sample_groups = sample_groups,
    group_id = "G1",
    n_grid = 2,
    x_range = c(0, 6),
    y_range = c(0, 6)
  )

  built <- ggplot2::ggplot_build(p)
  point_data <- built$data[[1]]

  expect_equal(nrow(point_data), 5)
})

test_that("plot_conserved_group trims spaces in sample list", {
  samples <- list(
    S1 = data.frame(
      Cell_xcoord = c(1),
      Cell_ycoord = c(1),
      region_id = c(1)
    ),
    S2 = data.frame(
      Cell_xcoord = c(2),
      Cell_ycoord = c(2),
      region_id = c(2)
    )
  )

  conserved_regions <- data.frame(
    group_id = "G1",
    region_id = c(1)
  )

  sample_groups <- list(
    connected_groups = data.frame(
      group_id = "G1",
      samples = "S1, S2"
    )
  )

  p <- plot_conserved_group(
    samples = samples,
    conserved_regions = conserved_regions,
    sample_groups = sample_groups,
    group_id = "G1",
    n_grid = 2,
    x_range = c(0, 3),
    y_range = c(0, 3)
  )

  built <- ggplot2::ggplot_build(p)

  expect_equal(nrow(built$data[[1]]), 2)
})

test_that("plot_conserved_group requires named samples", {
  samples <- list(
    data.frame(
      Cell_xcoord = c(1),
      Cell_ycoord = c(1),
      region_id = c(1)
    )
  )

  conserved_regions <- data.frame(
    group_id = "G1",
    region_id = c(1)
  )

  sample_groups <- list(
    connected_groups = data.frame(
      group_id = "G1",
      samples = "S1"
    )
  )

  expect_error(
    plot_conserved_group(
      samples = samples,
      conserved_regions = conserved_regions,
      sample_groups = sample_groups,
      group_id = "G1",
      n_grid = 2,
      x_range = c(0, 3),
      y_range = c(0, 3)
    ),
    "samples must be a named list"
  )
})

test_that("plot_conserved_group errors if group_id is not conserved", {
  samples <- list(
    S1 = data.frame(
      Cell_xcoord = c(1),
      Cell_ycoord = c(1),
      region_id = c(1)
    )
  )

  conserved_regions <- data.frame(
    group_id = "G1",
    region_id = c(1)
  )

  sample_groups <- list(
    connected_groups = data.frame(
      group_id = "G2",
      samples = "S1"
    )
  )

  expect_error(
    plot_conserved_group(
      samples = samples,
      conserved_regions = conserved_regions,
      sample_groups = sample_groups,
      group_id = "G2",
      n_grid = 2,
      x_range = c(0, 3),
      y_range = c(0, 3)
    ),
    "group_id not found"
  )
})

test_that("plot_conserved_group errors if group_id is missing from sample_groups", {
  samples <- list(
    S1 = data.frame(
      Cell_xcoord = c(1),
      Cell_ycoord = c(1),
      region_id = c(1)
    )
  )

  conserved_regions <- data.frame(
    group_id = "G1",
    region_id = c(1)
  )

  sample_groups <- list(
    connected_groups = data.frame(
      group_id = "G2",
      samples = "S1"
    )
  )

  expect_error(
    plot_conserved_group(
      samples = samples,
      conserved_regions = conserved_regions,
      sample_groups = sample_groups,
      group_id = "G1",
      n_grid = 2,
      x_range = c(0, 3),
      y_range = c(0, 3)
    ),
    "Expected exactly one row for group G1"
  )
})

test_that("plot_conserved_group errors when no cells are found", {
  samples <- list(
    S1 = data.frame(
      Cell_xcoord = numeric(),
      Cell_ycoord = numeric(),
      region_id = integer()
    )
  )

  conserved_regions <- data.frame(
    group_id = "G1",
    region_id = c(1)
  )

  sample_groups <- list(
    connected_groups = data.frame(
      group_id = "G1",
      samples = "S2"
    )
  )

  expect_error(
    plot_conserved_group(
      samples = samples,
      conserved_regions = conserved_regions,
      sample_groups = sample_groups,
      group_id = "G1",
      n_grid = 2,
      x_range = c(0, 3),
      y_range = c(0, 3)
    ),
    "No cells found"
  )
})
