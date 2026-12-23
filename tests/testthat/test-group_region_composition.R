test_that("compute_group_region_composition works in cell mode", {
  conserved_regions <- data.frame(
    group_id = "G1",
    region_id = c(1, 2)
  )

  sample_groups <- list(
    connected_groups = data.frame(
      group_id = "G1",
      samples = "S1,S2"
    ),
    cliques = data.frame()
  )

  rv_cell <- data.frame(
    sample = c("S1", "S2", "S1", "S2"),
    region_id = c(1, 1, 2, 2),
    A = c(0.7, 0.5, 0.2, 0.4),
    B = c(0.3, 0.5, 0.8, 0.6)
  )

  res <- compute_group_region_composition(
    conserved_regions = conserved_regions,
    sample_groups = sample_groups,
    region_vectors_cell = rv_cell,
    mode = "cell"
  )

  expect_s3_class(res, "data.frame")
  expect_true(all(c(
    "group_id", "region_id", "sample", "summary_type",
    "modality", "feature", "proportion"
  ) %in% colnames(res)))

  expect_setequal(res$summary_type, c("sample", "mean"))
  expect_true(all(res$modality == "cell"))
  expect_true(any(res$sample == "mean"))
})

test_that("compute_group_region_composition computes mean proportions", {
  conserved_regions <- data.frame(
    group_id = "G1",
    region_id = 1
  )

  sample_groups <- list(
    connected_groups = data.frame(
      group_id = "G1",
      samples = "S1,S2"
    ),
    cliques = data.frame()
  )

  rv_cell <- data.frame(
    sample = c("S1", "S2"),
    region_id = c(1, 1),
    A = c(0.7, 0.5),
    B = c(0.3, 0.5)
  )

  res <- compute_group_region_composition(
    conserved_regions,
    sample_groups,
    rv_cell,
    mode = "cell"
  )

  mean_rows <- res[res$sample == "mean", ]

  expect_equal(mean_rows$proportion[mean_rows$feature == "A"], 0.6)
  expect_equal(mean_rows$proportion[mean_rows$feature == "B"], 0.4)
})

test_that("compute_group_region_composition works in combined mode", {
  conserved_regions <- data.frame(
    group_id = "G1",
    region_id = 1
  )

  sample_groups <- list(
    connected_groups = data.frame(
      group_id = "G1",
      samples = "S1,S2"
    ),
    cliques = data.frame()
  )

  rv_cell <- data.frame(
    sample = c("S1", "S2"),
    region_id = c(1, 1),
    A = c(0.8, 0.6),
    B = c(0.2, 0.4)
  )

  rv_niche <- data.frame(
    sample = c("S1", "S2"),
    region_id = c(1, 1),
    niche_1 = c(0.3, 0.7),
    niche_2 = c(0.7, 0.3)
  )

  res <- compute_group_region_composition(
    conserved_regions = conserved_regions,
    sample_groups = sample_groups,
    region_vectors_cell = rv_cell,
    region_vectors_niche = rv_niche,
    mode = "combined",
    w_cell = 0.25,
    w_niche = 0.75
  )

  expect_setequal(
    unique(res$modality),
    c("cell", "niche", "combined_weighted_cell", "combined_weighted_niche")
  )

  weighted_cell <- res[
    res$sample == "S1" &
      res$modality == "combined_weighted_cell" &
      res$feature == "A",
  ]

  weighted_niche <- res[
    res$sample == "S1" &
      res$modality == "combined_weighted_niche" &
      res$feature == "niche_1",
  ]

  expect_equal(weighted_cell$proportion, 0.8 * 0.25)
  expect_equal(weighted_niche$proportion, 0.3 * 0.75)
})

test_that("compute_group_region_composition supports clique groups", {
  conserved_regions <- data.frame(
    group_id = "C1",
    region_id = 1
  )

  sample_groups <- list(
    connected_groups = data.frame(),
    cliques = data.frame(
      group_id = "C1",
      samples = "S1,S2"
    )
  )

  rv_cell <- data.frame(
    sample = c("S1", "S2"),
    region_id = c(1, 1),
    A = c(0.7, 0.5),
    B = c(0.3, 0.5)
  )

  res <- compute_group_region_composition(
    conserved_regions,
    sample_groups,
    rv_cell,
    mode = "cell",
    group_type = "cliques"
  )

  expect_equal(nrow(res), 6)
  expect_true(all(res$group_id == "C1"))
})

test_that("compute_group_region_composition validates inputs", {
  sample_groups <- list(
    connected_groups = data.frame(
      group_id = "G1",
      samples = "S1,S2"
    )
  )

  rv_cell <- data.frame(
    sample = c("S1", "S2"),
    region_id = c(1, 1),
    A = c(0.7, 0.5)
  )

  expect_error(
    compute_group_region_composition(
      conserved_regions = data.frame(group = "G1", region = 1),
      sample_groups = sample_groups,
      region_vectors_cell = rv_cell
    ),
    "conserved_regions must contain group_id and region_id"
  )

  expect_error(
    compute_group_region_composition(
      conserved_regions = data.frame(group_id = "G1", region_id = 1),
      sample_groups = list(connected_groups = data.frame()),
      region_vectors_cell = rv_cell
    ),
    "sample_groups does not contain a non-empty"
  )

  expect_error(
    compute_group_region_composition(
      conserved_regions = data.frame(group_id = "G1", region_id = 1),
      sample_groups = sample_groups,
      region_vectors_cell = data.frame(region_id = 1, A = 1)
    ),
    "region_vectors_cell must be a data frame containing sample and region_id"
  )

  expect_error(
    compute_group_region_composition(
      conserved_regions = data.frame(group_id = "G1", region_id = 1),
      sample_groups = sample_groups,
      region_vectors_cell = rv_cell,
      mode = "niche"
    ),
    "region_vectors_niche is required"
  )
})

test_that("build_composition_mosaic_tiles creates expected number of tiles", {
  composition_mean <- data.frame(
    group_id = "G1",
    region_id = 1,
    sample = "mean",
    summary_type = "mean",
    modality = "cell",
    feature = c("A", "B"),
    proportion = c(0.75, 0.25)
  )

  tiles <- build_composition_mosaic_tiles(
    composition_mean = composition_mean,
    n_grid = 2,
    x_range = c(0, 4),
    y_range = c(0, 4),
    mosaic_n = 4
  )

  expect_s3_class(tiles, "data.frame")
  expect_equal(nrow(tiles), 16)
  expect_equal(sum(tiles$feature == "A"), 12)
  expect_equal(sum(tiles$feature == "B"), 4)
})

test_that("build_composition_mosaic_tiles computes tile coordinates", {
  composition_mean <- data.frame(
    region_id = 4,
    feature = "A",
    proportion = 1
  )

  tiles <- build_composition_mosaic_tiles(
    composition_mean = composition_mean,
    n_grid = 2,
    x_range = c(0, 4),
    y_range = c(0, 4),
    mosaic_n = 2
  )

  expect_equal(nrow(tiles), 4)
  expect_true(all(tiles$xmin >= 2))
  expect_true(all(tiles$xmax <= 4))
  expect_true(all(tiles$ymin >= 2))
  expect_true(all(tiles$ymax <= 4))
})

test_that("build_composition_mosaic_tiles returns empty data frame for empty input", {
  tiles <- build_composition_mosaic_tiles(
    composition_mean = data.frame(),
    n_grid = 2,
    x_range = c(0, 4),
    y_range = c(0, 4),
    mosaic_n = 2
  )

  expect_s3_class(tiles, "data.frame")
  expect_equal(nrow(tiles), 0)
})

test_that("plot_group_region_composition returns a ggplot object", {
  group_region_composition <- data.frame(
    group_id = "G1",
    region_id = 1,
    sample = c("mean", "mean"),
    summary_type = c("mean", "mean"),
    modality = c("cell", "cell"),
    feature = c("A", "B"),
    proportion = c(0.75, 0.25)
  )

  p <- plot_group_region_composition(
    group_region_composition = group_region_composition,
    group_id = "G1",
    n_grid = 2,
    x_range = c(0, 4),
    y_range = c(0, 4),
    modality = "cell",
    similarity_method = "cell",
    mosaic_n = 4,
    feature_palette = c(A = "#000000", B = "#FFFFFF")
  )

  expect_s3_class(p, "ggplot")
})

test_that("plot_group_region_composition can hide region borders", {
  group_region_composition <- data.frame(
    group_id = "G1",
    region_id = 1,
    sample = c("mean", "mean"),
    summary_type = c("mean", "mean"),
    modality = c("cell", "cell"),
    feature = c("A", "B"),
    proportion = c(0.75, 0.25)
  )

  p <- plot_group_region_composition(
    group_region_composition = group_region_composition,
    group_id = "G1",
    n_grid = 2,
    x_range = c(0, 4),
    y_range = c(0, 4),
    modality = "cell",
    similarity_method = "cell",
    mosaic_n = 4,
    feature_palette = c(A = "#000000", B = "#FFFFFF"),
    show_region_border = FALSE
  )

  expect_equal(length(p$layers), 1)
})

test_that("plot_group_region_composition auto modality selects cell or niche", {
  group_region_composition <- data.frame(
    group_id = "G1",
    region_id = 1,
    sample = rep("mean", 4),
    summary_type = rep("mean", 4),
    modality = c("cell", "cell", "niche", "niche"),
    feature = c("A", "B", "N1", "N2"),
    proportion = c(0.75, 0.25, 0.4, 0.6)
  )

  p_cell <- plot_group_region_composition(
    group_region_composition,
    group_id = "G1",
    n_grid = 2,
    x_range = c(0, 4),
    y_range = c(0, 4),
    modality = "auto",
    similarity_method = "combined",
    w_cell = 0.6,
    w_niche = 0.4,
    mosaic_n = 2,
    feature_palette = c(A = "#000000", B = "#FFFFFF")
  )

  p_niche <- plot_group_region_composition(
    group_region_composition,
    group_id = "G1",
    n_grid = 2,
    x_range = c(0, 4),
    y_range = c(0, 4),
    modality = "auto",
    similarity_method = "combined",
    w_cell = 0.4,
    w_niche = 0.6,
    mosaic_n = 2,
    feature_palette = c(N1 = "#000000", N2 = "#FFFFFF")
  )

  expect_s3_class(p_cell, "ggplot")
  expect_s3_class(p_niche, "ggplot")
})

test_that("plot_group_region_composition validates inputs", {
  valid_comp <- data.frame(
    group_id = "G1",
    region_id = 1,
    sample = c("mean", "mean"),
    summary_type = c("mean", "mean"),
    modality = c("cell", "cell"),
    feature = c("A", "B"),
    proportion = c(0.75, 0.25)
  )

  expect_error(
    plot_group_region_composition(
      group_region_composition = data.frame(),
      group_id = "G1",
      n_grid = 2,
      x_range = c(0, 4),
      y_range = c(0, 4)
    ),
    "group_region_composition is empty"
  )

  expect_error(
    plot_group_region_composition(
      group_region_composition = valid_comp,
      group_id = "G2",
      n_grid = 2,
      x_range = c(0, 4),
      y_range = c(0, 4)
    ),
    "group_id not found"
  )

  expect_error(
    plot_group_region_composition(
      group_region_composition = valid_comp,
      group_id = "G1",
      n_grid = 2,
      x_range = c(0, 4),
      y_range = c(0, 4),
      modality = "niche"
    ),
    "No mean composition found"
  )
})
