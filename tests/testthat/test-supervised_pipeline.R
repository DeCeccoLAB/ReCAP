test_that("run_supervised_pipeline requires script_run in bulk mode", {
  out_dir <- tempfile("supervised-test-")

  expect_error(
    run_supervised_pipeline(
      out_dir = out_dir,
      input_mode = "bulk",
      bulk_dir = "dummy",
      sc_data = "dummy_sc_data",
      sc_meta = "dummy_sc_meta",
      st_data = "dummy_st_data",
      st_meta = "dummy_st_meta",
      sample_labels = c(S1 = "A")
    ),
    "script_run"
  )
})

test_that("run_supervised_pipeline requires bulk_dir in bulk mode", {
  out_dir <- tempfile("supervised-test-")

  expect_error(
    run_supervised_pipeline(
      out_dir = out_dir,
      input_mode = "bulk",
      script_run = "dummy.py",
      sc_data = "dummy_sc_data",
      sc_meta = "dummy_sc_meta",
      st_data = "dummy_st_data",
      st_meta = "dummy_st_meta",
      sample_labels = c(S1 = "A")
    ),
    "bulk_dir"
  )
})

test_that("run_supervised_pipeline errors when no samples are found", {
  out_dir <- tempfile("supervised-test-")
  dir.create(out_dir)

  local_mocked_bindings(
    load_bulk_results = function(out_dir) {
      list(df_meta = list())
    }
  )

  expect_error(
    run_supervised_pipeline(
      out_dir = out_dir,
      input_mode = "existing",
      sample_labels = c(S1 = "A"),
      run_niche = FALSE,
      similarity_method = "cell"
    ),
    "No samples found"
  )
})

test_that("run_supervised_pipeline runs minimal existing-mode pipeline without niches", {
  out_dir <- tempfile("supervised-test-")
  dir.create(out_dir)

  meta1 <- tempfile(fileext = ".csv")
  meta2 <- tempfile(fileext = ".csv")

  write.csv(
    data.frame(
      Cell_xcoord = c(1, 2, 3, 4),
      Cell_ycoord = c(1, 2, 1, 2),
      Cell_type = c("A", "B", "A", "B")
    ),
    meta1,
    row.names = FALSE
  )

  write.csv(
    data.frame(
      Cell_xcoord = c(1, 2, 3, 4),
      Cell_ycoord = c(1, 2, 1, 2),
      Cell_type = c("A", "A", "B", "B")
    ),
    meta2,
    row.names = FALSE
  )

  local_mocked_bindings(
    load_bulk_results = function(out_dir) {
      list(df_meta = list(S1 = meta1, S2 = meta2))
    },
    filter_spatial_columns = function(samples) {
      samples
    },
    get_global_ranges = function(samples) {
      list(x_range = c(1, 4), y_range = c(1, 2))
    },
    assign_region = function(df, n_grid, x_range, y_range) {
      df$region_id <- c(1, 1, 2, 2)
      df
    },
    compute_region_conservation = function(cell_region_vectors,
                                           niche_region_vectors = NULL,
                                           mode,
                                           sample_labels,
                                           js_fun = js_similarity,
                                           w_cell,
                                           w_niche) {
      data.frame(
        region_id = c(1, 2),
        group_id = c("Tumor", "Tumor"),
        conservation_score = c(0.9, 0.8),
        n_samples = c(2, 2)
      )
    }
  )

  res <- run_supervised_pipeline(
    out_dir = out_dir,
    input_mode = "existing",
    sample_labels = c(S1 = "Tumor", S2 = "Tumor"),
    run_niche = FALSE,
    run_plot_samples = FALSE,
    run_plot_groups = FALSE,
    similarity_method = "cell",
    n_grid = 2
  )

  expect_type(res, "list")

  expect_named(
    res,
    c(
      "samples",
      "region_vectors_cell",
      "region_vectors_niche",
      "sample_groups",
      "conserved_regions"
    )
  )

  expect_type(res$samples, "list")
  expect_s3_class(res$region_vectors_cell, "data.frame")
  expect_null(res$region_vectors_niche)
  expect_type(res$sample_groups, "list")
  expect_s3_class(res$conserved_regions, "data.frame")

  expect_named(res$sample_groups, "Tumor")
  expect_equal(res$sample_groups$Tumor, c("S1", "S2"))
})

test_that("run_supervised_pipeline runs niche branch", {
  out_dir <- tempfile("supervised-test-")
  dir.create(out_dir)

  meta1 <- tempfile(fileext = ".csv")
  meta2 <- tempfile(fileext = ".csv")

  write.csv(
    data.frame(
      Cell_xcoord = c(1, 2, 3, 4),
      Cell_ycoord = c(1, 2, 1, 2),
      Cell_type = c("A", "B", "A", "B")
    ),
    meta1,
    row.names = FALSE
  )

  write.csv(
    data.frame(
      Cell_xcoord = c(1, 2, 3, 4),
      Cell_ycoord = c(1, 2, 1, 2),
      Cell_type = c("A", "A", "B", "B")
    ),
    meta2,
    row.names = FALSE
  )

  local_mocked_bindings(
    load_bulk_results = function(out_dir) {
      list(df_meta = list(S1 = meta1, S2 = meta2))
    },
    filter_spatial_columns = function(samples) {
      samples
    },
    get_global_ranges = function(samples) {
      list(x_range = c(1, 4), y_range = c(1, 2))
    },
    assign_region = function(df, n_grid, x_range, y_range) {
      df$region_id <- c(1, 1, 2, 2)
      df
    },
    build_neighborhood_matrix = function(samples, k) {
      data.frame(
        A = c(0.5, 0.5, 0.5, 0.5),
        B = c(0.5, 0.5, 0.5, 0.5),
        sample = c("S1", "S1", "S2", "S2"),
        cell_id = c(1, 2, 1, 2)
      )
    },
    compute_niches = function(neigh_df, k_clusters = 8, seed = 1) {
      neigh_df$niche <- c(1, 1, 2, 2)
      neigh_df
    },
    sample_with_niche = function(samples, neigh_df) {
      lapply(names(samples), function(s) {
        df <- samples[[s]]
        df$niche <- c(1, 1, 2, 2)
        df
      }) |>
        setNames(names(samples))
    },
    compute_region_conservation = function(cell_region_vectors,
                                           niche_region_vectors = NULL,
                                           mode,
                                           sample_labels,
                                           js_fun = js_similarity,
                                           w_cell,
                                           w_niche) {
      data.frame(
        region_id = c(1, 2),
        group_id = c("Tumor", "Tumor"),
        conservation_score = c(0.9, 0.8),
        n_samples = c(2, 2)
      )
    }
  )

  res <- run_supervised_pipeline(
    out_dir = out_dir,
    input_mode = "existing",
    sample_labels = c(S1 = "Tumor", S2 = "Tumor"),
    run_niche = TRUE,
    run_plot_samples = FALSE,
    run_plot_groups = FALSE,
    similarity_method = "combined",
    n_grid = 2,
    k_knn = 1,
    k_clusters = 2
  )

  expect_s3_class(res$region_vectors_cell, "data.frame")
  expect_s3_class(res$region_vectors_niche, "data.frame")
  expect_true("niche" %in% colnames(res$samples$S1))
  expect_true("niche" %in% colnames(res$samples$S2))
})

test_that("run_supervised_pipeline propagates missing sample labels error", {
  out_dir <- tempfile("supervised-test-")
  dir.create(out_dir)

  meta1 <- tempfile(fileext = ".csv")
  meta2 <- tempfile(fileext = ".csv")

  write.csv(
    data.frame(
      Cell_xcoord = c(1, 2),
      Cell_ycoord = c(1, 2),
      Cell_type = c("A", "B")
    ),
    meta1,
    row.names = FALSE
  )

  write.csv(
    data.frame(
      Cell_xcoord = c(1, 2),
      Cell_ycoord = c(1, 2),
      Cell_type = c("A", "B")
    ),
    meta2,
    row.names = FALSE
  )

  local_mocked_bindings(
    load_bulk_results = function(out_dir) {
      list(df_meta = list(S1 = meta1, S2 = meta2))
    },
    filter_spatial_columns = function(samples) {
      samples
    },
    get_global_ranges = function(samples) {
      list(x_range = c(1, 2), y_range = c(1, 2))
    },
    assign_region = function(df, n_grid, x_range, y_range) {
      df$region_id <- c(1, 1)
      df
    }
  )

  expect_error(
    run_supervised_pipeline(
      out_dir = out_dir,
      input_mode = "existing",
      sample_labels = c(S1 = "Tumor"),
      run_niche = FALSE,
      run_plot_samples = FALSE,
      run_plot_groups = FALSE,
      similarity_method = "cell"
    ),
    "Missing supervised labels for samples: S2"
  )
})

test_that("run_supervised_pipeline rejects invalid argument choices", {
  out_dir <- tempfile("supervised-test-")

  expect_error(
    run_supervised_pipeline(
      out_dir = out_dir,
      input_mode = "invalid",
      sample_labels = c(S1 = "A")
    )
  )

  expect_error(
    run_supervised_pipeline(
      out_dir = out_dir,
      input_mode = "existing",
      similarity_method = "invalid",
      sample_labels = c(S1 = "A")
    )
  )

  expect_error(
    run_supervised_pipeline(
      out_dir = out_dir,
      input_mode = "existing",
      plot_mode = "invalid",
      sample_labels = c(S1 = "A")
    )
  )
})
