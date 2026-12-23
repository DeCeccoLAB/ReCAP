#' Run the Supervised Spatial Analysis Pipeline
#'
#' Runs the complete supervised spatial analysis workflow starting from either
#' Bulk2Space outputs or existing spatial data.
#'
#' @param bulk_dir Character. Directory containing bulk RNA-seq input files.
#'   Required when \code{input_mode = "bulk"}.
#' @param sc_data Character. Path to the single-cell expression input file used
#'   by Bulk2Space. Required when \code{input_mode = "bulk"}.
#' @param sc_meta Character. Path to the single-cell metadata file used by
#'   Bulk2Space. Required when \code{input_mode = "bulk"}.
#' @param st_data Character. Path to the spatial transcriptomics expression
#'   input file used by Bulk2Space. Required when
#'   \code{input_mode = "bulk"}.
#' @param st_meta Character. Path to the spatial transcriptomics metadata file
#'   used by Bulk2Space. Required when \code{input_mode = "bulk"}.
#' @param out_dir Character. Directory where intermediate files and results are
#'   written. In \code{"existing"} mode, this directory must contain previously
#'   generated Bulk2Space outputs.
#' @param input_mode Character. Either \code{"bulk"} to execute the Bulk2Space
#'   pipeline or \code{"existing"} to use previously generated outputs.
#' @param sample_labels Named character vector or factor defining supervised
#'   sample groups. Names must correspond to sample identifiers.
#' @param run_niche Logical. If \code{TRUE}, compute niche annotations before
#'   region-level analysis. Must be \code{TRUE} when
#'   \code{similarity_method = "niche"} or \code{"combined"}.
#' @param run_plot_samples Logical. Whether to generate spatial plots for
#'   individual samples.
#' @param plot_mode Character. One of \code{"all"}, \code{"subset"}, or
#'   \code{"none"}.
#' @param plot_sample_names Optional character vector of sample names to plot
#'   when \code{plot_mode = "subset"}.
#' @param plot_show Logical. If \code{TRUE}, display plots.
#' @param plot_save Logical. If \code{TRUE}, save plots to disk.
#' @param plot_out_dir Optional character. Output directory for plots. If
#'   \code{NULL}, plots are written under \code{out_dir/plots}.
#' @param run_plot_groups Logical. If \code{TRUE}, generate supervised group
#'   conservation plots.
#' @param python_path Character. Path to the Python executable used to run
#'   Bulk2Space. If \code{NULL}, the executable returned by
#'   \code{Sys.which("python")} is used.
#' @param script_run Character. Path to the Bulk2Space Python script. Required
#'   when \code{input_mode = "bulk"}.
#' @param k_knn Integer. Number of nearest neighbours used for niche
#'   construction.
#' @param k_clusters Integer. Number of niche clusters.
#' @param n_grid Integer. Number of grid divisions per spatial axis.
#' @param similarity_method Character. One of \code{"cell"}, \code{"niche"},
#'   or \code{"combined"}.
#' @param w_cell Numeric. Weight assigned to cell-type similarity in
#'   \code{"combined"} mode.
#' @param w_niche Numeric. Weight assigned to niche similarity in
#'   \code{"combined"} mode.
#'
#' @return A list containing:
#' \describe{
#'   \item{\code{samples}}{Processed spatial samples with assigned regions
#'   and, if requested, niche annotations.}
#'   \item{\code{region_vectors_cell}}{Region-level cell-type composition
#'   vectors.}
#'   \item{\code{region_vectors_niche}}{Region-level niche composition vectors,
#'   or \code{NULL} if niches were not computed.}
#'   \item{\code{sample_groups}}{Named list of samples grouped according to
#'   \code{sample_labels}.}
#'   \item{\code{conserved_regions}}{Region-level conservation scores computed
#'   within each supervised group.}
#' }
#'
#' @details
#' The pipeline performs the following steps:
#' \enumerate{
#'   \item Load Bulk2Space results or execute the Bulk2Space pipeline.
#'   \item Preprocess spatial samples and assign cells to spatial regions.
#'   \item Optionally infer spatial niches.
#'   \item Build region-level composition vectors.
#'   \item Group samples according to the supplied labels.
#'   \item Compute region conservation within each group.
#'   \item Optionally generate sample-level and group-level visualizations.
#' }
#'
#' In \code{"combined"} mode, region similarity is computed as a weighted
#' combination of cell-type and niche similarities:
#'
#' \deqn{
#' S = w_{cell} S_{cell} + w_{niche} S_{niche}
#' }
#'
#' @examples
#' \dontrun{
#' res <- run_supervised_pipeline(
#'   out_dir = "results",
#'   input_mode = "existing",
#'   sample_labels = c(
#'     S1 = "Tumor",
#'     S2 = "Tumor",
#'     S3 = "Metastasis"
#'   ),
#'   similarity_method = "combined"
#' )
#' }
#'
#' @export
run_supervised_pipeline <- function(
    bulk_dir = NULL,
    sc_data = NULL,
    sc_meta = NULL,
    st_data = NULL,
    st_meta = NULL,
    out_dir,
    input_mode = c("bulk", "existing"),
    sample_labels,
    run_niche = TRUE,
    run_plot_samples = FALSE,
    plot_mode = c("all", "subset", "none"),
    plot_sample_names = NULL,
    plot_show = TRUE,
    plot_save = TRUE,
    plot_out_dir = NULL,
    run_plot_groups = FALSE,
    python_path = NULL,
    script_run = NULL,
    k_knn = 20,
    k_clusters = 8,
    n_grid = 10,
    similarity_method = c("combined", "cell", "niche"),
    w_cell = 0.5,
    w_niche = 0.5
) {

  input_mode <- match.arg(input_mode)
  similarity_method <- match.arg(similarity_method)
  plot_mode <- match.arg(plot_mode)

  # ============================================================
  # INPUT CHECKS
  # ============================================================

  if (
    !is.character(out_dir) ||
    length(out_dir) != 1 ||
    is.na(out_dir) ||
    !nzchar(out_dir)
  ) {
    stop("out_dir must be a single non-empty character string")
  }

  if (
    is.null(sample_labels) ||
    is.null(names(sample_labels))
  ) {
    stop("sample_labels must be a named vector or factor")
  }

  if (anyNA(sample_labels)) {
    stop("sample_labels must not contain missing values")
  }

  if (
    anyNA(names(sample_labels)) ||
    any(!nzchar(names(sample_labels)))
  ) {
    stop("All sample_labels entries must have non-empty sample names")
  }

  if (anyDuplicated(names(sample_labels))) {
    stop("Sample names in sample_labels must be unique")
  }

  logical_args <- list(
    run_niche = run_niche,
    run_plot_samples = run_plot_samples,
    plot_show = plot_show,
    plot_save = plot_save,
    run_plot_groups = run_plot_groups
  )

  invalid_logical <- vapply(
    logical_args,
    function(x) {
      !is.logical(x) ||
        length(x) != 1 ||
        is.na(x)
    },
    logical(1)
  )

  if (any(invalid_logical)) {
    stop(
      "The following arguments must be single non-missing logical values: ",
      paste(names(logical_args)[invalid_logical], collapse = ", ")
    )
  }

  if (
    similarity_method %in% c("niche", "combined") &&
    !run_niche
  ) {
    stop(
      "run_niche must be TRUE when similarity_method is 'niche' or 'combined'"
    )
  }

  if (
    !is.numeric(k_knn) ||
    length(k_knn) != 1 ||
    is.na(k_knn) ||
    k_knn < 1 ||
    k_knn != as.integer(k_knn)
  ) {
    stop("k_knn must be a positive integer")
  }

  if (
    !is.numeric(k_clusters) ||
    length(k_clusters) != 1 ||
    is.na(k_clusters) ||
    k_clusters < 2 ||
    k_clusters != as.integer(k_clusters)
  ) {
    stop("k_clusters must be an integer greater than or equal to 2")
  }

  if (
    !is.numeric(n_grid) ||
    length(n_grid) != 1 ||
    is.na(n_grid) ||
    n_grid < 1 ||
    n_grid != as.integer(n_grid)
  ) {
    stop("n_grid must be a positive integer")
  }

  if (
    !is.numeric(w_cell) ||
    length(w_cell) != 1 ||
    is.na(w_cell) ||
    w_cell < 0
  ) {
    stop("w_cell must be a single non-negative numeric value")
  }

  if (
    !is.numeric(w_niche) ||
    length(w_niche) != 1 ||
    is.na(w_niche) ||
    w_niche < 0
  ) {
    stop("w_niche must be a single non-negative numeric value")
  }

  if (
    similarity_method == "combined" &&
    !isTRUE(all.equal(w_cell + w_niche, 1))
  ) {
    stop("w_cell and w_niche must sum to 1 in combined mode")
  }

  if (
    plot_mode == "subset" &&
    (
      is.null(plot_sample_names) ||
      length(plot_sample_names) == 0
    )
  ) {
    stop(
      "plot_sample_names must be provided when plot_mode is 'subset'"
    )
  }

  if (
    !is.null(plot_out_dir) &&
    (
      !is.character(plot_out_dir) ||
      length(plot_out_dir) != 1 ||
      is.na(plot_out_dir) ||
      !nzchar(plot_out_dir)
    )
  ) {
    stop(
      "plot_out_dir must be NULL or a single non-empty character string"
    )
  }

  dir.create(
    out_dir,
    recursive = TRUE,
    showWarnings = FALSE
  )

  # ============================================================
  # STEP 1 — INPUT
  # ============================================================

  if (input_mode == "bulk") {

    required_bulk_inputs <- list(
      bulk_dir = bulk_dir,
      sc_data = sc_data,
      sc_meta = sc_meta,
      st_data = st_data,
      st_meta = st_meta,
      script_run = script_run
    )

    missing_bulk_inputs <- names(required_bulk_inputs)[
      vapply(
        required_bulk_inputs,
        function(x) {
          is.null(x) ||
            length(x) != 1 ||
            is.na(x) ||
            !nzchar(x)
        },
        logical(1)
      )
    ]

    if (length(missing_bulk_inputs) > 0) {
      stop(
        "Missing required inputs for bulk mode: ",
        paste(missing_bulk_inputs, collapse = ", ")
      )
    }

    if (!dir.exists(bulk_dir)) {
      stop("bulk_dir does not exist: ", bulk_dir)
    }

    input_files <- c(
      sc_data,
      sc_meta,
      st_data,
      st_meta,
      script_run
    )

    missing_files <- input_files[!file.exists(input_files)]

    if (length(missing_files) > 0) {
      stop(
        "The following input files do not exist: ",
        paste(missing_files, collapse = ", ")
      )
    }

    if (is.null(python_path)) {
      python_path <- Sys.which("python")
    }

    if (
      length(python_path) != 1 ||
      is.na(python_path) ||
      !nzchar(python_path)
    ) {
      stop(
        "Python executable not found. Provide python_path explicitly."
      )
    }

    res <- processx::run(
      command = python_path,
      args = c(
        script_run,
        "--bulk", bulk_dir,
        "--sc-data", sc_data,
        "--sc-meta", sc_meta,
        "--st-data", st_data,
        "--st-meta", st_meta,
        "--out-dir", out_dir
      ),
      error_on_status = FALSE
    )

    if (res$status != 0) {
      stop(
        "Bulk2Space failed with status ",
        res$status,
        ". Error output: ",
        res$stderr
      )
    }
  }

  # ============================================================
  # STEP 2 — LOAD
  # ============================================================

  bulk_res <- load_bulk_results(out_dir)

  if (
    is.null(bulk_res$df_meta) ||
    length(bulk_res$df_meta) == 0
  ) {
    stop("No samples found in Bulk2Space results")
  }

  if (
    is.null(names(bulk_res$df_meta)) ||
    any(!nzchar(names(bulk_res$df_meta)))
  ) {
    stop("Loaded sample files must have valid sample names")
  }

  all_samples <- lapply(
    names(bulk_res$df_meta),
    function(pid) {

      df <- utils::read.csv(
        bulk_res$df_meta[[pid]],
        stringsAsFactors = FALSE
      )

      df$sample <- pid
      df
    }
  )

  names(all_samples) <- names(bulk_res$df_meta)

  missing_labels <- setdiff(
    names(all_samples),
    names(sample_labels)
  )

  if (length(missing_labels) > 0) {
    stop(
      "Missing supervised labels for samples: ",
      paste(missing_labels, collapse = ", ")
    )
  }

  # Ensure downstream analyses use labels in sample order.
  sample_labels <- sample_labels[names(all_samples)]

  # ============================================================
  # STEP 3 — PREPROCESS + REGION ASSIGNMENT
  # ============================================================

  all_samples <- filter_spatial_columns(all_samples)

  ranges <- get_global_ranges(all_samples)

  all_samples <- lapply(
    all_samples,
    function(df) {
      assign_region(
        df = df,
        n_grid = n_grid,
        x_range = ranges$x_range,
        y_range = ranges$y_range
      )
    }
  )

  # ============================================================
  # STEP 4 — SAMPLE PLOTS
  # ============================================================

  if (run_plot_samples && plot_mode != "none") {

    sample_dir <- file.path(
      if (is.null(plot_out_dir)) {
        file.path(out_dir, "plots")
      } else {
        plot_out_dir
      },
      "samples"
    )

    dir.create(
      sample_dir,
      recursive = TRUE,
      showWarnings = FALSE
    )

    plot_spatial_samples(
      samples = all_samples,
      mode = plot_mode,
      sample_names = plot_sample_names,
      show = plot_show,
      save = plot_save,
      out_dir = sample_dir,
      add_grid = FALSE
    )
  }

  # ============================================================
  # STEP 5 — NICHE
  # ============================================================

  if (run_niche) {

    neigh_df <- build_neighborhood_matrix(
      all_samples,
      k = as.integer(k_knn)
    )

    neigh_df <- compute_niches(
      neigh_df,
      k_clusters = as.integer(k_clusters)
    )

    all_samples <- sample_with_niche(
      all_samples,
      neigh_df
    )
  }

  # ============================================================
  # STEP 6 — REGION VECTORS
  # ============================================================

  rv_cell <- build_region_vectors(
    all_samples,
    "Cell_type"
  )$region_vectors

  rv_niche <- NULL

  if (run_niche) {
    rv_niche <- build_region_vectors(
      all_samples,
      "niche"
    )$region_vectors
  }

  # ============================================================
  # STEP 7 — GROUPING
  # ============================================================

  sample_groups <- group_samples_by_label(
    sample_names = names(all_samples),
    sample_labels = sample_labels
  )

  # ============================================================
  # STEP 8 — REGION CONSERVATION
  # ============================================================

  conserved_regions <- compute_region_conservation(
    cell_region_vectors = rv_cell,
    niche_region_vectors = rv_niche,
    mode = similarity_method,
    sample_labels = sample_labels,
    w_cell = w_cell,
    w_niche = w_niche
  )

  # ============================================================
  # STEP 9 — GROUP PLOTS
  # ============================================================

  if (
    run_plot_groups &&
    nrow(conserved_regions) > 0
  ) {

    group_dir <- file.path(
      if (is.null(plot_out_dir)) {
        file.path(out_dir, "plots")
      } else {
        plot_out_dir
      },
      "groups"
    )

    dir.create(
      group_dir,
      recursive = TRUE,
      showWarnings = FALSE
    )

    group_ids <- unique(conserved_regions$group_id)

    for (g in group_ids) {

      df_g <- conserved_regions |>
        dplyr::filter(
          .data$group_id == g
        )

      p <- plot_conserved_region_heatmap_supervised(
        samples = all_samples,
        conserved_regions = df_g,
        group_id = g,
        n_grid = n_grid,
        x_range = ranges$x_range,
        y_range = ranges$y_range
      )

      if (plot_save) {
        ggplot2::ggsave(
          filename = file.path(
            group_dir,
            paste0("group_", g, ".pdf")
          ),
          plot = p,
          width = 8,
          height = 7
        )
      }

      if (plot_show) {
        print(p)
      }
    }
  }

  # ============================================================
  # RETURN
  # ============================================================

  list(
    samples = all_samples,
    region_vectors_cell = rv_cell,
    region_vectors_niche = rv_niche,
    sample_groups = sample_groups,
    conserved_regions = conserved_regions
  )
}
