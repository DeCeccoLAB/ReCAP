#' Run unsupervised spatial integration pipeline
#'
#' Runs a complete unsupervised spatial analysis workflow and optionally
#' generates group-level compositional summaries and plots for conserved
#' spatial regions.
#'
#' @description
#' The pipeline identifies groups of spatial samples with similar region-level
#' composition and detects conserved/shared spatial regions within each inferred
#' group. Region similarity can be computed using cell-type composition, niche
#' composition, or a weighted combination of both.
#'
#' In addition to the standard conserved-region output, this version can compute
#' a region-by-region composition table and generate compositional mosaic plots
#' showing the average composition of conserved regions within each group.
#'
#' @param bulk_dir Path to bulk RNA-seq input directory. Required when
#'   \code{input_mode = "bulk"}.
#' @param sc_data Path to single-cell expression matrix.
#' @param sc_meta Path to single-cell metadata.
#' @param st_data Path to spatial transcriptomics expression matrix.
#' @param st_meta Path to spatial metadata.
#' @param out_dir Output directory.
#'
#' @param input_mode Input mode. Either \code{"bulk"} to run Bulk2Space or
#'   \code{"existing"} to use precomputed Bulk2Space output.
#'
#' @param run_niche Logical. Whether to infer spatial niches.
#'
#' @param run_plot_samples Logical. Whether to plot individual spatial samples.
#' @param plot_mode Which samples to plot: \code{"all"}, \code{"subset"}, or
#'   \code{"none"}.
#' @param plot_sample_names Optional vector of sample names used when
#'   \code{plot_mode = "subset"}.
#' @param plot_show Logical. Whether to display plots.
#' @param plot_save Logical. Whether to save plots.
#' @param plot_out_dir Optional custom plot output directory.
#'
#' @param run_plot_groups Logical. Whether to generate the original conserved
#'   region plots with highlighted region borders.
#'
#' @param run_plot_group_composition Logical. Whether to generate group-level
#'   compositional plots of conserved regions.
#' @param composition_by Character. Composition used for the group-level plot:
#'   \code{"auto"}, \code{"cell"}, or \code{"niche"}. If \code{"auto"} and
#'   \code{similarity_method = "combined"}, cell composition is used when
#'   \code{w_cell >= w_niche}; niche composition is used when
#'   \code{w_niche > w_cell}.
#' @param composition_fill_style Character. Fill style for compositional region
#'   plots. Currently intended for \code{"mosaic"}.
#' @param composition_n_pixels Integer. Number of internal mosaic units used to
#'   represent compositional proportions inside each region.
#'
#' @param python_path Path to Python executable used by Bulk2Space.
#' @param script_run Path to Bulk2Space Python script.
#'
#' @param k_knn Number of nearest neighbors used for niche construction.
#' @param k_clusters Number of clusters used to define niches.
#' @param n_grid Number of spatial grid divisions per axis.
#'
#' @param similarity_method Region similarity mode: \code{"cell"},
#'   \code{"niche"}, or \code{"combined"}.
#' @param similarity_threshold Region-level similarity threshold used to define
#'   shared/conserved regions.
#' @param threshold_global Sample-level similarity threshold used to infer
#'   unsupervised sample groups.
#' @param w_cell Weight assigned to cell-type similarity in
#'   \code{"combined"} mode.
#' @param w_niche Weight assigned to niche similarity in
#'   \code{"combined"} mode.
#'
#' @return A list containing:
#' \describe{
#'   \item{\code{samples}}{Processed spatial samples with region assignments.}
#'   \item{\code{region_vectors_cell}}{Region-level cell-type composition vectors.}
#'   \item{\code{region_vectors_niche}}{Region-level niche composition vectors, if computed.}
#'   \item{\code{region_similarity}}{Region-level pairwise sample similarities.}
#'   \item{\code{sample_similarity}}{Sample-level similarity results.}
#'   \item{\code{sample_groups}}{Unsupervised groups inferred from the sample similarity graph.}
#'   \item{\code{conserved_regions}}{Spatial regions conserved within each inferred group.}
#'   \item{\code{group_region_composition}}{Long-format table containing, for each group and conserved region, sample-level composition and group mean composition.}
#'   \item{\code{composition_plots}}{Named list of ggplot objects showing compositional mosaic plots for each group.}
#' }
#'
#' @details
#' In \code{"cell"} mode, conserved regions are defined and summarized using
#' cell-type composition. In \code{"niche"} mode, niche composition is used.
#'
#' In \code{"combined"} mode, conserved regions are identified using a weighted
#' combination of cell-type and niche similarities:
#'
#' \deqn{
#' S_{combined} = w_{cell} S_{cell} + w_{niche} S_{niche}
#' }
#'
#' The compositional summary table can report both cell and niche composition,
#' as well as a weighted representation when applicable. For visualization,
#' \code{composition_by = "auto"} selects the modality with the larger weight;
#' ties default to cell-type composition for interpretability.
#'
#' @examples
#' \dontrun{
#' res <- run_unsupervised_pipeline(
#'   out_dir = "results",
#'   input_mode = "existing",
#'   run_niche = TRUE,
#'   similarity_method = "combined",
#'   w_cell = 0.5,
#'   w_niche = 0.5,
#'   run_plot_group_composition = TRUE,
#'   composition_by = "auto"
#' )
#'
#' head(res$group_region_composition)
#' res$composition_plots[[1]]
#' }
#'
#' @import dplyr
#' @import ggplot2
#' @import processx
#'
#' @export
run_unsupervised_pipeline <- function(
    bulk_dir = NULL,
    sc_data = NULL,
    sc_meta = NULL,
    st_data = NULL,
    st_meta = NULL,
    out_dir,

    input_mode = c("bulk", "existing"),

    # analysis
    run_niche = TRUE,

    # plotting samples
    run_plot_samples = FALSE,
    plot_mode = c("all", "subset", "none"),
    plot_sample_names = NULL,
    plot_show = TRUE,
    plot_save = TRUE,
    plot_out_dir = NULL,

    # plotting groups
    run_plot_groups = FALSE,

    # compositional group plots
    run_plot_group_composition = FALSE,
    composition_by = c("auto", "cell", "niche"),
    composition_fill_style = "mosaic",
    composition_n_pixels = 25,

    # bulk2space
    python_path = NULL,
    script_run = NULL,

    # niche
    k_knn = 20,
    k_clusters = 8,

    # grid
    n_grid = 10,

    # similarity + grouping
    similarity_method = c("combined", "cell", "niche"),
    similarity_threshold = 0.8,
    threshold_global = 0.7,
    w_cell = 0.5,
    w_niche = 0.5
) {

  input_mode <- match.arg(input_mode)
  similarity_method <- match.arg(similarity_method)
  plot_mode <- match.arg(plot_mode)
  composition_by <- match.arg(composition_by)


  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  # ============================================================
  # STEP 1 - INPUT
  # ============================================================
  if (input_mode == "bulk") {

    if (is.null(script_run)) stop("script_run required")
    if (is.null(bulk_dir)) stop("bulk_dir required")

    python_path <- if (is.null(python_path)) Sys.which("python") else python_path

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

    if (res$status != 0) stop("Bulk2Space failed")
  }

  # ============================================================
  # STEP 2 - LOAD
  # ============================================================
  bulk_res <- load_bulk_results(out_dir)
  if (length(bulk_res$df_meta) == 0) stop("No samples found")

  all_samples <- lapply(names(bulk_res$df_meta), function(pid) {
    df <- utils::read.csv(bulk_res$df_meta[[pid]])
    df$sample <- pid
    df
  })
  names(all_samples) <- names(bulk_res$df_meta)

  # ============================================================
  # STEP 3 - PREPROCESS + REGION ASSIGNMENT
  # ============================================================
  all_samples <- filter_spatial_columns(all_samples)
  ranges <- get_global_ranges(all_samples)

  all_samples <- lapply(all_samples, function(df) {
    assign_region(df, n_grid, ranges$x_range, ranges$y_range)
  })

  # Fixed palettes used consistently across plots
  celltype_palette <- get_celltype_palette(all_samples)
  niche_palette <- NULL

  # ============================================================
  # STEP 4 - INITIAL SAMPLE PLOTS
  # ============================================================
  if (run_plot_samples) {

    sample_dir <- file.path(
      if (is.null(plot_out_dir)) file.path(out_dir, "plots") else plot_out_dir,
      "samples"
    )

    dir.create(sample_dir, recursive = TRUE, showWarnings = FALSE)

    plot_spatial_samples(
      samples = all_samples,
      mode = plot_mode,
      sample_names = plot_sample_names,
      show = plot_show,
      save = plot_save,
      out_dir = sample_dir,
      add_grid = FALSE,
      celltype_palette = celltype_palette
    )
  }

  # ============================================================
  # STEP 5 - NICHE
  # ============================================================
  if (run_niche) {

    neigh_df <- build_neighborhood_matrix(all_samples, k = k_knn)
    neigh_df <- compute_niches(neigh_df, k_clusters = k_clusters)

    all_samples <- sample_with_niche(all_samples, neigh_df)

    niche_palette <- get_niche_palette(all_samples)
  }

  # ============================================================
  # STEP 6 - REGION VECTORS
  # ============================================================
  rv_cell <- build_region_vectors(
    samples = all_samples,
    value_col = "Cell_type"
  )$region_vectors

  rv_niche <- NULL
  if (run_niche) {
    rv_niche <- build_region_vectors(
      samples = all_samples,
      value_col = "niche"
    )$region_vectors
  }

  # ============================================================
  # STEP 7 - REGION SIMILARITY
  # ============================================================
  region_similarity <- compute_region_similarity_flexible(
    cell_region_vectors = rv_cell,
    niche_region_vectors = rv_niche,
    mode = similarity_method,
    w_cell = w_cell,
    w_niche = w_niche
  )

  # ============================================================
  # STEP 8 - SAMPLE SIMILARITY
  # ============================================================
  sample_similarity <- compute_sample_similarity(
    region_similarity = region_similarity,
    threshold = similarity_threshold
  )

  sim_mat <- sample_similarity$sample_similarity_matrix

  # ============================================================
  # STEP 9 - SAMPLE GROUPS
  # ============================================================
  sample_groups <- find_sample_groups(
    sample_similarity_matrix = sim_mat,
    threshold = threshold_global
  )

  # ============================================================
  # STEP 10 - CONSERVED REGIONS
  # ============================================================
  conserved_regions <- find_conserved_regions(
    region_similarity = region_similarity,
    sample_groups = sample_groups,
    similarity_threshold = similarity_threshold
  )

  # ============================================================
  # STEP 10B - GROUP REGION COMPOSITION TABLE
  # ============================================================
  group_region_composition <- compute_group_region_composition(
    conserved_regions = conserved_regions,
    sample_groups = sample_groups,
    region_vectors_cell = rv_cell,
    region_vectors_niche = rv_niche,
    mode = similarity_method,
    w_cell = w_cell,
    w_niche = w_niche
  )

  # ============================================================
  # STEP 11 - OLD GROUP PLOTS: CONSERVED REGION BORDERS
  # ============================================================
  if (run_plot_groups) {

    group_ids <- unique(conserved_regions$group_id)

    group_dir <- file.path(
      if (is.null(plot_out_dir)) file.path(out_dir, "plots") else plot_out_dir,
      "groups"
    )

    dir.create(group_dir, recursive = TRUE, showWarnings = FALSE)

    for (g in group_ids) {

      p <- plot_conserved_group(
        samples = all_samples,
        conserved_regions = conserved_regions,
        sample_groups = sample_groups,
        group_id = g,
        n_grid = n_grid,
        x_range = ranges$x_range,
        y_range = ranges$y_range
      )

      if (plot_save) {
        ggplot2::ggsave(
          filename = file.path(group_dir, paste0("group_", g, ".pdf")),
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
  # STEP 12 - NEW GROUP COMPOSITION PLOTS
  # ============================================================
  composition_plots <- list()

  if (run_plot_group_composition) {

    group_ids <- unique(conserved_regions$group_id)

    comp_dir <- file.path(
      if (is.null(plot_out_dir)) file.path(out_dir, "plots") else plot_out_dir,
      "group_composition"
    )

    dir.create(comp_dir, recursive = TRUE, showWarnings = FALSE)

    for (g in group_ids) {

      # Resolve which modality is actually used for plotting.
      plot_modality <- composition_by

      if (plot_modality == "auto") {
        if (similarity_method == "cell") {
          plot_modality <- "cell"
        } else if (similarity_method == "niche") {
          plot_modality <- "niche"
        } else {
          plot_modality <- ifelse(w_cell >= w_niche, "cell", "niche")
        }
      }

      feature_palette <- if (plot_modality == "niche") {
        niche_palette
      } else {
        celltype_palette
      }

      p <- plot_group_region_composition(
        group_region_composition = group_region_composition,
        group_id = g,
        n_grid = n_grid,
        x_range = ranges$x_range,
        y_range = ranges$y_range,
        modality = composition_by,
        similarity_method = similarity_method,
        w_cell = w_cell,
        w_niche = w_niche,
        mosaic_n = composition_n_pixels,
        feature_palette = feature_palette
      )

      composition_plots[[as.character(g)]] <- p

      if (plot_save) {
        ggplot2::ggsave(
          filename = file.path(
            comp_dir,
            paste0("group_", g, "_composition.pdf")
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

    region_similarity = region_similarity,
    sample_similarity = sample_similarity,

    sample_groups = sample_groups,
    conserved_regions = conserved_regions,

    group_region_composition = group_region_composition,
    composition_plots = composition_plots,

    celltype_palette = celltype_palette,
    niche_palette = niche_palette
  )
}
