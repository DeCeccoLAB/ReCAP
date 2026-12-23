#' Compute Group-Level Composition of Conserved Regions
#'
#' Computes the composition of conserved spatial regions within each inferred
#' sample group.
#'
#' @param conserved_regions Data frame produced by
#'   \code{\link{find_conserved_regions}}. Must contain the columns
#'   \code{group_id} and \code{region_id}.
#' @param sample_groups List returned by
#'   \code{\link{find_sample_groups}}.
#' @param region_vectors_cell Data frame containing region-level cell-type
#'   composition vectors.
#' @param region_vectors_niche Optional data frame containing region-level
#'   niche composition vectors. Required when
#'   \code{mode = "niche"} or \code{mode = "combined"}.
#' @param mode Character. One of \code{"cell"}, \code{"niche"}, or
#'   \code{"combined"}.
#' @param group_type Character. Which grouping to use from
#'   \code{sample_groups}: \code{"connected_groups"} or \code{"cliques"}.
#' @param w_cell Numeric. Weight assigned to cell-type composition in
#'   \code{"combined"} mode.
#' @param w_niche Numeric. Weight assigned to niche composition in
#'   \code{"combined"} mode.
#'
#' @return A long-format data frame containing:
#' \describe{
#'   \item{\code{group_id}}{Sample group identifier.}
#'   \item{\code{region_id}}{Spatial region identifier.}
#'   \item{\code{sample}}{Sample identifier or \code{"mean"}.}
#'   \item{\code{summary_type}}{Either \code{"sample"} or \code{"mean"}.}
#'   \item{\code{modality}}{Composition modality.}
#'   \item{\code{feature}}{Cell type or niche.}
#'   \item{\code{proportion}}{Observed or mean proportion.}
#' }
#'
#' @details
#' For each conserved region within every sample group, the function retrieves
#' the region-level compositions of all member samples and computes the group
#' mean composition.
#'
#' In \code{"cell"} mode, compositions are computed from cell-type vectors.
#' In \code{"niche"} mode, compositions are computed from niche vectors.
#' In \code{"combined"} mode, both original compositions and weighted
#' representations are returned using the supplied values of
#' \code{w_cell} and \code{w_niche}.
#'
#' @importFrom rlang .env
#' @examples
#' \dontrun{
#' comp <- compute_group_region_composition(
#'   conserved_regions,
#'   sample_groups,
#'   region_vectors_cell = rv_cell,
#'   region_vectors_niche = rv_niche,
#'   mode = "combined"
#' )
#' }
#'
#'
#' @export
compute_group_region_composition <- function(
    conserved_regions,
    sample_groups,
    region_vectors_cell,
    region_vectors_niche = NULL,
    mode = c("cell", "niche", "combined"),
    group_type = c("connected_groups", "cliques"),
    w_cell = 0.5,
    w_niche = 0.5
) {

  mode <- match.arg(mode)
  group_type <- match.arg(group_type)

  if (
    is.null(conserved_regions) ||
    !is.data.frame(conserved_regions) ||
    nrow(conserved_regions) == 0
  ) {
    return(data.frame())
  }

  if (!all(c("group_id", "region_id") %in% names(conserved_regions))) {
    stop(
      "conserved_regions must contain group_id and region_id"
    )
  }

  if (
    is.null(sample_groups[[group_type]]) ||
    !is.data.frame(sample_groups[[group_type]]) ||
    nrow(sample_groups[[group_type]]) == 0
  ) {
    stop(
      "sample_groups does not contain a non-empty ",
      group_type,
      " table"
    )
  }

  if (
    !all(
      c("group_id", "samples") %in%
      names(sample_groups[[group_type]])
    )
  ) {
    stop(
      "sample_groups[['",
      group_type,
      "']] must contain group_id and samples"
    )
  }

  if (
    is.null(region_vectors_cell) ||
    !is.data.frame(region_vectors_cell) ||
    !all(
      c("sample", "region_id") %in%
      names(region_vectors_cell)
    )
  ) {
    stop(
      "region_vectors_cell must be a data frame containing ",
      "sample and region_id"
    )
  }

  if (mode %in% c("niche", "combined")) {

    if (
      is.null(region_vectors_niche) ||
      !is.data.frame(region_vectors_niche)
    ) {
      stop(
        "region_vectors_niche is required for mode = '",
        mode,
        "'"
      )
    }

    if (
      !all(
        c("sample", "region_id") %in%
        names(region_vectors_niche)
      )
    ) {
      stop(
        "region_vectors_niche must contain sample and region_id"
      )
    }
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

  groups_tbl <- sample_groups[[group_type]]

  output_cols <- c(
    "group_id",
    "region_id",
    "sample",
    "summary_type",
    "modality",
    "feature",
    "proportion"
  )

  # ------------------------------------------------------------
  # Helper: wide region vectors -> long format
  # ------------------------------------------------------------

  vector_to_long <- function(
    region_vectors,
    modality_name,
    weight = 1
  ) {

    feature_cols <- setdiff(
      names(region_vectors),
      c("sample", "region_id")
    )

    if (length(feature_cols) == 0) {
      stop(
        "region_vectors must contain at least one feature column"
      )
    }

    region_vectors |>
      tidyr::pivot_longer(
        cols = dplyr::all_of(feature_cols),
        names_to = "feature",
        values_to = "proportion"
      ) |>
      dplyr::mutate(
        modality = modality_name,
        proportion = as.numeric(.data$proportion) * weight
      )
  }

  comp_list <- list()

  if (mode %in% c("cell", "combined")) {
    comp_list[[length(comp_list) + 1]] <- vector_to_long(
      region_vectors = region_vectors_cell,
      modality_name = "cell",
      weight = 1
    )
  }

  if (mode %in% c("niche", "combined")) {
    comp_list[[length(comp_list) + 1]] <- vector_to_long(
      region_vectors = region_vectors_niche,
      modality_name = "niche",
      weight = 1
    )
  }

  sample_level_all <- dplyr::bind_rows(comp_list)

  # ------------------------------------------------------------
  # In combined mode, also add weighted cell and niche rows
  # ------------------------------------------------------------

  if (mode == "combined") {

    weighted_cell <- vector_to_long(
      region_vectors = region_vectors_cell,
      modality_name = "combined_weighted_cell",
      weight = w_cell
    )

    weighted_niche <- vector_to_long(
      region_vectors = region_vectors_niche,
      modality_name = "combined_weighted_niche",
      weight = w_niche
    )

    sample_level_all <- dplyr::bind_rows(
      sample_level_all,
      weighted_cell,
      weighted_niche
    )
  }

  results <- list()

  # ------------------------------------------------------------
  # Loop over conserved groups and regions
  # ------------------------------------------------------------

  for (i in seq_len(nrow(groups_tbl))) {

    group_id_i <- groups_tbl$group_id[i]

    group_regions <- conserved_regions |>
      dplyr::filter(
        .data$group_id == .env$group_id_i
      ) |>
      dplyr::pull(.data$region_id) |>
      unique()

    if (length(group_regions) == 0) {
      next
    }

    members <- strsplit(
      as.character(groups_tbl$samples[i]),
      ",",
      fixed = TRUE
    )[[1]]

    members <- trimws(members)
    members <- members[nzchar(members)]

    if (length(members) == 0) {
      next
    }

    sample_level <- sample_level_all |>
      dplyr::filter(
        .data$sample %in% .env$members,
        .data$region_id %in% .env$group_regions
      ) |>
      dplyr::mutate(
        group_id = group_id_i,
        summary_type = "sample"
      ) |>
      dplyr::select(
        dplyr::all_of(output_cols)
      )

    if (nrow(sample_level) == 0) {
      next
    }

    mean_level <- sample_level |>
      dplyr::group_by(
        .data$group_id,
        .data$region_id,
        .data$modality,
        .data$feature
      ) |>
      dplyr::summarise(
        proportion = mean(
          .data$proportion,
          na.rm = TRUE
        ),
        .groups = "drop"
      ) |>
      dplyr::mutate(
        sample = "mean",
        summary_type = "mean"
      ) |>
      dplyr::select(
        dplyr::all_of(output_cols)
      )

    results[[length(results) + 1]] <- dplyr::bind_rows(
      sample_level,
      mean_level
    )
  }

  if (length(results) == 0) {
    return(data.frame())
  }

  dplyr::bind_rows(results)
}


#' Build Mosaic Tiles for Region Composition Visualization
#'
#' Internal helper that converts region compositions into mosaic micro-tiles
#' for visualization.
#'
#' @param composition_mean Data frame containing the mean composition of each
#'   conserved region.
#' @param n_grid Integer. Number of grid divisions per spatial axis.
#' @param x_range Numeric vector defining the global x-axis range.
#' @param y_range Numeric vector defining the global y-axis range.
#' @param mosaic_n Integer. Number of micro-tiles per side within each spatial
#'   region.
#'
#' @return A data frame containing the coordinates of each micro-tile together
#' with the biological feature assigned to that tile.
#'
#' @details
#' Each conserved spatial region is subdivided into a regular
#' \code{mosaic_n × mosaic_n} grid. Micro-tiles are assigned to biological
#' features according to their proportional abundance, producing a mosaic whose
#' area occupied by each color reflects the mean composition of the region.
#'
#' @keywords internal
build_composition_mosaic_tiles <- function(
    composition_mean,
    n_grid,
    x_range,
    y_range,
    mosaic_n = 25
) {

  if (is.null(composition_mean) || nrow(composition_mean) == 0) {
    return(data.frame())
  }

  required_cols <- c("region_id", "feature", "proportion")

  if (!all(required_cols %in% names(composition_mean))) {
    stop(
      "composition_mean must contain: ",
      paste(required_cols, collapse = ", ")
    )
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
    !is.numeric(mosaic_n) ||
    length(mosaic_n) != 1 ||
    is.na(mosaic_n) ||
    mosaic_n < 1 ||
    mosaic_n != as.integer(mosaic_n)
  ) {
    stop("mosaic_n must be a positive integer")
  }

  if (
    !is.numeric(x_range) ||
    length(x_range) != 2 ||
    anyNA(x_range) ||
    x_range[1] >= x_range[2]
  ) {
    stop("x_range must contain two increasing numeric values")
  }

  if (
    !is.numeric(y_range) ||
    length(y_range) != 2 ||
    anyNA(y_range) ||
    y_range[1] >= y_range[2]
  ) {
    stop("y_range must contain two increasing numeric values")
  }

  x_breaks <- seq(
    x_range[1],
    x_range[2],
    length.out = n_grid + 1
  )

  y_breaks <- seq(
    y_range[1],
    y_range[2],
    length.out = n_grid + 1
  )

  micro_n <- mosaic_n * mosaic_n

  tiles <- lapply(
    split(composition_mean, composition_mean$region_id),
    function(df_r) {

      rid <- unique(df_r$region_id)[1]

      if (
        is.na(rid) ||
        rid < 1 ||
        rid > n_grid * n_grid
      ) {
        stop("region_id values must be between 1 and n_grid^2")
      }

      row_id <- ((rid - 1) %/% n_grid) + 1
      col_id <- ((rid - 1) %% n_grid) + 1

      xmin <- x_breaks[col_id]
      xmax <- x_breaks[col_id + 1]
      ymin <- y_breaks[row_id]
      ymax <- y_breaks[row_id + 1]

      df_r <- df_r |>
        dplyr::filter(
          !is.na(.data$proportion),
          .data$proportion > 0
        ) |>
        dplyr::arrange(
          dplyr::desc(.data$proportion),
          .data$feature
        )

      if (nrow(df_r) == 0) {
        return(NULL)
      }

      total_proportion <- sum(df_r$proportion)

      if (
        !is.finite(total_proportion) ||
        total_proportion <= 0
      ) {
        return(NULL)
      }

      raw_counts <- df_r$proportion / total_proportion * micro_n
      counts <- floor(raw_counts)

      remainder <- micro_n - sum(counts)

      if (remainder > 0) {

        add_idx <- order(
          raw_counts - counts,
          decreasing = TRUE
        )[seq_len(remainder)]

        counts[add_idx] <- counts[add_idx] + 1
      }

      features <- rep(
        as.character(df_r$feature),
        counts
      )

      micro <- expand.grid(
        ix = seq_len(mosaic_n),
        iy = seq_len(mosaic_n)
      )

      micro$feature <- features
      micro$region_id <- rid

      dx <- (xmax - xmin) / mosaic_n
      dy <- (ymax - ymin) / mosaic_n

      micro$xmin <- xmin + (micro$ix - 1) * dx
      micro$xmax <- xmin + micro$ix * dx
      micro$ymin <- ymin + (micro$iy - 1) * dy
      micro$ymax <- ymin + micro$iy * dy

      micro
    }
  )

  dplyr::bind_rows(tiles)
}


#' Plot Mean Composition of Conserved Regions
#'
#' Visualizes the mean composition of conserved spatial regions within a sample
#' group using a mosaic representation.
#'
#' @param group_region_composition Output of
#'   \code{\link{compute_group_region_composition}}.
#' @param group_id Character. Identifier of the sample group to display.
#' @param n_grid Integer. Number of grid divisions per spatial axis.
#' @param x_range Numeric vector defining the global x-axis range.
#' @param y_range Numeric vector defining the global y-axis range.
#' @param modality Character. Composition modality to visualize. One of
#'   \code{"auto"}, \code{"cell"}, \code{"niche"},
#'   \code{"combined_weighted_cell"}, or
#'   \code{"combined_weighted_niche"}.
#' @param similarity_method Character. Similarity method used during the
#'   upstream analysis. Used only when \code{modality = "auto"}.
#' @param w_cell Numeric. Cell-type weight used in combined similarity.
#' @param w_niche Numeric. Niche weight used in combined similarity.
#' @param mosaic_n Integer. Number of micro-tiles per side used to represent
#'   each conserved region.
#' @param feature_palette Optional named character vector mapping biological
#'   features to colors. If \code{NULL}, colors are generated automatically.
#' @param show_region_border Logical. Whether to draw borders around conserved
#'   regions.
#'
#' @return A ggplot object displaying the mean composition of conserved regions
#' for the selected sample group.
#'
#' @details
#' Conserved regions are subdivided into a regular grid of micro-tiles. Each
#' micro-tile is assigned to a biological feature (cell type or niche), and the
#' number of tiles assigned to each feature is proportional to its mean
#' abundance within the selected sample group.
#'
#' When \code{modality = "auto"}, the displayed feature space is selected from
#' the similarity method used upstream. For combined similarity, the function
#' displays cell-type composition when \code{w_cell >= w_niche} and niche
#' composition otherwise.
#'
#' @examples
#' \dontrun{
#' p <- plot_group_region_composition(
#'   group_region_composition = group_region_composition,
#'   group_id = "G1",
#'   n_grid = 10,
#'   x_range = c(0, 100),
#'   y_range = c(0, 100)
#' )
#'
#' p
#' }
#'
#'
#' @export
plot_group_region_composition <- function(
    group_region_composition,
    group_id,
    n_grid,
    x_range,
    y_range,
    modality = c(
      "auto",
      "cell",
      "niche",
      "combined_weighted_cell",
      "combined_weighted_niche"
    ),
    similarity_method = c("cell", "niche", "combined"),
    w_cell = 0.5,
    w_niche = 0.5,
    mosaic_n = 25,
    feature_palette = NULL,
    show_region_border = TRUE
) {

  modality <- match.arg(modality)
  similarity_method <- match.arg(similarity_method)

  if (
    is.null(group_region_composition) ||
    nrow(group_region_composition) == 0
  ) {
    stop("group_region_composition is empty")
  }

  required_cols <- c(
    "group_id",
    "region_id",
    "sample",
    "summary_type",
    "modality",
    "feature",
    "proportion"
  )

  if (!all(required_cols %in% names(group_region_composition))) {
    stop(
      "group_region_composition must contain: ",
      paste(required_cols, collapse = ", ")
    )
  }

  if (
    length(group_id) != 1 ||
    is.na(group_id)
  ) {
    stop("group_id must contain one non-missing value")
  }

  if (!group_id %in% group_region_composition$group_id) {
    stop("group_id not found in group_region_composition")
  }

  if (
    !is.logical(show_region_border) ||
    length(show_region_border) != 1 ||
    is.na(show_region_border)
  ) {
    stop("show_region_border must be TRUE or FALSE")
  }

  if (modality == "auto") {

    if (similarity_method == "cell") {
      modality <- "cell"
    } else if (similarity_method == "niche") {
      modality <- "niche"
    } else {
      modality <- if (w_cell >= w_niche) {
        "cell"
      } else {
        "niche"
      }
    }
  }

  comp_mean <- group_region_composition |>
    dplyr::filter(
      .data$group_id == .env$group_id,
      .data$sample == "mean",
      .data$summary_type == "mean",
      .data$modality == .env$modality
    )

  if (nrow(comp_mean) == 0) {
    stop(
      "No mean composition found for group_id = ",
      group_id,
      " and modality = ",
      modality
    )
  }

  if (is.null(feature_palette)) {

    feature_palette <- make_feature_palette(
      unique(comp_mean$feature)
    )

  } else {

    missing_features <- setdiff(
      unique(comp_mean$feature),
      names(feature_palette)
    )

    if (length(missing_features) > 0) {
      stop(
        "feature_palette is missing colors for: ",
        paste(missing_features, collapse = ", ")
      )
    }
  }

  mosaic_tiles <- build_composition_mosaic_tiles(
    composition_mean = comp_mean,
    n_grid = n_grid,
    x_range = x_range,
    y_range = y_range,
    mosaic_n = mosaic_n
  )

  if (nrow(mosaic_tiles) == 0) {
    stop("No mosaic tiles could be generated")
  }

  region_ids <- sort(
    unique(comp_mean$region_id)
  )

  region_boxes <- get_region_boxes(
    region_ids = region_ids,
    n_grid = n_grid,
    x_range = x_range,
    y_range = y_range
  )

  title_text <- paste0(
    "Group ", group_id,
    " - mean region composition",
    "\nModality: ", modality,
    " | Shared regions: ", length(region_ids)
  )

  p <- ggplot2::ggplot() +

    ggplot2::geom_rect(
      data = mosaic_tiles,
      ggplot2::aes(
        xmin = .data$xmin,
        xmax = .data$xmax,
        ymin = .data$ymin,
        ymax = .data$ymax,
        fill = .data$feature
      ),
      colour = NA
    ) +

    ggplot2::scale_fill_manual(
      values = feature_palette,
      drop = FALSE
    ) +

    ggplot2::coord_equal(
      xlim = x_range,
      ylim = y_range,
      expand = FALSE
    ) +

    ggplot2::theme_bw() +

    ggplot2::labs(
      title = title_text,
      x = NULL,
      y = NULL,
      fill = modality
    ) +

    ggplot2::theme(
      panel.grid = ggplot2::element_blank(),
      plot.title = ggplot2::element_text(face = "bold")
    )

  if (show_region_border) {

    p <- p +
      ggplot2::geom_rect(
        data = region_boxes,
        ggplot2::aes(
          xmin = .data$xmin,
          xmax = .data$xmax,
          ymin = .data$ymin,
          ymax = .data$ymax
        ),
        fill = NA,
        colour = "black",
        linewidth = 0.25
      )
  }

  p
}
