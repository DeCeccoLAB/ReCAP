#' Plot Spatial Heatmap of Conserved Regions for Supervised Groups
#'
#' Visualizes region-level conservation scores on a spatial grid for a specific
#' supervised sample group.
#'
#' @param samples Named list of spatial sample data frames. Each data frame must
#'   contain the columns \code{Cell_xcoord} and \code{Cell_ycoord}.
#' @param conserved_regions Data frame containing region-level conservation
#'   results. Must include \code{region_id}, \code{group_id}, and
#'   \code{conservation_score}.
#' @param group_id Character or numeric. Identifier of the group to visualize.
#' @param n_grid Integer. Number of grid divisions along each spatial axis.
#' @param x_range Numeric vector of length two defining the x-axis spatial
#'   range.
#' @param y_range Numeric vector of length two defining the y-axis spatial
#'   range.
#' @param fill_low Character. Color used for low conservation values.
#' @param fill_high Character. Color used for high conservation values.
#' @param point_alpha Numeric. Transparency of background spatial cells.
#' @param point_size Numeric. Size of background spatial cells.
#'
#' @return A \code{ggplot} object representing a spatial heatmap of
#'   conservation scores.
#'
#' @details
#' The function reconstructs spatial regions using a fixed grid system defined
#' by \code{n_grid}, \code{x_range}, and \code{y_range}. Each
#' \code{region_id} is mapped to a two-dimensional grid position.
#'
#' The resulting spatial tiles are filled according to their
#' \code{conservation_score}. Spatial cells from all samples are shown in the
#' background to provide anatomical context.
#'
#' @examples
#' \dontrun{
#' plot_conserved_region_heatmap_supervised(
#'   samples = res_supervised$samples,
#'   conserved_regions = res_supervised$conserved_regions,
#'   group_id = "N0",
#'   n_grid = 10,
#'   x_range = c(0, 100),
#'   y_range = c(0, 100)
#' )
#' }
#'
#' @export
plot_conserved_region_heatmap_supervised <- function(
    samples,
    conserved_regions,
    group_id,
    n_grid,
    x_range,
    y_range,
    fill_low = "white",
    fill_high = "red",
    point_alpha = 0.15,
    point_size = 0.2
) {

  # ============================================================
  # INPUT CHECKS
  # ============================================================

  required_conserved_cols <- c(
    "region_id",
    "group_id",
    "conservation_score"
  )

  if (
    is.null(conserved_regions) ||
    !is.data.frame(conserved_regions)
  ) {
    stop("conserved_regions must be a data frame")
  }

  if (!all(required_conserved_cols %in% names(conserved_regions))) {
    stop(
      "conserved_regions must contain: ",
      paste(required_conserved_cols, collapse = ", ")
    )
  }

  if (!is.list(samples) || length(samples) == 0) {
    stop("samples must be a non-empty list")
  }

  if (
    length(group_id) != 1 ||
    is.na(group_id)
  ) {
    stop("group_id must contain one non-missing value")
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

  if (
    !is.numeric(point_alpha) ||
    length(point_alpha) != 1 ||
    is.na(point_alpha) ||
    point_alpha < 0 ||
    point_alpha > 1
  ) {
    stop("point_alpha must be between 0 and 1")
  }

  if (
    !is.numeric(point_size) ||
    length(point_size) != 1 ||
    is.na(point_size) ||
    point_size <= 0
  ) {
    stop("point_size must be a positive numeric value")
  }

  # ============================================================
  # FILTER
  # ============================================================

  df <- conserved_regions |>
    dplyr::filter(
      .data$group_id == .env$group_id
    )

  if (nrow(df) == 0) {
    stop("No data found for the selected group_id")
  }

  invalid_regions <- (
    is.na(df$region_id) |
      df$region_id < 1 |
      df$region_id > n_grid * n_grid
  )

  if (any(invalid_regions)) {
    stop("region_id values must be between 1 and n_grid^2")
  }

  # ============================================================
  # CELL BACKGROUND
  # ============================================================

  plot_cells <- dplyr::bind_rows(
    lapply(
      names(samples),
      function(s) {

        df_s <- samples[[s]]

        if (is.null(df_s)) {
          return(NULL)
        }

        required_sample_cols <- c(
          "Cell_xcoord",
          "Cell_ycoord"
        )

        if (!all(required_sample_cols %in% names(df_s))) {
          stop(
            "Sample ",
            s,
            " must contain Cell_xcoord and Cell_ycoord"
          )
        }

        df_s |>
          dplyr::mutate(
            sample = s
          )
      }
    )
  )

  # ============================================================
  # REGION BOXES
  # ============================================================

  region_boxes <- get_region_boxes(
    region_ids = df$region_id,
    n_grid = n_grid,
    x_range = x_range,
    y_range = y_range
  )

  region_boxes$conservation_score <- df$conservation_score[
    match(region_boxes$region_id, df$region_id)
  ]

  region_boxes$label_x <- (
    region_boxes$xmin + region_boxes$xmax
  ) / 2

  region_boxes$label_y <- (
    region_boxes$ymin + region_boxes$ymax
  ) / 2

  # ============================================================
  # TITLE
  # ============================================================

  title_text <- paste0(
    "Group ", group_id,
    "\nRegions: ", nrow(df),
    "\nMean conservation: ",
    round(
      mean(
        df$conservation_score,
        na.rm = TRUE
      ),
      3
    )
  )

  # ============================================================
  # PLOT
  # ============================================================

  ggplot2::ggplot() +

    ggplot2::geom_point(
      data = plot_cells,
      ggplot2::aes(
        x = .data$Cell_xcoord,
        y = .data$Cell_ycoord
      ),
      colour = "grey25",
      alpha = point_alpha,
      size = point_size * 1.1
    ) +

    ggplot2::geom_rect(
      data = region_boxes,
      ggplot2::aes(
        xmin = .data$xmin,
        xmax = .data$xmax,
        ymin = .data$ymin,
        ymax = .data$ymax,
        fill = .data$conservation_score
      ),
      colour = "grey40",
      linewidth = 0.25,
      alpha = 0.62
    ) +

    ggplot2::geom_text(
      data = region_boxes,
      ggplot2::aes(
        x = .data$label_x,
        y = .data$label_y,
        label = round(
          .data$conservation_score,
          2
        )
      ),
      size = 3
    ) +

    ggplot2::scale_fill_gradient(
      low = fill_low,
      high = fill_high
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
      fill = "Conservation"
    ) +

    ggplot2::theme(
      panel.grid = ggplot2::element_blank(),
      plot.title = ggplot2::element_text(face = "bold")
    )
}
