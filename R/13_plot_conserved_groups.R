#' Plot Conserved Spatial Regions for a Sample Group
#'
#' Visualizes spatial cells from samples belonging to a selected group and
#' highlights conserved spatial regions with bounding boxes.
#'
#' @param samples Named list of data frames. Each data frame must contain
#'   \code{Cell_xcoord}, \code{Cell_ycoord}, and \code{region_id}.
#' @param conserved_regions Data frame containing conserved region information.
#'   Must include \code{group_id} and \code{region_id}.
#' @param sample_groups List returned by \code{find_sample_groups()}. The
#'   \code{connected_groups} component must contain \code{group_id} and
#'   \code{samples}.
#' @param group_id Character or numeric identifier of the group to visualize.
#' @param n_grid Integer. Number of grid divisions per axis used during region
#'   assignment.
#' @param x_range Numeric vector of length two defining the global x-axis range.
#' @param y_range Numeric vector of length two defining the global y-axis range.
#' @param point_size Numeric. Size of spatial points.
#' @param border_color Character. Color used for conserved region borders.
#' @param border_size Numeric. Line width for conserved region borders.
#'
#' @return A \code{\link[ggplot2]{ggplot}} object showing spatial cells and
#'   conserved region boundaries.
#'
#' @details
#' The function retrieves the samples belonging to \code{group_id} from
#' \code{sample_groups$connected_groups}, combines their spatial coordinates,
#' and reconstructs bounding boxes for conserved regions using the grid
#' definition supplied by \code{n_grid}, \code{x_range}, and \code{y_range}.
#'
#' @examples
#' samples <- list(
#'   S1 = data.frame(
#'     Cell_xcoord = c(1, 2),
#'     Cell_ycoord = c(1, 2),
#'     region_id = c(1, 2)
#'   ),
#'   S2 = data.frame(
#'     Cell_xcoord = c(1.5, 2.5),
#'     Cell_ycoord = c(1.5, 2.5),
#'     region_id = c(1, 2)
#'   )
#' )
#'
#' conserved_regions <- data.frame(
#'   group_id = "G1",
#'   region_id = c(1, 2)
#' )
#'
#' sample_groups <- list(
#'   connected_groups = data.frame(
#'     group_id = "G1",
#'     samples = "S1,S2"
#'   )
#' )
#'
#' plot_conserved_group(
#'   samples = samples,
#'   conserved_regions = conserved_regions,
#'   sample_groups = sample_groups,
#'   group_id = "G1",
#'   n_grid = 2,
#'   x_range = c(0, 3),
#'   y_range = c(0, 3)
#' )
#'
#'
#' @export
plot_conserved_group <- function(
    samples,
    conserved_regions,
    sample_groups,
    group_id,
    n_grid,
    x_range,
    y_range,
    point_size = 0.2,
    border_color = "red",
    border_size = 1
) {


  # ============================================================
  # CHECKS
  # ============================================================

  if (is.null(names(samples))) {
    stop("samples must be a named list")
  }

  if (!group_id %in% conserved_regions$group_id) {
    stop("group_id not found")
  }

  # ============================================================
  # GROUP MEMBERS
  # ============================================================

  group_row <- sample_groups$connected_groups |>
    dplyr::filter(.data$group_id == .env$group_id)

  if (nrow(group_row) != 1) {
    stop("Expected exactly one row for group ", group_id)
  }

  # Number of samples in the current group
  n_samples <- group_row$size[[1]]

  # Sample identifiers
  group_samples <- strsplit(
    group_row$samples[[1]],
    ","
  )[[1]]

  group_samples <- trimws(group_samples)

  # ============================================================
  # SHARED REGIONS
  # ============================================================

  group_regions <- unique(
    conserved_regions$region_id[
      conserved_regions$group_id == group_id
    ]
  )

  # ============================================================
  # ALL CELLS FROM GROUP
  # ============================================================

  plot_cells <- dplyr::bind_rows(

    lapply(group_samples, function(s) {

      df <- samples[[s]]

      if (is.null(df)) return(NULL)

      df |>
        mutate(sample = s)

    })

  )

  if (nrow(plot_cells) == 0) {
    stop("No cells found")
  }

  # ============================================================
  # ORIGINAL GRID
  # ============================================================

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

  # ============================================================
  # REGION BOXES FROM region_id
  # ============================================================

  region_boxes <- lapply(group_regions, function(rid) {

    row_id <- ((rid - 1) %/% n_grid) + 1
    col_id <- ((rid - 1) %% n_grid) + 1

    data.frame(
      region_id = rid,
      xmin = x_breaks[col_id],
      xmax = x_breaks[col_id + 1],
      ymin = y_breaks[row_id],
      ymax = y_breaks[row_id + 1]
    )

  })

  region_boxes <- dplyr::bind_rows(region_boxes)

  # ============================================================
  # TITLE
  # ============================================================

  title_text <- paste0(
    "Group ", group_id,
    "\nSamples: ", n_samples,
    "\nShared regions: ",
    length(group_regions)
  )

  # ============================================================
  # PLOT
  # ============================================================

  p <- ggplot2::ggplot() +

    ggplot2::geom_point(
      data = plot_cells,
      ggplot2::aes(
        x = .data$Cell_xcoord,
        y = .data$Cell_ycoord
      ),
      colour = "grey70",
      alpha = 0.25,
      size = point_size
    ) +

    ggplot2::geom_rect(
      data = region_boxes,
      ggplot2::aes(
        xmin = .data$xmin,
        xmax = .data$xmax,
        ymin = .data$ymin,
        ymax = .data$ymax
      ),
      fill = NA,
      colour = border_color,
      linewidth = border_size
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
      y = NULL
    ) +

    ggplot2::theme(
      panel.grid = ggplot2::element_blank(),
      plot.title = ggplot2::element_text(face = "bold")
    )

  return(p)
}
