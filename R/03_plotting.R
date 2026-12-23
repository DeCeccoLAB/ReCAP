#' Plot Spatial Distribution of Cells
#'
#' Creates a spatial scatter plot of cells colored by cell type, with optional
#' grid overlay and fixed color mapping.
#'
#' @param df Data frame containing spatial cell data. Must include
#'   \code{Cell_xcoord}, \code{Cell_ycoord}, and \code{Cell_type}.
#' @param title Character. Optional plot title.
#' @param x_range Numeric vector of length two defining x-axis limits. If
#'   \code{NULL}, limits are computed from \code{df}.
#' @param y_range Numeric vector of length two defining y-axis limits. If
#'   \code{NULL}, limits are computed from \code{df}.
#' @param add_grid Logical. If \code{TRUE}, overlays a regular spatial grid.
#' @param grid_n Integer. Number of grid divisions per axis when
#'   \code{add_grid = TRUE}.
#' @param celltype_palette Optional named character vector mapping cell types
#'   to colors. If \code{NULL}, a palette is generated from the cell types
#'   present in \code{df}.
#'
#' @return A \code{\link[ggplot2]{ggplot}} object.
#'
#' @details
#' The function enforces fixed aspect ratio and can use externally supplied
#' coordinate ranges to make plots comparable across samples. When
#' \code{celltype_palette} is supplied, the same cell type is represented by
#' the same color across multiple plots.
#'
#' @examples
#' df <- data.frame(
#'   Cell_xcoord = c(1, 2, 3),
#'   Cell_ycoord = c(1, 3, 2),
#'   Cell_type = c("T_cell", "B_cell", "T_cell")
#' )
#'
#' plot_spatial(df, title = "Sample A")
#'
#' @export
plot_spatial <- function(df,
                         title = NULL,
                         x_range = NULL,
                         y_range = NULL,
                         add_grid = FALSE,
                         grid_n = 10,
                         celltype_palette = NULL) {

  stopifnot(all(c("Cell_xcoord", "Cell_ycoord", "Cell_type") %in% colnames(df)))

  if (is.null(x_range)) {
    x_range <- range(df$Cell_xcoord, na.rm = TRUE)
  }

  if (is.null(y_range)) {
    y_range <- range(df$Cell_ycoord, na.rm = TRUE)
  }

  if (is.null(celltype_palette)) {
    celltype_palette <- make_feature_palette(df$Cell_type)
  }

  p <- ggplot2::ggplot(
    df,
    ggplot2::aes(
      x = .data$Cell_xcoord,
      y = .data$Cell_ycoord,
      color = .data$Cell_type
    )
  ) +
    ggplot2::geom_point(size = 0.6, alpha = 0.8) +
    ggplot2::scale_color_manual(
      values = celltype_palette,
      drop = FALSE
    ) +
    ggplot2::coord_fixed(
      ratio = 1,
      xlim = x_range,
      ylim = y_range,
      expand = FALSE
    ) +
    ggplot2::theme_minimal() +
    ggplot2::theme(
      aspect.ratio = 1,
      plot.margin = ggplot2::margin(8, 8, 8, 8)
    ) +
    ggplot2::labs(title = title, color = "Cell type")

  if (add_grid) {
    x_seq <- seq(x_range[1], x_range[2], length.out = grid_n + 1)
    y_seq <- seq(y_range[1], y_range[2], length.out = grid_n + 1)

    p <- p +
      ggplot2::geom_vline(
        xintercept = x_seq,
        colour = "grey90",
        linewidth = 0.3
      ) +
      ggplot2::geom_hline(
        yintercept = y_seq,
        colour = "grey90",
        linewidth = 0.3
      )
  }

  p
}


#' Plot Spatial Distributions for Multiple Samples
#'
#' Generates spatial plots for multiple samples with consistent coordinate
#' scaling and fixed cell-type color mapping.
#'
#' @param samples Named list of data frames. Each data frame must include
#'   \code{Cell_xcoord}, \code{Cell_ycoord}, and \code{Cell_type}.
#' @param sample_names Optional character vector of sample names to plot. Used
#'   only when \code{mode = "subset"}.
#' @param mode Character. Plotting mode: \code{"all"}, \code{"subset"}, or
#'   \code{"none"}.
#' @param show Logical. If \code{TRUE}, plots are printed.
#' @param save Logical. If \code{TRUE}, plots are saved to disk.
#' @param out_dir Character. Output directory for saved plots. Required when
#'   \code{save = TRUE}.
#' @param prefix Character. Prefix used for saved file names.
#' @param x_range Optional numeric vector of length two defining common x-axis
#'   limits.
#' @param y_range Optional numeric vector of length two defining common y-axis
#'   limits.
#' @param add_grid Logical. If \code{TRUE}, adds a grid overlay to all plots.
#' @param celltype_palette Optional named character vector mapping cell types
#'   to colors. If \code{NULL}, a palette is generated from all cell types
#'   present in \code{samples}.
#'
#' @return Invisibly returns a named list of \code{\link[ggplot2]{ggplot}}
#'   objects.
#'
#' @details
#' If coordinate ranges are not supplied, global ranges are computed across
#' all selected samples. This ensures that spatial plots are directly
#' comparable. A shared cell-type palette is used so that the same cell type
#' has the same color in every sample plot.
#'
#' If \code{save = TRUE}, each plot is saved as a PDF file in \code{out_dir}
#' using the naming pattern \code{<prefix>_<sample_name>.pdf}.
#'
#' @examples
#' samples <- list(
#'   sample1 = data.frame(
#'     Cell_xcoord = c(1, 2),
#'     Cell_ycoord = c(1, 2),
#'     Cell_type = c("T_cell", "B_cell")
#'   ),
#'   sample2 = data.frame(
#'     Cell_xcoord = c(2, 3),
#'     Cell_ycoord = c(2, 3),
#'     Cell_type = c("T_cell", "Macrophage")
#'   )
#' )
#'
#' plot_spatial_samples(samples, show = FALSE)
#'
#'
#' @export
plot_spatial_samples <- function(
    samples,
    sample_names = NULL,
    mode = c("all", "subset", "none"),
    show = TRUE,
    save = FALSE,
    out_dir = NULL,
    prefix = "spatial_plot",
    x_range = NULL,
    y_range = NULL,
    add_grid = FALSE,
    celltype_palette = NULL
) {

  mode <- match.arg(mode)

  if (is.null(samples) || length(samples) == 0) {
    stop("samples list is empty")
  }

  if (is.null(names(samples))) {
    stop("samples must be a named list")
  }

  if (!all(names(samples) != "")) {
    stop("All samples must have names")
  }

  if (mode == "none") {
    return(invisible(NULL))
  }

  if (mode == "subset") {
    if (is.null(sample_names)) {
      stop("sample_names must be provided when mode = 'subset'")
    }

    missing <- setdiff(sample_names, names(samples))
    if (length(missing) > 0) {
      stop("These samples are missing: ", paste(missing, collapse = ", "))
    }

    samples <- samples[sample_names]
  }

  if (is.null(x_range) || is.null(y_range)) {
    ranges <- get_global_ranges(samples)
    x_range <- ranges$x_range
    y_range <- ranges$y_range
  }

  if (is.null(celltype_palette)) {
    celltype_palette <- get_celltype_palette(samples)
  }

  if (save) {
    if (is.null(out_dir)) {
      stop("out_dir must be provided if save = TRUE")
    }
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  }

  plots <- lapply(names(samples), function(s) {

    df <- samples[[s]]

    p <- plot_spatial(
      df,
      title = paste("Spatial distribution -", s),
      x_range = x_range,
      y_range = y_range,
      add_grid = add_grid,
      celltype_palette = celltype_palette
    )

    if (save) {
      file_path <- file.path(out_dir, paste0(prefix, "_", s, ".pdf"))

      ggplot2::ggsave(
        filename = file_path,
        plot = p,
        width = 7,
        height = 7,
        dpi = 300
      )
    }

    if (show) {
      print(p)
    }

    p
  })

  names(plots) <- names(samples)

  invisible(plots)
}
