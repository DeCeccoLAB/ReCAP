#' Reconstruct Spatial Grid Boundaries from Region IDs
#'
#' Generates rectangular spatial boundaries for selected grid region IDs.
#'
#' @param region_ids Integer or numeric vector of region identifiers.
#' @param n_grid Integer. Number of grid divisions per axis.
#' @param x_range Numeric vector of length two defining the global x-axis range.
#' @param y_range Numeric vector of length two defining the global y-axis range.
#'
#' @return A data frame with one row per region and the following columns:
#' \describe{
#'   \item{\code{region_id}}{Region identifier.}
#'   \item{\code{xmin}}{Left boundary of the region.}
#'   \item{\code{xmax}}{Right boundary of the region.}
#'   \item{\code{ymin}}{Lower boundary of the region.}
#'   \item{\code{ymax}}{Upper boundary of the region.}
#' }
#'
#' @details
#' This function reconstructs region boundaries using the same row-major
#' indexing convention used by \code{assign_region()}. The spatial domain is
#' divided into a regular \code{n_grid * n_grid} grid using the supplied global
#' coordinate ranges.
#'
#' @examples
#' get_region_boxes(
#'   region_ids = c(1, 2, 5),
#'   n_grid = 3,
#'   x_range = c(0, 9),
#'   y_range = c(0, 9)
#' )
#'
#' @seealso
#' \code{\link{assign_region}},
#' \code{\link{get_global_ranges}},
#' \code{\link{plot_conserved_group}}
#'
#'
#' @export
get_region_boxes <- function(
    region_ids,
    n_grid,
    x_range,
    y_range
) {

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

  boxes <- lapply(region_ids, function(r) {

    x_id <- ((r - 1) %% n_grid) + 1
    y_id <- ((r - 1) %/% n_grid) + 1

    data.frame(
      region_id = r,
      xmin = x_breaks[x_id],
      xmax = x_breaks[x_id + 1],
      ymin = y_breaks[y_id],
      ymax = y_breaks[y_id + 1]
    )

  })

  dplyr::bind_rows(boxes)
}
