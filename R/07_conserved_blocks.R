#' Detect Conserved Spatial Blocks
#'
#' Identifies contiguous square blocks of conserved spatial regions within each
#' sample group.
#'
#' @param conserved_regions Data frame containing conserved regions per group.
#'   Must include the columns \code{group_id} and \code{region_id}.
#' @param n_grid Integer. Number of grid divisions per axis. The spatial grid
#'   is assumed to be square with \code{n_grid * n_grid} regions.
#' @param max_block_size Integer. Maximum side length of square blocks to
#'   search.
#'
#' @return A data frame listing detected conserved blocks with the following
#' columns:
#' \describe{
#'   \item{\code{group_id}}{Group identifier.}
#'   \item{\code{block_size}}{Side length of the square block.}
#'   \item{\code{start_region}}{Region identifier of the upper-left block
#'   position according to the grid indexing scheme.}
#'   \item{\code{n_regions}}{Number of regions in the block.}
#'   \item{\code{regions}}{Comma-separated region identifiers included in the
#'   block.}
#' }
#'
#' @details
#' The function searches all possible square blocks of size
#' \code{k * k}, for \code{k} from 2 to \code{max_block_size}. A block is
#' retained if all regions belonging to that block are present among the
#' conserved regions of the corresponding group.
#'
#' Region indexing is assumed to follow row-major ordering over a square grid.
#'
#' @examples
#' conserved_regions <- data.frame(
#'   group_id = c("G1", "G1", "G1", "G1"),
#'   region_id = c(1, 2, 4, 5)
#' )
#'
#' find_conserved_blocks(
#'   conserved_regions,
#'   n_grid = 3,
#'   max_block_size = 2
#' )
#'
#'
#' @export
find_conserved_blocks <- function(
    conserved_regions,
    n_grid,
    max_block_size = 6
) {

  required_cols <- c("group_id", "region_id")
  missing_cols <- setdiff(required_cols, colnames(conserved_regions))

  if (length(missing_cols) > 0) {
    stop(
      "Missing columns: ",
      paste(missing_cols, collapse = ", ")
    )
  }

  if (
    !is.numeric(n_grid) ||
    length(n_grid) != 1 ||
    is.na(n_grid) ||
    n_grid < 1
  ) {
    stop("n_grid must be a single positive integer")
  }

  if (
    !is.numeric(max_block_size) ||
    length(max_block_size) != 1 ||
    is.na(max_block_size) ||
    max_block_size < 2
  ) {
    stop("max_block_size must be an integer greater than or equal to 2")
  }

  n_grid <- as.integer(n_grid)
  max_block_size <- min(as.integer(max_block_size), n_grid)

  if (nrow(conserved_regions) == 0) {
    return(data.frame())
  }

  region_to_xy <- function(r) {
    list(
      x = ((r - 1) %% n_grid) + 1,
      y = ((r - 1) %/% n_grid) + 1
    )
  }

  get_k_block <- function(start_region, k) {

    coords <- region_to_xy(start_region)

    if (coords$x + k - 1 > n_grid) {
      return(NULL)
    }

    if (coords$y + k - 1 > n_grid) {
      return(NULL)
    }

    regions <- integer(0)

    for (dx in 0:(k - 1)) {
      for (dy in 0:(k - 1)) {
        regions <- c(
          regions,
          (coords$y + dy - 1) * n_grid +
            (coords$x + dx)
        )
      }
    }

    sort(regions)
  }

  results <- list()
  groups <- unique(conserved_regions$group_id)

  for (g in groups) {

    group_regions <- conserved_regions |>
      dplyr::filter(.data$group_id == g) |>
      dplyr::pull(.data$region_id) |>
      unique()

    for (k in seq.int(2, max_block_size)) {
      for (r in seq_len(n_grid * n_grid)) {

        block_regions <- get_k_block(r, k)

        if (is.null(block_regions)) {
          next
        }

        if (all(block_regions %in% group_regions)) {
          results[[length(results) + 1]] <- data.frame(
            group_id = g,
            block_size = k,
            start_region = r,
            n_regions = length(block_regions),
            regions = paste(block_regions, collapse = ","),
            stringsAsFactors = FALSE
          )
        }
      }
    }
  }

  dplyr::bind_rows(results)
}
