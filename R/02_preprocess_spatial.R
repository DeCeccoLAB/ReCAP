#' Filter and Validate Spatial Columns
#'
#' Validates and standardizes spatial sample data by checking the presence of
#' required columns and returning a cleaned list of data frames with a
#' consistent structure.
#'
#' @param samples A named list of data frames, each representing a spatial
#'   sample.
#'
#' @details
#' The function performs the following operations for each sample:
#' \itemize{
#'   \item Checks that the input is a non-empty list.
#'   \item Verifies the presence of the required columns:
#'   \code{Cell}, \code{Cell_type}, \code{Cell_xcoord},
#'   and \code{Cell_ycoord}.
#'   \item Retains only the required columns.
#'   \item Converts spatial coordinates to numeric values.
#' }
#'
#' @return
#' A named list of data frames containing the standardized columns
#' \code{Cell}, \code{Cell_type}, \code{Cell_xcoord},
#' and \code{Cell_ycoord}.
#'
#' @examples
#' samples <- list(
#'   sample1 = data.frame(
#'     Cell = c("C1", "C2"),
#'     Cell_type = c("T_cell", "B_cell"),
#'     Cell_xcoord = c(1, 2),
#'     Cell_ycoord = c(3, 4)
#'   )
#' )
#'
#' samples_filt <- filter_spatial_columns(samples)
#'
#' @importFrom dplyr select all_of
#'
#' @export
filter_spatial_columns <- function(samples) {

  if (is.null(samples) || length(samples) == 0) {
    stop("samples list is empty")
  }

  required_cols <- c("Cell", "Cell_type", "Cell_xcoord", "Cell_ycoord")

  samples_filt <- lapply(samples, function(df){

    missing <- setdiff(required_cols, colnames(df))

    if (length(missing) > 0) {
      stop(paste("Missing columns:", paste(missing, collapse = ", ")))
    }

    df <- dplyr::select(df, dplyr::all_of(required_cols))

    # 🔥 aggiunto: sicurezza tipo
    df$Cell_xcoord <- as.numeric(df$Cell_xcoord)
    df$Cell_ycoord <- as.numeric(df$Cell_ycoord)

    df
  })

  return(samples_filt)
}


#' Assign Cells to Spatial Grid Regions
#'
#' Assigns each cell to a spatial region defined by a regular grid spanning the
#' global coordinate space.
#'
#' @param df A data frame containing spatial coordinates.
#' @param n_grid Integer specifying the number of grid divisions per axis.
#' @param x_range Numeric vector of length two defining the global x-axis range.
#' @param y_range Numeric vector of length two defining the global y-axis range.
#'
#' @details
#' The spatial domain is divided into a regular
#' \code{n_grid x n_grid} grid. Each observation is assigned to one grid
#' region according to its spatial coordinates.
#'
#' Region identifiers are computed as:
#'
#' \deqn{region\_id = (y\_id - 1) \times n\_grid + x\_id}
#'
#' Using global coordinate ranges ensures that regions are comparable across
#' multiple samples.
#'
#' @return
#' The input data frame with three additional columns:
#' \describe{
#'   \item{\code{x_id}}{Grid index along the x-axis.}
#'   \item{\code{y_id}}{Grid index along the y-axis.}
#'   \item{\code{region_id}}{Unique region identifier.}
#' }
#'
#' @examples
#' df <- data.frame(
#'   Cell_xcoord = c(1, 5, 9),
#'   Cell_ycoord = c(1, 5, 9)
#' )
#'
#' assign_region(
#'   df,
#'   n_grid = 3,
#'   x_range = c(0, 10),
#'   y_range = c(0, 10)
#' )
#'
#' @export
assign_region <- function(df, n_grid = 10, x_range, y_range) {

  if (missing(x_range) || missing(y_range)) {
    stop("x_range and y_range must be provided (use get_global_ranges)")
  }

  x_breaks <- seq(x_range[1], x_range[2], length.out = n_grid + 1)
  y_breaks <- seq(y_range[1], y_range[2], length.out = n_grid + 1)

  df$x_id <- findInterval(df$Cell_xcoord, x_breaks, all.inside = TRUE)
  df$y_id <- findInterval(df$Cell_ycoord, y_breaks, all.inside = TRUE)

  df$region_id <- (df$y_id - 1) * n_grid + df$x_id

  df
}


#' Compute Global Spatial Coordinate Ranges
#'
#' Computes the global coordinate ranges across multiple spatial samples.
#'
#' @param samples A list of data frames containing the columns
#'   \code{Cell_xcoord} and \code{Cell_ycoord}.
#'
#' @details
#' All samples are merged into a single data frame to compute the global
#' minimum and maximum coordinates along both spatial axes.
#' These ranges are used to define a common spatial grid across samples.
#'
#' @return
#' A list containing:
#' \describe{
#'   \item{\code{x_range}}{Numeric vector containing the minimum and maximum
#'   x coordinates.}
#'   \item{\code{y_range}}{Numeric vector containing the minimum and maximum
#'   y coordinates.}
#' }
#'
#' @examples
#' samples <- list(
#'   sample1 = data.frame(
#'     Cell_xcoord = c(1, 2),
#'     Cell_ycoord = c(3, 4)
#'   ),
#'   sample2 = data.frame(
#'     Cell_xcoord = c(5, 6),
#'     Cell_ycoord = c(7, 8)
#'   )
#' )
#'
#' get_global_ranges(samples)
#'
#' @importFrom dplyr bind_rows
#'
#' @export
get_global_ranges <- function(samples) {

  if (is.null(samples) || length(samples) == 0) {
    stop("samples list is empty")
  }

  if (!is.list(samples)) {
    stop("samples must be a list of data.frames")
  }

  all_cells <- dplyr::bind_rows(samples, .id = "sample")

  required_cols <- c("Cell_xcoord", "Cell_ycoord")

  missing <- setdiff(required_cols, colnames(all_cells))
  if (length(missing) > 0) {
    stop(paste("Missing columns:", paste(missing, collapse = ", ")))
  }

  x_range <- range(all_cells$Cell_xcoord, na.rm = TRUE)
  y_range <- range(all_cells$Cell_ycoord, na.rm = TRUE)

  list(
    x_range = x_range,
    y_range = y_range
  )
}


#' Load Bulk2Space Output Files
#'
#' Locates and organizes output files generated by the Bulk2Space pipeline.
#'
#' @param out_dir Character. Path to the Bulk2Space output directory.
#'
#' @return A list containing:
#' \describe{
#'   \item{\code{df_meta}}{Named character vector of deconvolution metadata
#'   file paths. These files are required by the downstream ReCAP pipelines.}
#'   \item{\code{df_data}}{Named character vector of deconvolution expression
#'   matrix file paths. The vector may be empty when these files are not
#'   available.}
#'   \item{\code{gen_meta}}{Named character vector of generated single-cell
#'   metadata file paths. The vector may be empty when these files are not
#'   available.}
#'   \item{\code{gen_data}}{Named character vector of generated single-cell
#'   expression matrix file paths. The vector may be empty when these files
#'   are not available.}
#' }
#'
#' @details
#' The function recursively scans \code{out_dir} for the standard Bulk2Space
#' output files:
#'
#' \itemize{
#'   \item Deconvolution metadata:
#'   \code{*_df_meta.csv}
#'   \item Deconvolution expression matrix:
#'   \code{*_df_data.csv}
#'   \item Generated single-cell metadata:
#'   \code{*_generate_sc_meta.csv}
#'   \item Generated single-cell expression matrix:
#'   \code{*_generate_sc_data.csv}
#' }
#'
#' Files are matched to samples using their filename prefix, and the returned
#' character vectors are named using the corresponding sample identifiers.
#'
#' At least one \code{*_df_meta.csv} file must be present. These metadata files
#' contain the spatial cell information required by the current ReCAP
#' workflows. If no deconvolution metadata files are found, the function stops
#' with an error.
#'
#' The remaining Bulk2Space files are treated as optional. If one or more of
#' \code{*_df_data.csv}, \code{*_generate_sc_meta.csv}, or
#' \code{*_generate_sc_data.csv} are missing, the function issues a warning
#' but still returns the available files. This allows reduced example datasets
#' containing only deconvolution metadata to be used by the ReCAP pipelines.
#'
#' @examples
#' \dontrun{
#' res <- load_bulk_results("path/to/Bulk2Space_output")
#'
#' names(res$df_meta)
#' res$df_data
#' }
#'
#' @export
load_bulk_results <- function(out_dir) {

  df_meta <- list.files(
    out_dir,
    pattern = "_df_meta\\.csv$",
    full.names = TRUE,
    recursive = TRUE
  )

  df_data <- list.files(
    out_dir,
    pattern = "_df_data\\.csv$",
    full.names = TRUE,
    recursive = TRUE
  )

  gen_meta <- list.files(
    out_dir,
    pattern = "_generate_sc_meta\\.csv$",
    full.names = TRUE,
    recursive = TRUE
  )

  gen_data <- list.files(
    out_dir,
    pattern = "_generate_sc_data\\.csv$",
    full.names = TRUE,
    recursive = TRUE
  )

  if (length(df_meta) == 0) {
    stop("No *_df_meta.csv files found in ", out_dir)
  }

  if (
    length(df_data) == 0 ||
    length(gen_meta) == 0 ||
    length(gen_data) == 0
  ) {

    warning(
      paste(
        "Only df_meta files were found.",
        "Some Bulk2Space output files are missing ",
        "(df_data, generate_sc_meta and/or generate_sc_data).",
        "Current ReCAP analyses only require df_meta,",
        "so execution will continue."
      ),
      call. = FALSE
    )
  }

  get_id <- function(x) {
    sub(
      "_df_meta\\.csv$|_df_data\\.csv$|_generate_sc_meta\\.csv$|_generate_sc_data\\.csv$",
      "",
      basename(x)
    )
  }

  list(
    df_meta = stats::setNames(df_meta, get_id(df_meta)),
    df_data = stats::setNames(df_data, get_id(df_data)),
    gen_meta = stats::setNames(gen_meta, get_id(gen_meta)),
    gen_data = stats::setNames(gen_data, get_id(gen_data))
  )
}
