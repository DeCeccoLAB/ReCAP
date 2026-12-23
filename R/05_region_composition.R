#' Build Region Composition Vectors
#'
#' Constructs compositional vectors for each spatial region and sample.
#'
#' @param samples Named list of data frames containing spatially annotated
#'   cells. Each data frame must contain a \code{region_id} column and the
#'   categorical feature specified by \code{value_col}.
#' @param value_col Character. Name of the categorical column used to build
#'   region compositions, for example \code{"Cell_type"} or \code{"niche"}.
#'
#' @return A list containing:
#' \describe{
#'   \item{\code{region_vectors}}{Wide-format data frame with one row per
#'   sample-region combination. Columns contain relative abundances of each
#'   category.}
#'   \item{\code{region_table}}{Long-format data frame containing counts and
#'   proportions used to construct the vectors.}
#' }
#'
#' @details
#' For each sample and spatial region, the function counts the occurrences of
#' each category in \code{value_col}, converts counts into relative abundances,
#' and returns a wide region-by-feature matrix.
#'
#' Missing categories are filled with zero. Each row of
#' \code{region_vectors} represents a compositional vector and should sum to
#' one across feature columns.
#'
#' These vectors can be used for downstream compositional similarity analyses,
#' such as Jensen-Shannon similarity.
#'
#' @examples
#' samples <- list(
#'   sample1 = data.frame(
#'     region_id = c(1, 1, 2, 2),
#'     Cell_type = c("T_cell", "B_cell", "T_cell", "Macrophage")
#'   ),
#'   sample2 = data.frame(
#'     region_id = c(1, 1, 2, 2),
#'     Cell_type = c("T_cell", "T_cell", "B_cell", "Macrophage")
#'   )
#' )
#'
#' rv <- build_region_vectors(samples, value_col = "Cell_type")
#' head(rv$region_vectors)
#'
#'
#' @export

build_region_vectors <- function(
    samples,
    value_col = "Cell_type"
) {

  if (is.null(samples) || length(samples) == 0) {
    stop("samples must be a non-empty named list")
  }

  if (is.null(names(samples))) {
    stop("samples must be a named list")
  }

  # ============================================================
  # BUILD LONG TABLE
  # ============================================================
  region_table <- dplyr::bind_rows(
    lapply(names(samples), function(sample_name) {

      df <- samples[[sample_name]]

      if (!"region_id" %in% colnames(df)) {
        stop(
          "Missing column: region_id in sample ",
          sample_name
        )
      }

      if (!value_col %in% colnames(df)) {
        stop(
          "Missing column: ",
          value_col,
          " in sample ",
          sample_name
        )
      }

      df |>
        dplyr::count(
          region_id,
          !!rlang::sym(value_col),
          name = "n"
        ) |>
        dplyr::group_by(
          region_id
        ) |>
        dplyr::mutate(
          prop = .data$n / sum(.data$n)
        ) |>
        dplyr::ungroup() |>
        dplyr::mutate(
          sample = sample_name
        )
    })
  )

  # ============================================================
  # BUILD REGION VECTORS
  # ============================================================
  region_vectors <- region_table |>
    dplyr::select(
      sample,
      region_id,
      dplyr::all_of(value_col),
      prop
    ) |>
    tidyr::pivot_wider(
      id_cols = c(sample, region_id),
      names_from = !!rlang::sym(value_col),
      values_from = prop,
      values_fill = 0
    ) |>
    dplyr::arrange(
      sample,
      region_id
    )

  # ============================================================
  # SAFETY CHECK
  # ============================================================
  mat <- region_vectors |>
    dplyr::select(
      -sample,
      -region_id
    ) |>
    as.matrix()

  rs <- rowSums(mat)

  if (any(abs(rs - 1) > 1e-8)) {
    warning(
      "Some region vectors do not sum to 1. ",
      "Check region vector construction.",
      call. = FALSE
    )
  }

  # ============================================================
  # OUTPUT
  # ============================================================
  list(
    region_vectors = region_vectors,
    region_table = region_table
  )
}
