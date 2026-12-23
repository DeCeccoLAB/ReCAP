#' Compute Flexible Region-Level Sample Similarity
#'
#' Computes pairwise sample similarity within each spatial region using
#' cell-type composition, niche composition, or a weighted combination of both.
#'
#' @param cell_region_vectors Data frame containing region-level cell-type
#'   composition vectors. Must include \code{sample}, \code{region_id}, and
#'   numeric feature columns.
#' @param niche_region_vectors Optional data frame containing region-level niche
#'   composition vectors. Required when \code{mode = "niche"} or
#'   \code{mode = "combined"}.
#' @param mode Character. Similarity mode. One of \code{"cell"},
#'   \code{"niche"}, or \code{"combined"}.
#' @param js_fun Function used to compute similarity between two compositional
#'   vectors. Defaults to \code{js_similarity()}.
#' @param w_cell Numeric. Weight assigned to cell-type similarity in
#'   \code{"combined"} mode.
#' @param w_niche Numeric. Weight assigned to niche similarity in
#'   \code{"combined"} mode.
#'
#' @return A data frame with one row per region and sample pair, containing:
#' \describe{
#'   \item{\code{region_id}}{Spatial region identifier.}
#'   \item{\code{sample1}}{First sample identifier.}
#'   \item{\code{sample2}}{Second sample identifier.}
#'   \item{\code{similarity}}{Region-level similarity score.}
#' }
#'
#' @details
#' For each spatial region, the function compares all available sample pairs
#' using Jensen-Shannon similarity or another user-supplied similarity
#' function.
#'
#' In \code{"cell"} mode, similarities are computed from cell-type composition
#' vectors. In \code{"niche"} mode, similarities are computed from niche
#' composition vectors. In \code{"combined"} mode, the final similarity is a
#' weighted sum of the two similarities:
#'
#' \deqn{
#' S = w_{cell} S_{cell} + w_{niche} S_{niche}
#' }
#'
#' The output is used by downstream functions such as
#' \code{compute_sample_similarity()}, \code{find_sample_groups()}, and
#' \code{find_conserved_regions()}.
#'
#' @examples
#' cell_vectors <- data.frame(
#'   sample = c("S1", "S2", "S1", "S2"),
#'   region_id = c(1, 1, 2, 2),
#'   T_cell = c(0.7, 0.6, 0.2, 0.3),
#'   B_cell = c(0.3, 0.4, 0.8, 0.7)
#' )
#'
#' niche_vectors <- data.frame(
#'   sample = c("S1", "S2", "S1", "S2"),
#'   region_id = c(1, 1, 2, 2),
#'   niche_1 = c(0.5, 0.4, 0.8, 0.7),
#'   niche_2 = c(0.5, 0.6, 0.2, 0.3)
#' )
#'
#' compute_region_similarity_flexible(
#'   cell_region_vectors = cell_vectors,
#'   niche_region_vectors = niche_vectors,
#'   mode = "combined",
#'   w_cell = 0.5,
#'   w_niche = 0.5
#' )
#'
#'
#' @export
compute_region_similarity_flexible <- function(
    cell_region_vectors,
    niche_region_vectors = NULL,
    mode = c("cell", "niche", "combined"),
    js_fun = js_similarity,
    w_cell = 0.5,
    w_niche = 0.5
) {

  mode <- match.arg(mode)

  if (
    mode %in% c("niche", "combined") &&
    is.null(niche_region_vectors)
  ) {
    stop(
      "niche_region_vectors must be provided when mode is ",
      "'niche' or 'combined'"
    )
  }

  if (!is.function(js_fun)) {
    stop("js_fun must be a function")
  }

  if (mode == "combined") {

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

    weight_sum <- w_cell + w_niche

    if (weight_sum == 0) {
      stop("At least one weight must be greater than zero")
    }

    w_cell <- w_cell / weight_sum
    w_niche <- w_niche / weight_sum
  }

  regions <- sort(unique(cell_region_vectors$region_id))
  results <- list()

  for (r in regions) {

    df_cell <- dplyr::filter(
      cell_region_vectors,
      .data$region_id == r
    )

    if (nrow(df_cell) < 2) {
      next
    }

    mat_cell <- as.matrix(
      df_cell[, !(names(df_cell) %in% c("sample", "region_id"))]
    )

    rownames(mat_cell) <- df_cell$sample

    sim_final <- NULL
    combs <- NULL

    if (mode == "cell") {

      samples_use <- rownames(mat_cell)

      if (length(samples_use) < 2) {
        next
      }

      combs <- utils::combn(samples_use, 2)

      sim_final <- apply(combs, 2, function(p) {
        js_fun(mat_cell[p[1], ], mat_cell[p[2], ])
      })
    }

    if (mode %in% c("niche", "combined")) {

      df_niche <- dplyr::filter(
        niche_region_vectors,
        .data$region_id == r
      )

      if (nrow(df_niche) < 2) {
        next
      }

      mat_niche <- as.matrix(
        df_niche[, !(names(df_niche) %in% c("sample", "region_id"))]
      )

      rownames(mat_niche) <- df_niche$sample

      common_samples <- intersect(
        rownames(mat_cell),
        rownames(mat_niche)
      )

      if (length(common_samples) < 2) {
        next
      }

      combs <- utils::combn(common_samples, 2)

      if (mode == "niche") {
        sim_final <- apply(combs, 2, function(p) {
          js_fun(mat_niche[p[1], ], mat_niche[p[2], ])
        })
      }

      if (mode == "combined") {
        sim_final <- apply(combs, 2, function(p) {

          sim_cell <- js_fun(
            mat_cell[p[1], ],
            mat_cell[p[2], ]
          )

          sim_niche <- js_fun(
            mat_niche[p[1], ],
            mat_niche[p[2], ]
          )

          w_cell * sim_cell + w_niche * sim_niche
        })
      }
    }

    if (is.null(combs) || is.null(sim_final)) {
      next
    }

    results[[length(results) + 1]] <- data.frame(
      region_id = r,
      sample1 = combs[1, ],
      sample2 = combs[2, ],
      similarity = sim_final,
      stringsAsFactors = FALSE
    )
  }

  dplyr::bind_rows(results)
}
