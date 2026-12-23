#' Compute Region Conservation Within Labelled Sample Groups
#'
#' Computes region-level conservation scores within user-defined sample groups.
#'
#' @param cell_region_vectors Data frame containing region-level cell-type
#'   composition vectors. Must include \code{sample}, \code{region_id}, and
#'   numeric feature columns.
#' @param niche_region_vectors Optional data frame containing region-level niche
#'   composition vectors. Required when \code{mode = "niche"} or
#'   \code{mode = "combined"}.
#' @param mode Character. Similarity mode. One of \code{"cell"},
#'   \code{"niche"}, or \code{"combined"}.
#' @param sample_labels Named character vector or factor defining sample groups.
#'   Names must correspond to sample identifiers.
#' @param js_fun Function used to compute similarity between two compositional
#'   vectors. Defaults to \code{js_similarity()}.
#' @param w_cell Numeric. Weight assigned to cell-type similarity in
#'   \code{"combined"} mode.
#' @param w_niche Numeric. Weight assigned to niche similarity in
#'   \code{"combined"} mode.
#'
#' @return A data frame with one row per group and region, containing:
#' \describe{
#'   \item{\code{region_id}}{Spatial region identifier.}
#'   \item{\code{group_id}}{User-defined group label.}
#'   \item{\code{conservation_score}}{Mean pairwise similarity among samples
#'   from the same group in that region.}
#'   \item{\code{n_samples}}{Number of samples contributing to the estimate.}
#' }
#'
#' @details
#' For each region and each labelled sample group, all pairwise combinations of
#' samples are compared using the selected similarity mode. The conservation
#' score is the mean pairwise similarity within that group and region.
#'
#' In \code{"cell"} mode, similarities are computed from cell-type composition.
#' In \code{"niche"} mode, similarities are computed from niche composition.
#' In \code{"combined"} mode, the final similarity is:
#'
#' \deqn{
#' S = w_{cell} S_{cell} + w_{niche} S_{niche}
#' }
#'
#' Regions with fewer than two samples in a group are skipped.
#'
#' @examples
#' cell_vectors <- data.frame(
#'   sample = c("S1", "S2", "S3", "S4"),
#'   region_id = c(1, 1, 1, 1),
#'   T_cell = c(0.7, 0.6, 0.2, 0.3),
#'   B_cell = c(0.3, 0.4, 0.8, 0.7)
#' )
#'
#' sample_labels <- c(
#'   S1 = "tumor",
#'   S2 = "tumor",
#'   S3 = "metastasis",
#'   S4 = "metastasis"
#' )
#'
#' compute_region_conservation(
#'   cell_region_vectors = cell_vectors,
#'   mode = "cell",
#'   sample_labels = sample_labels
#' )
#'
#' @export
compute_region_conservation <- function(
    cell_region_vectors,
    niche_region_vectors = NULL,
    mode = c("cell", "niche", "combined"),
    sample_labels = NULL,
    js_fun = js_similarity,
    w_cell = 0.5,
    w_niche = 0.5
) {

  mode <- match.arg(mode)

  if (is.null(sample_labels)) {
    stop("sample_labels must be provided for supervised conservation")
  }

  if (
    mode %in% c("niche", "combined") &&
    is.null(niche_region_vectors)
  ) {
    stop(
      "niche_region_vectors must be provided when mode is 'niche' or 'combined'"
    )
  }

  regions <- sort(unique(cell_region_vectors$region_id))
  groups <- unique(sample_labels)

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
      df_cell[
        ,
        !(names(df_cell) %in% c("sample", "region_id")),
        drop = FALSE
      ]
    )

    rownames(mat_cell) <- df_cell$sample

    mat_niche <- NULL

    if (mode %in% c("niche", "combined")) {

      df_niche <- dplyr::filter(
        niche_region_vectors,
        .data$region_id == r
      )

      if (nrow(df_niche) < 2) {
        next
      }

      mat_niche <- as.matrix(
        df_niche[
          ,
          !(names(df_niche) %in% c("sample", "region_id")),
          drop = FALSE
        ]
      )

      rownames(mat_niche) <- df_niche$sample
    }

    # ======================================================
    # LOOP SU GRUPPI
    # ======================================================

    for (g in groups) {

      samples_g <- names(sample_labels[sample_labels == g])

      samples_g <- intersect(
        samples_g,
        rownames(mat_cell)
      )

      if (length(samples_g) < 2) {
        next
      }

      samples_used <- samples_g
      sim_values <- NULL

      # ======================================================
      # CELL
      # ======================================================

      if (mode == "cell") {

        combs <- utils::combn(samples_g, 2)

        sim_values <- apply(
          combs,
          2,
          function(p) {
            js_fun(
              mat_cell[p[1], ],
              mat_cell[p[2], ]
            )
          }
        )
      }

      # ======================================================
      # NICHE / COMBINED
      # ======================================================

      if (mode %in% c("niche", "combined")) {

        samples_used <- intersect(
          samples_g,
          rownames(mat_niche)
        )

        if (length(samples_used) < 2) {
          next
        }

        combs <- utils::combn(samples_used, 2)

        if (mode == "niche") {

          sim_values <- apply(
            combs,
            2,
            function(p) {
              js_fun(
                mat_niche[p[1], ],
                mat_niche[p[2], ]
              )
            }
          )
        }

        if (mode == "combined") {

          sim_values <- apply(
            combs,
            2,
            function(p) {

              sim_cell <- js_fun(
                mat_cell[p[1], ],
                mat_cell[p[2], ]
              )

              sim_niche <- js_fun(
                mat_niche[p[1], ],
                mat_niche[p[2], ]
              )

              w_cell * sim_cell +
                w_niche * sim_niche
            }
          )
        }
      }

      results[[length(results) + 1]] <- data.frame(
        region_id = r,
        group_id = g,
        conservation_score = mean(
          sim_values,
          na.rm = TRUE
        ),
        n_samples = length(samples_used),
        stringsAsFactors = FALSE
      )
    }
  }

  dplyr::bind_rows(results)
}
