#' Compute Sample-Level Similarity
#'
#' Aggregates region-level pairwise similarities into a sample-to-sample
#' similarity matrix.
#'
#' @param region_similarity Data frame containing region-level pairwise
#'   similarities. Must include \code{sample1}, \code{sample2}, and
#'   \code{similarity}.
#' @param threshold Numeric. Region-level similarity threshold used to define
#'   whether a region is shared between two samples.
#'
#' @return A list containing:
#' \describe{
#'   \item{\code{pairwise}}{Data frame summarizing sample-pair relationships,
#'   including shared regions, total regions, fraction of shared regions, and
#'   mean similarity.}
#'   \item{\code{sample_similarity_matrix}}{Symmetric matrix of sample-level
#'   similarities based on fraction of shared regions.}
#' }
#'
#' @details
#' For each sample pair, the function computes the fraction of regions whose
#' similarity is greater than or equal to \code{threshold}. This fraction is
#' used as the sample-level similarity score.
#'
#' @examples
#' region_similarity <- data.frame(
#'   region_id = c(1, 2, 1, 2),
#'   sample1 = c("S1", "S1", "S1", "S1"),
#'   sample2 = c("S2", "S2", "S3", "S3"),
#'   similarity = c(0.9, 0.7, 0.85, 0.4)
#' )
#'
#' res <- compute_sample_similarity(
#'   region_similarity,
#'   threshold = 0.8
#' )
#'
#' res$sample_similarity_matrix
#'
#'
#' @export
compute_sample_similarity <- function(
    region_similarity,
    threshold = 0.8
) {

  # ============================================================
  # INPUT CHECKS
  # ============================================================

  if (!is.data.frame(region_similarity)) {
    stop("region_similarity must be a data frame")
  }

  required_cols <- c("sample1", "sample2", "similarity")

  missing_cols <- setdiff(
    required_cols,
    colnames(region_similarity)
  )

  if (length(missing_cols) > 0) {
    stop(
      "Missing columns: ",
      paste(missing_cols, collapse = ", ")
    )
  }

  if (
    !is.numeric(threshold) ||
    length(threshold) != 1 ||
    is.na(threshold) ||
    threshold < 0 ||
    threshold > 1
  ) {
    stop(
      "threshold must be a single numeric value between 0 and 1"
    )
  }

  if (nrow(region_similarity) == 0) {
    stop("region_similarity contains no rows")
  }

  if (!is.numeric(region_similarity$similarity)) {
    stop("similarity must be a numeric column")
  }

  # ============================================================
  # PAIRWISE SAMPLE SIMILARITY
  # ============================================================

  pairwise <- region_similarity |>
    dplyr::mutate(
      shared = .data$similarity >= threshold
    ) |>
    dplyr::group_by(
      .data$sample1,
      .data$sample2
    ) |>
    dplyr::summarise(
      shared_regions = sum(
        .data$shared,
        na.rm = TRUE
      ),
      total_regions = sum(
        !is.na(.data$similarity)
      ),
      fraction_shared = dplyr::if_else(
        .data$total_regions > 0,
        .data$shared_regions /
          .data$total_regions,
        NA_real_
      ),
      mean_similarity = mean(
        .data$similarity,
        na.rm = TRUE
      ),
      .groups = "drop"
    )

  # ============================================================
  # SAMPLE SIMILARITY MATRIX
  # ============================================================

  samples <- sort(unique(c(
    pairwise$sample1,
    pairwise$sample2
  )))

  sim_mat <- matrix(
    NA_real_,
    nrow = length(samples),
    ncol = length(samples),
    dimnames = list(samples, samples)
  )

  diag(sim_mat) <- 1

  for (i in seq_len(nrow(pairwise))) {

    s1 <- pairwise$sample1[i]
    s2 <- pairwise$sample2[i]
    similarity_value <- pairwise$fraction_shared[i]

    sim_mat[s1, s2] <- similarity_value
    sim_mat[s2, s1] <- similarity_value
  }

  # ============================================================
  # OUTPUT
  # ============================================================

  list(
    pairwise = pairwise,
    sample_similarity_matrix = sim_mat
  )
}
