#' Identify Conserved Spatial Regions Within Sample Groups
#'
#' Detects spatial regions that are consistently similar across samples within
#' each inferred sample group.
#'
#' @param region_similarity Data frame containing region-level pairwise
#'   similarities. Must include \code{region_id}, \code{sample1},
#'   \code{sample2}, and \code{similarity}.
#' @param sample_groups List returned by \code{find_sample_groups()}. Must
#'   contain a component selected by \code{group_type}, with columns
#'   \code{group_id} and \code{samples}.
#' @param group_type Character. Which sample grouping to use:
#'   \code{"connected_groups"} or \code{"cliques"}.
#' @param similarity_threshold Numeric. Minimum region-level similarity required
#'   for a region to be considered conserved within a group.
#'
#' @return A data frame containing conserved regions with:
#' \describe{
#'   \item{\code{group_id}}{Sample group identifier.}
#'   \item{\code{region_id}}{Spatial region identifier.}
#'   \item{\code{mean_similarity}}{Mean pairwise similarity across samples in
#'   the group.}
#'   \item{\code{min_similarity}}{Minimum pairwise similarity across samples in
#'   the group.}
#'   \item{\code{n_pairs}}{Number of sample pairs contributing to the estimate.}
#' }
#'
#' @details
#' For each group, the function extracts all pairwise region similarities among
#' samples belonging to that group. A region is considered conserved when its
#' minimum pairwise similarity across group members is greater than or equal to
#' \code{similarity_threshold}.
#'
#' @examples
#' region_similarity <- data.frame(
#'   region_id = c(1, 1, 2, 2),
#'   sample1 = c("S1", "S1", "S1", "S1"),
#'   sample2 = c("S2", "S3", "S2", "S3"),
#'   similarity = c(0.9, 0.85, 0.6, 0.7)
#' )
#'
#' sample_groups <- list(
#'   connected_groups = data.frame(
#'     group_id = "G1",
#'     samples = "S1,S2,S3"
#'   ),
#'   cliques = data.frame()
#' )
#'
#' find_conserved_regions(
#'   region_similarity,
#'   sample_groups,
#'   similarity_threshold = 0.8
#' )
#'
#' @importFrom dplyr filter group_by summarise n bind_rows
#'
#' @export
find_conserved_regions <- function(
    region_similarity,
    sample_groups,
    group_type = c(
      "connected_groups",
      "cliques"
    ),
    similarity_threshold = 0.8
) {


  group_type <- match.arg(group_type)

  region_df <- region_similarity

  if (nrow(region_df) == 0) {
    return(data.frame())
  }

  groups_tbl <- sample_groups[[group_type]]

  if (nrow(groups_tbl) == 0) {
    return(data.frame())
  }

  results <- list()

  # ============================================================
  # LOOP GROUPS
  # ============================================================

  for (i in seq_len(nrow(groups_tbl))) {

    group_id <- groups_tbl$group_id[i]

    members <- strsplit(
      groups_tbl$samples[i],
      ","
    )[[1]]

    members <- trimws(members)

    df_group <- region_df |>
      dplyr::filter(
        .data$sample1 %in% members,
        .data$sample2 %in% members
      )

    if (nrow(df_group) == 0) next

    conserved <- df_group |>
      dplyr::group_by(.data$region_id) |>
      dplyr::summarise(
        mean_similarity =
          mean(.data$similarity, na.rm = TRUE),

        min_similarity =
          min(.data$similarity, na.rm = TRUE),

        n_pairs =
          dplyr::n(),

        .groups = "drop"
      ) %>%
      dplyr::filter(
        .data$min_similarity >= similarity_threshold
      )

    if (nrow(conserved) == 0) next

    conserved$group_id <- group_id

    results[[length(results) + 1]] <- conserved
  }

  dplyr::bind_rows(results)
}
