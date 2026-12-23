#' Detect Sample Groups from a Similarity Network
#'
#' Builds a sample similarity graph and extracts sample groups using connected
#' components and maximal cliques.
#'
#' @param sample_similarity_matrix Numeric square matrix of pairwise sample
#'   similarities. Row names and column names must correspond to sample IDs.
#' @param threshold Numeric. Minimum similarity required to create an edge
#'   between two samples.
#' @param min_group_size Integer. Minimum number of samples required for a group
#'   to be retained.
#'
#' @return A list containing:
#' \describe{
#'   \item{\code{graph}}{\pkg{igraph} object representing the sample similarity
#'   network.}
#'   \item{\code{edge_table}}{Data frame of sample pairs with similarity greater
#'   than or equal to \code{threshold}.}
#'   \item{\code{connected_groups}}{Data frame of connected components retained
#'   as broad sample groups.}
#'   \item{\code{cliques}}{Data frame of maximal cliques retained as coherent
#'   sample groups.}
#' }
#'
#' @details
#' The similarity matrix is thresholded to construct an undirected graph.
#' Nodes represent samples and edges connect sample pairs whose similarity is
#' greater than or equal to \code{threshold}.
#'
#' Connected components represent broad groups of samples connected through
#' similarity paths. Maximal cliques represent stricter groups in which all
#' samples are mutually connected.
#'
#' @examples
#' sim_mat <- matrix(
#'   c(
#'     1.0, 0.8, 0.2,
#'     0.8, 1.0, 0.3,
#'     0.2, 0.3, 1.0
#'   ),
#'   nrow = 3,
#'   byrow = TRUE,
#'   dimnames = list(c("S1", "S2", "S3"), c("S1", "S2", "S3"))
#' )
#'
#' groups <- find_sample_groups(
#'   sample_similarity_matrix = sim_mat,
#'   threshold = 0.7,
#'   min_group_size = 2
#' )
#'
#' groups$connected_groups
#'
#' @export
find_sample_groups <- function(
    sample_similarity_matrix,
    threshold = 0.7,
    min_group_size = 2
) {

  # ============================================================
  # INPUT CHECKS
  # ============================================================

  if (!is.matrix(sample_similarity_matrix)) {
    stop("sample_similarity_matrix must be a matrix")
  }

  if (!is.numeric(sample_similarity_matrix)) {
    stop("sample_similarity_matrix must be numeric")
  }

  if (nrow(sample_similarity_matrix) != ncol(sample_similarity_matrix)) {
    stop("sample_similarity_matrix must be square")
  }

  if (
    is.null(rownames(sample_similarity_matrix)) ||
    is.null(colnames(sample_similarity_matrix))
  ) {
    stop(
      "sample_similarity_matrix must have row names and column names"
    )
  }

  if (!identical(
    rownames(sample_similarity_matrix),
    colnames(sample_similarity_matrix)
  )) {
    stop(
      "Row names and column names of sample_similarity_matrix must match"
    )
  }

  if (
    !is.numeric(threshold) ||
    length(threshold) != 1 ||
    is.na(threshold) ||
    threshold < 0 ||
    threshold > 1
  ) {
    stop("threshold must be a single numeric value between 0 and 1")
  }

  if (
    !is.numeric(min_group_size) ||
    length(min_group_size) != 1 ||
    is.na(min_group_size) ||
    min_group_size < 2 ||
    min_group_size != as.integer(min_group_size)
  ) {
    stop(
      "min_group_size must be a single integer greater than or equal to 2"
    )
  }

  min_group_size <- as.integer(min_group_size)
  samples <- rownames(sample_similarity_matrix)

  # ============================================================
  # EDGE LIST
  # ============================================================

  edges <- which(
    sample_similarity_matrix >= threshold,
    arr.ind = TRUE
  )

  edges <- edges[
    edges[, 1] < edges[, 2],
    ,
    drop = FALSE
  ]

  if (nrow(edges) == 0) {

    g <- igraph::make_empty_graph(
      n = length(samples),
      directed = FALSE
    )

    igraph::V(g)$name <- samples

    return(list(
      graph = g,
      edge_table = data.frame(
        sample1 = character(0),
        sample2 = character(0),
        similarity = numeric(0),
        stringsAsFactors = FALSE
      ),
      connected_groups = data.frame(
        group_id = character(0),
        size = integer(0),
        samples = character(0),
        mean_similarity = numeric(0),
        min_similarity = numeric(0),
        stringsAsFactors = FALSE
      ),
      cliques = data.frame(
        clique_id = character(0),
        size = integer(0),
        samples = character(0),
        mean_similarity = numeric(0),
        min_similarity = numeric(0),
        stringsAsFactors = FALSE
      )
    ))
  }

  edge_df <- data.frame(
    sample1 = samples[edges[, 1]],
    sample2 = samples[edges[, 2]],
    similarity = sample_similarity_matrix[edges],
    stringsAsFactors = FALSE
  )

  # ============================================================
  # GRAPH
  # ============================================================

  g <- igraph::graph_from_data_frame(
    edge_df,
    directed = FALSE,
    vertices = data.frame(
      name = samples,
      stringsAsFactors = FALSE
    )
  )

  # ============================================================
  # CONNECTED COMPONENTS
  # ============================================================

  comps <- igraph::components(g)

  connected_groups <- lapply(
    unique(comps$membership),
    function(id) {

      members <- names(comps$membership)[
        comps$membership == id
      ]

      if (length(members) < min_group_size) {
        return(NULL)
      }

      members <- sort(members)

      pair_df <- edge_df |>
        dplyr::filter(
          .data$sample1 %in% members,
          .data$sample2 %in% members
        )

      data.frame(
        group_id = paste0("G", id),
        size = length(members),
        samples = paste(members, collapse = ","),
        mean_similarity = mean(
          pair_df$similarity,
          na.rm = TRUE
        ),
        min_similarity = min(
          pair_df$similarity,
          na.rm = TRUE
        ),
        stringsAsFactors = FALSE
      )
    }
  )

  connected_groups <- dplyr::bind_rows(connected_groups)

  # ============================================================
  # MAXIMAL CLIQUES
  # ============================================================

  cliques <- igraph::max_cliques(
    g,
    min = min_group_size
  )

  clique_df <- lapply(
    seq_along(cliques),
    function(i) {

      members <- sort(
        igraph::as_ids(cliques[[i]])
      )

      pair_df <- edge_df |>
        dplyr::filter(
          .data$sample1 %in% members,
          .data$sample2 %in% members
        )

      data.frame(
        clique_id = paste0("C", i),
        size = length(members),
        samples = paste(members, collapse = ","),
        mean_similarity = mean(
          pair_df$similarity,
          na.rm = TRUE
        ),
        min_similarity = min(
          pair_df$similarity,
          na.rm = TRUE
        ),
        stringsAsFactors = FALSE
      )
    }
  )

  clique_df <- dplyr::bind_rows(clique_df)

  # ============================================================
  # OUTPUT
  # ============================================================

  list(
    graph = g,
    edge_table = edge_df,
    connected_groups = connected_groups,
    cliques = clique_df
  )
}
