#' Compute k-Nearest Neighbor Cell Neighborhoods
#'
#' Computes the cell-type composition of local spatial neighborhoods using
#' k-nearest neighbors.
#'
#' @param df Data frame containing spatial cell data. Must include
#'   \code{Cell_xcoord}, \code{Cell_ycoord}, and \code{Cell_type}.
#' @param k Integer. Number of nearest neighbors to include.
#'
#' @return A list of named numeric vectors. Each vector contains the relative
#'   abundance of cell types in the neighborhood of one cell.
#'
#' @details
#' For each cell, the function identifies the \code{k} nearest spatial
#' neighbors using Euclidean distance and computes cell-type proportions in
#' the local neighborhood. The focal cell itself is also included in the
#' composition.
#'
#' The value of \code{k} must be smaller than the number of cells in \code{df}.
#'
#' @examples
#' df <- data.frame(
#'   Cell_xcoord = c(1, 2, 3, 4),
#'   Cell_ycoord = c(1, 2, 1, 2),
#'   Cell_type = c("T_cell", "B_cell", "T_cell", "Macrophage")
#' )
#'
#' compute_knn_neighborhoods(df, k = 2)
#'
#'
#' @export
compute_knn_neighborhoods <- function(df, k = 20){

  required_cols <- c("Cell_xcoord", "Cell_ycoord", "Cell_type")

  missing <- setdiff(required_cols, colnames(df))
  if(length(missing) > 0){
    stop(paste("Missing columns:", paste(missing, collapse = ", ")))
  }

  if (!is.numeric(k) || length(k) != 1 || is.na(k) || k < 1) {
    stop("k must be a single positive integer")
  }

  k <- as.integer(k)

  if (k >= nrow(df)) {
    stop("k must be smaller than the number of cells in df")
  }

  coords <- as.matrix(df[, c("Cell_xcoord", "Cell_ycoord")])

  knn <- FNN::get.knn(coords, k = k)

  lapply(seq_len(nrow(knn$nn.index)), function(i){

    neighbors <- knn$nn.index[i, ]
    cells <- df[c(i, neighbors), ]

    counts <- table(cells$Cell_type)
    props <- counts / sum(counts)

    vec <- stats::setNames(as.numeric(props), names(props))
    vec
  })
}


#' Build Neighborhood Composition Matrix
#'
#' Builds a unified matrix of k-nearest neighbor cell-type compositions across
#' multiple samples.
#'
#' @param samples Named list of data frames. Each data frame must include
#'   \code{Cell_type}, \code{Cell_xcoord}, and \code{Cell_ycoord}.
#' @param k Integer. Number of nearest neighbors used to define local
#'   neighborhoods.
#'
#' @return A data frame containing one row per cell. Cell-type composition
#'   columns contain relative abundances, and metadata columns include:
#'   \describe{
#'     \item{\code{sample}}{Sample identifier.}
#'     \item{\code{cell_id}}{Cell index within each sample.}
#'   }
#'
#' @details
#' The function computes neighborhood compositions independently for each
#' sample, aligns all cell-type columns across samples, and fills absent
#' cell types with zero.
#'
#' The output is used as input for spatial niche clustering.
#'
#' @examples
#' samples <- list(
#'   sample1 = data.frame(
#'     Cell_xcoord = c(1, 2, 3, 4),
#'     Cell_ycoord = c(1, 2, 1, 2),
#'     Cell_type = c("T_cell", "B_cell", "T_cell", "Macrophage")
#'   ),
#'   sample2 = data.frame(
#'     Cell_xcoord = c(1, 2, 3, 4),
#'     Cell_ycoord = c(2, 1, 2, 1),
#'     Cell_type = c("B_cell", "B_cell", "T_cell", "Macrophage")
#'   )
#' )
#'
#' build_neighborhood_matrix(samples, k = 2)
#'
#'
#' @export
build_neighborhood_matrix <- function(samples, k = 20){

  if(is.null(names(samples))){
    stop("samples must be a named list")
  }

  all_types <- unique(unlist(lapply(samples, function(df) df$Cell_type)))

  results <- lapply(names(samples), function(sample_name){

    df <- samples[[sample_name]]

    neigh <- compute_knn_neighborhoods(df, k)

    mat <- t(sapply(neigh, function(v){

      vec <- stats::setNames(rep(0, length(all_types)), all_types)
      vec[names(v)] <- v
      vec
    }))

    df_out <- as.data.frame(mat)
    df_out$sample <- sample_name
    df_out$cell_id <- seq_len(nrow(df_out))

    df_out
  })

  dplyr::bind_rows(results)
}



#' Cluster Neighborhoods into Spatial Niches
#'
#' Performs k-means clustering on neighborhood composition vectors to define
#' spatial niches.
#'
#' @param neigh_df Data frame produced by \code{build_neighborhood_matrix()}.
#'   Must contain numeric composition columns and the metadata columns
#'   \code{sample} and \code{cell_id}.
#' @param k_clusters Integer. Number of clusters used to define niches.
#' @param seed Integer. Random seed used for reproducibility.
#'
#' @return The input data frame with an added \code{niche} column containing
#'   cluster assignments.
#'
#' @details
#' The function applies \code{\link[stats]{kmeans}} to the neighborhood
#' composition matrix. Each cluster represents a recurring local spatial
#' microenvironment, referred to as a niche.
#'
#' @examples
#' neigh_df <- data.frame(
#'   T_cell = c(0.8, 0.7, 0.1, 0.2),
#'   B_cell = c(0.2, 0.3, 0.9, 0.8),
#'   sample = c("s1", "s1", "s2", "s2"),
#'   cell_id = 1:4
#' )
#'
#' compute_niches(neigh_df, k_clusters = 2)
#'
#'
#' @export
compute_niches <- function(neigh_df, k_clusters = 8, seed = 1){

  if(is.null(neigh_df)){
    stop("neigh_df is NULL")
  }

  if (
    !is.numeric(k_clusters) ||
    length(k_clusters) != 1 ||
    is.na(k_clusters) ||
    k_clusters < 1
  ) {
    stop("k_clusters must be a single positive integer")
  }

  k_clusters <- as.integer(k_clusters)

  if (k_clusters > nrow(neigh_df)) {
    stop("k_clusters cannot exceed the number of neighborhoods")
  }

  set.seed(seed)

  composition_matrix <- neigh_df[, !(names(neigh_df) %in% c("sample", "cell_id"))]

  clusters <- stats::kmeans(composition_matrix, centers = k_clusters)

  neigh_df$niche <- clusters$cluster

  neigh_df
}


#' Attach Niche Assignments to Spatial Samples
#'
#' Merges spatial niche assignments back into the original sample-level cell
#' data.
#'
#' @param samples Named list of data frames containing spatial cell data.
#' @param neigh_df Data frame containing niche assignments. Must include
#'   \code{sample}, \code{cell_id}, and \code{niche}.
#'
#' @return A named list of data frames with an added \code{niche} column.
#'
#' @details
#' Cells are matched by sample name and within-sample cell index
#' (\code{cell_id}). This function is typically called after
#' \code{build_neighborhood_matrix()} and \code{compute_niches()}.
#'
#' @examples
#' samples <- list(
#'   sample1 = data.frame(
#'     Cell_xcoord = c(1, 2),
#'     Cell_ycoord = c(1, 2),
#'     Cell_type = c("T_cell", "B_cell")
#'   )
#' )
#'
#' neigh_df <- data.frame(
#'   sample = "sample1",
#'   cell_id = 1:2,
#'   niche = c(1, 2)
#' )
#'
#' sample_with_niche(samples, neigh_df)
#'
#'
#' @export
sample_with_niche <- function(samples, neigh_df){

  if(is.null(names(samples))){
    stop("samples must be a named list")
  }

  if(is.null(neigh_df)){
    stop("neigh_df is NULL")
  }

  lapply(names(samples), function(s){

    df <- samples[[s]]

    df$sample <- s
    df$cell_id <- seq_len(nrow(df))

    df2 <- dplyr::inner_join(
      df,
      neigh_df[, c("sample", "cell_id", "niche")],
      by = c("sample", "cell_id")
    )

    df2
  }) |>
    stats::setNames(names(samples))
}
