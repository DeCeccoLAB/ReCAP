#' Create a Named Color Palette for Categorical Features
#'
#' Generates a reproducible named color palette for a set of categorical
#' features, such as cell types or spatial niches.
#'
#' @param features Character vector containing feature names.
#' @param palette Character. Name of the HCL palette passed to
#'   \code{\link[grDevices]{hcl.colors}}. Default is \code{"Dark 3"}.
#'
#' @return A named character vector mapping each feature to a unique
#' hexadecimal color.
#'
#' @details
#' Duplicate and missing feature names are removed before palette generation.
#' Colors are generated using \code{\link[grDevices]{hcl.colors}}, producing a
#' reusable palette that ensures consistent coloring of biological features
#' across multiple visualizations.
#'
#' @examples
#' cols <- make_feature_palette(
#'   c("T cell", "B cell", "Macrophage", "Fibroblast")
#' )
#'
#' cols
#'
#'
#' @export
make_feature_palette <- function(features, palette = "Dark 3") {
  features <- sort(unique(as.character(features)))
  features <- features[!is.na(features)]

  cols <- grDevices::hcl.colors(
    n = length(features),
    palette = palette
  )

  stats::setNames(cols, features)
}


#' Create a Consistent Cell-Type Color Palette
#'
#' Extracts all unique cell types from a collection of spatial samples and
#' generates a named color palette for downstream visualization.
#'
#' @param samples Named list of spatial samples. Each sample must contain a
#'   column named \code{Cell_type}.
#' @param palette Character. Name of the HCL palette used to generate colors.
#'   Default is \code{"Dark 3"}.
#'
#' @return A named character vector mapping each cell type to a unique color.
#'
#' @details
#' This helper extracts all unique cell types present across the supplied
#' samples and generates a single palette that can be reused across multiple
#' plots to ensure consistent coloring of cell types.
#'
#' @keywords internal
get_celltype_palette <- function(samples, palette = "Dark 3") {
  cell_types <- unique(unlist(
    lapply(samples, function(df) df$Cell_type)
  ))

  make_feature_palette(cell_types, palette = palette)
}


#' Create a Consistent Niche Color Palette
#'
#' Extracts all unique niche labels from a collection of spatial samples and
#' generates a named color palette for downstream visualization.
#'
#' @param samples Named list of spatial samples. Each sample must contain a
#'   column named \code{niche}.
#' @param palette Character. Name of the HCL palette used to generate colors.
#'   Default is \code{"Set 2"}.
#'
#' @return A named character vector mapping each niche to a unique color.
#'
#' @details
#' This helper extracts all unique niche labels present across the supplied
#' samples and generates a single palette that can be reused across multiple
#' plots to ensure consistent coloring of niches.
#'
#' @keywords internal
get_niche_palette <- function(samples, palette = "Set 2") {
  niches <- unique(unlist(
    lapply(samples, function(df) df$niche)
  ))

  make_feature_palette(niches, palette = palette)
}



