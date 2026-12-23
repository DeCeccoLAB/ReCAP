#' Group Samples by User-Defined Labels
#'
#' Groups samples according to user-provided biological or clinical labels.
#'
#' @param sample_names Character vector containing the sample identifiers used
#'   in the analysis.
#' @param sample_labels Named character vector defining the group assignment of
#'   each sample. Vector names must correspond to sample identifiers and values
#'   represent group labels.
#'
#' @return A named list where each element corresponds to one group label and
#'   contains the sample identifiers assigned to that group.
#'
#' @details
#' This function is used in the supervised analysis workflow, where sample
#' groups are defined a priori rather than inferred from sample similarity.
#'
#' The function verifies that:
#' \itemize{
#'   \item \code{sample_labels} is a named vector;
#'   \item every sample listed in \code{sample_names} has a corresponding
#'   label.
#' }
#'
#'
#' @examples
#' sample_names <- c("S1", "S2", "S3", "S4")
#'
#' sample_labels <- c(
#'   S1 = "tumor",
#'   S2 = "tumor",
#'   S3 = "metastasis",
#'   S4 = "metastasis"
#' )
#'
#' groups <- group_samples_by_label(
#'   sample_names,
#'   sample_labels
#' )
#'
#' groups
#'
#' @export
group_samples_by_label <- function(sample_names, sample_labels) {

  if (is.null(names(sample_labels))) {
    stop("sample_labels must be a named vector.")
  }

  missing_samples <- setdiff(sample_names, names(sample_labels))

  if (length(missing_samples) > 0) {
    stop(
      "Missing labels for: ",
      paste(missing_samples, collapse = ", ")
    )
  }

  sample_labels <- sample_labels[sample_names]

  groups <- split(sample_names, sample_labels)

  groups
}
