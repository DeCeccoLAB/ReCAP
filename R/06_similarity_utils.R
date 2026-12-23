#' Jensen-Shannon Similarity
#'
#' Computes the Jensen-Shannon similarity between two probability
#' distributions.
#'
#' @param p Numeric vector representing a probability distribution.
#' @param q Numeric vector representing a probability distribution.
#'
#' @return A numeric value between 0 and 1, where 1 indicates identical
#'   distributions and values closer to 0 indicate increasingly different
#'   distributions. Returns \code{NA_real_} if either input contains missing
#'   values.
#'
#' @details
#' The Jensen-Shannon similarity is derived from the Jensen-Shannon divergence:
#'
#' \deqn{
#' JS(p, q) =
#' \frac{1}{2} KL(p || m) + \frac{1}{2} KL(q || m)
#' }
#'
#' where:
#'
#' \deqn{
#' m = \frac{p + q}{2}
#' }
#'
#' The similarity is defined as:
#'
#' \deqn{
#' 1 - \sqrt{JS(p, q)}
#' }
#'
#' The Jensen-Shannon divergence is symmetric and finite for probability
#' distributions, making it suitable for comparing compositional vectors.
#'
#' Input vectors should be non-negative and normalized to sum to one.
#'
#' @examples
#' p <- c(A = 0.5, B = 0.5)
#' q <- c(A = 0.8, B = 0.2)
#'
#' js_similarity(p, q)
#'
#' @export
js_similarity <- function(p, q) {

  if (!is.numeric(p) || !is.numeric(q)) {
    stop("p and q must be numeric vectors")
  }

  if (length(p) != length(q)) {
    stop("p and q must have the same length")
  }

  if (any(is.na(p)) || any(is.na(q))) {
    return(NA_real_)
  }

  if (any(p < 0) || any(q < 0)) {
    stop("p and q must contain non-negative values")
  }

  if (sum(p) <= 0 || sum(q) <= 0) {
    stop("p and q must each have a positive sum")
  }

  p <- p / sum(p)
  q <- q / sum(q)

  m <- (p + q) / 2

  kl <- function(x, y) {
    sum(ifelse(
      x == 0,
      0,
      x * log(x / y)
    ))
  }

  js <- (kl(p, m) + kl(q, m)) / 2

  1 - sqrt(js)
}
