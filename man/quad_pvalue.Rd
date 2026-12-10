\name{quad_pvalue}
\alias{quad_pvalue}
\title{Upper-tail probability of a weighted chi-square sum}
\usage{
quad_pvalue(q, weights, df = 1, log.p = FALSE, ...)
}
\arguments{
  \item{q}{Numeric vector of observed values.}
  \item{weights}{Numeric vector of strictly positive weights.}
  \item{df}{Degrees of freedom, one value for all weights or one per weight.}
  \item{log.p}{If \code{TRUE}, return the natural log of the probability.
  Use this when the probability would underflow.}
  \item{...}{Further arguments passed to \code{\link{quad_tail}}, such as
  \code{rel_tol} and \code{max_terms}.}
}
\description{
  Return \eqn{P(Q > q)} for \eqn{Q = \sum_i w_i X_i} with independent
  \eqn{X_i \sim \chi^2_{\nu_i}}, as a plain numeric vector.
}
\details{
  This is a convenience wrapper around \code{\link{quad_tail}}. It returns
  the midpoint of the probability interval that \code{quad_tail} reports and
  warns if the relative truncation target was not met for some value of
  \code{q}. Call \code{quad_tail} directly to see the interval, stopping
  status, and \code{precision_limited} flag for floating-point precision.
  Thresholds with status \code{"numeric_limit"} warn and return \code{NA}
  on either scale.
}
\value{
  A numeric vector with one probability, or log probability, per element of
  \code{q}.
}
\examples{
# p-value of an observed statistic of 30
quad_pvalue(30, weights = c(3, 2, 1))

# far tail, on the log scale
quad_pvalue(6000, weights = c(2.9, 3), df = 2, log.p = TRUE)
}
