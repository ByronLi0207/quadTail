\name{quad_tail}
\alias{quad_tail}
\title{Evaluate a weighted chi-square log upper tail with a truncation bound}
\usage{
quad_tail(q, weights, df = 1, rel_tol = 1e-8, max_terms = 5000L,
          method = c("joint", "mass", "ratio", "ratio_tight"))
}
\arguments{
  \item{q}{Numeric vector of thresholds without missing values. Infinite
  thresholds and a vector of length zero are supported.}
  \item{weights}{Non-empty numeric vector of finite, strictly positive
  weights. Identical weights are pooled.}
  \item{df}{One finite positive degrees-of-freedom parameter for all weights,
  or one per weight. Fractional values are supported.}
  \item{rel_tol}{Requested relative truncation bound, strictly between zero
  and one.}
  \item{max_terms}{Positive integer smaller than
  \code{.Machine$integer.max}. The maximum number of included mixture
  terms per series evaluation. A split can use several evaluations at
  one threshold, so its reported term count can exceed this limit.}
  \item{method}{Stopping rule. \code{"joint"} uses the threshold and
  omitted count in a joint exponential bound and takes the minimum with
  \code{"mass"}. \code{"mass"} bounds the omitted mixture mass, using
  its beta-function expression for one active scale and an exponential
  count bound otherwise. \code{"ratio"} takes the minimum of the mass
  bound and a geometric bound from adjacent tail terms, when available.
  The latter uses up to four terms from integration by parts of the gamma
  survival integral. \code{"ratio_tight"} also tries the consecutive
  survival-term ratio when each active mixing shape is at least one
  and unit shape increments remain distinguishable in binary64.
  Positive real degrees of freedom are supported. Otherwise it uses
  the four-term rule.}
}
\description{
  Evaluate \eqn{P(Q > q)} for a positive weighted sum of independent
  central chi-square variables. Return a log-space interval derived from
  an exact-arithmetic bound on the omitted terms of a positive gamma
  mixture.
}
\details{
  The function adds the component survival probabilities in log space.
  The coefficients are generated as needed and shared across thresholds
  in a single call. Geometrically spaced checkpoints limit the cost of
  evaluating bounds after the initial terms. The ratio rule may also
  compute the first omitted coefficient and its gamma survival
  probability to form its bound. The tight variant can evaluate the first
  two omitted terms when the log-concavity conditions hold.

  Where the first gamma component has less than half of its mass below
  the normalized threshold, the upper tail exceeds one half. The function
  then also accumulates the lower-tail series with the same coefficients
  and bounds its omitted part by the omitted mass times the next gamma
  distribution function. The reported interval is the intersection of the
  two intervals. A tail within \eqn{10^{-20}} of one is resolved this way,
  where one minus a partial sum of upper-tail terms is not.

  A status of \code{"converged"} reports that the computed relative
  truncation bound meets \code{rel_tol}. A status of \code{"term_limit"}
  returns the interval at the final budget. \code{"exact"} indicates
  that no series truncation was required, as for equal weights or
  thresholds outside the positive finite support. \code{"numeric_limit"}
  marks a scaling outside the supported numerical domain or a failure to
  evaluate a log term. Positive finite thresholds and weights must be
  normal doubles. If either would be subnormal, rescale the threshold
  and all weights together to normal values before converting them to
  doubles. The normalized threshold \eqn{q/(2\min_i w_i)} must be a normal
  double below \eqn{2^{26}} on binary64. Component half-degrees of freedom
  and ratios of the smallest weight to other weights also have to be normal.
  The total shape must be finite. These guards limit precision loss from
  subnormal scaling and coarse input spacing before evaluating the mixture.
  When no terms are usable, it returns the trivial probability interval
  \eqn{[0,1]}.

  With normal input thresholds, weights and half-degrees of freedom, a row
  left at \code{"term_limit"} or \code{"numeric_limit"} gets a second pair
  of bounds when the smallest weight \eqn{b} is at most one sixteenth of
  the next one. Write \eqn{Q = bX + R}, with \eqn{R} the part
  with the larger weights. Then
  \eqn{P(R > q) \le P(Q > q) \le P(R > q - t) + P(bX > t)} for
  \eqn{0 < t < q}, and both sides need the shorter series for \eqn{R} only.
  Two values of \eqn{t} are tried. If either bound improves on the series
  interval the status becomes \code{"split"}, and \code{tolerance_met}
  reports whether the final width meets \code{rel_tol}. The rule applies
  again to \eqn{R}, up to three levels. Finite thresholds at or below zero
  give probability one, as does \code{-Inf}. The threshold \code{Inf} gives
  probability zero.

  The primary interval and \code{tolerance_met} describe truncation.
  The return value additionally contains a widened interval and a
  precision flag for near-threshold decisions. The widening combines
  a normalization allowance with a spacing reserve. For exact support
  values and the one-weight, two-degrees-of-freedom case in binary64
  round-to-nearest, the widened interval bounds the mathematical log tail.
  In the general case, the reserve is diagnostic. It supplies no
  error bound for coefficient recurrence, gamma tail evaluation or tilting.
  The installed example abstains when the result is not certified.
  The optional Arb verifier in the source repository can independently
  enclose a mixture tail and compare it with a cutoff.
  Extreme weight ratios can require a large term budget. With multiple active scales the
  coefficient recurrence uses quadratic time in the number of terms.
}
\value{
  A data frame with one row per element of \code{q}, in input order.
  \describe{
    \item{\code{q}}{The original threshold.}
    \item{\code{log_lower}}{Natural log of the sum of included terms.}
    \item{\code{log_upper}}{Natural log of the partial sum plus the
    remainder bound, capped at zero. If this evaluation rounds to the
    lower endpoint despite a positive bound and negative log tail, the
    upper endpoint is widened to display positive width.}
    \item{\code{log_remainder_bound}}{Natural log of the absolute
    truncation bound.}
    \item{\code{log_relative_bound}}{Natural log of the absolute bound
    divided by the partial sum. \code{-Inf} denotes zero omitted error
    for a series-free result. \code{Inf} denotes an unavailable bound.}
    \item{\code{terms}}{Number of included gamma terms. This is one for
    an equal-weight evaluation and zero for exact support values. For a
    \code{"split"} row it is the total over the series evaluations behind
    the two reported endpoints.}
    \item{\code{tolerance_met}}{Whether the truncation criterion was met
    or no series was required.}
    \item{\code{status}}{One of \code{"converged"}, \code{"term_limit"},
    \code{"exact"}, \code{"split"} and \code{"numeric_limit"}.}
    \item{\code{roundoff_guard}}{Additive reserve in natural-log units.
    Zero for exact support and \code{Inf} when a numerical result is
    unavailable. For a series it includes an estimate of the accumulated
    rounding in the coefficients: four times the measured defect of their
    total from one, where the omitted mass is small enough to show it, and
    otherwise a multiple of machine epsilon that grows with the number of
    terms and the size of the log coefficients. It is a diagnostic in the
    general case.}
    \item{\code{precision_limited}}{Whether the reserve is at least as
    large as \code{log1p(rel_tol)} or the numerical result is unavailable.
    This flag is separate from the truncation status.}
    \item{\code{log_guard_lower}, \code{log_guard_upper}}{The log endpoints
    after subtracting and adding the reserve, with the upper endpoint
    capped at zero.}
    \item{\code{roundoff_certified}}{Whether the guarded interval is
    justified by exact support or the exponential formula with a
    binary64 normalization enclosure.}
  }
}
\references{
  Ruben, H. (1962). Probability Content of Regions Under Spherical
  Normal Distributions, IV. \emph{The Annals of Mathematical Statistics},
  33(2), 542--570. \doi{10.1214/aoms/1177704580}.
}
\examples{
w <- c(2.9, 3)
quad_tail(c(15, 600, 6000), w, df = 2)

# Stop with a usable but wide interval if the budget is small.
quad_tail(600, w, df = 2, max_terms = 4)

# A tail close to one, and a smallest weight far below the others.
quad_tail(1e-10, c(1, 500), df = 2)
quad_tail(1000, c(1, 100, 10000), df = 2)

# Beyond the normalization range the status reports a numeric limit.
quad_tail(c(1, 2^26), weights = 0.5, df = 2)

# Compare two stopping rules in the same mixture.
quad_tail(600, w, df = 2, method = "mass")$terms
quad_tail(600, w, df = 2, method = "ratio")$terms
quad_tail(600, w, df = 2, method = "ratio_tight")$terms
quad_tail(1, 0.5, df = 2)[, c("log_guard_lower", "log_guard_upper", "roundoff_certified")]
}
