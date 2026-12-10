if (!exists("quad_tail", mode = "function")) library(quadTail)

log_exp_pair <- function(q, a, b) {
    d <- (b - a) / b
    ramp <- -expm1(-(q / (2 * a)) * d)
    -q / (2 * b) + log1p((a / b) * ramp / d)
}

support <- quad_tail(c(-Inf, -1, 0, Inf), 3)
stopifnot(identical(support$log_lower, c(0, 0, 0, -Inf)),
          identical(support$log_lower, support$log_upper),
          all(support$tolerance_met), all(support$terms == 0))
empty <- quad_tail(numeric(), 1)
stopifnot(nrow(empty) == 0L, identical(names(empty), names(support)))

q <- c(1, 15, 120, 600, 6000)
expected <- stats::pchisq(q / 3, 3.5, lower.tail = FALSE, log.p = TRUE)
equal <- quad_tail(q, c(3, 3), c(1, 2.5))
stopifnot(isTRUE(all.equal(equal$log_lower, expected, tolerance = 1e-13)),
          identical(equal$log_lower, equal$log_upper),
          all(equal$status == "exact"))

ref <- log_exp_pair(q, 2.9, 3)
for (rule in c("joint", "mass", "ratio")) {
    fit <- quad_tail(q, c(2.9, 3), 2, method = rule)
    stopifnot(all(fit$log_lower <= ref + 2e-12),
              all(fit$log_upper >= ref - 2e-12),
              all(abs(expm1(fit$log_lower - ref)) <= 1.01e-8),
              all(fit$tolerance_met), all(fit$status == "converged"),
              all(fit$log_relative_bound <= log(1e-8)),
              is.finite(fit$log_lower[5]), exp(fit$log_lower[5]) == 0)
}
joint <- quad_tail(600, c(2.9, 3), 2)
mass <- quad_tail(600, c(2.9, 3), 2, method = "mass")
ratio <- quad_tail(600, c(2.9, 3), 2, method = "ratio")
stopifnot(joint$terms < mass$terms, ratio$terms < mass$terms)

limited <- quad_tail(600, c(2.9, 3), 2, max_terms = 4)
stopifnot(!limited$tolerance_met, limited$status == "term_limit",
          limited$terms == 4, limited$log_lower < ref[4],
          limited$log_upper >= ref[4])

w <- c(1, 3, 2, 2)
df <- c(2, 1, 4, 3)
q <- c(40, 86, 12, 86)
fit <- quad_tail(q, w, df)
rescaled <- quad_tail(10 * q, w[c(4, 1, 3, 2)] * 10, df[c(4, 1, 3, 2)])
stopifnot(isTRUE(all.equal(fit$log_lower, rescaled$log_lower,
                           tolerance = 5e-13)),
          all(fit$tolerance_met), identical(fit$log_lower[2], fit$log_lower[4]),
          identical(fit$q, q))
for (i in seq_along(q)) {
    stopifnot(isTRUE(all.equal(fit[i, ], quad_tail(q[i], w, df),
                              check.attributes = FALSE)))
}

# Compare a non-equal Gaussian ellipse with independent polar quadrature.
q <- c(3, 150, 2400)
polar <- vapply(q, function(x) {
    f <- function(t) exp(-x * (3 - (1 + 2 * sin(t)^2)) /
                         (6 * (1 + 2 * sin(t)^2)))
    -x / 6 + log(2 / pi * stats::integrate(f, 0, pi / 2, rel.tol = 1e-12)$value)
}, 0)
ellipse <- quad_tail(q, c(1, 3))
stopifnot(all(ellipse$tolerance_met), all(ellipse$log_lower <= polar + 2e-12),
          all(ellipse$log_upper >= polar - 2e-12))

# A highly spread spectrum stops at the cap. The interval then comes from
# the two larger weights and stays inside the series interval.
wide <- quad_tail(40, c(1e-6, 0.4, 1), c(1, 2, 1), max_terms = 128)
larger <- quad_tail(40, c(0.4, 1), c(2, 1), max_terms = 128)
stopifnot(wide$status == "split", !wide$tolerance_met, larger$tolerance_met,
          wide$log_lower == larger$log_lower, wide$log_upper > wide$log_lower,
          wide$log_upper - wide$log_lower < 1e-4, wide$terms > 128)
outside <- quad_tail(c(-1, 1, Inf), c(1e-300, 1e300))
stopifnot(identical(outside$status, c("exact", "split", "exact")),
          outside$log_lower[c(1, 3)] == c(0, -Inf), outside$log_lower[2] < 0,
          identical(outside$log_upper, c(0, 0, -Inf)))

# Avoid overflow or underflow when weights and thresholds share extreme units.
tiny <- .Machine$double.xmin * .Machine$double.eps
small_normal <- .Machine$double.xmin
stopifnot(isTRUE(all.equal(quad_tail(small_normal, small_normal, 2)$log_lower, -0.5)),
          isTRUE(all.equal(quad_tail(1e308, 1e308, 2)$log_lower, -0.5)))

fails <- function(expr) inherits(try(force(expr), silent = TRUE), "try-error")
stopifnot(fails(quad_tail(NA_real_, 1)), fails(quad_tail(NaN, 1)),
          fails(quad_tail(matrix(1), 1)), fails(quad_tail("1", 1)),
          fails(quad_tail(1, numeric())), fails(quad_tail(1, 0)),
          fails(quad_tail(1, c(1, -2))), fails(quad_tail(1, Inf)),
          fails(quad_tail(1, c(1, 2, 3), c(1, 2))), fails(quad_tail(1, 1, 0)),
          fails(quad_tail(1, 1, rel_tol = 0)), fails(quad_tail(1, 1, rel_tol = 1)),
          fails(quad_tail(1, 1, max_terms = 1.5)),
          fails(quad_tail(1, 1, max_terms = 0)), fails(quad_tail(1, 1, method = "other")))

# A positive normalized threshold below the numeric range is not at support.
below_range <- quad_tail(tiny, 1e308, df = 1e-20)
stopifnot(below_range$status == "numeric_limit", !below_range$tolerance_met,
          below_range$log_lower == -Inf, below_range$log_upper == 0)

# Extreme normalization can move the input by a substantial fraction of a
# gamma standard deviation, or lose most digits in a subnormal argument.
limit_cases <- list(
    list(q = 5 * 2^123 + 2^75, weights = 1.25, df = 2^125 + 3 * 2^73),
    list(q = 2^-1074, weights = 0.75, df = 0.001),
    list(q = 3 * 2^-53, weights = c(1, 1.1) * 2^1022, df = 0.001)
)
for (case in limit_cases) {
    ans <- do.call(quad_tail, case)
    stopifnot(identical(ans$status, "numeric_limit"), !ans$tolerance_met,
              ans$log_lower == -Inf, ans$log_upper == 0, ans$terms == 0)
}

# Only the unsupported rows of a vector are flagged.
upper <- 2^26
edge <- quad_tail(c(0, 0.25, upper - 2^-27, upper, Inf), 0.5, df = 2)
stopifnot(identical(edge$status, c("exact", "exact", "exact", "numeric_limit", "exact")),
          edge$log_lower[3] == -(upper - 2^-27))

small_shape <- quad_tail(c(0, 1, Inf), 1, df = 3 * tiny)
stopifnot(identical(small_shape$status, c("exact", "numeric_limit", "exact")))

# Subnormal inputs can already have lost digits before normalization.
subnormal_inputs <- quad_tail(c(0, 7e-324, Inf), 1e-323, df = 2)
subnormal_threshold <- quad_tail(c(7e-324, .Machine$double.xmin), .Machine$double.xmin, df = 2)
subnormal_weight <- quad_tail(0.7, c(1e-323, 1), df = 2)
stopifnot("subnormal inputs leave the tail unresolved" =
              identical(subnormal_inputs$status, c("exact", "numeric_limit", "exact")),
          !subnormal_inputs$tolerance_met[2], subnormal_inputs$log_lower[2] == -Inf,
          subnormal_inputs$log_upper[2] == 0,
          identical(subnormal_threshold$status, c("numeric_limit", "exact")),
          subnormal_weight$status == "numeric_limit", !subnormal_weight$tolerance_met,
          quad_tail(0.7, 1, df = 2)$log_lower == -0.35)
