if (!exists("quad_tail", mode = "function")) library(quadTail)

# Independent hypoexponential survival for weights (1, 2, 4), df = 2.
log_reference <- function(q) {
    -q / 8 + log(8 / 3 - 2 * exp(-q / 8) + exp(-3 * q / 8) / 3)
}
for (case in list(c(6000, 2550), c(6010, 2540))) {
    q <- case[1L]
    cap <- case[2L]
    args <- list(q = q, weights = c(1, 2, 4), df = 2, max_terms = cap)
    tight <- do.call(quad_tail, c(args, method = "ratio_tight"))
    joint <- do.call(quad_tail, c(args, method = "joint"))
    four <- do.call(quad_tail, c(args, method = "ratio"))
    stopifnot(tight$tolerance_met, tight$terms <= cap,
              abs(expm1(tight$log_lower - log_reference(q))) <= 1e-8,
              tight$log_lower <= log_reference(q) + 2e-12,
              tight$log_upper >= log_reference(q) - 2e-12,
              !joint$tolerance_met, !four$tolerance_met)
}

# Independent convolution of a scale-2 Gamma and two exponentials
# of scales 4 and 8. Condition on the Gamma and tilt its finite integrals.
fractional_log_reference <- function(q, shape) {
    leading <- log(2) - q / 8 - shape * log(.75) +
        stats::pgamma(q * .75 / 2, shape, log.p = TRUE)
    subtraction <- -q / 4 - shape * log(.5) +
        stats::pgamma(q * .5 / 2, shape, log.p = TRUE)
    upper_gamma <- stats::pgamma(q / 2, shape, lower.tail = FALSE, log.p = TRUE)
    leading + log1p(exp(upper_gamma - leading) - exp(subtraction - leading))
}
for (first_df in c(2.01, 2.1)) {
    args <- list(q = 6000, weights = c(1, 2, 4),
                 df = c(first_df, 2, 2), max_terms = 2550)
    tight <- do.call(quad_tail, c(args, method = "ratio_tight"))
    joint <- do.call(quad_tail, c(args, method = "joint"))
    four <- do.call(quad_tail, c(args, method = "ratio"))
    reference <- fractional_log_reference(args$q, first_df / 2)
    stopifnot(tight$tolerance_met, tight$terms <= 2550,
              abs(expm1(tight$log_lower - reference)) <= 1e-8,
              tight$log_lower <= reference + 2e-12,
              tight$log_upper >= reference - 2e-12,
              !joint$tolerance_met, !four$tolerance_met)
}

# Here the active count shape itself is fractional. This reference is
# from beta-Gamma quadrature in validation/references.csv.
args <- list(q = 6000, weights = c(1.7, 3), df = c(.75, 3.25),
             max_terms = 927)
tight <- do.call(quad_tail, c(args, method = "ratio_tight"))
four <- do.call(quad_tail, c(args, method = "ratio"))
reference <- -995.25956757144395221
stopifnot(tight$tolerance_met, !four$tolerance_met,
          tight$log_lower <= reference + 2e-12,
          tight$log_upper >= reference - 2e-12)

# An active shape below one still uses the four-term rule.
args <- list(q = c(1, 150, 500), weights = c(1, 2), df = c(3, 1))
stopifnot(identical(do.call(quad_tail, c(args, method = "ratio_tight")),
                    do.call(quad_tail, c(args, method = "ratio"))))
