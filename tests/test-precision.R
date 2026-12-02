if (!exists("quad_tail", mode = "function")) library(quadTail)
if (!exists("interval_decision", mode = "function")) {
    source(system.file("examples", "decision-rule.R", package = "quadTail", mustWork = TRUE))
}

# For these binary64 inputs, the closed-form probability exceeds alpha
# although the returned log p and log(alpha) can round to the same value.
close_to_alpha <- quad_tail(5.991464547107982, 1, 2)
close_to_alpha2 <- quad_tail(4, 0.5, 2)
stopifnot(interval_decision(close_to_alpha, alpha = 0.05) == "undecided",
          interval_decision(close_to_alpha2, alpha = 0.01831563888873418) == "undecided")

deep <- quad_tail(6000, c(2.9, 3), 2)
certified_deep <- quad_tail(6000, 3, 2)
stopifnot(exp(deep$log_lower) == 0,
          interval_decision(deep, log_alpha = -400 * log(10)) == "undecided",
          interval_decision(certified_deep, log_alpha = -400 * log(10)) == "reject",
          interval_decision(certified_deep, log_alpha = -450 * log(10)) == "do_not_reject",
          inherits(try(interval_decision(deep, alpha = 0), silent = TRUE), "try-error"),
          inherits(try(interval_decision(deep, alpha = 0.1, log_alpha = -3), silent = TRUE), "try-error"))

# The previous endpoints coincided despite nonzero omitted mass. The
# requested truncation target is now reported separately from resolution.
w <- c(pi, pi * (1 + 2^-20))
q <- 2 * pi * (2^26 - 1)
stress <- quad_tail(q, w, 2, method = "ratio")
stopifnot(stress$tolerance_met, stress$precision_limited, !stress$roundoff_certified,
          stress$log_upper > stress$log_lower, stress$log_remainder_bound > -Inf,
          stress$log_guard_lower < stress$log_lower,
          stress$log_guard_upper >= stress$log_upper,
          interval_decision(stress, log_alpha = stress$log_lower) == "undecided")

# Exponential log survival is the negative of the normalized threshold.
exact <- quad_tail(c(0, 1, Inf), 0.5, 2)
ordinary <- quad_tail(10, c(1, 2), 2)
stopifnot(all(exact$roundoff_certified), exact$log_guard_upper[1] == 0,
          exact$log_guard_lower[3] == -Inf,
          exact$log_guard_lower[2] <= -1, exact$log_guard_upper[2] >= -1,
          interval_decision(exact[1, ], alpha = 1 - .Machine$double.neg.eps) == "do_not_reject",
          interval_decision(exact[3, ], alpha = 0.05) == "reject",
          !ordinary$roundoff_certified, !ordinary$precision_limited)

stopifnot(identical(quad_tail(600, c(2.9, 3), 2, method = "r"),
                    quad_tail(600, c(2.9, 3), 2, method = "ratio")))
