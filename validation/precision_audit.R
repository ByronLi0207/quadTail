# Capture the exact binary64 inputs and output of the installed package.
library(quadTail)
source("validation/common.R")
source(system.file("examples", "decision-rule.R", package = "quadTail", mustWork = TRUE))

point <- function(id, q, weights, alpha = NA_real_, log_alpha = NA_real_, method = "joint") {
    computed <- quad_tail(q, weights, 2, method = method)
    decision <- if (is.na(alpha)) interval_decision(computed, log_alpha = log_alpha) else
        interval_decision(computed, alpha = alpha)
    data.frame(id = id, weight1 = weights[1L], weight2 = weights[2L], method = method,
               alpha = alpha, log_alpha = log_alpha, computed, decision = decision)
}

rows <- rbind(
    point("chi_square_2_boundary", 5.991464547107982, 1, alpha = 0.05),
    point("scaled_exponential_boundary", 4, 0.5, alpha = 0.01831563888873418),
    point("non_dyadic_normalization", 0.3, 1.1, log_alpha = -1),
    point("log_alpha_below_probability_range", 6000, c(2.9, 3), log_alpha = -400 * log(10)),
    point("near_normalization_limit", 2 * pi * (2^26 - 1), c(pi, pi * (1 + 2^-20)),
          log_alpha = -67108785.137117426, method = "ratio")
)
write_numeric_csv(rows, "validation/precision_cases.csv")
