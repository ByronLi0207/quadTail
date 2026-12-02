# A fixed, known two-axis projection checks centering, scaling and orientation.
library(quadTail)
source("validation/ridge_model.R")
basis <- cbind(c(1, -1, 0, 0), c(0, 0, 1, -1)) / sqrt(2)
model <- list(basis = basis, weight = c(0.5, 0.75), sigma = 2)
first <- c(1, 5, 2, 8)
second <- c(3, 1, 4, 4)
q <- ridge_scores(cbind(first, first + 11, second), model)
expected <- c(4.375, 4.375, 0.25)
stopifnot(isTRUE(all.equal(unname(q$projected), expected, tolerance = 1e-13)),
          isTRUE(all.equal(unname(q$matrix_form), expected, tolerance = 1e-13)))

# Replay a specific null sample whose interval misses the nominal level.
# The calibration pipeline reports this outcome without failing.
weights <- ridge_model()$weight
critical <- stats::uniroot(
    function(q) quad_tail(q, weights)$log_upper - log(0.05), c(1, 40), tol = 1e-11
)$root
set.seed(6L, kind = "Mersenne-Twister", normal.kind = "Inversion",
         sample.kind = "Rejection")
draws <- numeric(5000L)
for (weight in weights) draws <- draws + weight * stats::rchisq(length(draws), 1)
row <- calibration_summary(sum(draws > critical), length(draws), 0.05)
stopifnot(!row$nominal_in_interval,
          row$rejections == 284,
          row$binomial_ci_low > 0.05,
          row$rejection_rate == 284 / 5000,
          row$mc_se == sqrt((284 / 5000) * (1 - 284 / 5000) / 5000))
cat("Ridge calibration regressions passed.\n")
