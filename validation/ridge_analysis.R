library(quadTail)
source("validation/common.R")
source("validation/decision_helpers.R")
source("validation/ridge_model.R")
source(system.file("examples", "decision-rule.R", package = "quadTail", mustWork = TRUE),
       local = TRUE)

inputs <- read.csv("validation/ridge_inputs.csv")
observed_q <- unique(inputs$observed_q)
weights <- inputs$weight
df <- inputs$df
stopifnot(length(observed_q) == 1L, all(df == 1))

alphas <- c(0.05, 0.01)
critical_values <- lapply(alphas, function(alpha) {
    eval <- function(q) quad_tail(q, weights, df)
    critical <- stats::uniroot(function(q) eval(q)$log_upper - log(alpha),
                              c(1, 40), tol = 1e-11)$root
    at_critical <- eval(critical)
    stopifnot(at_critical$tolerance_met, abs(at_critical$log_upper - log(alpha)) < 1e-9)
    at_critical
})

# Reproduce the pilot's independent weighted chi-square draws.
nsim <- 200000L
seed <- 58013L
set.seed(seed, kind = "Mersenne-Twister", normal.kind = "Inversion",
         sample.kind = "Rejection")
simulated <- numeric(nsim)
for (w in weights) simulated <- simulated + w * stats::rchisq(nsim, df = 1)
calibration <- do.call(rbind, Map(function(alpha, at_critical) {
    data.frame(
        alpha = alpha, q_critical = at_critical$q, seed = seed, nsim = nsim,
        calibration_summary(sum(simulated > at_critical$q), nsim, alpha),
        critical_log_lower = at_critical$log_lower, critical_log_upper = at_critical$log_upper,
        critical_terms = at_critical$terms, critical_status = at_critical$status
    )
}, alphas, critical_values))
write_numeric_csv(calibration, "validation/ridge_calibration.csv")

# Generate response vectors, center them and project them through the fixed
# design. Compare the scores against the dense quadratic before evaluating the
# package and its actual guarded decision helper on every simulated response.
model <- ridge_model()
nsim_response <- 12000L
seed_response <- 904231L
intercept <- 23
set.seed(seed_response, kind = "Mersenne-Twister", normal.kind = "Inversion",
         sample.kind = "Rejection")
responses <- intercept + model$sigma * matrix(
    stats::rnorm(nrow(model$design) * nsim_response), nrow = nrow(model$design)
)
scores <- ridge_scores(responses, model)
distance <- max(abs(scores$projected - scores$matrix_form))
stopifnot(distance <= 2e-11,
          abs(ridge_scores(model$response, model)$projected - observed_q) <= 2e-11)
response_tails <- quad_tail(scores$projected, model$weight)
stopifnot(all(response_tails$tolerance_met))
response_calibration <- do.call(rbind, Map(function(alpha, at_critical) {
    decisions <- vapply(seq_len(nsim_response), function(i) {
        interval_decision(response_tails[i, ], alpha = alpha)
    }, "")
    rejected <- decisions == "reject"
    unresolved <- decisions == "undecided"
    disagreement <- (rejected != (scores$matrix_form > at_critical$q)) & !unresolved
    away <- abs(scores$matrix_form - at_critical$q) > 2e-8
    stopifnot(!any(disagreement & away))
    data.frame(
        alpha = alpha, q_critical = at_critical$q, seed = seed_response, nsim = nsim_response,
        simulated_intercept = intercept, known_sigma = model$sigma,
        calibration_summary(sum(rejected), nsim_response, alpha),
        do_not_reject = sum(decisions == "do_not_reject"), undecided = sum(unresolved),
        max_quadratic_difference = distance,
        cutoff_disagreements_outside_q_margin = sum(disagreement & away)
    )
}, alphas, critical_values))
write_numeric_csv(response_calibration, "validation/ridge_response_calibration.csv")

# The ordinary decision uses 5%. The second cutoff is a sensitivity exercise
# for unusually stringent multiplicity, rather than a claim about this dataset.
decision_alphas <- c(0.05, 1e-36)
caps <- c(4L, 1000L)
native_results <- lapply(caps, function(cap) {
    quad_tail(observed_q, weights, df, max_terms = cap)
})
stopifnot(interval_decision(native_results[[1L]], 1e-36) == "undecided",
          interval_decision(native_results[[2L]], 1e-36) == "reject",
          !native_results[[1L]]$tolerance_met, native_results[[2L]]$tolerance_met)
accuracy <- read.csv("validation/accuracy.csv")
comparison <- accuracy[accuracy$case == "ridge_observed" &
                       !accuracy$method %in% c("joint", "mass", "ratio", "ratio_tight"), ]
reference <- unique(comparison$log_reference)
stopifnot(length(reference) == 1L, is.finite(reference))

decisions <- do.call(rbind, lapply(decision_alphas, function(alpha) {
    internal <- do.call(rbind, Map(function(cap, answer) data.frame(
        alpha = alpha, q = observed_q, method = "joint", max_terms = cap,
        log_estimate = answer$log_lower, log_lower = answer$log_lower,
        log_upper = answer$log_upper, terms = answer$terms,
        log_guard_lower = answer$log_guard_lower, log_guard_upper = answer$log_guard_upper,
        tolerance_met = answer$tolerance_met, status = answer$status,
        requested_abs_tol = NA_real_, decision_basis = "truncation_interval",
        decision = interval_decision(answer, alpha)
    ), caps, native_results))

    independent <- data.frame(
        alpha = alpha, q = observed_q, method = "independent_reference", max_terms = NA_integer_,
        log_estimate = reference, log_lower = NA_real_, log_upper = NA_real_,
        log_guard_lower = NA_real_, log_guard_upper = NA_real_,
        terms = NA_integer_, tolerance_met = NA, status = "precision_rerun_agrees",
        requested_abs_tol = NA_real_, decision_basis = "reference_comparison",
        decision = if (reference <= log(alpha)) "reject" else "do_not_reject"
    )
    assessment <- lapply(seq_len(nrow(comparison)),
                         function(i) external_decision(comparison[i, ], alpha))
    external <- data.frame(
        alpha = alpha, q = observed_q, method = comparison$method, max_terms = NA_integer_,
        log_estimate = comparison$log_estimate, log_lower = NA_real_, log_upper = NA_real_,
        log_guard_lower = NA_real_, log_guard_upper = NA_real_,
        terms = NA_integer_, tolerance_met = NA, status = comparison$status,
        requested_abs_tol = comparison$requested_abs_tol,
        decision_basis = vapply(assessment, `[[`, "", "basis"),
        decision = vapply(assessment, `[[`, "", "decision")
    )
    rbind(internal, independent, external)
}))
write_numeric_csv(decisions, "validation/ridge_decisions.csv")

cat(sprintf("Longley observed q %.10f; independent log10 p %.8f\n",
            observed_q, reference / log(10)))
for (i in seq_len(nrow(calibration))) {
    row <- calibration[i, ]
    cat(sprintf("alpha %g: %d/%d rejections, MCSE %.5g, exact 95%% CI [%.5f, %.5f]\n",
                row$alpha, row$rejections, row$nsim, row$mc_se,
                row$binomial_ci_low, row$binomial_ci_high))
}
for (i in seq_len(nrow(response_calibration))) {
    row <- response_calibration[i, ]
    cat(sprintf("Gaussian responses at alpha %g: %d/%d rejected, %d undecided, MCSE %.5g\n",
                row$alpha, row$rejections, row$nsim, row$undecided, row$mc_se))
}
