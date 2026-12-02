library(quadTail)
source("validation/common.R")
source("validation/decision_helpers.R")
source("validation/ridge_model.R")
source(system.file("examples", "decision-rule.R", package = "quadTail", mustWork = TRUE),
       local = TRUE)

model <- ridge_model()
inputs <- read.csv("validation/ridge_inputs.csv",
                   colClasses = c(weight_binary64 = "character", observed_q_binary64 = "character"))
observed_q <- unique(from_binary64(inputs$observed_q_binary64))
weights <- from_binary64(inputs$weight_binary64)
df <- inputs$df
stopifnot(length(observed_q) == 1L, all(df == 1), identical(weights, model$weight))

columns <- c(q_reference_binary64 = "character", q_reference_lower_binary64 = "character",
             q_reference_upper_binary64 = "character")
critical <- read.csv("validation/ridge_critical_references.csv", colClasses = columns)
critical$q <- from_binary64(critical$q_reference_binary64)
critical$lower <- from_binary64(critical$q_reference_lower_binary64)
critical$upper <- from_binary64(critical$q_reference_upper_binary64)
stopifnot(all(critical$lower < critical$q & critical$q < critical$upper))
at_reference <- quad_tail(critical$q, weights, df)

# The weighted-chi-square draw reproduces the pilot workload, with its
# decision thresholds determined by independent high-precision inversion.
nsim <- 200000L
seed <- 58013L
set.seed(seed, kind = "Mersenne-Twister", normal.kind = "Inversion",
         sample.kind = "Rejection")
simulated <- numeric(nsim)
for (w in weights) simulated <- simulated + w * stats::rchisq(nsim, df = 1)
calibration <- do.call(rbind, lapply(seq_len(nrow(critical)), function(i) {
    cut <- critical[i, ]
    count <- sum(simulated > cut$upper)
    data.frame(
        alpha = cut$alpha, q_critical = cut$q, seed = seed, nsim = nsim,
        calibration_summary(count, nsim, cut$alpha),
        critical_log_lower = at_reference$log_lower[i],
        critical_log_upper = at_reference$log_upper[i],
        critical_terms = at_reference$terms[i], critical_status = at_reference$status[i],
        decision_threshold_source = "independent_laplace_root",
        undecided = sum(simulated >= cut$lower & simulated <= cut$upper)
    )
}))
write_numeric_csv(calibration, "validation/ridge_calibration.csv")

# Generate centered Gaussian responses and compare quadratic score paths.
# The independent critical bracket supplies the validation decisions.
# The default package decision helper is evaluated as a separate check.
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
response_calibration <- do.call(rbind, lapply(seq_len(nrow(critical)), function(i) {
    cut <- critical[i, ]
    # A separate empirical score margin keeps computed statistics near a
    # critical point out of the independent decision comparison.
    score_margin <- max(distance, 128 * .Machine$double.eps * max(scores$matrix_form))
    rejected <- scores$matrix_form > cut$upper + score_margin
    accepted <- scores$matrix_form < cut$lower - score_margin
    default <- vapply(seq_len(nsim_response), function(j) {
        interval_decision(response_tails[j, ], alpha = cut$alpha)
    }, "")
    disagreements <- sum((default == "reject" & accepted) |
                         (default == "do_not_reject" & rejected))
    stopifnot(disagreements == 0)
    # The helper abstains without a certificate, so that count cannot fail.
    # Decide from the widened interval as well, and compare every such
    # decision with the independent bracket.
    log_cut <- binary64_log_cutoff(cut$alpha)
    widened <- ifelse(response_tails$log_guard_upper <= log_cut[1L], "reject",
                      ifelse(response_tails$log_guard_lower > log_cut[2L],
                             "do_not_reject", "undecided"))
    widened_disagreements <- sum((widened == "reject" & accepted) |
                                 (widened == "do_not_reject" & rejected))
    stopifnot(widened_disagreements == 0,
              sum(widened == "reject") == sum(rejected),
              sum(widened == "do_not_reject") == sum(accepted))
    data.frame(
        alpha = cut$alpha, q_critical = cut$q, seed = seed_response, nsim = nsim_response,
        simulated_intercept = intercept, known_sigma = model$sigma,
        calibration_summary(sum(rejected), nsim_response, cut$alpha),
        do_not_reject = sum(accepted), undecided = sum(!accepted & !rejected),
        max_quadratic_difference = distance, score_margin = score_margin,
        closest_score_to_critical_q = min(abs(scores$matrix_form - cut$q)),
        default_reject = sum(default == "reject"),
        default_do_not_reject = sum(default == "do_not_reject"),
        default_undecided = sum(default == "undecided"),
        default_disagreements = disagreements,
        widened_reject = sum(widened == "reject"),
        widened_do_not_reject = sum(widened == "do_not_reject"),
        widened_undecided = sum(widened == "undecided"),
        widened_disagreements = widened_disagreements
    )
}))
write_numeric_csv(response_calibration, "validation/ridge_response_calibration.csv")

# The ordinary decision uses 5%. The second cutoff is a sensitivity exercise
# for unusually stringent multiplicity, rather than a claim about this dataset.
decision_alphas <- c(0.05, 1e-36)
caps <- c(4L, 1000L)
native_results <- lapply(caps, function(cap) {
    quad_tail(observed_q, weights, df, max_terms = cap)
})
stopifnot(all(vapply(native_results, interval_decision, "", alpha = 1e-36) == "undecided"),
          !native_results[[1L]]$tolerance_met, native_results[[2L]]$tolerance_met)
accuracy <- read.csv("validation/accuracy.csv")
comparison <- accuracy[accuracy$case == "ridge_observed" &
                       !accuracy$method %in% native_methods, ]
reference <- unique(comparison$log_reference)
stopifnot(length(reference) == 1L, is.finite(reference))

decisions <- do.call(rbind, lapply(decision_alphas, function(alpha) {
    internal <- do.call(rbind, Map(function(cap, answer) data.frame(
        alpha = alpha, q = observed_q, method = "joint", max_terms = cap,
        log_estimate = answer$log_lower, log_lower = answer$log_lower,
        log_upper = answer$log_upper, terms = answer$terms,
        log_guard_lower = answer$log_guard_lower, log_guard_upper = answer$log_guard_upper,
        roundoff_certified = answer$roundoff_certified,
        tolerance_met = answer$tolerance_met, status = answer$status,
        requested_abs_tol = NA_real_, decision_basis = "requires_certified_endpoints",
        decision = interval_decision(answer, alpha)
    ), caps, native_results))

    independent <- data.frame(
        alpha = alpha, q = observed_q, method = "independent_reference", max_terms = NA_integer_,
        log_estimate = reference, log_lower = NA_real_, log_upper = NA_real_,
        log_guard_lower = NA_real_, log_guard_upper = NA_real_,
        roundoff_certified = NA,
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
        roundoff_certified = NA,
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
    cat(sprintf(paste0("Gaussian responses at alpha %g: independent %d/%d rejected, ",
                       "%d undecided, MCSE %.5g. Package default abstained %d times. ",
                       "Widened intervals: %d reject, %d do not reject, %d undecided, ",
                       "%d disagreements.\n"),
                row$alpha, row$rejections, row$nsim, row$undecided, row$mc_se,
                row$default_undecided, row$widened_reject, row$widened_do_not_reject,
                row$widened_undecided, row$widened_disagreements))
}
