library(quadTail)
source("validation/common.R")

inputs <- read.csv("validation/ridge_inputs.csv")
observed_q <- unique(inputs$observed_q)
weights <- inputs$weight
df <- inputs$df
stopifnot(length(observed_q) == 1L, all(df == 1))

# Evaluate null calibration under fixed predictors and known variance. Use the
# upper endpoint for the critical value; the simulation draws directly from
# the eigenspectrum of the Gaussian quadratic form.
alphas <- c(0.05, 0.01)
nsim <- 200000L
seed <- 58013L
set.seed(seed, kind = "Mersenne-Twister", normal.kind = "Inversion",
         sample.kind = "Rejection")
simulated <- numeric(nsim)
for (w in weights) simulated <- simulated + w * stats::rchisq(nsim, df = 1)
calibration <- do.call(rbind, lapply(alphas, function(alpha) {
    eval <- function(q) quad_tail(q, weights, df)
    critical <- stats::uniroot(function(q) eval(q)$log_upper - log(alpha),
                              c(1, 40), tol = 1e-11)$root
    at_critical <- eval(critical)
    count <- sum(simulated > critical)
    interval <- stats::binom.test(count, nsim)$conf.int
    rate <- count / nsim
    stopifnot(at_critical$tolerance_met, abs(at_critical$log_upper - log(alpha)) < 1e-9,
              interval[1L] <= alpha, alpha <= interval[2L])
    data.frame(
        alpha = alpha, q_critical = critical, seed = seed, nsim = nsim,
        rejections = count, rejection_rate = rate, mc_se = sqrt(rate * (1 - rate) / nsim),
        binomial_ci_low = interval[1L], binomial_ci_high = interval[2L],
        critical_log_lower = at_critical$log_lower, critical_log_upper = at_critical$log_upper,
        critical_terms = at_critical$terms, critical_status = at_critical$status
    )
}))
write_numeric_csv(calibration, "validation/ridge_calibration.csv")

# The ordinary decision uses 5%. The second cutoff is a sensitivity exercise
# for unusually stringent multiplicity, rather than a claim about this dataset.
native_decision <- function(result, alpha) {
    if (result$log_upper <= log(alpha)) return("reject")
    if (result$log_lower > log(alpha)) return("do_not_reject")
    "undecided"
}
decision_alphas <- c(0.05, 1e-36)
caps <- c(4L, 1000L)
native_results <- lapply(caps, function(cap) {
    quad_tail(observed_q, weights, df, max_terms = cap)
})
stopifnot(native_decision(native_results[[1L]], 1e-36) == "undecided",
          native_decision(native_results[[2L]], 1e-36) == "reject",
          !native_results[[1L]]$tolerance_met, native_results[[2L]]$tolerance_met)
accuracy <- read.csv("validation/accuracy.csv")
comparison <- accuracy[accuracy$case == "ridge_observed" &
                       !accuracy$method %in% c("joint", "mass", "ratio"), ]
reference <- unique(comparison$log_reference)
stopifnot(length(reference) == 1L, is.finite(reference))

decisions <- do.call(rbind, lapply(decision_alphas, function(alpha) {
    internal <- do.call(rbind, Map(function(cap, answer) data.frame(
        alpha = alpha, q = observed_q, method = "joint", max_terms = cap,
        log_estimate = answer$log_lower, log_lower = answer$log_lower,
        log_upper = answer$log_upper, terms = answer$terms,
        tolerance_met = answer$tolerance_met, status = answer$status,
        decision_rule = "interval", decision = native_decision(answer, alpha)
    ), caps, native_results))

    compare <- rbind(
        data.frame(method = "independent_reference", log_estimate = reference,
                   status = "precision_rerun_agrees"),
        comparison[c("method", "log_estimate", "status")]
    )
    external <- data.frame(
        alpha = alpha, q = observed_q, method = compare$method, max_terms = NA_integer_,
        log_estimate = compare$log_estimate, log_lower = NA_real_, log_upper = NA_real_,
        terms = NA_integer_, tolerance_met = NA, status = compare$status,
        decision_rule = "point_estimate",
        decision = ifelse(is.na(compare$log_estimate), "unavailable",
                          ifelse(compare$log_estimate <= log(alpha), "reject", "do_not_reject"))
    )
    rbind(internal, external)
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
