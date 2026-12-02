# Lightweight regressions for the shared Longley decision rule.
source("inst/examples/decision-rule.R")
source("validation/decision_helpers.R")

alpha <- 0.05
cutoff <- log(alpha)
enclosure <- function(lo, hi, status = "converged") {
    data.frame(log_lower = lo, log_upper = hi, status = status)
}
stopifnot(
    interval_decision(enclosure(cutoff, cutoff), alpha) == "reject",
    interval_decision(enclosure(cutoff - 1, cutoff), alpha) == "reject",
    interval_decision(enclosure(cutoff, cutoff + 1), alpha) == "undecided",
    interval_decision(enclosure(cutoff + 1, cutoff + 2), alpha) == "do_not_reject",
    interval_decision(enclosure(cutoff - 2, cutoff - 1, "numeric_limit"), alpha) == "undecided"
)

point <- function(p, status = "fault_0", abs_tol = 1e-12) {
    data.frame(log_estimate = log(p), status = status, requested_abs_tol = abs_tol)
}
stopifnot(
    external_decision(point(0, "fault_0_zero"), 1e-43)$basis == "numeric_zero",
    external_decision(point(1.88e-15), 1e-43)$basis == "estimate_below_absolute_target",
    external_decision(point(0.04, "fault_1"), alpha)$basis == "unreliable_exit",
    external_decision(point(0.04, abs_tol = NA), alpha)$decision == "undecided",
    external_decision(point(alpha), alpha)$basis == "target_overlaps_cutoff",
    external_decision(point(0.01), alpha)$decision == "estimated_reject",
    external_decision(point(0.50), alpha)$decision == "estimated_do_not_reject"
)

if (requireNamespace("CompQuadForm", quietly = TRUE)) {
    # A zero with fault 0 would reverse the independent decision at 1e-43.
    d <- CompQuadForm::davies(600, c(2.9, 3), h = c(2, 2), acc = 1e-12, lim = 100000)
    cutoff <- 1e-43
    ref <- exp(-600 / 6) * (3 - 2.9 * exp(-600 / 5.8 + 600 / 6)) / (3 - 2.9)
    stopifnot(d$Qq == 0, d$ifault == 0, ref > cutoff,
              external_decision(point(d$Qq, "fault_0_zero"), cutoff)$decision == "undecided")
}
cat("Decision regressions passed.\n")
