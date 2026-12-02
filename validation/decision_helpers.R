# External absolute targets are requested accuracies. A far-from-cutoff
# positive estimate with a clean status can suggest a provisional decision.
external_decision <- function(row, alpha) {
    result <- function(basis, decision = "undecided") {
        list(basis = basis, decision = decision)
    }
    if (is.na(row$log_estimate)) return(result("missing_or_invalid_estimate", "unavailable"))
    if (row$log_estimate == -Inf) return(result("numeric_zero"))
    if (row$status != "fault_0" && startsWith(row$status, "fault_")) {
        return(result("unreliable_exit"))
    }
    tol <- row$requested_abs_tol
    if (is.na(tol)) return(result("comparison_only"))
    p <- exp(row$log_estimate)
    if (p <= tol) return(result("estimate_below_absolute_target"))
    if (abs(p - alpha) <= tol) return(result("target_overlaps_cutoff"))
    decision <- if (p <= alpha) "estimated_reject" else "estimated_do_not_reject"
    result("absolute_target_comparison", decision)
}
