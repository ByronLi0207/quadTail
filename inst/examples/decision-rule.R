# The test rejects when p <= alpha. Both callers use this boundary rule.
interval_decision <- function(result, alpha) {
    endpoints <- c(result$log_lower, result$log_upper)
    if (anyNA(endpoints) || result$status == "numeric_limit") return("undecided")
    cutoff <- log(alpha)
    if (result$log_upper <= cutoff) return("reject")
    if (result$log_lower > cutoff) return("do_not_reject")
    "undecided"
}
