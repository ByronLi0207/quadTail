quad_pvalue <- function(q, weights, df = 1, log.p = FALSE, ...) {
    out <- quad_tail(q, weights, df, ...)
    unresolved <- out$status == "numeric_limit"
    if (any(unresolved)) {
        warning("No p-value for ", sum(unresolved),
                " threshold(s) because of numerical limits. Use quad_tail() to see the bounds.",
                call. = FALSE)
    }
    limited <- !out$tolerance_met & !unresolved
    if (any(limited)) {
        warning("The truncation target was not met for ", sum(limited),
                " threshold(s). Use quad_tail() to see the bounds.", call. = FALSE)
    }
    # Factor out the upper endpoint so expm1() always has a nonpositive argument.
    log_p <- out$log_upper
    wide <- !unresolved & out$log_lower < out$log_upper
    log_p[wide] <- out$log_upper[wide] +
        log1p(expm1(out$log_lower[wide] - out$log_upper[wide]) / 2)
    log_p[unresolved] <- NA_real_
    if (log.p) log_p else exp(log_p)
}
