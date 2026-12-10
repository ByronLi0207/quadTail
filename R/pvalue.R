quad_pvalue <- function(q, weights, df = 1, log.p = FALSE, ...) {
    out <- quad_tail(q, weights, df, ...)
    if (!all(out$tolerance_met)) {
        warning("The error target was not met for ", sum(!out$tolerance_met),
                " threshold(s). Use quad_tail() to see the bounds.", call. = FALSE)
    }
    # Midpoint of the probability interval, computed on the log scale.
    log_p <- out$log_upper
    wide <- out$log_lower < out$log_upper
    open <- wide & is.finite(out$log_lower)
    log_p[open] <- out$log_lower[open] +
        log1p(expm1(out$log_upper[open] - out$log_lower[open]) / 2)
    half <- wide & !is.finite(out$log_lower)
    log_p[half] <- out$log_upper[half] - log(2)
    if (log.p) log_p else exp(log_p)
}
