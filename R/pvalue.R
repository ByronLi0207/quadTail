quad_pvalue <- function(q, weights, df = 1, log.p = FALSE, ...) {
    out <- quad_tail(q, weights, df, ...)
    if (!all(out$tolerance_met)) {
        warning("The error target was not met for ", sum(!out$tolerance_met),
                " threshold(s). Use quad_tail() to see the bounds.", call. = FALSE)
    }
    # Factor out the upper endpoint so expm1() always has a nonpositive argument.
    log_p <- out$log_upper
    wide <- out$log_lower < out$log_upper
    log_p[wide] <- out$log_upper[wide] +
        log1p(expm1(out$log_lower[wide] - out$log_upper[wide]) / 2)
    if (log.p) log_p else exp(log_p)
}
