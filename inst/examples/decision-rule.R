# A decision is made only when the guarded interval resolves p <= alpha.
# Ordinary probability input adds a buffer around the binary64 log cutoff.
interval_decision <- function(result, alpha = NULL, log_alpha = NULL) {
    scalar <- function(x) is.numeric(x) && !is.complex(x) &&
        length(x) == 1L && is.null(dim(x)) && is.finite(x)
    if (is.null(alpha) == is.null(log_alpha)) {
        stop("Supply either 'alpha' or 'log_alpha'.", call. = FALSE)
    }
    cutoff_buffer <- 0
    if (is.null(log_alpha)) {
        if (!scalar(alpha) || alpha <= 0 || alpha >= 1) {
            stop("'alpha' must be in (0,1). Use 'log_alpha' for very small cutoffs.",
                 call. = FALSE)
        }
        cutoff <- log(alpha)
        cutoff_buffer <- 8 * .Machine$double.eps * max(1, abs(cutoff))
    } else {
        if (!scalar(log_alpha) || log_alpha >= 0) {
            stop("'log_alpha' must be a finite negative natural logarithm.", call. = FALSE)
        }
        cutoff <- log_alpha
    }

    if (isTRUE(result$status == "numeric_limit")) return("undecided")
    if (is.null(result$log_guard_lower) || is.null(result$log_guard_upper)) {
        endpoints <- c(result$log_lower, result$log_upper)
        if (length(endpoints) != 2L || anyNA(endpoints)) return("undecided")
        pads <- 8 * .Machine$double.eps * pmax(1, abs(endpoints))
        lo <- if (is.finite(endpoints[1L])) endpoints[1L] - pads[1L] else endpoints[1L]
        hi <- if (is.finite(endpoints[2L])) endpoints[2L] + pads[2L] else endpoints[2L]
    } else {
        lo <- result$log_guard_lower
        hi <- result$log_guard_upper
        if (length(lo) != 1L || length(hi) != 1L || anyNA(c(lo, hi))) return("undecided")
    }

    if (lo == 0) return("do_not_reject")
    if (hi == -Inf) return("reject")
    if (hi <= cutoff - cutoff_buffer) return("reject")
    if (lo > cutoff + cutoff_buffer) return("do_not_reject")
    "undecided"
}
