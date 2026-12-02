# Enclose log(alpha) for a binary64 probability using its exact dyadic
# decomposition and a positive, fixed-length atanh series.
binary64_log_cutoff <- function(alpha) {
    code <- as.integer(writeBin(as.double(alpha), raw(), size = 8L, endian = "big"))
    biased <- 16L * (code[1L] %% 128L) + code[2L] %/% 16L
    fraction <- as.double(code[2L] %% 16L)
    for (byte in code[3:8]) fraction <- 256 * fraction + byte
    mantissa <- fraction / 4503599627370496 + (biased != 0)
    exponent <- max(1, biased) - 1023
    while (mantissa < 1) {
        mantissa <- 2 * mantissa
        exponent <- exponent - 1
    }

    log_series <- function(m) {
        t <- (m - 1) / (m + 1)
        square <- t * t
        power <- t
        total <- 0
        for (j in 0:19) {
            total <- total + power / (2 * j + 1)
            power <- power * square
        }
        2 * total
    }

    center <- log_series(mantissa) + exponent * log_series(2)
    # Each series has |t| <= 1/3 and omitted mass below one epsilon.
    # The reserve bounds recurrence, scaling, cancellation and endpoint rounding.
    reserve <- 512 * .Machine$double.eps * (1 + abs(exponent))
    c(center - reserve, min(0, center + reserve))
}

# The significance rule is p <= alpha. Abstain unless the supplied interval
# is certified and lies entirely on one side of the enclosed cutoff.
interval_decision <- function(result, alpha = NULL, log_alpha = NULL) {
    scalar <- function(x) is.numeric(x) && !is.complex(x) &&
        length(x) == 1L && is.null(dim(x)) && is.finite(x)
    if (is.null(alpha) == is.null(log_alpha)) {
        stop("Supply either 'alpha' or 'log_alpha'.", call. = FALSE)
    }
    if (is.null(log_alpha)) {
        if (!scalar(alpha) || alpha <= 0 || alpha >= 1) {
            stop("'alpha' must be in (0,1). Use 'log_alpha' for very small cutoffs.",
                 call. = FALSE)
        }
    } else if (!scalar(log_alpha) || log_alpha >= 0) {
        stop("'log_alpha' must be a finite negative natural logarithm.", call. = FALSE)
    }

    if (!isTRUE(result$roundoff_certified) || isTRUE(result$status == "numeric_limit")) {
        return("undecided")
    }
    lo <- result$log_guard_lower
    hi <- result$log_guard_upper
    if (length(lo) != 1L || length(hi) != 1L || anyNA(c(lo, hi)) ||
        lo > hi || hi > 0) return("undecided")
    if (lo == 0) return("do_not_reject")
    if (hi == -Inf) return("reject")

    if (is.null(log_alpha)) {
        binary64 <- .Machine$double.base == 2 && .Machine$double.digits == 53 &&
            .Machine$double.rounding %in% c(2L, 5L)
        if (!binary64) return("undecided")
        cutoff <- binary64_log_cutoff(alpha)
    } else {
        cutoff <- c(log_alpha, log_alpha)
    }
    if (hi <= cutoff[1L]) return("reject")
    if (lo > cutoff[2L]) return("do_not_reject")
    "undecided"
}
