quad_tail <- function(q, weights, df = 1, rel_tol = 1e-8,
                      max_terms = 5000L,
                      method = c("joint", "mass", "ratio", "ratio_tight")) {
    check_inputs(q, weights, df, rel_tol, max_terms)
    # Preserve partial matches that resolved to the original ratio rule.
    if (length(method) == 1L && method %in% c("r", "ra", "rat", "rati")) method <- "ratio"
    method <- match.arg(method)
    max_terms <- as.integer(max_terms)
    # Pool duplicate weights (same gamma scale) before building the mixture.
    ord <- order(weights)
    w <- weights[ord]
    shape <- rep_len(df, length(w))[ord] / 2
    exponential <- length(weights) == 1L && df == 2
    normal_shapes <- all(shape >= .Machine$double.xmin)
    groups <- cumsum(c(TRUE, w[-1L] != w[-length(w)]))
    if (anyDuplicated(groups)) {
        shape <- as.numeric(rowsum(shape, groups, reorder = FALSE))
        w <- unique(w)
    }
    r <- sum(shape)

    result <- data.frame(
        q = q, log_lower = rep(-Inf, length(q)), log_upper = rep(0, length(q)),
        log_remainder_bound = rep(0, length(q)),
        log_relative_bound = rep(Inf, length(q)), terms = integer(length(q)),
        tolerance_met = rep(FALSE, length(q)), status = rep("numeric_limit", length(q)),
        roundoff_guard = rep(Inf, length(q)), precision_limited = rep(TRUE, length(q)),
        log_guard_lower = rep(-Inf, length(q)), log_guard_upper = rep(0, length(q)),
        roundoff_certified = rep(FALSE, length(q))
    )
    at_support <- q <= 0 | q == Inf
    result$log_lower[q <= 0] <- 0
    result$log_upper[q == Inf] <- -Inf
    result$log_remainder_bound[at_support] <- -Inf
    result$log_relative_bound[at_support] <- -Inf
    result$tolerance_met[at_support] <- TRUE
    result$status[at_support] <- "exact"
    result$roundoff_guard[at_support] <- 0
    result$precision_limited[at_support] <- FALSE
    result$log_guard_lower[at_support] <- result$log_lower[at_support]
    result$log_guard_upper[at_support] <- result$log_upper[at_support]
    result$roundoff_certified[at_support] <- TRUE

    target <- which(!at_support)
    if (!length(target) || !normal_shapes || !is.finite(r)) return(result)
    b <- w[1L]
    x <- if (b <= .Machine$double.xmax / 2) q[target] / (2 * b) else
        (q[target] / b) / 2
    # Subnormals can lose most of the input digits. The upper cutoff keeps
    # the half-ULP of the scaled threshold below 2^-27 in binary64.
    usable <- x >= .Machine$double.xmin & x < 1 / sqrt(.Machine$double.eps)
    target <- target[usable]
    x <- x[usable]
    if (!length(target)) return(result)

    if (length(w) == 1L) {
        survival <- if (exponential) -x else gamma_logtail(x, r)
        usable <- is.finite(survival)
        i <- target[usable]
        result$log_lower[i] <- result$log_upper[i] <- survival[usable]
        result$log_remainder_bound[i] <- result$log_relative_bound[i] <- -Inf
        result$terms[i] <- 1L
        result$tolerance_met[i] <- TRUE
        result$status[i] <- "exact"
        return(add_precision_guard(result, i, x[usable], r, rel_tol, exponential))
    }

    shape <- shape[-1L]
    small <- b / w[-1L]
    if (any(small < .Machine$double.xmin)) return(result)
    lp <- log((w[-1L] - b) / w[-1L])
    lp[small < 0.5] <- log1p(-small[small < 0.5])
    if (any(lp >= 0) || any(!is.finite(lp))) return(result)

    if (method == "ratio_tight" &&
        (any(df != trunc(df)) || r != trunc(r) || r >= 2^52)) {
        method <- "ratio"
    }
    evaluated <- mixture_tails(x, r, shape, lp, log(rel_tol), max_terms, method)
    result[target, names(evaluated)] <- evaluated
    add_precision_guard(result, target, x, r, rel_tol, FALSE)
}

add_precision_guard <- function(result, target, x, r, rel_tol, exponential) {
    finite <- result$status[target] != "numeric_limit"
    i <- target[finite]
    x <- x[finite]
    lower <- result$log_lower[i]
    upper <- result$log_upper[i]
    eps <- .Machine$double.eps

    # Preserve a positive display width if the log addition rounded down
    # to the partial sum despite a nonzero analytic remainder bound.
    collapsed <- upper == lower & lower < 0 & is.finite(result$log_remainder_bound[i])
    upper[collapsed] <- pmin(0, lower[collapsed] +
                             pmax(.Machine$double.xmin * eps, 2 * eps * abs(lower[collapsed])))
    result$log_upper[i] <- upper

    # The normalization term bounds that perturbation at fixed weights and
    # shapes. The spacing reserve is diagnostic for the general evaluator.
    normalization <- eps * (x + max(0, 1 - r))
    padding <- normalization + 8 * eps * pmax(1, abs(lower), abs(upper))
    result$roundoff_guard[i] <- padding
    result$precision_limited[i] <- padding >= log1p(rel_tol)
    result$log_guard_lower[i] <- lower - padding
    result$log_guard_upper[i] <- pmin(0, upper + padding)
    binary64 <- .Machine$double.base == 2 && .Machine$double.digits == 53 &&
        .Machine$double.rounding %in% c(2L, 5L)
    result$roundoff_certified[i] <- exponential && binary64
    result
}

check_inputs <- function(q, weights, df, rel_tol, max_terms) {
    is_vector <- function(x) is.numeric(x) && !is.complex(x) && is.null(dim(x))
    if (!is_vector(q) || anyNA(q)) {
        stop("'q' must be a numeric vector without missing values.", call. = FALSE)
    }
    if (!is_vector(weights) || !length(weights) ||
        any(!is.finite(weights) | weights <= 0)) {
        stop("'weights' must be a non-empty vector of finite positive numbers.",
             call. = FALSE)
    }
    if (!is_vector(df) || !(length(df) %in% c(1L, length(weights))) ||
        any(!is.finite(df) | df <= 0)) {
        stop("'df' must contain one finite positive number or one per weight.",
             call. = FALSE)
    }
    if (!is_vector(rel_tol) || length(rel_tol) != 1L ||
        !is.finite(rel_tol) || rel_tol <= 0 || rel_tol >= 1) {
        stop("'rel_tol' must be a finite number strictly between zero and one.",
             call. = FALSE)
    }
    if (!is_vector(max_terms) || length(max_terms) != 1L ||
        !is.finite(max_terms) || max_terms < 1 ||
        max_terms > .Machine$integer.max - 1L || max_terms != trunc(max_terms)) {
        stop("'max_terms' must be a positive integer below .Machine$integer.max.",
             call. = FALSE)
    }
}

gamma_logtail <- function(x, a) {
    stats::pgamma(x, shape = a, lower.tail = FALSE, log.p = TRUE)
}

log_sum <- function(x) {
    high <- max(x)
    if (!is.finite(high)) return(high)
    high + log(sum(exp(x - high)))
}

log_add <- function(a, b) {
    high <- pmax(a, b)
    low <- pmin(a, b)
    j <- is.finite(high)
    high[j] <- high[j] + log1p(exp(low[j] - high[j]))
    high
}

# log(1 - exp(x)) for x < 0, including probabilities near either endpoint.
log1mexp <- function(x) {
    low <- x <= -log(2)
    x[low] <- log1p(-exp(x[low]))
    x[!low] <- log(-expm1(x[!low]))
    x
}
