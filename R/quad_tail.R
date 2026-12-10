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
    normal_parameters <- w[1L] >= .Machine$double.xmin && all(shape >= .Machine$double.xmin)
    groups <- cumsum(c(TRUE, w[-1L] != w[-length(w)]))
    if (anyDuplicated(groups)) {
        shape <- as.numeric(rowsum(shape, groups, reorder = FALSE))
        w <- unique(w)
    }
    pooled_tail(q, w, shape, normal_parameters, rel_tol, max_terms, method, 0L)
}

# Evaluate distinct increasing weights with their pooled half-degrees of
# freedom, then try the split bounds on rows that the series left open.
pooled_tail <- function(q, w, shape, normal_parameters, rel_tol, max_terms, method, depth) {
    result <- series_tail(q, w, shape, normal_parameters, rel_tol, max_terms, method)
    if (!normal_parameters || !is.finite(sum(shape))) return(result)
    split_bounds(result, q, w, shape, rel_tol, max_terms, method, depth)
}

series_tail <- function(q, w, shape, normal_parameters, rel_tol, max_terms, method) {
    r <- sum(shape)
    # One scale with total shape one is an exponential variable, however the
    # degrees of freedom were entered.
    exponential <- length(w) == 1L && r == 1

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

    # Rescaling a subnormal input cannot restore digits lost before this call.
    target <- which(!at_support & q >= .Machine$double.xmin)
    if (!length(target) || !normal_parameters || !is.finite(r)) return(result)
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

    evaluated <- mixture_tails(x, r, shape, lp, log(rel_tol), max_terms, method)
    result[target, names(evaluated)] <- evaluated
    add_precision_guard(result, target, x, r, rel_tol, FALSE, attr(evaluated, "roundoff"))
}

# Rows that stopped at the term limit, or whose scaling is out of range, get
# a second pair of bounds when the smallest weight b is well below the next
# one. With Q = b X + R, where R collects the larger weights,
#   P(R > q) <= P(Q > q) <= P(R > q - t) + P(b X > t)   for 0 < t < q,
# and both bounds only need the shorter series for R. The reported interval
# is the intersection with the series interval.
split_bounds <- function(result, q, w, shape, rel_tol, max_terms, method, depth) {
    if (length(w) < 2L || depth >= 3L || w[2L] < 16 * w[1L]) return(result)
    open <- which(!result$tolerance_met & q >= .Machine$double.xmin & q < Inf &
                  result$status %in% c("term_limit", "numeric_limit"))
    if (!length(open)) return(result)
    b <- w[1L]
    a <- shape[1L]
    eps <- .Machine$double.eps
    rest <- function(v) pooled_tail(v, w[-1L], shape[-1L], TRUE, rel_tol,
                                    max_terms, method, depth + 1L)
    q0 <- q[open]
    base <- rest(q0)
    lower <- base$log_lower
    upper <- guard_upper <- rep(0, length(open))
    terms <- base$terms
    for (power in c(1, 0.5)) {
        # Remove t so that the small part exceeds it with probability near
        # rel_tol^power times the lower bound.
        k <- suppressWarnings(stats::qgamma(pmin(lower, 0) + power * log(rel_tol), a,
                                            lower.tail = FALSE, log.p = TRUE))
        shifted <- q0 - 2 * b * k
        ok <- which(is.finite(lower) & is.finite(k) & shifted > 0 & shifted < q0)
        if (!length(ok)) next
        # The represented shift, shortened so that rounding cannot overstate it.
        scaled <- ((q0[ok] - shifted[ok]) / b) / 2 * (1 - 4 * eps)
        small <- gamma_logtail(scaled, a)
        part <- rest(shifted[ok])
        candidate <- pmin(0, log_add(part$log_upper, small))
        pad <- eps * (scaled + max(0, 1 - a)) + 8 * eps * pmax(1, abs(small))
        better <- is.finite(small) & candidate < upper[ok]
        j <- ok[better]
        upper[j] <- candidate[better]
        guard_upper[j] <- pmin(0, log_add(part$log_guard_upper[better],
                                          small[better] + pad[better]))
        terms[j] <- base$terms[j] + part$terms[better]
    }

    old_lower <- result$log_lower[open]
    old_upper <- result$log_upper[open]
    raise <- lower > old_lower
    cut <- upper < old_upper
    new_lower <- ifelse(raise, lower, old_lower)
    new_upper <- ifelse(cut, upper, old_upper)
    use <- (raise | cut) & new_lower <= new_upper
    if (!any(use)) return(result)
    i <- open[use]
    new_lower <- new_lower[use]
    new_upper <- new_upper[use]
    guard_lower <- ifelse(raise, base$log_guard_lower, result$log_guard_lower[open])[use]
    guard_upper <- ifelse(cut, guard_upper, result$log_guard_upper[open])[use]
    remainder <- new_upper + ifelse(new_lower < new_upper, log1mexp(new_lower - new_upper), -Inf)
    result$log_lower[i] <- new_lower
    result$log_upper[i] <- new_upper
    result$log_remainder_bound[i] <- remainder
    result$log_relative_bound[i] <- remainder - new_lower
    result$terms[i] <- result$terms[i] + terms[use]
    result$tolerance_met[i] <- new_upper - new_lower <= log1p(rel_tol)
    result$status[i] <- "split"
    result$log_guard_lower[i] <- guard_lower
    result$log_guard_upper[i] <- guard_upper
    result$roundoff_guard[i] <- pmax(new_lower - guard_lower, guard_upper - new_upper)
    result$precision_limited[i] <- !(result$roundoff_guard[i] < log1p(rel_tol))
    result$roundoff_certified[i] <- FALSE
    result
}

add_precision_guard <- function(result, target, x, r, rel_tol, exponential,
                                roundoff = NULL) {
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
    pad_lower <- pad_upper <- padding
    if (!is.null(roundoff)) {
        # Add the estimated relative error of the accumulated series. An
        # endpoint taken from the lower-tail series carries that error scaled
        # by the odds of the lower tail.
        direct <- padding + roundoff$relative[finite]
        complement <- roundoff$complement[finite]
        pad_lower <- ifelse(roundoff$lower_from_complement[finite], complement, direct)
        pad_upper <- ifelse(roundoff$upper_from_complement[finite], complement, direct)
    }
    result$roundoff_guard[i] <- pmax(pad_lower, pad_upper)
    result$precision_limited[i] <- !(result$roundoff_guard[i] < log1p(rel_tol))
    result$log_guard_lower[i] <- lower - pad_lower
    result$log_guard_upper[i] <- pmin(0, upper + pad_upper)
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
