quad_weights <- function(kernel = NULL, design = NULL, null_design = NULL, tol = NULL) {
    if (is.null(kernel) == is.null(design)) {
        stop("Supply exactly one of 'kernel' and 'design'.", call. = FALSE)
    }
    from_kernel <- !is.null(kernel)
    x <- if (from_kernel) kernel else design
    check_weight_matrix(x, if (from_kernel) "kernel" else "design")
    n <- nrow(x)
    if (from_kernel && ncol(x) != n) {
        stop("'kernel' must be square. Use one row and column per observation.",
             call. = FALSE)
    }
    if (is.null(tol)) tol <- max(dim(x)) * .Machine$double.eps
    if (!is.numeric(tol) || is.complex(tol) || !is.null(dim(tol)) ||
        length(tol) != 1L || !is.finite(tol) || tol <= 0 || tol >= 1) {
        stop("'tol' must be a finite number strictly between zero and one.",
             call. = FALSE)
    }

    if (!is.null(null_design)) {
        check_weight_matrix(null_design, "null_design")
        if (nrow(null_design) != n) {
            stop("'null_design' must have ", n, " rows in observation order.",
                 call. = FALSE)
        }
    }
    scale <- max(abs(x))
    if (scale == 0) return(numeric())
    x <- x / scale
    # Keep the unprojected scale to distinguish projection noise from signal.
    kernel_scale <- if (from_kernel) 1 else max(rowSums(x^2))
    if (from_kernel && max(abs(x - t(x))) > tol) {
        stop("'kernel' must be symmetric. Use matching rows and columns in observation order.",
             call. = FALSE)
    }

    if (!is.null(null_design)) {
        column_bounds <- apply(null_design, 2L, range)
        constant <- column_bounds[1L, ] == column_bounds[2L, ]
        # Use a midpoint to keep the differences in range.
        offset <- column_bounds[1L, ] / 2 + column_bounds[2L, ] / 2
        offset[constant] <- 0
        if (any(constant & column_bounds[1L, ] != 0)) {
            # With an intercept, shifting covariates preserves their span.
            fit <- qr(scale_weight_columns(sweep(null_design, 2L, offset, "-")))
        } else {
            scaled <- scale_weight_columns(null_design)
            fit <- qr(scaled)
            if (fit$rank < min(dim(scaled))) {
                intercept <- rep(1, n)
                centered <- scale_weight_columns(sweep(null_design, 2L, offset, "-"))
                candidate <- qr(cbind(intercept, centered))
                if (candidate$rank > fit$rank) {
                    # Check for an intercept at roundoff scale. A large offset
                    # can hide a direction at the usual QR rank tolerance.
                    rank_tol <- max(dim(scaled)) * .Machine$double.eps
                    span <- qr(scaled, tol = rank_tol)
                    if (candidate$rank > span$rank) {
                        # Check well-scaled columns on their own when the
                        # whole span is poorly resolved.
                        spread <- apply(scaled, 2L, function(column) diff(range(column)))
                        span <- qr(scaled[, spread > sqrt(rank_tol), drop = FALSE], tol = rank_tol)
                    }
                    if (max(abs(qr.resid(span, intercept))) <= rank_tol) fit <- candidate
                }
            }
        }
        if (fit$rank == n) return(numeric())
        if (fit$rank > 0L) {
            # Work in residual coordinates without forming the projector.
            keep <- seq.int(fit$rank + 1L, n)
            x <- qr.qty(fit, x)[keep, , drop = FALSE]
            if (from_kernel) x <- qr.qty(fit, t(x))[keep, , drop = FALSE]
        }
    }

    values <- if (from_kernel) {
        eigen((x + t(x)) / 2, symmetric = TRUE, only.values = TRUE)$values
    } else {
        svd(x, nu = 0L, nv = 0L)$d^2
    }
    cutoff <- tol * max(kernel_scale, abs(values))
    if (any(values < -cutoff)) {
        stop("'kernel' must be positive semidefinite in the residual space. Check the kernel.",
             call. = FALSE)
    }
    weights <- scale * values[values > cutoff]
    if (!from_kernel) weights <- scale * weights
    if (any(!is.finite(weights))) {
        stop("The weights exceed the numeric range. Rescale the input and the statistic consistently.",
             call. = FALSE)
    }
    weights[weights > 0]
}

scale_weight_columns <- function(x) {
    column_scale <- apply(abs(x), 2L, max)
    column_scale[column_scale == 0] <- 1
    sweep(x, 2L, column_scale, "/")
}

check_weight_matrix <- function(x, name) {
    if (!is.matrix(x) || !is.numeric(x) || is.complex(x) || any(dim(x) == 0L)) {
        stop("'", name, "' must be a non-empty real numeric matrix.", call. = FALSE)
    }
    bad <- match(FALSE, is.finite(x), nomatch = 0L)
    if (bad) {
        location <- arrayInd(bad, dim(x))
        stop("'", name, "' has a non-finite value at row ", location[1L],
             ", column ", location[2L], ". Supply a finite number.", call. = FALSE)
    }
}
