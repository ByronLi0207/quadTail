# Run the installed QuadTail package and comparisons implemented in R.
library(quadTail)
source("validation/common.R")

reference <- read.csv("validation/references.csv", stringsAsFactors = FALSE)
native <- c("joint", "mass", "ratio")
comparisons <- c("farebrother", "compquadform_davies", "mgcv_davies")
as_vector <- function(x) as.numeric(strsplit(x, "|", fixed = TRUE)[[1L]])
elapsed_seconds <- function() unname(proc.time()[["elapsed"]])

# Warm the call once. For fast calls, use three timed batches long enough
# to reduce the effect of the millisecond-resolution R elapsed clock.
time_call <- function(f) {
    before <- elapsed_seconds()
    value <- f()
    startup <- elapsed_seconds() - before
    reps <- max(1L, min(2500L, ceiling(0.025 / max(startup, 0.00001))))
    batches <- replicate(3L, {
        before <- elapsed_seconds()
        for (i in seq_len(reps)) f()
        (elapsed_seconds() - before) / reps
    })
    list(value = value, ms = 1000 * median(batches), reps = 3L * reps)
}

reference_row <- function(point, method) {
    data.frame(
        point_id = point$point_id, method = method, log_estimate = NA_real_,
        log_lower = NA_real_, log_upper = NA_real_, log_remainder_bound = NA_real_,
        log_relative_bound = NA_real_, terms = NA_integer_,
        tolerance_met = NA, status = "not_run", elapsed_ms = NA_real_,
        timed_calls = NA_integer_, raw_value = NA_real_, raw_encoding = NA_character_,
        fault = NA_integer_, reported_error = NA_real_, integration_terms = NA_integer_,
        requested_abs_tol = NA_real_, diagnostics = "", settings = "",
        stringsAsFactors = FALSE
    )
}

eval_quad <- function(points, method) {
    first <- points[1L, ]
    quad_tail(points$q, as_vector(first$weights), as_vector(first$df),
              rel_tol = first$rel_tol, max_terms = first$max_terms, method = method)
}

benchmark_native <- function(point, method) {
    row <- reference_row(point, method)
    timed <- time_call(function() eval_quad(point, method))
    fields <- c("log_lower", "log_upper", "log_remainder_bound",
                "log_relative_bound", "terms", "tolerance_met", "status")
    row[fields] <- timed$value[fields]
    row$log_estimate <- row$log_lower
    row$raw_encoding <- "natural_log"
    row$raw_value <- row$log_lower
    row$elapsed_ms <- timed$ms
    row$timed_calls <- timed$reps
    row$settings <- sprintf("relative truncation target=%g; mixture term cap=%d",
                            point$rel_tol, point$max_terms)
    row
}

benchmark_comparison <- function(point, method) {
    row <- reference_row(point, method)
    df <- as_vector(point$df)
    if (any(df != floor(df))) {
        row$status <- "unsupported_fractional_df"
        return(row)
    }
    weights <- as_vector(point$weights)
    distinct <- unique(weights)
    df <- as.integer(vapply(distinct, function(w) sum(df[weights == w]), 0))
    weights <- distinct
    q <- point$q
    eps <- 1e-12
    maxit <- 5000L
    lim <- 100000L
    pkg <- if (method == "mgcv_davies") "mgcv" else "CompQuadForm"
    if (!requireNamespace(pkg, quietly = TRUE)) {
        row$status <- "package_unavailable"
        return(row)
    }
    row$requested_abs_tol <- eps
    row$settings <- switch(method,
        farebrother = sprintf("absolute eps=%g; maxit=%d; mode=1", eps, maxit),
        compquadform_davies = sprintf("absolute acc=%g; lim=%d", eps, lim),
        mgcv_davies = sprintf("absolute tol=%g; nlim=%d; trace=TRUE", eps, lim)
    )
    run <- function() {
        notes <- character()
        value <- tryCatch(withCallingHandlers(
            switch(method,
                farebrother = CompQuadForm::farebrother(
                    q, weights, h = df, eps = eps, maxit = maxit
                ),
                compquadform_davies = CompQuadForm::davies(
                    q, weights, h = df, acc = eps, lim = lim
                ),
                mgcv_davies = mgcv::psum.chisq(
                    q, weights, df = df, tol = eps, nlim = lim, trace = TRUE
                )
            ),
            warning = function(w) {
                notes <<- c(notes, conditionMessage(w))
                invokeRestart("muffleWarning")
            }
        ), error = identity)
        list(value = value, warning = paste(unique(notes), collapse = " | "))
    }
    timed <- time_call(run)
    observed <- timed$value$value
    row$diagnostics <- timed$value$warning
    row$timed_calls <- timed$reps
    row$elapsed_ms <- timed$ms
    if (inherits(observed, "error")) {
        row$status <- "error"
        return(row)
    }
    if (method == "mgcv_davies") {
        row$raw_value <- as.numeric(observed)
        row$fault <- as.integer(attr(observed, "ifault"))
        trace <- attr(observed, "trace")
    } else {
        row$raw_value <- observed$Qq
        row$fault <- as.integer(observed$ifault)
        trace <- observed$trace
    }
    if (length(trace) >= 2L) row$integration_terms <- trace[2L]
    if (!is.na(row$raw_value) && row$raw_value >= 0 && row$raw_value <= 1) {
        row$log_estimate <- log(row$raw_value)
        row$raw_encoding <- "probability"
    }
    row$status <- paste0("fault_", row$fault)
    if (is.na(row$log_estimate)) row$status <- paste0(row$status, "_invalid")
    if (is.infinite(row$log_estimate)) row$status <- paste0(row$status, "_zero")
    row
}

rows <- lapply(seq_len(nrow(reference)), function(i) {
    point <- reference[i, ]
    order <- (i + seq_along(native) - 2L) %% length(native) + 1L
    rbind(
        do.call(rbind, lapply(native[order], benchmark_native, point = point)),
        do.call(rbind, lapply(comparisons, benchmark_comparison, point = point))
    )
})
scalar <- do.call(rbind, rows)
write_numeric_csv(scalar, "validation/r_results.csv")

# Use the same inputs as the scalar run to quantify amortization of shared
# coefficient and tilt work. One vector call is timed from start to finish.
batches <- lapply(split(reference, reference$case), function(points) {
    do.call(rbind, lapply(native, function(method) {
        timed <- time_call(function() eval_quad(points, method))
        ids <- which(scalar$method == method)
        single <- scalar[ids[match(points$point_id, scalar$point_id[ids])], ]
        stopifnot(identical(timed$value$status, single$status),
                  identical(timed$value$terms, single$terms))
        finite <- is.finite(timed$value$log_lower) & is.finite(single$log_lower)
        gaps <- abs(timed$value$log_lower[finite] - single$log_lower[finite])
        max_gap <- if (length(gaps)) max(gaps) else NA_real_
        stopifnot(is.na(max_gap) || max_gap <= 2e-11)
        scalar_ms <- sum(single$elapsed_ms)
        data.frame(
            case = points$case[[1L]], method = method, thresholds = nrow(points),
            vector_elapsed_ms = timed$ms, summed_scalar_elapsed_ms = scalar_ms,
            scalar_to_vector_ratio = if (timed$ms > 0) scalar_ms / timed$ms else NA_real_,
            largest_log_gap = max_gap, timed_vector_calls = timed$reps
        )
    }))
})
write_numeric_csv(do.call(rbind, batches), "validation/batch_timings.csv")

versions <- c("quadTail", "CompQuadForm", "mgcv")
version_lines <- vapply(versions, function(pkg) {
    version <- if (requireNamespace(pkg, quietly = TRUE)) {
        as.character(utils::packageVersion(pkg))
    } else {
        "unavailable"
    }
    paste(pkg, version, sep = "=")
}, "")
writeLines(c(paste0("R=", getRversion()), paste0("platform=", R.version$platform),
             version_lines), "validation/environment-r.txt")
