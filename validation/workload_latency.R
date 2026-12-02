# The parent measures a fresh process separately from this loaded R workload.
source("validation/common.R")
args <- commandArgs(trailingOnly = TRUE)
method <- args[1L]
repetitions <- as.integer(args[2L])
grid <- merge(read.csv("validation/sweep_workloads.csv"), read_reference_grid(),
              by = c("case", "q"))
as_log_probability <- function(p) if (!is.na(p) && p >= 0 && p <= 1) log(p) else NA_real_
calls <- lapply(seq_len(nrow(grid)), function(i) {
    row <- grid[i, ]
    w <- binary64_vector(row$weights_binary64)
    df <- binary64_vector(row$df_binary64)
    if (method %in% native_methods) {
        return(function() quadTail::quad_tail(row$q, w, df, max_terms = row$max_terms,
                                               rel_tol = row$rel_tol, method = method)$log_lower)
    }
    if (method == "farebrother") {
        return(function() as_log_probability(CompQuadForm::farebrother(
            row$q, w, as.integer(df), eps = 1e-12, maxit = 5000L
        )$Qq))
    }
    if (method == "compquadform_davies") {
        return(function() as_log_probability(CompQuadForm::davies(
            row$q, w, as.integer(df), acc = 1e-12, lim = 100000L
        )$Qq))
    }
    stop("Unknown workload method.")
})
run <- function() vapply(calls, function(f) f(), 0)
first <- run()
inner <- if (method %in% native_methods) 1L else 512L
elapsed <- if (repetitions > 0L) {
    median(replicate(repetitions, {
        start <- proc.time()[["elapsed"]]
        for (j in seq_len(inner)) answer <- run()
        ms_per_workload <- 1000 * (proc.time()[["elapsed"]] - start) / inner
        stopifnot(identical(first, answer))
        ms_per_workload
    }))
} else 0
errors <- abs(expm1(first - grid$log_reference))
hits <- sum(is.finite(first) & !is.na(errors) & errors <= grid$rel_tol)
cat(sprintf("%.17g %d %d\n", elapsed, hits, repetitions * inner))
