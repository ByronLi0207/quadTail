# Sampling gives the inclusive share of R CPU time spent in the tilt solver.
# The solver appears in both joint and count-only bounds. Allocations and bound
# evaluations outside tilt_root are part of total time and outside that share.
library(quadTail)
source("validation/common.R")

specs <- list(
    list(workload = "near_equal_scalar", weights = c(2.9, 3), df = c(2, 2),
         q = 600, calls = 750L),
    list(workload = "near_equal_batch", weights = c(2.9, 3), df = c(2, 2),
         q = c(15, 30, 60, 90, 120, 180, 240, 300, 450, 600, 900,
               1200, 1800, 3000, 4500, 6000), calls = 180L),
    list(workload = "high_shape_scalar", weights = c(1.5, 2, 3),
         df = c(20, 60, 140), q = 6000, calls = 50L)
)
profile <- function(spec, method) {
    trace <- tempfile()
    on.exit(unlink(trace))
    call <- function() quad_tail(spec$q, spec$weights, spec$df, method = method)
    invisible(call())
    utils::Rprof(trace, interval = 0.001)
    tryCatch(for (i in seq_len(spec$calls)) call(), finally = utils::Rprof(NULL))
    samples <- utils::summaryRprof(trace, memory = "none")
    by_total <- samples$by.total
    tilt_row <- which(rownames(by_total) == '"tilt_root"')
    tilt_sec <- if (length(tilt_row)) by_total[tilt_row, "total.time"] else 0
    data.frame(
        workload = spec$workload, method = method, calls = spec$calls,
        thresholds_per_call = length(spec$q), sampling_interval_sec = samples$sample.interval,
        total_profile_sec = samples$sampling.time, tilt_root_inclusive_sec = tilt_sec,
        tilt_cpu_share = if (samples$sampling.time > 0) tilt_sec / samples$sampling.time else NA_real_
    )
}

evidence <- lapply(specs, function(spec) do.call(rbind, lapply(c("joint", "mass", "ratio"),
                                                             profile, spec = spec)))
write_numeric_csv(do.call(rbind, evidence), "validation/tilt_profile.csv")
