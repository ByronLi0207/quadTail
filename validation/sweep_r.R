library(quadTail)
source("validation/common.R")

reference <- read_reference_grid()
rows <- merge(read.csv("validation/sweep_workloads.csv"), reference, by = c("case", "q"))
caps <- c(8L, 16L, 32L, 128L, 512L, 2048L, 4096L)
truncation_target <- 1e-12
grid <- expand.grid(point = seq_len(nrow(rows)), method = native_methods, cap = caps,
                    stringsAsFactors = FALSE)
sweep <- lapply(seq_len(nrow(grid)), function(i) {
    config <- grid[i, ]
    row <- rows[config$point, ]
    w <- binary64_vector(row$weights_binary64)
    df <- binary64_vector(row$df_binary64)
    measured <- time_call(function() quad_tail(
        row$q, w, df, rel_tol = truncation_target, method = config$method,
        max_terms = config$cap
    ))
    out <- measured$value
    data.frame(
        point_id = row$point_id, method = config$method, budget = config$cap,
        budget_unit = "mixture_term_cap", requested_relative_target = truncation_target,
        seed = NA_integer_, log_estimate = out$log_lower, status = out$status,
        terms = out$terms, truncation_target_met = out$tolerance_met,
        elapsed_ms = measured$ms, timed_calls = measured$reps,
        package_records_per_process = NA_integer_, whole_process_ms = NA_real_
    )
})
write_numeric_csv(do.call(rbind, sweep), "validation/sweep_r.csv")
