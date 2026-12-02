source("validation/common.R")

accuracy <- read.csv("validation/accuracy.csv", stringsAsFactors = FALSE)
reference <- read_reference_grid()
draws <- read.csv("validation/ray_replicates_raw.csv", stringsAsFactors = FALSE)
draws <- merge(reference[c("point_id", "case", "family", "q", "log_reference", "rel_tol")],
               draws, by = "point_id")
stopifnot(!anyDuplicated(draws$seed),
          all(table(draws$point_id) == 8L))
draws$relative_error <- abs(expm1(draws$log_estimate - draws$log_reference))
draws$verified_target <- is.finite(draws$log_estimate) &
    !is.na(draws$relative_error) & draws$relative_error <= draws$rel_tol
write_numeric_csv(draws, "validation/ray_replicates.csv")

variability <- do.call(rbind, lapply(split(draws, draws$point_id), function(rows) {
    finite <- is.finite(rows$log_estimate)
    valid <- !is.na(rows$relative_error)
    data.frame(
        point_id = rows$point_id[1L], case = rows$case[1L], q = rows$q[1L],
        replicate_count = nrow(rows), finite_log_count = sum(finite),
        zero_count = sum(rows$log_estimate == -Inf, na.rm = TRUE),
        verified_target_count = sum(rows$verified_target),
        all_replicates_meet_target = all(rows$verified_target),
        min_finite_log_estimate = if (any(finite)) min(rows$log_estimate[finite]) else NA_real_,
        max_finite_log_estimate = if (any(finite)) max(rows$log_estimate[finite]) else NA_real_,
        median_observed_relative_error = if (any(valid)) median(rows$relative_error[valid]) else NA_real_,
        max_observed_relative_error = if (any(valid)) max(rows$relative_error[valid]) else NA_real_,
        median_elapsed_ms = median(rows$elapsed_ms)
    )
}))
write_numeric_csv(variability, "validation/ray_variability.csv")

# An observed accuracy hit is distinct from the method's own termination
# status. The sample criterion applies to every retained seed.
meets_observed_target <- function(rows) {
    ok <- is.finite(rows$log_estimate) &
        !is.na(rows$within_reference_target) & rows$within_reference_target
    sampled <- which(rows$method == "gx2_log_ray")
    if (length(sampled)) {
        tests <- variability$all_replicates_meet_target[
            match(rows$point_id[sampled], variability$point_id)
        ]
        ok[sampled] <- ok[sampled] & !is.na(tests) & tests
    }
    ok
}

timing_scope <- function(method) {
    if (startsWith(method, "bach")) return("fresh_executable")
    if (method == "gx2_log_ray_auto") return("first_loaded_call")
    "warmed_in_process"
}

joint <- accuracy[accuracy$method == "joint", ]
alternatives <- accuracy[accuracy$method != "joint", ]
times <- do.call(rbind, lapply(split(alternatives, alternatives$method), function(other) {
    baseline <- joint[match(other$point_id, joint$point_id), ]
    stopifnot(!anyNA(baseline$point_id))
    joint_ok <- meets_observed_target(baseline)
    other_ok <- meets_observed_target(other)
    pair <- joint_ok & other_ok
    scope <- timing_scope(other$method[1L])
    same_scope <- scope == timing_scope("joint")
    data.frame(
        point_id = other$point_id, case = other$case, family = other$family,
        q = other$q, comparator = other$method, relative_target = other$rel_tol,
        joint_actual_error = baseline$relative_error,
        comparator_actual_error = other$relative_error,
        joint_status = baseline$status, comparator_status = other$status,
        joint_truncation_target_met = baseline$tolerance_met,
        comparator_truncation_target_met = other$tolerance_met,
        joint_roundoff_certified = baseline$roundoff_certified,
        comparator_roundoff_certified = other$roundoff_certified,
        joint_qualified = joint_ok, comparator_qualified = other_ok,
        timing_pair_eligible = pair, joint_elapsed_ms = baseline$elapsed_ms,
        comparator_elapsed_ms = other$elapsed_ms,
        joint_timing_scope = timing_scope("joint"), comparator_timing_scope = scope,
        same_timing_scope = same_scope,
        joint_to_comparator_elapsed_ratio = ifelse(
            pair & same_scope & other$elapsed_ms > 0,
            baseline$elapsed_ms / other$elapsed_ms, NA_real_
        )
    )
}))
write_numeric_csv(times, "validation/matched_accuracy_timing.csv")

median_known <- function(x) if (all(is.na(x))) NA_real_ else median(x, na.rm = TRUE)
summary <- do.call(rbind, lapply(split(times, times$comparator), function(rows) {
    paired <- rows[rows$timing_pair_eligible, ]
    data.frame(
        comparator = rows$comparator[1L], points_tested = nrow(rows),
        joint_qualified = sum(rows$joint_qualified),
        comparator_qualified = sum(rows$comparator_qualified),
        same_target_pairs = nrow(paired),
        same_scope_pairs = sum(paired$same_timing_scope),
        joint_timing_scope = rows$joint_timing_scope[1L],
        comparator_timing_scope = rows$comparator_timing_scope[1L],
        median_joint_ms = median_known(paired$joint_elapsed_ms),
        median_comparator_ms = median_known(paired$comparator_elapsed_ms),
        median_joint_to_comparator_ratio = median_known(paired$joint_to_comparator_elapsed_ratio)
    )
}))
write_numeric_csv(summary, "validation/matched_accuracy_summary.csv")
