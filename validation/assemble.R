source("validation/common.R")
work <- Sys.getenv("QUADTAIL_WORK", ".work")
environment_files <- file.path(work, c("environment-r.txt", "environment-python.txt"))
missing_environment <- environment_files[!file.exists(environment_files)]
if (length(missing_environment)) {
    stop("Missing environment files: ",
         paste(missing_environment, collapse = ", "),
         ". Run validation/run.sh to regenerate them.", call. = FALSE)
}
reference <- read_reference_grid()
byte_columns <- c(q_used_binary64 = "character", weights_used_binary64 = "character",
                  df_used_binary64 = "character", rel_tol_used_binary64 = "character")
r <- read.csv("validation/r_results.csv", stringsAsFactors = FALSE, colClasses = byte_columns)
external_path <- "validation/external_results.csv"
if (file.exists(external_path)) {
    external <- read.csv(external_path, stringsAsFactors = FALSE, colClasses = byte_columns)
    stopifnot(identical(names(r), names(external)))
    r <- rbind(r, external)
}

modes <- c(native_methods, "farebrother", "compquadform_davies",
           "mgcv_davies", "gx2_ruben", "gx2_log_ray", "gx2_log_ray_auto", "bach_f256", "bach")
stopifnot(!anyDuplicated(r[c("point_id", "method")]))
results <- merge(reference, r, by = "point_id")
results <- results[order(match(results$point_id, reference$point_id),
                         match(results$method, modes)), ]
row.names(results) <- NULL

# Compute errors from stored logs. The arbitrary-precision endpoint check
# gives native methods the signed lower-endpoint error and inclusion flags
# without rounding the reference to binary64 before comparison.
precision <- read.csv("validation/endpoint_precision.csv", stringsAsFactors = FALSE)
keys <- function(x) paste(x$point_id, x$method)
indices <- match(keys(results), keys(precision))
contains_interval <- results$method %in% native_methods
stopifnot(!anyDuplicated(keys(precision)),
          identical(!is.na(indices), contains_interval))
results$log_error <- results$log_estimate - results$log_reference
results$log_error[contains_interval] <- precision$log_lower_minus_reference[
    indices[contains_interval]
]
results$relative_error <- abs(expm1(results$log_error))
results$within_reference_target <- ifelse(is.na(results$relative_error), NA,
                                          results$relative_error <= results$rel_tol)
results$endpoint_inside <- as.logical(precision$inside[indices])
results$inside_with_slack <- as.logical(precision$inside_with_log_slack[indices])
results$guarded_endpoint_inside <- as.logical(precision$inside_guarded[indices])
results$log_slack <- precision$log_slack[indices]
native <- results[contains_interval, ]
met <- native[native$tolerance_met, ]
stopifnot(nrow(native) == length(native_methods) * nrow(reference),
          all(native$inside_with_slack),
          all(met$relative_error <= met$rel_tol + met$log_slack),
          all(met$log_relative_bound <= log(met$rel_tol)))
write_numeric_csv(results, "validation/accuracy.csv")

med <- function(x) if (all(is.na(x))) NA_real_ else median(x, na.rm = TRUE)
sum_known <- function(x) if (all(is.na(x))) NA_integer_ else sum(x, na.rm = TRUE)

summarize <- function(rows, family) {
    do.call(rbind, lapply(split(rows, rows$method), function(g) {
        data.frame(
            family = family, method = g$method[1L], points = nrow(g),
            finite_log_results = sum(is.finite(g$log_estimate)),
            returned_zeros = sum(g$log_estimate == -Inf, na.rm = TRUE),
            reference_target_met = sum_known(g$within_reference_target),
            truncation_target_met = sum_known(g$tolerance_met),
            term_limits = sum(g$status == "term_limit"),
            strict_endpoint_hits = sum_known(g$endpoint_inside),
            guarded_endpoint_hits = sum_known(g$guarded_endpoint_inside),
            endpoint_hits_with_slack = sum_known(g$inside_with_slack),
            precision_limited = sum_known(g$precision_limited),
            median_terms = med(g$terms), median_elapsed_ms = med(g$elapsed_ms)
        )
    }))
}
summary <- do.call(rbind, c(
    list(summarize(results, "all")),
    Map(summarize, split(results, results$family), unique(sort(results$family)))
))
write_numeric_csv(summary, "validation/summary.csv")

joint <- native[native$method == "joint", ]
paired <- do.call(rbind, lapply(setdiff(native_methods, "joint"), function(other) {
    alternatives <- native[native$method == other, ]
    alternate <- alternatives[match(joint$point_id, alternatives$point_id), ]
    data.frame(
        point_id = joint$point_id, case = joint$case, family = joint$family,
        q = joint$q, log10_reference = joint$log10_reference,
        comparator = other, both_met = joint$tolerance_met & alternate$tolerance_met,
        joint_met = joint$tolerance_met, comparator_met = alternate$tolerance_met,
        joint_terms = joint$terms, comparator_terms = alternate$terms,
        terms_saved = alternate$terms - joint$terms,
        joint_elapsed_ms = joint$elapsed_ms, comparator_elapsed_ms = alternate$elapsed_ms,
        elapsed_ratio = ifelse(alternate$elapsed_ms > 0,
                               joint$elapsed_ms / alternate$elapsed_ms, NA_real_)
    )
}))
write_numeric_csv(paired, "validation/paired_work.csv")

writeLines(unlist(lapply(environment_files, readLines), use.names = FALSE),
           "validation/environment.txt")
cat(sprintf("%d independent reference points; minimum log10 p %.6f\n",
            nrow(reference), min(reference$log10_reference)))
for (method in native_methods) {
    view <- native[native$method == method, ]
    passes <- view[view$tolerance_met, ]
    cat(sprintf("%s: %d/%d truncation passes; %d/%d strict hits; maximum pass error %.6g\n",
                method, nrow(passes), nrow(view), sum(view$endpoint_inside),
                nrow(view), max(passes$relative_error)))
}
