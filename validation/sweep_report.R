source("validation/common.R")

r <- read.csv("validation/sweep_r.csv")
external <- read.csv("validation/sweep_external.csv")
stopifnot(identical(names(r), names(external)))
ray <- external[external$method == "gx2_log_ray", ]
main_seeds <- read.csv("validation/ray_replicates_raw.csv")$seed
stopifnot(!anyNA(ray$seed), !anyDuplicated(ray$seed), !any(ray$seed %in% main_seeds))

reference <- read.csv("validation/references.csv")
workloads <- merge(read.csv("validation/sweep_workloads.csv"), reference,
                   by = c("case", "q"))
regular <- read.csv("validation/accuracy.csv")
native_ray <- regular[regular$point_id %in% workloads$point_id &
                      regular$method == "gx2_log_ray_auto", ]
deterministic <- data.frame(
    point_id = native_ray$point_id, method = native_ray$method, budget = 0L,
    budget_unit = "native_defaults", requested_relative_target = NA_real_,
    seed = NA_integer_, log_estimate = native_ray$log_estimate, status = native_ray$status,
    terms = NA_integer_, truncation_target_met = NA, elapsed_ms = native_ray$elapsed_ms,
    timed_calls = native_ray$timed_calls, package_records_per_process = NA_integer_,
    whole_process_ms = NA_real_
)
d <- merge(workloads[c("point_id", "case", "q", "log10_reference", "log_reference")],
           rbind(r, external, deterministic), by = "point_id")
d$relative_error <- abs(expm1(d$log_estimate - d$log_reference))
d$verified_1e8 <- is.finite(d$log_estimate) & !is.na(d$relative_error) &
    d$relative_error <= 1e-8
write_numeric_csv(d, "validation/accuracy_sweep.csv")

median_known <- function(x) if (all(is.na(x))) NA_real_ else median(x, na.rm = TRUE)
aggregate_setting <- function(rows) {
    errors <- rows$relative_error[!is.na(rows$relative_error)]
    data.frame(
        rows[1L, c("point_id", "case", "q", "log10_reference", "method", "budget",
                   "budget_unit", "requested_relative_target")],
        trials = nrow(rows), finite_log_count = sum(is.finite(rows$log_estimate)),
        verified_1e8 = sum(rows$verified_1e8),
        median_actual_error = median_known(errors),
        min_actual_error = if (length(errors)) min(errors) else NA_real_,
        max_actual_error = if (length(errors)) max(errors) else NA_real_,
        median_elapsed_ms = median_known(rows$elapsed_ms),
        whole_process_ms = median_known(rows$whole_process_ms),
        package_records_per_process = rows$package_records_per_process[1L]
    )
}
key <- interaction(d$point_id, d$method, d$budget, drop = TRUE)
summary <- do.call(rbind, lapply(split(d, key), aggregate_setting))
row.names(summary) <- NULL
write_numeric_csv(summary, "validation/accuracy_sweep_summary.csv")

bach <- d[d$method %in% c("bach_process", "bach_amortized"), ]
startup <- do.call(rbind, lapply(split(bach, bach$budget), function(rows) {
    solo <- rows[rows$method == "bach_process", ]
    batch <- rows[rows$method == "bach_amortized", ]
    batch <- batch[match(solo$point_id, batch$point_id), ]
    stopifnot(nrow(solo) == nrow(workloads), !anyNA(batch$point_id),
              length(unique(batch$whole_process_ms)) == 1L)
    finite <- is.finite(solo$log_estimate) & is.finite(batch$log_estimate)
    single_time <- sum(solo$whole_process_ms)
    batch_time <- unique(batch$whole_process_ms)
    data.frame(
        requested_relative_target = solo$requested_relative_target[1L],
        points = nrow(solo), separate_processes_ms = single_time,
        one_batch_process_ms = batch_time,
        separate_to_batch_ratio = if (!is.na(batch_time) && batch_time > 0) {
            single_time / batch_time
        } else NA_real_,
        finite_output_pairs = sum(finite),
        max_log_gap = if (any(finite)) {
            max(abs(solo$log_estimate[finite] - batch$log_estimate[finite]))
        } else NA_real_
    )
}))
write_numeric_csv(startup, "validation/bach_process_timings.csv")

# Plot one panel per input. Each trace walks through that method's own budget.
methods <- c(native_methods, "gx2_log_ray", "gx2_log_ray_auto",
             "bach_process", "bach_amortized")
labels <- c("Joint", "Mass", "Adjacent", "Tight adjacent", "Sampled ray",
            "Native ray", "BACH single", "BACH batch avg.")
colors <- c("#006699", "#565656", "#565656", "#006699", "#8a932d",
            "#8a932d", "#565656", "#565656")
markers <- c(16, 1, 2, 17, 15, 0, 5, 18)
floor_error <- 1e-15
ceiling_error <- 100
clip <- function(y) pmax(floor_error, pmin(ceiling_error, y))
# Keep times from unsuccessful settings in the CSV and omit cells without an
# estimate from the plot. Probability zeros have relative error one.
plotted <- summary[!is.na(summary$median_actual_error) &
                   is.finite(summary$median_elapsed_ms) &
                   summary$median_elapsed_ms > 0, ]
grDevices::png("validation/accuracy_sweep.png", width = 1530, height = 690,
               res = 146, bg = "white")
layout(matrix(c(1, 2, 3, 4, 4, 4), 2L, 3L, byrow = TRUE), heights = c(5, 1))
par(oma = c(2.5, 1.2, 4.4, 1.2), mar = c(4.0, 4.3, 2.2, 0.8),
    family = "sans", las = 1, cex.axis = 0.8, mgp = c(2.6, 0.6, 0), tcl = -0.23)
for (id in workloads$point_id) {
    point <- plotted[plotted$point_id == id, ]
    times <- sort(plotted$median_elapsed_ms)
    title <- sprintf("q = %g  |  log10 p = %.1f", point$q[1L], point$log10_reference[1L])
    plot(times, rep(1e-8, length(times)), type = "n", log = "xy",
         ylim = c(floor_error, ceiling_error), bty = "n", yaxt = "n",
         xlab = "Median elapsed time (ms)", ylab = "Observed relative error")
    axis(2, at = c(1e-15, 1e-12, 1e-8, 1e-4, 1, 100),
         labels = c("1e-15", "1e-12", "1e-8", "1e-4", "1", "100"))
    abline(h = 1e-8, col = "#aaaaaa", lty = 2)
    graphics::title(main = title, adj = 0, cex.main = 0.91)
    for (i in seq_along(methods)) {
        group <- point[point$method == methods[i], ]
        group <- group[order(group$budget), ]
        if (!nrow(group)) next
        x <- group$median_elapsed_ms
        y <- clip(group$median_actual_error)
        if (methods[i] == "gx2_log_ray") {
            segments(x, clip(group$min_actual_error), x, clip(group$max_actual_error),
                     col = "#9ca355", lwd = 0.7)
        }
        lines(x, y, type = "b", col = colors[i], pch = markers[i], cex = 0.72, lwd = 0.9)
    }
}
par(mar = c(0, 0, 0, 0))
plot.new()
legend("center", labels, col = colors, pch = markers, ncol = 4, bty = "n", cex = 0.88)
mtext("Timing and observed error change with the computational budget.",
      outer = TRUE, side = 3, line = 2.4, adj = 0.025, font = 2, cex = 1.32, col = "#262626")
mtext("Three fixed inputs. Sampled ray bars span 16 seeds. The dashed line marks 1e-8 relative error.",
      outer = TRUE, side = 3, line = 0.9, adj = 0.025, cex = 0.83, col = "#575757")
mtext("Errors are clipped to the plotting range. BACH batch time is the whole process divided by three.",
      outer = TRUE, side = 1, line = 0.15, adj = 0.025, cex = 0.74, col = "#575757")
mtext("Source: validation/accuracy_sweep_summary.csv  |  ByronLi0207/QuadTail",
      outer = TRUE, side = 1, line = 1.3, adj = 0.025, cex = 0.72, col = "#575757")
invisible(grDevices::dev.off())
