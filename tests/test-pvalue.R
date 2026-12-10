if (!exists("quad_pvalue", mode = "function")) library(quadTail)

# Equal weights reduce to a scaled chi-square.
q <- c(1, 15, 120)
stopifnot(isTRUE(all.equal(quad_pvalue(q, c(3, 3), c(1, 2.5)),
                           stats::pchisq(q / 3, 3.5, lower.tail = FALSE), tolerance = 1e-12)))

# The value lies inside the interval reported by quad_tail().
bounds <- quad_tail(c(30, 600), c(3, 2, 1))
log_p <- quad_pvalue(c(30, 600), c(3, 2, 1), log.p = TRUE)
stopifnot(all(log_p >= bounds$log_lower), all(log_p <= bounds$log_upper),
          isTRUE(all.equal(exp(log_p), quad_pvalue(c(30, 600), c(3, 2, 1)))))

# Support edges and the far tail.
stopifnot(identical(quad_pvalue(c(-1, 0, Inf), 2), c(1, 1, 0)),
          is.finite(quad_pvalue(6000, c(2.9, 3), 2, log.p = TRUE)),
          quad_pvalue(6000, c(2.9, 3), 2) == 0)

# An unresolved threshold leaves an NA in its original vector position.
weights <- c(1e-10, 1e-9, 1e-8, 1, 2, 3)
q <- c(0, 15, Inf)
bounds <- quad_tail(q, weights)
stopifnot(
    identical(bounds$status, c("exact", "numeric_limit", "exact")),
    identical(suppressWarnings(quad_pvalue(q, weights)), c(1, NA_real_, 0)),
    identical(suppressWarnings(quad_pvalue(q, weights, log.p = TRUE)),
              c(0, NA_real_, -Inf))
)

# A term budget that is too small warns about the truncation target.
truncation_warning <- tryCatch(quad_pvalue(600, c(2.9, 3), 2, max_terms = 4),
                               warning = conditionMessage)
stopifnot("short term budget warns about truncation" =
              is.character(truncation_warning) &&
              grepl("truncation target", truncation_warning, fixed = TRUE))

# Roundoff can exceed rel_tol even when no truncation is needed.
precision_limited_tail <- quad_tail(100000001, 3, df = 2, rel_tol = 1e-12)
precision_limited_p <- tryCatch(quad_pvalue(100000001, 3, df = 2, log.p = TRUE,
                                           rel_tol = 1e-12),
                               warning = conditionMessage)
stopifnot("roundoff flag is separate from truncation warnings" =
              precision_limited_tail$tolerance_met && precision_limited_tail$precision_limited &&
              identical(precision_limited_p, -100000001 / 6))

# A wide interval still has a finite log midpoint. Here the mass bound is
# 1/2 and the first term underflows on the probability scale.
wide_mass_log <- suppressWarnings(quad_pvalue(10000, c(1, 2), 2, log.p = TRUE,
                                             max_terms = 1, method = "mass"))
wide_mass <- suppressWarnings(quad_pvalue(10000, c(1, 2), 2,
                                         max_terms = 1, method = "mass"))
stopifnot(isTRUE(all.equal(wide_mass_log, log(0.25), tolerance = 1e-12)),
          isTRUE(all.equal(wide_mass, 0.25, tolerance = 1e-12)))

# With the joint bound, the midpoint itself underflows on the probability
# scale. The first term is negligible, so the log midpoint is log(upper/2).
wide_joint <- quad_tail(10000, c(1, 2), 2, max_terms = 1)
wide_joint_log <- suppressWarnings(quad_pvalue(10000, c(1, 2), 2, log.p = TRUE,
                                              max_terms = 1))
stopifnot(is.finite(wide_joint_log),
          abs(wide_joint_log - (wide_joint$log_upper - log(2))) < 1e-12,
          suppressWarnings(quad_pvalue(10000, c(1, 2), 2, max_terms = 1)) == 0)
