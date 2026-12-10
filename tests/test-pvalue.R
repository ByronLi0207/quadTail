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

# A term budget that is too small is reported.
warned <- tryCatch({ quad_pvalue(600, c(2.9, 3), 2, max_terms = 4); FALSE },
                   warning = function(w) TRUE)
stopifnot(warned)
