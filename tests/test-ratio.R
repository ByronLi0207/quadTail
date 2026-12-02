if (!exists("quad_tail", mode = "function")) library(quadTail)

# The first-order bound could not certify this high-shape tail at this cap.
weights <- c(1.5, 2, 3)
df <- c(20, 60, 140)
ratio <- quad_tail(6000, weights, df, max_terms = 1168, method = "ratio")
joint <- quad_tail(6000, weights, df, max_terms = 1168, method = "joint")
# Independent Erlang residue reference, recorded in validation/references.csv.
reference <- -714.27629672366378809
stopifnot(ratio$tolerance_met, ratio$terms <= 1168,
          ratio$log_lower <= reference + 2e-12,
          ratio$log_upper >= reference - 2e-12,
          !joint$tolerance_met)

# At fractional shapes, stopping integration by parts one step too late
# makes the residual negative. Check the actual gamma survival ratio.
ratio_bound <- if (exists("log_gamma_ratio_bound", mode = "function"))
    log_gamma_ratio_bound else getFromNamespace("log_gamma_ratio_bound", "quadTail")
x <- c(1, 5, 30, 300)
for (a in c(1.5, 2, 2.5, 3.5, 4.5)) {
    reference <- stats::pgamma(x, a + 1, lower.tail = FALSE, log.p = TRUE) -
        stats::pgamma(x, a, lower.tail = FALSE, log.p = TRUE)
    stopifnot(all(ratio_bound(x, a) >= reference - 2e-13))
}

# At a different spectrum the sharpened ratio still falls back to mass.
q <- c(5990, 6010)
weights <- c(1, 2, 4)
results <- lapply(c("joint", "mass", "ratio"), function(method) {
    quad_tail(q, weights, df = 2, max_terms = 2651, method = method)
})
stopifnot(all(results[[1L]]$tolerance_met),
          all(results[[2L]]$status == "term_limit"),
          identical(results[[2L]], results[[3L]]))
