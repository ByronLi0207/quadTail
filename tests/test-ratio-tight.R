if (!exists("quad_tail", mode = "function")) library(quadTail)

# Independent hypoexponential survival for weights (1, 2, 4), df = 2.
log_reference <- function(q) {
    -q / 8 + log(8 / 3 - 2 * exp(-q / 8) + exp(-3 * q / 8) / 3)
}
for (case in list(c(6000, 2550), c(6010, 2540))) {
    q <- case[1L]
    cap <- case[2L]
    args <- list(q = q, weights = c(1, 2, 4), df = 2, max_terms = cap)
    tight <- do.call(quad_tail, c(args, method = "ratio_tight"))
    joint <- do.call(quad_tail, c(args, method = "joint"))
    four <- do.call(quad_tail, c(args, method = "ratio"))
    stopifnot(tight$tolerance_met, tight$terms <= cap,
              abs(expm1(tight$log_lower - log_reference(q))) <= 1e-8,
              tight$log_lower <= log_reference(q) + 2e-12,
              tight$log_upper >= log_reference(q) - 2e-12,
              !joint$tolerance_met, !four$tolerance_met)
}

# Fractional degrees, fractional total shape, or an active shape below one
# use the four-term rule even when the other conditions hold.
for (df in list(c(2.5, 3.5), c(3, 2), c(3, 1))) {
    args <- list(q = c(1, 150, 500), weights = c(1, 2), df = df)
    stopifnot(identical(do.call(quad_tail, c(args, method = "ratio_tight")),
                        do.call(quad_tail, c(args, method = "ratio"))))
}
