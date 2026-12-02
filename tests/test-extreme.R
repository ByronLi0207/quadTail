if (!exists("quad_tail", mode = "function")) library(quadTail)
if (!exists("interval_decision", mode = "function")) {
    source(system.file("examples", "decision-rule.R", package = "quadTail", mustWork = TRUE))
}
inside <- function(ans, ref) ans$log_lower <= ref && ref <= ans$log_upper
guarded <- function(ans, ref) ans$log_guard_lower <= ref && ref <= ans$log_guard_upper

# Upper tails within 1e-5 of one. The references are 400-digit evaluations
# of the closed form for distinct weights with two degrees of freedom each.
# The upper-tail series alone returned -1.2e-14 for the second case.
near_one <- quad_tail(0.1, c(1, 240), 2, rel_tol = 3e-15, max_terms = 10000)
ref <- -5.122258010170674651383958e-06
stopifnot(near_one$tolerance_met, inside(near_one, ref), guarded(near_one, ref),
          near_one$terms < 100)
nearer <- quad_tail(1e-10, c(1, 500), 2, rel_tol = 1e-14, max_terms = 20000)
ref <- -2.499999999958250182161512e-24
stopifnot(nearer$tolerance_met, inside(nearer, ref), guarded(nearer, ref),
          !nearer$precision_limited, nearer$log_upper - nearer$log_lower <= 1e-14)

# Large shapes: chi-square with 200002 degrees of freedom bounds the tail
# from below by 1 - 1.6e-30. The recurrence alone accumulated 1.2e-11.
shapes <- quad_tail(1, c(1, 1.01, 1.02), c(2, 1e5, 1e5), rel_tol = 1e-13)
stopifnot(shapes$tolerance_met, shapes$log_lower >= -1.6e-30, shapes$log_upper == 0,
          shapes$log_guard_lower >= -1.6e-30)

# Where the upper-tail series supplies an endpoint, the reserve includes the
# measured defect of the coefficient total, and the flag follows it.
slow <- quad_tail(2.1, c(1, 240), 2, rel_tol = 3e-15, max_terms = 10000)
ref <- -0.001665168972178311076139703
stopifnot(slow$tolerance_met, guarded(slow, ref))
loose <- quad_tail(2.1, c(1, 240), 2)
stopifnot(loose$tolerance_met, !loose$precision_limited, guarded(loose, ref))

# One scale entered as two equal weights is the same exponential variable.
single <- quad_tail(1, 0.5, 2)
pooled <- quad_tail(1, c(0.5, 0.5), 1)
stopifnot(isTRUE(all.equal(single, pooled)), pooled$roundoff_certified,
          identical(interval_decision(single, alpha = 0.4),
                    interval_decision(pooled, alpha = 0.4)),
          interval_decision(pooled, alpha = 0.4) == "reject",
          !quad_tail(1, c(0.5, 0.5), c(1, 2))$roundoff_certified)

# A smallest weight far below the others: bounds from the remaining weights.
# The normalized threshold 3e8 is outside the series domain.
tiny_weight <- quad_tail(6, c(1e-8, 1), 2)
ref <- -2.999999989999999949999999
stopifnot(tiny_weight$status == "split", inside(tiny_weight, ref),
          guarded(tiny_weight, ref), tiny_weight$log_lower == -3,
          tiny_weight$log_upper - tiny_weight$log_lower < 3e-7,
          !tiny_weight$roundoff_certified,
          interval_decision(tiny_weight, alpha = 0.05) == "undecided")
# The series stops at 5000 terms with the lower bound 0.348 here.
spread <- quad_tail(1000, c(1, 100, 10000), 2)
ref <- -0.03992120413563035071922527
stopifnot(spread$status == "split", !spread$tolerance_met, inside(spread, ref),
          guarded(spread, ref), exp(spread$log_lower) > 0.96,
          spread$log_upper - spread$log_lower < 2e-3,
          spread$log_remainder_bound < spread$log_upper)
resolved <- quad_tail(1, c(1e-300, 1e300))
stopifnot(resolved$status == "split", resolved$tolerance_met,
          isTRUE(all.equal(resolved$log_lower, -sqrt(2 / pi) * 1e-150, tolerance = 1e-12)),
          resolved$log_upper == 0)

# Comparable weights keep the series result at the term limit.
close <- quad_tail(600, c(2.9, 3), 2, max_terms = 4)
stopifnot(close$status == "term_limit", close$terms == 4)
# Rows that the series resolves are unaffected by the open ones.
mixed <- quad_tail(c(1000, 5e5), c(1, 100, 10000), 2)
stopifnot(identical(mixed$status, c("split", "split")) ||
          identical(mixed$status, c("split", "converged")),
          isTRUE(all.equal(mixed[1, ], spread, check.attributes = FALSE)))
