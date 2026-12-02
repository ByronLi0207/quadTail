# Compare tails near one and spread-weight cases with closed-form references.
# The reserve is a diagnostic outside the certified cases. This check
# records how it behaves on inputs chosen to stress it.
library(quadTail)
source("validation/common.R")

reference <- read.csv("validation/extreme_references.csv", colClasses = "character")
rows <- do.call(rbind, lapply(seq_len(nrow(reference)), function(i) {
    weights <- as.numeric(strsplit(reference$weights[i], "|", fixed = TRUE)[[1L]])
    answer <- quad_tail(as.numeric(reference$q[i]), weights, df = 2,
                        rel_tol = as.numeric(reference$rel_tol[i]), max_terms = 20000L)
    # The 40-digit reference rounds to the nearest double, which moves it by
    # at most half a unit in the last place. The reserve is at least sixteen.
    truth <- as.numeric(reference$log_reference[i])
    error <- max(abs(answer$log_lower - truth), abs(answer$log_upper - truth))
    data.frame(
        q = reference$q[i], weights = reference$weights[i], rel_tol = reference$rel_tol[i],
        log_reference = reference$log_reference[i],
        answer[c("log_lower", "log_upper", "terms", "tolerance_met", "status",
                 "roundoff_guard", "precision_limited", "log_guard_lower", "log_guard_upper")],
        guard_contains_reference = answer$log_guard_lower <= truth & truth <= answer$log_guard_upper,
        claim_holds = !(answer$tolerance_met & !answer$precision_limited) ||
            error <= 1.01 * as.numeric(reference$rel_tol[i]),
        stringsAsFactors = FALSE
    )
}))
write_numeric_csv(rows, "validation/extreme_checks.csv")
stopifnot(all(rows$guard_contains_reference), all(rows$claim_holds))
cat(sprintf(paste0("%d extreme cases: every widened interval contains the reference, and every ",
                   "result reported as within tolerance and not precision limited is within it.\n"),
            nrow(rows)))
print(table(status = rows$status, tolerance_met = rows$tolerance_met))
print(table(rel_tol = rows$rel_tol, precision_limited = rows$precision_limited))
