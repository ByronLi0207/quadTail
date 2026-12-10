if (!exists("quad_tail", mode = "function")) library(quadTail)
if (!exists("interval_decision", mode = "function")) {
    source(system.file("examples", "decision-rule.R", package = "quadTail", mustWork = TRUE))
}

# Run the README cutoff command in a fresh session when testing the checkout.
if (file.exists("README.md")) {
    row <- grep("docs/details.md#certified-decisions", readLines("README.md"),
                value = TRUE, fixed = TRUE)
    stopifnot(length(row) == 1L)
    command <- strsplit(row, "`", fixed = TRUE)[[1L]][2L]
    output <- system2("Rscript", c("--vanilla", "-e",
                                   shQuote(paste("library(quadTail);", command))),
                      stdout = TRUE)
    stopifnot(identical(output, '[1] "reject"'))
}

# These diagnostic upper endpoints previously yielded rejection.
near_tie <- quad_tail(1, c(1, 240), 2)
near_one <- quad_tail(2, c(1, 50), c(2, 40))
tiny_threshold <- quad_tail(1e-20, c(0.5, 44), 2)
stopifnot(!near_tie$roundoff_certified, !near_one$roundoff_certified,
          !tiny_threshold$roundoff_certified,
          interval_decision(near_tie, log_alpha = -0.000443655672098) == "undecided",
          interval_decision(near_one, alpha = 1 - 1e-14) == "undecided",
          interval_decision(tiny_threshold, log_alpha = -2e-15) == "undecided")

# Certified exponential tails resolve decisions on both sides of a cutoff.
ordinary <- quad_tail(1, 0.5, 2)
stopifnot(ordinary$roundoff_certified,
          interval_decision(ordinary, alpha = 0.4) == "reject",
          interval_decision(ordinary, alpha = 0.3) == "do_not_reject",
          interval_decision(ordinary, log_alpha = -1) == "undecided")
tiny <- .Machine$double.xmin * .Machine$double.eps
deep <- quad_tail(800, 0.5, 2)
stopifnot(interval_decision(deep, alpha = tiny) == "reject",
          interval_decision(ordinary, alpha = tiny) == "do_not_reject")
probabilities <- c(tiny, .Machine$double.xmin, 2^-500, 0.05, 0.5,
                   1 - .Machine$double.neg.eps)
for (alpha in probabilities) {
    interval <- binary64_log_cutoff(alpha)
    stopifnot(interval[1L] <= log(alpha), log(alpha) <= interval[2L])
}
