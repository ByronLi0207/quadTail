library(quadTail)

# The residual directions are (1, -1, 0, 0) and (0, 0, 1, -1),
# normalized by sqrt(2). The projected two-column Gram matrix has
# diagonal (4, 2) and off-diagonal 2, so its eigenvalues are 3 +/- sqrt(5).
group <- c(0, 0, 1, 1)
null_design <- cbind(1, group, 2 * group)
design <- cbind(c(2, 0, 3, 1), c(1, 1, 2, 0), group)
expected <- 3 + c(1, -1) * sqrt(5)
weights <- quad_weights(design = design, null_design = null_design)
kernel_weights <- quad_weights(kernel = tcrossprod(design), null_design = null_design)
stopifnot(isTRUE(all.equal(weights, expected, tolerance = 1e-13)),
          isTRUE(all.equal(kernel_weights, expected, tolerance = 1e-13)))

# The alternating column has centered sum of squares 3. Its cross product
# with the centered time index is 3, and that index has sum of squares 143.
time <- 20 * (0:11)
time_design <- cbind(time / 20, rep(0:1, 6))
time_weight <- 3 - 9 / 143
for (covariates in list(cbind(1, time), cbind(1.8e9 + time, 1))) {
    stopifnot(large_offset_covariate =
                  isTRUE(all.equal(quad_weights(design = time_design, null_design = covariates),
                                   time_weight, tolerance = 1e-13)),
              large_offset_kernel =
                  isTRUE(all.equal(quad_weights(kernel = tcrossprod(time_design),
                                                null_design = covariates),
                                   time_weight, tolerance = 1e-13)))
}

# The two cohort indicators span the intercept. Time is in the null design,
# and the remaining feature is orthogonal to its columns with squared norm 8.
time <- 10 * (0:11)
cohort <- factor(rep(c("A", "B"), 6))
offset_design <- model.matrix(~ 0 + cohort + I(1.8e9 + time))
extreme_offset_design <- model.matrix(~ 0 + cohort + I(1.8e16 + time))
cohort_design <- cbind(time / 10, rep(c(1, -1, -1, 1, 0, 0), each = 2))
for (covariates in list(model.matrix(~ 0 + cohort + time), offset_design,
                        offset_design[, c(3L, 1L, 2L)],
                        extreme_offset_design[, c(3L, 1L, 2L)])) {
    stopifnot(implicit_intercept_design =
                  isTRUE(all.equal(quad_weights(design = cohort_design,
                                                null_design = covariates),
                                   8, tolerance = 1e-13)),
              implicit_intercept_kernel =
                  isTRUE(all.equal(quad_weights(kernel = tcrossprod(cohort_design),
                                                null_design = covariates),
                                   8, tolerance = 1e-13)))
}

# This covariate is nearly constant but spans only one direction. A separate
# intercept would also remove the time trend and leave no weight.
stopifnot(near_constant_without_intercept =
              isTRUE(all.equal(quad_weights(design = matrix(0:11),
                                           null_design = matrix(1.8e16 + 2 * (0:11))),
                               143, tolerance = 1e-13)))

# Integrate the exponential polar-radius tail for two independent normals.
# The normalized residual is (1, -1, -2, 2), giving squared scores 4 and 16.
statistic <- 20
polar <- function(angle) {
    scale <- expected[1L] * cos(angle)^2 + expected[2L] * sin(angle)^2
    exp(-statistic / (2 * scale))
}
reference <- log(2 / pi * stats::integrate(polar, 0, pi / 2, rel.tol = 1e-12)$value)
tail <- quad_tail(statistic, weights)
stopifnot(tail$tolerance_met, tail$log_lower <= reference + 2e-13,
          reference - 2e-13 <= tail$log_upper)

# Zero spectra, relative filtering under a change of units, and residual rank zero.
stopifnot(identical(quad_weights(kernel = diag(c(5, 0))), 5),
          identical(quad_weights(kernel = diag(c(1, -1e-16))), 1),
          identical(quad_weights(design = matrix(0, 3, 2)), numeric()),
          identical(quad_weights(kernel = matrix(1, 7, 7),
                                 null_design = matrix(1, 7, 1)), numeric()),
          identical(quad_weights(design = matrix(1, 7, 2),
                                 null_design = matrix(1, 7, 1)), numeric()),
          identical(quad_weights(kernel = diag(2), null_design = diag(2)), numeric()),
          identical(quad_weights(kernel = 1e-200 * diag(c(1, 1e-17))), 1e-200),
          isTRUE(all.equal(quad_weights(kernel = diag(c(1, 1e-17)), tol = 1e-18),
                           c(1, 1e-17), tolerance = 1e-13)))

has_error <- function(expr, message) {
    actual <- tryCatch(force(expr), error = conditionMessage)
    is.character(actual) && grepl(message, actual, fixed = TRUE)
}
stopifnot(has_error(quad_weights(), "Supply exactly one"),
          has_error(quad_weights(kernel = diag(2), design = diag(2)), "Supply exactly one"),
          has_error(quad_weights(kernel = matrix(1, 2, 3)), "'kernel' must be square"),
          has_error(quad_weights(kernel = rbind(c(1, 0), c(1, 1))), "'kernel' must be symmetric"),
          has_error(quad_weights(kernel = diag(c(1, 1, -0.5)), null_design = matrix(c(1, 0, 0))),
                    "positive semidefinite"),
          has_error(quad_weights(design = rbind(c(1, 3), c(4, NA))), "row 2, column 2"),
          has_error(quad_weights(design = diag(2), null_design = matrix(1, 3, 1)),
                    "'null_design' must have 2 rows"),
          has_error(quad_weights(design = diag(2), tol = 0), "'tol' must be"))

# Run the guide command with a large age offset when testing the checkout.
if (file.exists("docs/details.md")) local({
    guide <- readLines("docs/details.md")
    section <- match("## Get p-values from genotypes", guide)
    fence <- which(seq_along(guide) > section & guide == "```sh")[1L]
    end <- which(seq_along(guide) > fence & guide == "```")[1L]
    command <- paste(guide[seq.int(fence + 1L, end - 1L)], collapse = "\n")

    work <- tempfile("genotype-guide-")
    dir.create(work)
    on.exit(unlink(work, recursive = TRUE))
    dir.create(file.path(work, "examples"))
    d <- read.csv("examples/genotype-score.csv")
    d$age <- 1.8e9 + d$age
    write.csv(d, file.path(work, "examples", "genotype-score.csv"), row.names = FALSE)
    output <- system(paste("cd", shQuote(work), "&&", command), intern = TRUE)
    result <- read.csv(text = paste(output, collapse = "\n"))
    stopifnot(guide_shared_null_projection =
                  isTRUE(all.equal(result$statistic, 8.98652759925984, tolerance = 1e-13)) &&
                  isTRUE(all.equal(result$log_p, -1.92035063105068, tolerance = 1e-13)))
})
