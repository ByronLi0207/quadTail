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
