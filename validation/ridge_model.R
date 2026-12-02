# Fixed-design model shared by the derived inputs and calibration experiment.
ridge_model <- function() {
    data <- datasets::longley
    response <- data[["Employed"]]
    design <- scale(data[setdiff(names(data), "Employed")])
    sv <- svd(design, nv = 0L)
    singular_sq <- sv$d^2
    penalty <- min(singular_sq)
    list(response = response, design = design, basis = sv$u, penalty = penalty,
         weight = singular_sq / (singular_sq + penalty), sigma = 1)
}

ridge_scores <- function(response, model) {
    y <- as.matrix(response)
    centered <- sweep(y, 2L, colMeans(y)) / model$sigma
    projection <- crossprod(model$basis, centered)
    projected <- colSums(model$weight * projection^2)
    # Evaluate the same quadratic through its dense matrix as a cross-check.
    h <- tcrossprod(sweep(model$basis, 2L, sqrt(model$weight), "*"))
    matrix_form <- colSums(centered * (h %*% centered))
    list(projected = projected, matrix_form = matrix_form)
}

calibration_summary <- function(rejections, nsim, alpha) {
    rate <- rejections / nsim
    interval <- stats::binom.test(rejections, nsim, p = alpha)$conf.int
    data.frame(
        rejections = rejections, rejection_rate = rate, mc_se = sqrt(rate * (1 - rate) / nsim),
        binomial_ci_low = interval[1L], binomial_ci_high = interval[2L],
        nominal_in_interval = interval[1L] <= alpha && alpha <= interval[2L]
    )
}
