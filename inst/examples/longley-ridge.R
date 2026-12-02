# Fixed-design known-variance Gaussian ridge score test on public predictors.
library(quadTail)
d <- datasets::longley
y <- d$Employed
design <- scale(d[setdiff(names(d), "Employed")])
sv <- svd(design, nv = 0)
singular_sq <- sv$d^2
penalty <- min(singular_sq)
weights <- singular_sq / (singular_sq + penalty)
sigma <- 1  # Illustrative known null SD in the dataset's response units.
scores <- drop(crossprod(sv$u, (y - mean(y)) / sigma))
q <- sum(weights * scores^2)

at_budget <- function(budget, alpha) {
    ans <- quad_tail(q, weights, max_terms = budget)
    cutoff <- log(alpha)
    decisive <- if (ans$log_upper < cutoff) "reject" else if
        (ans$log_lower >= cutoff) "do_not_reject" else "undecided"
    data.frame(alpha = alpha, decision = decisive, ans)
}

# Compare the whole interval with a pre-specified threshold.
print(rbind(at_budget(4L, 1e-36), at_budget(1000L, 1e-36)), digits = 15)
