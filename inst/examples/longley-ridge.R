# Fixed-design known-variance Gaussian ridge score test on public predictors.
library(quadTail)
source(system.file("examples", "decision-rule.R", package = "quadTail", mustWork = TRUE),
       local = TRUE)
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
    data.frame(alpha = alpha, decision = interval_decision(ans, alpha = alpha), ans)
}

# The pure-R predicate abstains on diagnostic mixture endpoints.
# The separate Arb verifier in the source repository can check this input.
# Use exact binary64 tokens from sprintf("%a", c(q, weights)).
print(rbind(at_budget(4L, 1e-36), at_budget(1000L, 1e-36)), digits = 15)
