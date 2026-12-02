# Derive the fixed-design inputs from a public historical benchmark.
# Data: https://stat.ethz.ch/R-manual/R-devel/library/datasets/html/longley.html
# Public benchmark provenance: https://www.itl.nist.gov/div898/strd/general/faq.html
# Distributed with R under https://www.r-project.org/Licenses/
# Only derived scores and eigenweights are written to this repository.
data <- datasets::longley
response <- data[["Employed"]]
design <- scale(data[setdiff(names(data), "Employed")])
sv <- svd(design, nv = 0L)
singular_sq <- sv$d^2
penalty <- min(singular_sq)
weight <- singular_sq / (singular_sq + penalty)

# The assumed known null standard deviation is one in the data's response
# units (thousands). Under the null the response has an unknown intercept
# and independent Gaussian errors. The centered design removes the intercept.
sigma <- 1
scores <- drop(crossprod(sv$u, (response - mean(response)) / sigma))
observed_q <- sum(weight * scores^2)
write.csv(
    data.frame(component = seq_along(weight), weight = sprintf("%.17g", weight),
               df = 1, observed_q = sprintf("%.17g", observed_q),
               ridge_penalty = sprintf("%.17g", penalty), known_sigma = sigma,
               design_rows = nrow(design), design_columns = ncol(design)),
    "validation/ridge_inputs.csv", row.names = FALSE, quote = FALSE
)
