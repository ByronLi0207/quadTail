# Derive the fixed-design inputs from a public historical benchmark.
# Data: https://stat.ethz.ch/R-manual/R-devel/library/datasets/html/longley.html
# Public benchmark provenance: https://www.itl.nist.gov/div898/strd/general/faq.html
# Distributed with R under https://www.r-project.org/Licenses/
# Only derived scores and eigenweights are written to this repository.
source("validation/ridge_model.R")
source("validation/common.R")
model <- ridge_model()
centered <- (model$response - mean(model$response)) / model$sigma
scores <- drop(crossprod(model$basis, centered))
observed_q <- sum(model$weight * scores^2)
write.csv(
    data.frame(component = seq_along(model$weight), weight = sprintf("%.17g", model$weight),
               df = 1, observed_q = sprintf("%.17g", observed_q),
               weight_binary64 = binary64(model$weight), observed_q_binary64 = binary64(observed_q),
               ridge_penalty = sprintf("%.17g", model$penalty), known_sigma = model$sigma,
               design_rows = nrow(model$design), design_columns = ncol(model$design)),
    "validation/ridge_inputs.csv", row.names = FALSE, quote = FALSE
)
