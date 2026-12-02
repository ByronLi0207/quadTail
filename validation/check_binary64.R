source("validation/common.R")

# On some R 4.5.2 builds this decimal parses to the following higher ULP.
# The CSV's IEEE bytes must carry the Python/reference value regardless of
# the platform's choice of decimal parser.
text <- "0.99991817370156522"
expected <- "3fefff5465d72d38"
legacy <- binary64(as.numeric(text))
recovered <- from_binary64(expected)
stopifnot(identical(binary64(recovered), expected),
          recovered == 0x1.fff5465d72d38p-1,
          binary64(from_binary64("4000000000000000")) == "4000000000000000")
cat(sprintf("Binary64 transport regression passed (legacy decimal parser %s).\n", legacy))
