# Preserve all binary64 digits in numeric columns used to compute errors.
write_numeric_csv <- function(x, path) {
    quote_columns <- which(vapply(x, is.character, FALSE))
    formatted <- lapply(x, function(column) {
        if (!is.double(column)) return(column)
        value <- sprintf("%.17g", column)
        value[is.na(column)] <- NA_character_
        value
    })
    write.table(as.data.frame(formatted, stringsAsFactors = FALSE), path,
                sep = ",", row.names = FALSE, quote = quote_columns, qmethod = "double")
}
