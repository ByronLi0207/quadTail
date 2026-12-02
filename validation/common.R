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

native_methods <- c("joint", "mass", "ratio", "ratio_tight")
as_vector <- function(x) as.numeric(strsplit(x, "|", fixed = TRUE)[[1L]])

# Warm the call once. For fast calls, use three timed batches long enough
# to reduce the effect of the millisecond-resolution R elapsed clock.
time_call <- function(f) {
    elapsed_seconds <- function() unname(proc.time()[["elapsed"]])
    before <- elapsed_seconds()
    value <- f()
    startup <- elapsed_seconds() - before
    reps <- max(1L, min(2500L, ceiling(0.025 / max(startup, 0.00001))))
    batches <- replicate(3L, {
        before <- elapsed_seconds()
        for (i in seq_len(reps)) f()
        (elapsed_seconds() - before) / reps
    })
    list(value = value, ms = 1000 * median(batches), reps = 3L * reps)
}
