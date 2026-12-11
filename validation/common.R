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

median_known <- function(x) if (all(is.na(x))) NA_real_ else median(x, na.rm = TRUE)

binary64 <- function(x) {
    vapply(as.double(x), function(value) {
        bytes <- writeBin(value, raw(), size = 8L, endian = "big")
        paste(sprintf("%02x", as.integer(bytes)), collapse = "")
    }, "")
}

from_binary64 <- function(x) {
    stopifnot(all(grepl("^[a-f0-9]{16}$", x)))
    positions <- seq.int(1L, 15L, by = 2L)
    vapply(x, function(value) {
        bytes <- as.raw(strtoi(substring(value, positions, positions + 1L), base = 16L))
        readBin(bytes, "double", n = 1L, size = 8L, endian = "big")
    }, 0, USE.NAMES = FALSE)
}

binary64_vector <- function(x) from_binary64(strsplit(x, "|", fixed = TRUE)[[1L]])

read_reference_grid <- function(path = "validation/references.csv") {
    columns <- c(q_binary64 = "character", weights_binary64 = "character",
                 df_binary64 = "character", rel_tol_binary64 = "character")
    grid <- read.csv(path, stringsAsFactors = FALSE, colClasses = columns)
    grid$q <- from_binary64(grid$q_binary64)
    grid$rel_tol <- from_binary64(grid$rel_tol_binary64)
    grid
}

# Warm the call once. For fast calls, use three timed batches long enough
# to reduce the effect of the millisecond-resolution R elapsed clock.
time_call <- function(f) {
    elapsed_seconds <- function() unname(proc.time()[["elapsed"]])
    before <- elapsed_seconds()
    value <- f()
    startup <- elapsed_seconds() - before
    if (startup < 0.002) {
        before <- elapsed_seconds()
        for (i in seq_len(8L)) f()
        startup <- (elapsed_seconds() - before) / 8
    }
    reps <- max(1L, min(2500L, ceiling(0.025 / max(startup, 0.00001))))
    batches <- replicate(3L, {
        before <- elapsed_seconds()
        for (i in seq_len(reps)) f()
        (elapsed_seconds() - before) / reps
    })
    list(value = value, ms = 1000 * median(batches), reps = 3L * reps)
}
