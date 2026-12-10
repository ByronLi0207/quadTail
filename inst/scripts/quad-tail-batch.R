csv_error <- function(line, column, detail) {
    if (is.character(column)) column <- paste0("'", column, "'")
    stop(sprintf("line %d, column %s: %s", line, column, detail), call. = FALSE)
}

csv_fields <- function(record, line) {
    # Match consecutive fields, consuming a comma after each (including the last).
    record <- paste0(record, ",")
    pattern <- '\\G(?:[ \t]*"[^"]*(?:""[^"]*)*"[ \t]*|[^",]*),'
    fields <- regmatches(record, gregexpr(pattern, record, perl = TRUE))[[1L]]
    if (sum(nchar(fields, type = "bytes")) != nchar(record, type = "bytes")) {
        csv_error(line, length(fields) + 1L,
                  "malformed CSV field. Put quotes around the entire field on one line.")
    }
    fields <- trimws(sub(",$", "", fields))
    quoted <- startsWith(fields, '"')
    fields[quoted] <- gsub('""', '"',
                           substring(fields[quoted], 2L, nchar(fields[quoted]) - 1L),
                           fixed = TRUE)
    fields
}

csv_numbers <- function(field, line, column, positive_vector = FALSE) {
    # An appended sentinel preserves an empty item after a trailing semicolon.
    items <- field
    if (positive_vector) {
        items <- head(strsplit(paste0(field, ";end"), ";", fixed = TRUE)[[1L]], -1L)
    }
    items <- trimws(items)
    missing <- toupper(items) %in% c("", "NA", "N/A")
    if (any(missing)) {
        detail <- if (length(items) == 1L) "Enter a number." else
            "Fill each item or remove the extra semicolon."
        csv_error(line, column, paste("missing value.", detail))
    }
    decimal <- "(?:[0-9]+|[0-9]{1,3}(?:,[0-9]{3})+)(?:\\.[0-9]*)?|\\.[0-9]+"
    pattern <- paste0("^[+-]?(?:", decimal, ")(?:[eE][+-]?[0-9]+)?$")
    if (any(!grepl(pattern, items, perl = TRUE))) {
        csv_error(line, column, "invalid number. Use a decimal point and standard thousands grouping.")
    }
    values <- as.numeric(gsub(",", "", items, fixed = TRUE))
    nonzero <- grepl("[1-9]", sub("[eE].*$", "", items))
    if (any(!is.finite(values) | (values == 0 & nonzero))) {
        csv_error(line, column, "number is outside the double-precision range")
    }
    if (positive_vector && any(values <= 0)) {
        csv_error(line, column, "values must be positive")
    }
    values
}

batch_csv <- function(path) {
    records <- withCallingHandlers(readLines(path, encoding = "UTF-8"),
        warning = function(w) {
            prefix <- sub("%s.*$", "", gettext("incomplete final line found on '%s'", domain = "R"))
            if (startsWith(conditionMessage(w), prefix)) invokeRestart("muffleWarning")
            stop(conditionMessage(w), call. = FALSE)
        }
    )
    invalid <- match(FALSE, validUTF8(records), nomatch = 0L)
    if (invalid) csv_error(invalid, 1L, "expected UTF-8 text")
    lines <- which(nzchar(trimws(records)))
    if (!length(lines)) csv_error(1L, 1L, "expected a CSV header")

    header_line <- lines[1L]
    header <- trimws(csv_fields(records[header_line], header_line))
    header <- chartr("ABCDEFGHIJKLMNOPQRSTUVWXYZ", "abcdefghijklmnopqrstuvwxyz", header)
    empty <- match("", header, nomatch = 0L)
    if (empty) csv_error(header_line, empty, "column name is empty")
    duplicate <- anyDuplicated(header)
    if (duplicate) csv_error(header_line, duplicate, paste("duplicate column name", header[duplicate]))
    required <- setdiff(c("test_id", "statistic", "weights"), header)
    if (length(required)) csv_error(header_line, required[1L], "missing required column")
    if (length(lines) == 1L) csv_error(header_line + 1L, 1L, "expected at least one test")

    has_df <- "df" %in% header
    rows <- lapply(lines[-1L], function(line) {
        fields <- csv_fields(records[line], line)
        width <- length(fields)
        if (width < length(header)) csv_error(line, header[width + 1L], "missing field")
        if (width > length(header)) {
            csv_error(line, length(header) + 1L, "extra field. Use quotes around fields containing commas.")
        }
        names(fields) <- header
        id <- fields[["test_id"]]
        if (!nzchar(trimws(id))) csv_error(line, "test_id", "test ID is empty")
        statistic <- csv_numbers(fields[["statistic"]], line, "statistic")
        weights_field <- fields[["weights"]]
        weights <- csv_numbers(weights_field, line, "weights", positive_vector = TRUE)
        df_field <- "1"
        df <- 1
        if (has_df) {
            df_field <- fields[["df"]]
            df <- csv_numbers(df_field, line, "df", positive_vector = TRUE)
            if (!(length(df) %in% c(1L, length(weights)))) {
                csv_error(line, "df", "expected one value or one per weight")
            }
        }

        # Key by validated text to avoid rounding distinct numbers to the
        # same printed value. Neither numeric field can contain a pipe.
        list(id = id, statistic = statistic, weights = weights, df = df,
             key = paste(weights_field, df_field, sep = "|"))
    })

    test_id <- vapply(rows, `[[`, "", "id")
    statistic <- vapply(rows, `[[`, 0, "statistic")
    keys <- vapply(rows, `[[`, "", "key")
    groups <- split(seq_along(rows), match(keys, keys))
    count <- length(rows)
    log_lower <- log_upper <- numeric(count)
    status <- character(count)
    tolerance_met <- precision_limited <- logical(count)
    for (i in groups) {
        config <- rows[[i[1L]]]
        tail <- quadTail::quad_tail(statistic[i], config$weights, config$df)
        log_lower[i] <- tail$log_lower
        log_upper[i] <- tail$log_upper
        status[i] <- tail$status
        tolerance_met[i] <- tail$tolerance_met
        precision_limited[i] <- tail$precision_limited
    }
    unresolved <- status == "numeric_limit"
    p_upper <- exp(log_upper)
    p_upper[unresolved] <- NA_real_
    result <- data.frame(test_id, p_upper, log_lower, log_upper,
                         status, tolerance_met, precision_limited)
    utils::write.table(result, stdout(), sep = ",", row.names = FALSE,
                       quote = 1L, qmethod = "double")
    invisible(sum(unresolved))
}

args <- commandArgs(trailingOnly = TRUE)
unresolved <- tryCatch({
    if (length(args) != 1L || !nzchar(args[1L]) || startsWith(args[1L], "-")) {
        stop("Expected a CSV file path. Usage: Rscript --vanilla quad-tail-batch.R INPUT.csv",
             call. = FALSE)
    }
    batch_csv(args[1L])
}, error = function(e) {
    message("Error: ", conditionMessage(e))
    quit(save = "no", status = 1L)
})
if (unresolved > 0L) {
    message("No p-value for ", unresolved,
            " test(s). See rows with status numeric_limit in the CSV output.")
    quit(save = "no", status = 2L)
}
