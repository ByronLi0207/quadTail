csv_error <- function(line, column, detail) {
    label <- if (length(column) > 1L) "columns" else "column"
    if (is.character(column)) column <- paste(sprintf("'%s'", column), collapse = ", ")
    stop(sprintf("line %d, %s %s: %s", line, label, column, detail), call. = FALSE)
}

csv_require_columns <- function(header, required, line, fail = csv_error) {
    missing <- setdiff(required, header)
    if (length(missing) == 1L) {
        fail(line, missing, "missing required column. Add it to the header and every row.")
    }
    if (length(missing) > 1L) {
        fail(line, missing, paste("missing required columns. Add these names to the comma-separated header",
                                  "and include a field for each column in every row."))
    }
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

csv_numbers <- function(field, line, column, positive_vector = FALSE, allow_subnormal = FALSE) {
    # An appended sentinel preserves an empty item after a trailing semicolon.
    items <- field
    if (positive_vector) {
        items <- head(strsplit(paste0(field, ";end"), ";", fixed = TRUE)[[1L]], -1L)
    }
    items <- trimws(items)
    fail <- function(bad, detail) {
        csv_error(if (length(line) == 1L) line else line[which(bad)[1L]], column, detail)
    }
    missing <- toupper(items) %in% c("", "NA", "N/A")
    if (any(missing)) {
        detail <- if (!positive_vector || length(items) == 1L) "Enter a number." else
            "Fill each item or remove the extra semicolon."
        fail(missing, paste("missing value.", detail))
    }
    decimal <- "(?:[0-9]+|[1-9][0-9]{0,2}(?:,[0-9]{3})+)(?:\\.[0-9]*)?|\\.[0-9]+"
    pattern <- paste0("^[+-]?(?:", decimal, ")(?:[eE][+-]?[0-9]+)?$")
    invalid <- !grepl(pattern, items, perl = TRUE)
    if (any(invalid)) {
        fail(invalid, "invalid number. Use a decimal point, as in 0.125, or standard thousands grouping, as in 1,234.5.")
    }
    values <- as.numeric(gsub(",", "", items, fixed = TRUE))
    nonzero <- grepl("[1-9]", sub("[eE].*$", "", items))
    outside <- !is.finite(values) | (values == 0 & nonzero)
    if (any(outside)) {
        fail(outside, "number is outside the double-precision range. Check the exponent.")
    }
    subnormal <- values != 0 & abs(values) < .Machine$double.xmin
    if (!allow_subnormal && any(subnormal)) {
        remedy <- if (column == "df") "Use a positive df in the normal double-precision range." else
            "Rescale the statistic and weights by the same factor before export."
        fail(subnormal, paste("number is subnormal.", remedy))
    }
    if (positive_vector && any(values <= 0)) {
        csv_error(line, column, "values must be positive. Enter numbers greater than zero.")
    }
    values
}

# Excel and the export command start UTF-8 files with a byte-order mark.
# Drop it by bytes so the result does not depend on the session locale.
drop_bom <- function(records) {
    if (!length(records)) return(records)
    first <- charToRaw(records[1L])
    if (length(first) >= 3L && identical(first[1:3], as.raw(c(0xef, 0xbb, 0xbf)))) {
        records[1L] <- rawToChar(first[-(1:3)])
        Encoding(records[1L]) <- "UTF-8"
    }
    records
}

read_csv_lines <- function(path) {
    withCallingHandlers(readLines(path, encoding = "UTF-8"),
        warning = function(w) {
            prefix <- sub("%s.*$", "", gettext("incomplete final line found on '%s'", domain = "R"))
            if (startsWith(conditionMessage(w), prefix)) invokeRestart("muffleWarning")
            stop(conditionMessage(w), call. = FALSE)
        }
    )
}

batch_csv <- function(path, max_terms, details, output_file = stdout(), warn = TRUE) {
    records <- drop_bom(read_csv_lines(path))
    invalid <- match(FALSE, validUTF8(records), nomatch = 0L)
    if (invalid) csv_error(invalid, 1L, "expected UTF-8 text. Save the file as UTF-8 CSV.")
    lines <- which(nzchar(trimws(records)))
    if (!length(lines)) csv_error(1L, 1L, "add a header with test_id, statistic and weights.")

    header_line <- lines[1L]
    header <- trimws(csv_fields(records[header_line], header_line))
    header <- chartr("ABCDEFGHIJKLMNOPQRSTUVWXYZ", "abcdefghijklmnopqrstuvwxyz", header)
    empty <- match("", header, nomatch = 0L)
    if (empty) {
        detail <- "column name is empty. Give each column a name."
        if (empty == 1L) {
            detail <- paste(detail, "If write.csv() added row names, export with row.names = FALSE.")
        }
        csv_error(header_line, empty, detail)
    }
    duplicate <- anyDuplicated(header)
    if (duplicate) {
        csv_error(header_line, duplicate, paste0("duplicate column name '", header[duplicate],
                  "'. Rename or remove the duplicate column."))
    }
    csv_require_columns(header, c("test_id", "statistic", "weights"), header_line)
    if (length(lines) == 1L) csv_error(header_line + 1L, 1L, "add at least one test below the header.")

    has_df <- "df" %in% header
    rows <- lapply(lines[-1L], function(line) {
        fields <- csv_fields(records[line], line)
        width <- length(fields)
        if (width < length(header)) {
            csv_error(line, header[width + 1L], "missing field. Supply a field for each header column.")
        }
        if (width > length(header)) {
            csv_error(line, length(header) + 1L, "extra field. Use quotes around fields containing commas.")
        }
        names(fields) <- header
        id <- fields[["test_id"]]
        if (!nzchar(trimws(id))) csv_error(line, "test_id", "test ID is empty. Enter an ID for the test.")
        statistic <- csv_numbers(fields[["statistic"]], line, "statistic")
        weights_field <- fields[["weights"]]
        weights <- csv_numbers(weights_field, line, "weights", positive_vector = TRUE)
        df_field <- "1"
        df <- 1
        if (has_df) {
            df_field <- fields[["df"]]
            df <- csv_numbers(df_field, line, "df", positive_vector = TRUE)
            if (!(length(df) %in% c(1L, length(weights)))) {
                csv_error(line, "df", "expected one value or one per weight. Correct the semicolon-separated list.")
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
    if (details) terms <- integer(count)
    if (is.null(max_terms)) max_terms <- formals(quadTail::quad_tail)$max_terms
    for (i in groups) {
        config <- rows[[i[1L]]]
        tail <- quadTail::quad_tail(statistic[i], config$weights, config$df, max_terms = max_terms)
        log_lower[i] <- tail$log_lower
        log_upper[i] <- tail$log_upper
        status[i] <- tail$status
        tolerance_met[i] <- tail$tolerance_met
        precision_limited[i] <- tail$precision_limited
        if (details) terms[i] <- tail$terms
    }
    unresolved <- status == "numeric_limit"
    p_upper <- exp(log_upper)
    p_upper[unresolved] <- NA_real_
    result <- data.frame(p_upper, log_lower, log_upper, status, tolerance_met, precision_limited)
    if (details) result$terms <- terms
    # Format the ASCII columns with write.table and write IDs without locale conversion.
    output <- utils::capture.output(
        utils::write.table(result, sep = ",", row.names = FALSE, quote = 1L)
    )
    ids <- gsub('"', '""', test_id, fixed = TRUE)
    output <- c(paste0('"test_id",', output[1L]), paste0('"', ids, '",', output[-1L]))
    writeLines(enc2utf8(output), con = output_file, useBytes = TRUE)
    numeric_count <- sum(unresolved)
    missed <- which(!tolerance_met)
    if (warn && length(missed)) {
        affected <- split(lines[-1L][missed], status[missed])
        locations <- vapply(affected, function(line) {
            label <- if (length(line) == 1L) "line" else "lines"
            paste(label, paste(line, collapse = ", "))
        }, "")
        columns <- if (has_df) "'statistic', 'weights' and 'df'" else "'statistic' and 'weights'"
        advice <- c(
            paste0("Review input columns ", columns, ". Check the log bounds before using p_upper."),
            if ("term_limit" %in% names(affected)) "Try a higher --max-terms for term_limit rows.",
            if (numeric_count) paste0("No p-value for ", numeric_count,
                                      " test(s). Try a method with higher precision for numeric_limit rows.")
        )
        message("Warning: ", path, ": ", length(missed), " test(s) missed the truncation target (",
                paste(names(locations), "at", locations, collapse = ", "), "). ",
                paste(advice, collapse = " "))
    }
    invisible(numeric_count)
}

batch_usage <- paste(
    "Usage: Rscript --vanilla -e \"source(system.file('scripts', 'quad-tail-batch.R',",
    "package = 'quadTail', mustWork = TRUE))\" [--max-terms N] [--details] INPUT.csv"
)

batch_args <- function(args) {
    path <- max_terms <- NULL
    details <- FALSE
    while (length(args)) {
        arg <- args[1L]
        args <- args[-1L]
        if (arg == "--max-terms") {
            if (!is.null(max_terms)) stop("Use --max-terms only once.", call. = FALSE)
            n <- if (length(args) && grepl("^[0-9]+$", args[1L])) as.numeric(args[1L]) else 0
            if (n < 1 || n >= .Machine$integer.max) {
                stop("--max-terms needs an integer from 1 through 2147483646.", call. = FALSE)
            }
            max_terms <- as.integer(n)
            args <- args[-1L]
        } else if (arg == "--details") {
            details <- TRUE
        } else if (is.null(path) && nzchar(arg) && !startsWith(arg, "-")) {
            path <- arg
        } else {
            stop("Expected one CSV file path. ", batch_usage, call. = FALSE)
        }
    }
    if (is.null(path)) stop("Expected a CSV file path. ", batch_usage, call. = FALSE)
    list(path = path, max_terms = max_terms, details = details)
}

args <- commandArgs(trailingOnly = TRUE)
if (length(args) == 1L && args %in% c("--help", "-h")) {
    writeLines(c(batch_usage, "", "Use one test per line in a UTF-8 CSV with these columns.",
                 "  test_id     Test identifier",
                 "  statistic   Observed quadratic-form statistic",
                 "  weights     Positive null distribution weights separated by semicolons",
                 "  df          Optional positive degrees of freedom separated by semicolons",
                 "              Use one value or one per weight. Omit the column to use 1.",
                 "", 'Use a decimal point. Quote fields with thousands commas, as in "6,000".',
                 "A grouped number must start with 1-9 and have three digits after each comma.",
                 "Rescale subnormal statistics and weights together before export.",
                 "", "Use --max-terms N to raise the series limit for term_limit rows.",
                 "Use --details to append the reported term count as the terms column.",
                 "", "Use --skat-export --help for a continuous SKAT export.",
                 "Use --skat-scan-export --help to export an existing continuous SKAT scan.",
                 "Use --skat-scan-review --help to review a saved scan at its original cutoff.",
                 "Use --review --help to join batch input and results."))
    quit(save = "no", status = 0L)
}
if (length(args) && args[1L] %in% c("--skat-export", "--skat-scan-export", "--skat-scan-review", "--review")) {
    status <- tryCatch({
        scripts <- system.file("scripts", package = "quadTail", mustWork = TRUE)
        source(file.path(scripts, "quad-tail-workflow.R"), local = TRUE)
        if (args[1L] != "--review") {
            source(file.path(scripts, "quad-tail-skat.R"), local = TRUE)
        }
        if (args[1L] %in% c("--review", "--skat-scan-review")) {
            source(file.path(scripts, "quad-tail-review.R"), local = TRUE)
            review_command(args[-1L], from_scan = args[1L] == "--skat-scan-review")
        } else if (args[1L] == "--skat-export") {
            skat_export_command(args[-1L])
        } else {
            skat_scan_export_command(args[-1L])
        }
        0L
    }, error = function(e) {
        message("Error: ", conditionMessage(e))
        1L
    })
    quit(save = "no", status = status)
}
path <- NULL
unresolved <- tryCatch({
    options <- batch_args(args)
    path <- options$path
    batch_csv(path, options$max_terms, options$details)
}, error = function(e) {
    location <- if (is.null(path)) "" else paste0(path, ": ")
    message("Error: ", location, conditionMessage(e))
    quit(save = "no", status = 1L)
})
if (unresolved > 0L) {
    quit(save = "no", status = 2L)
}
