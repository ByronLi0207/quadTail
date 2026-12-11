csv_error <- function(line, column, detail) {
    label <- if (length(column) > 1L) "columns" else "column"
    if (is.character(column)) column <- paste(sprintf("'%s'", column), collapse = ", ")
    stop(errorCondition(sprintf("line %d, %s %s: %s", line, label, column, detail),
                        class = "quadtail_csv_error"))
}

csv_require_columns <- function(header, required, line, fail = csv_error, delimiter = ",") {
    missing <- setdiff(required, header)
    if (length(missing) == 1L) {
        fail(line, missing, "missing required column. Add it to the header and every row.")
    }
    if (length(missing) > 1L) {
        separator <- if (delimiter == "\t") "tab" else "comma"
        fail(line, missing, paste0("missing required columns. Add these names to the ", separator,
                                  "-separated header and include a field for each column in every row."))
    }
}

csv_fields <- function(record, line, delimiter = ",") {
    # Match consecutive fields, consuming a delimiter after each (including the last).
    record <- paste0(record, delimiter)
    padding <- if (delimiter == "\t") " *" else "[ \t]*"
    pattern <- paste0('\\G(?:', padding, '"[^"]*(?:""[^"]*)*"', padding,
                      '|[^"', delimiter, ']*)', delimiter)
    fields <- regmatches(record, gregexpr(pattern, record, perl = TRUE))[[1L]]
    if (sum(nchar(fields, type = "bytes")) != nchar(record, type = "bytes")) {
        format <- if (delimiter == "\t") "TSV" else "CSV"
        csv_error(line, length(fields) + 1L, paste("malformed", format,
                  "field. Put quotes around the entire field on one line."))
    }
    fields <- trimws(sub(paste0(delimiter, "$"), "", fields))
    quoted <- startsWith(fields, '"')
    fields[quoted] <- gsub('""', '"',
                           substring(fields[quoted], 2L, nchar(fields[quoted]) - 1L),
                           fixed = TRUE)
    fields
}

csv_numbers <- function(field, line, column, positive_vector = FALSE, allow_subnormal = FALSE,
                        separator = ";", allow_zero = FALSE,
                        subnormal_remedy = "Rescale the statistic and weights by the same factor before export.") {
    decimal <- "(?:[0-9]+|[1-9][0-9]{0,2}(?:,[0-9]{3})+)(?:\\.[0-9]*)?|\\.[0-9]+"
    pattern <- paste0("^[+-]?(?:", decimal, ")(?:[eE][+-]?[0-9]+)?$")
    if (separator == "," && grepl(",", field, fixed = TRUE) && grepl(pattern, trimws(field), perl = TRUE)) {
        csv_error(line, column, paste("ambiguous commas in the eigenvalue field.",
                                     "Remove thousands separators from a single weight or use semicolons between weights."))
    }

    # An appended sentinel preserves an empty item after a trailing separator.
    items <- field
    if (positive_vector) {
        items <- head(strsplit(paste0(field, separator, "end"), separator, fixed = TRUE)[[1L]], -1L)
    }
    items <- trimws(items)
    fail <- function(bad, detail) {
        csv_error(if (length(line) == 1L) line else line[which(bad)[1L]], column, detail)
    }
    missing <- toupper(items) %in% c("", "NA", "N/A")
    if (any(missing)) {
        delimiter <- if (separator == ";") "semicolon" else "comma"
        detail <- if (!positive_vector || length(items) == 1L) "Enter a number." else
            paste0("Fill each item or remove the extra ", delimiter, ".")
        fail(missing, paste("missing value.", detail))
    }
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
        fail(subnormal, paste("number is subnormal.", subnormal_remedy))
    }
    if (positive_vector) {
        if (allow_zero && any(values < 0)) {
            csv_error(line, column, "weights must be nonnegative. Check the eigenvalues.")
        }
        if (!allow_zero && any(values <= 0)) {
            csv_error(line, column, "values must be positive. Enter numbers greater than zero.")
        }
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

read_csv_lines <- function(path, delimiter = ",") {
    withCallingHandlers(readLines(path, encoding = "UTF-8"),
        warning = function(w) {
            detail <- conditionMessage(w)
            prefix <- sub("%s.*$", "", gettext("incomplete final line found on '%s'", domain = "R"))
            if (startsWith(detail, prefix)) invokeRestart("muffleWarning")
            embedded_nul <- gettext("line %d appears to contain an embedded nul", domain = "R")
            line <- suppressWarnings(as.integer(regmatches(detail, regexpr("[0-9]+", detail))))
            if (length(line) && !is.na(line) && detail == sprintf(embedded_nul, line)) {
                format <- if (delimiter == "\t") "TSV" else "CSV"
                csv_error(line, 1L, paste0("expected UTF-8 text without embedded NUL bytes. ",
                          "Re-export the file as UTF-8 ", format, "."))
            }
            stop(detail, call. = FALSE)
        }
    )
}

batch_delimiter <- function(path) {
    if (endsWith(tolower(path), ".tsv")) "\t" else ","
}

csv_record_lines <- function(records, delimiter) {
    # A line of tabs represents empty fields in TSV.
    whitespace <- if (delimiter == "\t") "[ \r\n]" else "[ \t\r\n]"
    which(nzchar(trimws(records, whitespace = whitespace)))
}

csv_match_columns <- function(header, line, aliases) {
    standard <- names(aliases)
    columns <- match(standard, header)
    normalized <- gsub("[\\h\\v-]+", "_", header, perl = TRUE)
    for (i in which(is.na(columns))) {
        candidates <- which(normalized %in% aliases[[i]])
        if (length(candidates) > 1L) {
            csv_error(line, standard[i], paste0("ambiguous aliases: ",
                      paste(header[candidates], collapse = ", "), ". Use the standard column name."))
        }
        if (length(candidates)) columns[i] <- candidates
    }
    setNames(columns, standard)
}

batch_columns <- function(header, line, required = c("test_id", "statistic", "weights"), delimiter = ",") {
    aliases <- list(test_id = c("test_id", "gene", "gene_id", "region", "region_id", "set_id"),
                    statistic = c("statistic", "q", "skat_q", "q_statistic", "test_statistic"),
                    weights = c("eigenvalues", "eigen_values", "lambda"))
    columns <- csv_match_columns(header, line, aliases[required])
    csv_require_columns(names(columns)[!is.na(columns)], required, line, delimiter = delimiter)
    columns
}

batch_csv <- function(path, max_terms, details, output_file = stdout(), warn = TRUE,
                      drop_small_weights = NULL, retry_split = NULL, source_path = path) {
    delimiter <- batch_delimiter(path)
    format <- if (delimiter == "\t") "TSV" else "CSV"
    records <- drop_bom(read_csv_lines(path, delimiter))
    invalid <- match(FALSE, validUTF8(records), nomatch = 0L)
    if (invalid) csv_error(invalid, 1L, paste0("expected UTF-8 text. Save the file as UTF-8 ", format, "."))
    lines <- csv_record_lines(records, delimiter)
    if (!length(lines)) csv_error(1L, 1L, "add a header with test_id, statistic and weights.")

    header_line <- lines[1L]
    header_record <- records[header_line]
    if (delimiter == "," && !grepl(",", header_record, fixed = TRUE) && grepl(";", header_record, fixed = TRUE)) {
        csv_error(header_line, 1L, paste("expected a comma-separated header.",
                                        "Export a comma-separated UTF-8 CSV and use a decimal point."))
    }
    original <- trimws(csv_fields(header_record, header_line, delimiter), whitespace = "[\\h\\v]")
    header <- chartr("ABCDEFGHIJKLMNOPQRSTUVWXYZ", "abcdefghijklmnopqrstuvwxyz", original)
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
    columns <- c(batch_columns(header, header_line, delimiter = delimiter),
                 csv_match_columns(header, header_line, list(df = "degrees_of_freedom")))
    columns <- columns[!is.na(columns)]
    if (length(lines) == 1L) csv_error(header_line + 1L, 1L, "add at least one test below the header.")

    source_names <- setNames(header[columns], names(columns))
    df_column <- unname(source_names["df"])
    has_df <- !is.na(df_column)
    id_column <- source_names[["test_id"]]
    statistic_column <- source_names[["statistic"]]
    weights_column <- source_names[["weights"]]
    eigenvalue_column <- weights_column != "weights"
    filter_weights <- !is.null(drop_small_weights)
    rows <- lapply(lines[-1L], function(line) {
        fields <- csv_fields(records[line], line, delimiter)
        width <- length(fields)
        if (width < length(header)) {
            csv_error(line, header[width + 1L], "missing field. Supply a field for each header column.")
        }
        if (width > length(header)) {
            separators <- if (delimiter == "\t") "tabs" else "commas"
            csv_error(line, length(header) + 1L,
                      paste0("extra field. Use quotes around fields containing ", separators, "."))
        }
        names(fields) <- header
        id <- fields[[id_column]]
        if (!nzchar(trimws(id))) csv_error(line, id_column, "test ID is empty. Enter an ID for the test.")
        statistic <- csv_numbers(fields[[statistic_column]], line, statistic_column)
        weights_field <- fields[[weights_column]]
        # A single comma-grouped weight in the standard column remains a number.
        separator <- if (eigenvalue_column && !grepl(";", weights_field, fixed = TRUE)) "," else ";"
        weights <- csv_numbers(weights_field, line, weights_column, positive_vector = TRUE,
                               allow_subnormal = filter_weights, separator = separator,
                               allow_zero = filter_weights)
        df_field <- "1"
        df <- 1
        if (has_df) {
            df_field <- fields[[df_column]]
            df <- csv_numbers(df_field, line, df_column, positive_vector = TRUE,
                              subnormal_remedy = "Use a positive df in the normal double-precision range.")
            if (!(length(df) %in% c(1L, length(weights)))) {
                csv_error(line, df_column, "expected one value or one per weight. Correct the semicolon-separated list.")
            }
        }

        dropped <- 0L
        if (filter_weights) {
            keep <- weights > 0
            if (drop_small_weights > 0 && any(keep)) {
                keep <- weights / max(weights) > drop_small_weights
            }
            if (!any(keep)) {
                csv_error(line, weights_column,
                          "no positive weights remain after filtering. Supply at least one positive weight.")
            }
            dropped <- sum(!keep)
            weights <- weights[keep]
            if (any(weights < .Machine$double.xmin)) {
                csv_error(line, weights_column,
                          "retained weight is subnormal. Rescale the statistic and weights by the same factor before export.")
            }
            if (length(df) > 1L) df <- df[keep]
        }

        # Key by validated text to avoid rounding distinct numbers to the
        # same printed value. Neither numeric field can contain a pipe.
        list(id = id, statistic = statistic, weights = weights, df = df, dropped = dropped,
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
        if (!is.null(retry_split)) {
            pending <- which(tail$status == "split" & !tail$tolerance_met)
            if (length(pending)) {
                retried <- quadTail::quad_tail(statistic[i[pending]], config$weights, config$df,
                                               max_terms = retry_split)
                narrower <- retried$log_upper - retried$log_lower <
                    tail$log_upper[pending] - tail$log_lower[pending]
                use <- retried$tolerance_met | (retried$status != "numeric_limit" & narrower)
                tail[pending[use], ] <- retried[use, , drop = FALSE]
            }
        }
        log_lower[i] <- tail$log_lower
        log_upper[i] <- tail$log_upper
        status[i] <- tail$status
        tolerance_met[i] <- tail$tolerance_met
        precision_limited[i] <- tail$precision_limited
        if (details) terms[i] <- tail$terms
    }
    unresolved <- status == "numeric_limit"
    p_upper <- exp(log_upper)
    log10_p_upper <- log_upper / log(10)
    p_upper[unresolved] <- NA_real_
    log10_p_upper[unresolved] <- NA_real_
    result <- data.frame(p_upper, log_lower, log_upper, status, tolerance_met, precision_limited,
                         log10_p_upper)
    if (details) result$terms <- terms
    # Format the ASCII columns with write.table and write IDs without locale conversion.
    output <- utils::capture.output(
        utils::write.table(result, sep = ",", row.names = FALSE, quote = 1L)
    )
    ids <- gsub('"', '""', test_id, fixed = TRUE)
    output <- c(paste0('"test_id",', output[1L]), paste0('"', ids, '",', output[-1L]))
    writeLines(enc2utf8(output), con = output_file, useBytes = TRUE)
    if (warn && any(source_names != names(columns))) {
        mapping <- paste0(names(columns), "='", original[columns], "'")
        message("Input columns: ", paste(mapping, collapse = ", "), ".")
    }
    if (warn && filter_weights) {
        dropped <- vapply(rows, function(row) row$dropped, 0L)
        if (any(dropped > 0L)) {
            message("Dropped ", sum(dropped), " weights at relative cutoff ", format(drop_small_weights),
                    " across ", sum(dropped > 0L), " test(s). Bounds use the retained weights.")
        }
    }
    numeric_count <- sum(unresolved)
    missed <- which(!tolerance_met)
    if (warn && length(missed)) {
        affected <- split(lines[-1L][missed], status[missed])
        locations <- vapply(affected, function(line) {
            label <- if (length(line) == 1L) "line" else "lines"
            paste(label, paste(line, collapse = ", "))
        }, "")
        input <- sprintf("'%s'", c(statistic_column, weights_column))
        inputs <- if (has_df) paste0(paste(input, collapse = ", "), " and '", df_column, "'") else
            paste(input, collapse = " and ")
        advice <- c(
            paste0("Review input columns ", inputs, ". Check the log bounds before using p_upper."),
            if ("term_limit" %in% names(affected)) "Try a higher --max-terms for term_limit rows.",
            if (numeric_count) paste0("No p-value for ", numeric_count,
                                      " test(s). Try a method with higher precision for numeric_limit rows.")
        )
        message("Warning: ", source_path, ": ", length(missed), " test(s) missed the truncation target (",
                paste(names(locations), "at", locations, collapse = ", "), "). ",
                paste(advice, collapse = " "))
    }
    invisible(numeric_count)
}

batch_usage <- paste(
    "Usage: Rscript --vanilla -e \"source(system.file('scripts', 'quad-tail-batch.R',",
    "package = 'quadTail', mustWork = TRUE))\" [--max-terms N] [--retry-split N]",
    "[--drop-small-weights REL] [--details] INPUT.csv (or INPUT.tsv)"
)

batch_term_budget <- function(args, flag) {
    n <- if (length(args) && grepl("^[0-9]+$", args[1L])) as.numeric(args[1L]) else 0
    if (n < 1 || n >= .Machine$integer.max) {
        stop(flag, " needs an integer from 1 through 2147483646.", call. = FALSE)
    }
    as.integer(n)
}

batch_args <- function(args) {
    options <- list(path = NULL, max_terms = NULL, details = FALSE,
                    drop_small_weights = NULL, retry_split = NULL)
    while (length(args)) {
        arg <- args[1L]
        args <- args[-1L]
        if (arg %in% c("--max-terms", "--retry-split")) {
            key <- if (arg == "--max-terms") "max_terms" else "retry_split"
            if (!is.null(options[[key]])) stop("Use ", arg, " only once.", call. = FALSE)
            options[[key]] <- batch_term_budget(args, arg)
            args <- args[-1L]
        } else if (arg == "--drop-small-weights") {
            if (!is.null(options$drop_small_weights)) {
                stop("Use --drop-small-weights only once.", call. = FALSE)
            }
            detail <- paste("--drop-small-weights needs a relative cutoff from 0 up to but below 1.",
                            "Use a decimal point, as in 0.125.")
            if (!length(args)) stop(detail, call. = FALSE)
            rel <- tryCatch(csv_numbers(args[1L], 1L, arg, allow_subnormal = TRUE),
                            quadtail_csv_error = function(e) stop(detail, call. = FALSE))
            if (rel < 0 || rel >= 1) stop(detail, call. = FALSE)
            options$drop_small_weights <- rel
            args <- args[-1L]
        } else if (arg == "--details") {
            options$details <- TRUE
        } else if (is.null(options$path) && nzchar(arg) && !startsWith(arg, "-")) {
            options$path <- arg
        } else {
            stop("Expected one CSV or TSV file path. ", batch_usage, call. = FALSE)
        }
    }
    if (is.null(options$path)) stop("Expected a CSV or TSV file path. ", batch_usage, call. = FALSE)
    if (!is.null(options$retry_split)) {
        initial <- if (is.null(options$max_terms)) formals(quadTail::quad_tail)$max_terms else options$max_terms
        if (options$retry_split <= initial) {
            stop("--retry-split must exceed the initial term budget (", initial, ").", call. = FALSE)
        }
    }
    options
}

args <- commandArgs(trailingOnly = TRUE)
if (length(args) == 1L && args %in% c("--help", "-h")) {
    writeLines(c(batch_usage, "", "Use one test per line in a UTF-8 CSV or a tab-separated .tsv file.",
                 "The output is CSV. The input columns are:",
                 "  test_id     Test identifier",
                 "  statistic   Observed quadratic-form statistic",
                 "  weights     Positive null distribution weights separated by semicolons",
                 "  df          Optional positive degrees of freedom separated by semicolons",
                 "              Degrees of Freedom is a fallback header. Use one value or one per weight.",
                 "              Omit both headers to use 1.",
                 "              Gene, Q and Eigenvalues are SKAT-style aliases.",
                 '              Use quoted comma lists in Eigenvalues, as in "2,0.001,0".',
                 "", 'Use a decimal point. Quote fields with thousands commas, as in "6,000".',
                 "A grouped number must start with 1-9 and have three digits after each comma.",
                 "Rescale subnormal statistics and weights together before export.",
                 "", "Use --max-terms N to raise the series limit for term_limit rows.",
                 "Use --retry-split N to retry unresolved split rows with a higher limit.",
                 "Use --drop-small-weights REL to drop weights at or below REL times the row maximum.",
                 "Use --details to append the reported term count as the terms column.",
                 "", "Use --skat-export --help for a continuous SKAT export.",
                 "Use --skat-scan-export --help to export an existing continuous SKAT scan.",
                 "Use --skat-scan-review --help to review a saved scan at its original cutoff.",
                 "Use --batch-review --help to compute and review one batch in a single command.",
                 "Use --review --help to join batch input and results."))
    quit(save = "no", status = 0L)
}
review_modes <- c("--review", "--batch-review", "--skat-scan-review")
if (length(args) && args[1L] %in% c("--skat-export", "--skat-scan-export", review_modes)) {
    status <- tryCatch({
        scripts <- system.file("scripts", package = "quadTail", mustWork = TRUE)
        source(file.path(scripts, "quad-tail-workflow.R"), local = TRUE)
        if (startsWith(args[1L], "--skat-")) {
            source(file.path(scripts, "quad-tail-skat.R"), local = TRUE)
        }
        if (args[1L] %in% review_modes) {
            source(file.path(scripts, "quad-tail-review.R"), local = TRUE)
            review_command(args[-1L], args[1L])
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
    do.call(batch_csv, options)
}, error = function(e) {
    location <- if (is.null(path)) "" else paste0(path, ": ")
    message("Error: ", location, conditionMessage(e))
    quit(save = "no", status = 1L)
})
if (unresolved > 0L) {
    quit(save = "no", status = 2L)
}
