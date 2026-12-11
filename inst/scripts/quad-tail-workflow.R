workflow_name <- function(x) {
    chartr("ABCDEFGHIJKLMNOPQRSTUVWXYZ", "abcdefghijklmnopqrstuvwxyz", trimws(x))
}

workflow_error <- function(path, line, column, detail) {
    tryCatch(csv_error(line, column, detail),
             error = function(e) stop(path, ": ", conditionMessage(e), call. = FALSE))
}

workflow_read <- function(path, required, delimiter = ",", read_path = path) {
    format <- if (delimiter == "\t") "TSV" else "CSV"
    records <- tryCatch(
        read_csv_lines(read_path, delimiter),
        error = function(e) {
            advice <- if (inherits(e, "quadtail_csv_error")) "" else ". Check the input file."
            stop(path, ": ", conditionMessage(e), advice, call. = FALSE)
        }
    )
    records <- drop_bom(records)
    fail <- function(line, column, detail) workflow_error(path, line, column, detail)
    fields <- function(line) {
        tryCatch(csv_fields(records[line], line, delimiter),
                 error = function(e) stop(path, ": ", conditionMessage(e), call. = FALSE))
    }

    invalid <- which(!validUTF8(records))[1L]
    if (!is.na(invalid)) fail(invalid, 1L, paste0("expected UTF-8 text. Save as UTF-8 ", format, "."))
    lines <- csv_record_lines(records, delimiter)
    if (!length(lines)) fail(1L, 1L, paste("add a", format, "header and at least one data row."))
    header_line <- lines[1L]
    original <- trimws(fields(header_line), whitespace = "[\\h\\v]")
    header <- workflow_name(original)
    if (any(!nzchar(header))) fail(header_line, which(!nzchar(header))[1L], "give each column a name.")
    duplicate <- anyDuplicated(header)
    if (duplicate) fail(header_line, duplicate, "rename or remove the duplicate column.")
    csv_require_columns(header, required, header_line, fail, delimiter)
    if (length(lines) == 1L) fail(header_line + 1L, 1L, "add at least one data row.")
    lines <- lines[-1L]
    values <- vapply(lines, function(line) {
        row <- fields(line)
        if (length(row) < length(header)) {
            fail(line, header[length(row) + 1L], "missing field. Supply a field for each column.")
        }
        if (length(row) > length(header)) {
            separators <- if (delimiter == "\t") "tabs" else "commas"
            fail(line, length(header) + 1L,
                 paste0("extra field. Put quotes around fields containing ", separators, "."))
        }
        row
    }, character(length(header)))
    dim(values) <- c(length(header), length(lines))
    columns <- setNames(lapply(seq_along(header), function(j) values[j, ]), header)
    list(path = path, header_line = header_line, lines = lines, columns = columns, header = original)
}

workflow_number <- function(input, column, allow_subnormal = FALSE) {
    tryCatch(csv_numbers(input$columns[[column]], input$lines, column,
                         allow_subnormal = allow_subnormal),
             error = function(e) stop(input$path, ": ", conditionMessage(e), call. = FALSE))
}

workflow_threshold_text <- function(value) {
    short <- sprintf("%.8g", value)
    if (as.numeric(short) == value) short else sprintf("%.17g", value)
}

workflow_marker_counts <- function(columns, parse, fail) {
    labels <- c(n.marker.all = "N.Marker.All", n.marker.test = "N.Marker.Test")
    fields <- intersect(names(labels), columns)
    counts <- setNames(lapply(fields, function(column) {
        label <- labels[[column]]
        values <- parse(column, label)
        bad <- which(values < 0 | values != trunc(values) | values >= 2^53)
        if (length(bad)) fail(bad[1L], label, "enter the original nonnegative whole marker count below 2^53.")
        values
    }), labels[fields])
    if (length(counts) == 2L) {
        bad <- which(counts$N.Marker.Test > counts$N.Marker.All)
        if (length(bad)) fail(bad[1L], "N.Marker.Test", "use the original count. It cannot exceed N.Marker.All.")
    }
    counts
}

workflow_scan_threshold <- function(columns, fail) {
    fields <- c("scan_cutoff", "scan_alpha", "scan_planned_tests")
    saved <- intersect(fields, names(columns))
    if (!length(saved)) return(NULL)
    plan <- fields[-1L]
    if (any(plan %in% saved) && !all(plan %in% saved)) {
        fail(1L, setdiff(plan, saved)[1L], "supply both alpha and the original planned test count.")
    }
    for (column in saved) {
        values <- columns[[column]]
        if (column == "scan_planned_tests") {
            invalid <- !is.finite(values) | values < 1 | values != trunc(values) | values >= 2^53
            remedy <- "enter a positive whole number below 2^53 for the original planned test count."
        } else {
            invalid <- !is.finite(values) | values <= 0 | values > 1
            remedy <- "enter a probability greater than 0 and at most 1."
        }
        if (any(invalid)) fail(which(invalid)[1L], column, remedy)
        other <- which(values != values[1L])
        if (length(other)) fail(other[1L], column, "use the same original scan value on every row.")
    }
    if ("scan_cutoff" %in% saved) {
        return(list(cutoff = columns$scan_cutoff[1L], alpha = NA_real_, source = "scan_cutoff",
                    description = "Saved scan cutoff."))
    }
    alpha <- columns$scan_alpha[1L]
    tests <- columns$scan_planned_tests[1L]
    cutoff <- alpha / tests
    if (cutoff == 0) {
        fail(1L, "scan_alpha", "alpha divided by the planned test count is too small to store. Check the saved values.")
    }
    list(cutoff = cutoff, alpha = alpha, source = "scan_alpha_and_planned_tests",
         description = paste0("Saved scan alpha ", workflow_threshold_text(alpha), " / ",
                              formatC(tests, format = "f", digits = 0L, big.mark = ","), " planned tests."))
}

workflow_write_lines <- function(path, output) {
    temporary <- tempfile(".quad-tail-", tmpdir = dirname(path))
    on.exit(unlink(temporary))
    tryCatch({
        writeLines(enc2utf8(output), temporary, useBytes = TRUE)
        if (!file.rename(temporary, path)) stop("could not replace the output file.")
    }, error = function(e) stop(path, ": ", conditionMessage(e), call. = FALSE))
}

workflow_nonempty_columns <- function(data) {
    keep <- vapply(data, function(column) {
        if (is.character(column)) return(any(nzchar(trimws(column), keepNA = TRUE), na.rm = TRUE))
        any(!is.na(column))
    }, logical(1))
    data[keep]
}

workflow_write <- function(path, data) {
    data <- workflow_nonempty_columns(data)
    quote <- function(x) paste0('"', gsub('"', '""', x, fixed = TRUE), '"')
    fields <- lapply(unname(data), function(column) {
        value <- if (is.character(column)) quote(column) else as.character(column)
        value[is.na(column)] <- ""
        value
    })
    # The BOM tells Excel to read UTF-8. Avoid locale conversion of text fields.
    header <- paste0("\ufeff", paste(quote(names(data)), collapse = ","))
    workflow_write_lines(path, c(header, do.call(paste, c(fields, list(sep = ",")))))
}
