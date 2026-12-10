workflow_name <- function(x) {
    chartr("ABCDEFGHIJKLMNOPQRSTUVWXYZ", "abcdefghijklmnopqrstuvwxyz", trimws(x))
}

workflow_error <- function(path, line, column, detail) {
    tryCatch(csv_error(line, column, detail),
             error = function(e) stop(path, ": ", conditionMessage(e), call. = FALSE))
}

workflow_read <- function(path, required) {
    records <- tryCatch(
        withCallingHandlers(readLines(path, encoding = "UTF-8"), warning = function(w) {
            prefix <- sub("%s.*$", "", gettext("incomplete final line found on '%s'", domain = "R"))
            if (startsWith(conditionMessage(w), prefix)) invokeRestart("muffleWarning")
            stop(conditionMessage(w), call. = FALSE)
        }),
        error = function(e) stop(path, ": ", conditionMessage(e), ". Check the input file.", call. = FALSE)
    )
    records <- drop_bom(records)
    fail <- function(line, column, detail) workflow_error(path, line, column, detail)
    fields <- function(line) {
        tryCatch(csv_fields(records[line], line),
                 error = function(e) stop(path, ": ", conditionMessage(e), call. = FALSE))
    }

    invalid <- which(!validUTF8(records))[1L]
    if (!is.na(invalid)) fail(invalid, 1L, "expected UTF-8 text. Save as UTF-8 CSV.")
    lines <- which(nzchar(trimws(records)))
    if (!length(lines)) fail(1L, 1L, "add a CSV header and at least one data row.")
    header_line <- lines[1L]
    original <- trimws(fields(header_line))
    header <- workflow_name(original)
    if (any(!nzchar(header))) fail(header_line, which(!nzchar(header))[1L], "give each column a name.")
    duplicate <- anyDuplicated(header)
    if (duplicate) fail(header_line, duplicate, "rename or remove the duplicate column.")
    missing <- setdiff(required, header)
    if (length(missing)) fail(header_line, missing[1L], "add the required column and fill it in.")
    if (length(lines) == 1L) fail(header_line + 1L, 1L, "add at least one data row.")
    lines <- lines[-1L]
    values <- vapply(lines, function(line) {
        row <- fields(line)
        if (length(row) < length(header)) {
            fail(line, header[length(row) + 1L], "missing field. Supply a field for each column.")
        }
        if (length(row) > length(header)) {
            fail(line, length(header) + 1L, "extra field. Put quotes around fields containing commas.")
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
