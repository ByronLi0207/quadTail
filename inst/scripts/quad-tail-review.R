review_check <- function(input, column, invalid, detail) {
    row <- match(TRUE, invalid, nomatch = 0L)
    if (row) workflow_error(input$path, input$lines[row], column, detail)
}

review_ids <- function(input, column = "test_id") {
    ids <- input$columns[[column]]
    review_check(input, column, !nzchar(trimws(ids)), "empty test ID. Enter the original test ID.")
    review_check(input, column, duplicated(ids), "duplicate test ID. Use a unique ID for each test.")
    ids
}

review_numbers <- function(input, column, special = numeric(), allow_subnormal = FALSE) {
    index <- match(toupper(trimws(input$columns[[column]])), names(special))
    result <- unname(special[index])
    parse <- is.na(index)
    if (any(parse)) {
        input$lines <- input$lines[parse]
        input$columns[[column]] <- input$columns[[column]][parse]
        result[parse] <- workflow_number(input, column, allow_subnormal = allow_subnormal)
    }
    result
}

review_flag <- function(input, column) {
    flag <- toupper(trimws(input$columns[[column]]))
    review_check(input, column, !flag %in% c("TRUE", "FALSE"),
                 "invalid flag. Use TRUE or FALSE from the quadTail CSV.")
    flag == "TRUE"
}

review_markdown <- function(path, data, summary, focus, inputs, scan_file, cutoff_source, row_cutoffs) {
    escape <- function(value) {
        value <- ifelse(is.na(value), "", as.character(value))
        value <- gsub("&", "&amp;", value, fixed = TRUE)
        value <- gsub("<", "&lt;", value, fixed = TRUE)
        value <- gsub(">", "&gt;", value, fixed = TRUE)
        gsub("|", "&#124;", value, fixed = TRUE)
    }
    if (is.null(cutoff_source) && !is.na(data$review_alpha[1L])) {
        summary <- paste(summary, sprintf("Review alpha %.3g.", data$review_alpha[1L]))
    }
    comparable <- !is.na(data$call_changed)
    if (any(comparable)) {
        summary <- paste(summary, sprintf("%d of %d comparable calls changed.",
                                          sum(data$call_changed[comparable]), sum(comparable)))
    }
    context <- character()
    if (!is.null(cutoff_source)) context <- c(paste("**Cutoff source**", cutoff_source), "")
    context_labels <- c(model = "Model", phenotype_unit = "Trait unit")
    if (focus || length(inputs) == 1L) {
        files <- if (is.null(scan_file)) {
            c(paste("**Batch file**", escape(basename(inputs[1L]))), "",
              if (length(inputs) == 2L) c(paste("**Tail file**", escape(basename(inputs[2L]))), ""))
        } else {
            c(paste("**Source file**", escape(basename(scan_file))), "")
        }
        context <- c(context, files, paste("**quadTail version**", packageVersion("quadTail")), "")
        context_labels <- c(scan_id = "Scan ID", scan_file = "Scan file", cohort = "Cohort", build = "Genome build",
                            collection_date = "Collection date", phenotype = "Trait", context_labels,
                            dosage_unit = "Dosage unit", sample_count = "Samples", rho = "Rho",
                            variant_weights = "Variant weights", old_p_method = "Old p method",
                            skat_version = "SKAT version")
        if (!is.null(scan_file)) context_labels <- context_labels[names(context_labels) != "scan_file"]
    }
    for (column in intersect(names(context_labels), names(data))) {
        value <- unique(data[[column]])
        if (length(value) == 1L && !is.na(value) && nzchar(trimws(value))) {
            context <- c(context, paste0("**", context_labels[[column]], "** ", escape(value)), "")
        }
    }

    labels <- c(test_id = "test_id", station_id = "Station ID", sampling_point = "Sampling Point",
                analyte_pair = "Analyte Pair", gene = "gene", mask = "mask", old_p_value = "Old p",
                p_upper = "Upper p", if (row_cutoffs) c(review_cutoff = "Cutoff"),
                old_call = "Old call", review_result = "New call")
    if (focus) {
        keep <- data$review_result != "above cutoff" | data$call_changed %in% TRUE
        summary <- paste(summary, sprintf("Showing %d of %d tests.", sum(keep), nrow(data)))
        if (!any(keep)) {
            workflow_write_lines(path, c("# Tail review", "", summary, "", context,
                                         "No tests to hand off."))
            return(invisible(NULL))
        }
        data <- data[keep, , drop = FALSE]
    }
    if (focus || !is.null(scan_file)) {
        labels[c("test_id", "gene", "mask", "p_upper")] <- c("Test ID", "Gene", "Mask", "Upper p bound")
    }
    data$review_result <- sub(" cutoff$", "", data$review_result)
    pending <- data$review_result == "review needed"
    reason <- rep("p-value interval spans the cutoff", nrow(data))
    reason[!data$tolerance_met] <- "stopping target not met"
    reason[data$precision_limited & data$tolerance_met] <- "precision limit reached"
    reason[data$status == "split"] <- paste0("split: ", reason[data$status == "split"])
    reason[data$status == "term_limit"] <- "term_limit: reached the series term limit"
    reason[data$status == "numeric_limit"] <- "numeric_limit: outside the numerical range"
    data$review_result[pending] <- paste0("review needed (", reason[pending], ")")
    log_upper <- data$log_upper
    data <- workflow_nonempty_columns(data[intersect(names(labels), names(data))])
    for (column in intersect(c("old_p_value", "p_upper"), names(data))) {
        value <- data[[column]]
        data[[column]] <- ifelse(is.na(value), "", sprintf("%.6g", value))
        if (column == "p_upper") {
            tiny <- !is.na(value) & value < .Machine$double.xmin & is.finite(log_upper)
            log10_p <- log_upper[tiny] / log(10)
            power <- floor(log10_p)
            mantissa <- signif(10^(log10_p - power), 6L)
            carry <- mantissa >= 10
            mantissa[carry] <- 1
            power[carry] <- power[carry] + 1
            data[[column]][tiny] <- sprintf("%.6ge%.0f", mantissa, power)
        }
    }

    row <- function(value) paste0("| ", paste(escape(value), collapse = " | "), " |")
    body <- vapply(seq_len(nrow(data)), function(i) row(unlist(data[i, ], use.names = FALSE)), "")
    table <- c(row(labels[names(data)]), row(rep("---", ncol(data))), body)
    note <- "Calls use unrounded values."
    if ("p_upper" %in% names(data)) {
        note <- paste(labels[["p_upper"]], "is the upper bound of the p-value interval.", note)
    }
    workflow_write_lines(path, c("# Tail review", "", summary, "", context, table, "", note))
}

review_command <- function(args, command) {
    from_scan <- command == "--skat-scan-review"
    from_batch <- command == "--batch-review"
    usage <- switch(command,
        "--skat-scan-review" = "Use --skat-scan-review [--markdown [--focus]] SCAN.rds OUTPUT.",
        "--batch-review" = paste("Use --batch-review [--markdown [--focus]] BATCH.csv OUTPUT",
                                  "[--cutoff P | --row-cutoffs] [--max-terms N]."),
        "--review" = "Use --review [--markdown [--focus]] BATCH.csv TAIL.csv OUTPUT [--cutoff P | --row-cutoffs]."
    )
    if (length(args) == 1L && args %in% c("--help", "-h")) {
        cutoff_help <- if (from_scan) {
            "Save the original cutoff, or alpha and planned_tests, in the scan metadata."
        } else {
            input_help <- if (from_batch) {
                c("Compute new tail bounds from the supplied batch, then rank smaller upper bounds first.",
                  "Use --max-terms N to raise the series limit for term_limit rows.",
                  "Use BATCH.tsv for a tab-separated batch.")
            } else {
                c("Join by test_id and rank smaller upper p-value bounds first.",
                  "Use BATCH.tsv for a tab-separated batch. Keep the tail file as CSV.")
            }
            c(input_help,
              "Use --cutoff P to set the cutoff (greater than 0 and at most 1).",
              "Otherwise use the saved cutoff when available (scan_cutoff or P-value Cutoff).",
              "For a batch of independent thresholds, use --row-cutoffs to use the saved cutoff on each row.",
              "Use old_p_value or Reported p-value for the original p-values.",
              "For a batch without a saved cutoff, use 0.05 divided by the number of tests.")
        }
        writeLines(c(usage, cutoff_help,
                     "Output is CSV. Use --markdown for a short handoff table.",
                     "Markdown includes station_id or Station ID when present.",
                     "Markdown includes sampling_point (Sampling Point) and analyte_pair (Analyte Pair) when present.",
                     "Add --focus to show only selected, changed, or unresolved tests in Markdown."))
        return(invisible(NULL))
    }
    files <- character()
    markdown <- FALSE
    focus <- FALSE
    row_cutoffs <- FALSE
    max_terms <- NULL
    cutoff <- cutoff_text <- NULL
    while (length(args)) {
        arg <- args[1L]
        args <- args[-1L]
        if (arg == "--markdown" && !markdown) {
            markdown <- TRUE
        } else if (arg == "--focus" && !focus) {
            focus <- TRUE
        } else if (arg == "--row-cutoffs" && !from_scan && !row_cutoffs) {
            row_cutoffs <- TRUE
        } else if (arg == "--max-terms" && from_batch) {
            if (!is.null(max_terms)) stop("Use --max-terms only once.", call. = FALSE)
            max_terms <- batch_term_budget(args, arg)
            args <- args[-1L]
        } else if (arg == "--cutoff" && !from_scan) {
            if (!is.null(cutoff)) stop("Use --cutoff only once.", call. = FALSE)
            cutoff_text <- if (length(args)) trimws(args[1L]) else ""
            cutoff <- tryCatch(csv_numbers(cutoff_text, 1L, "--cutoff", allow_subnormal = TRUE),
                               error = function(e) NA_real_)
            if (is.na(cutoff) || cutoff <= 0 || cutoff > 1) {
                stop("--cutoff needs a probability greater than 0 and at most 1, such as 2.5e-6.",
                     call. = FALSE)
            }
            args <- args[-1L]
        } else if (nzchar(arg) && !startsWith(arg, "-")) {
            files <- c(files, arg)
        } else {
            stop(usage, call. = FALSE)
        }
    }
    input_count <- if (from_scan || from_batch) 1L else 2L
    if (length(files) != input_count + 1L) stop(usage, call. = FALSE)
    if (focus && !markdown) stop("Use --focus with --markdown.", call. = FALSE)
    if (row_cutoffs && !is.null(cutoff)) {
        stop("Use either --row-cutoffs or --cutoff.", call. = FALSE)
    }
    paths <- normalizePath(files, mustWork = FALSE)
    if (paths[input_count + 1L] %in% paths[seq_len(input_count)]) {
        stop("Choose a separate output file.", call. = FALSE)
    }

    inputs <- files[seq_len(input_count)]
    batch_path <- inputs[1L]
    scan_file <- NULL
    if (from_scan || from_batch) {
        work <- tempfile("quad-tail-review-")
        if (!dir.create(work, mode = "0700")) {
            stop("Could not create a temporary directory for the review.", call. = FALSE)
        }
        on.exit(unlink(work, recursive = TRUE))
        files <- c(file.path(work, c("batch.csv", "tails.csv")), files[2L])
        if (from_scan) {
            scan_file <- inputs[1L]
            batch_path <- files[1L]
            skat_scan_export_command(c(scan_file, files[1L]), announce = FALSE, require_cutoff = TRUE)
        } else {
            # Use the same source bytes for the tail calculation and the review join.
            if (batch_delimiter(batch_path) == "\t") files[1L] <- file.path(work, "batch.tsv")
            if (!suppressWarnings(file.copy(batch_path, files[1L]))) {
                stop(batch_path, ": could not copy the batch input for review.", call. = FALSE)
            }
        }
        stream <- file(files[2L], open = "wb")
        tryCatch(batch_csv(files[1L], max_terms, FALSE, output_file = stream, warn = from_batch,
                           source_path = batch_path),
                 quadtail_csv_error = function(e) {
                     if (!from_batch) stop(e)
                     stop(batch_path, ": ", conditionMessage(e), call. = FALSE)
                 }, finally = close(stream))
    }

    delimiter <- batch_delimiter(files[1L])
    batch <- workflow_read(batch_path, character(), delimiter, read_path = files[1L])
    batch_header <- names(batch$columns)
    review_aliases <- list(old_p_value = "reported_p_value", scan_cutoff = "p_value_cutoff")
    markdown_aliases <- list(station_id = "station_id", sampling_point = "sampling_point",
                             analyte_pair = "analyte_pair")
    if (markdown) review_aliases <- c(review_aliases, markdown_aliases)
    columns <- tryCatch(
        c(batch_columns(batch_header, batch$header_line, "test_id"),
          csv_match_columns(batch_header, batch$header_line, review_aliases)),
        error = function(e) stop(batch$path, ": ", conditionMessage(e), call. = FALSE)
    )
    sources <- setNames(batch_header[columns], names(columns))
    batch_id <- sources[["test_id"]]
    tail_columns <- c("p_upper", "log_lower", "log_upper", "status", "tolerance_met", "precision_limited")
    tails <- workflow_read(files[2L], c("test_id", tail_columns))
    ids <- review_ids(batch, batch_id)
    tail_ids <- review_ids(tails)
    index <- match(ids, tail_ids)
    review_check(tails, "test_id", !tail_ids %in% ids,
                 "no matching test ID in the batch CSV. Use the output from this batch.")
    review_check(batch, batch_id, is.na(index),
                 "no matching test ID in the quadTail CSV. Rerun the tail command on this batch.")

    status <- trimws(tails$columns$status)
    review_check(tails, "status", !status %in% c("converged", "exact", "term_limit", "split", "numeric_limit"),
                 "unknown status. Use the status from the quadTail CSV.")
    unresolved <- status == "numeric_limit"
    lower <- review_numbers(tails, "log_lower", c("-INF" = -Inf))
    upper <- review_numbers(tails, "log_upper", c("-INF" = -Inf))
    review_check(tails, "log_upper", upper > 0, "invalid log probability. Use zero or a negative value.")
    review_check(tails, "log_lower", lower > upper, "lower bound exceeds the upper bound. Check the quadTail CSV.")
    missing_p <- setNames(rep(NA_real_, 3L), c("", "NA", "N/A"))
    p_upper <- review_numbers(tails, "p_upper", missing_p, allow_subnormal = TRUE)
    review_check(tails, "p_upper", p_upper < 0 | p_upper > 1 | (is.na(p_upper) & !unresolved),
                 "invalid probability. Use a value from zero to one, or NA for numeric_limit.")
    p_upper[unresolved] <- NA_real_
    tolerance_met <- review_flag(tails, "tolerance_met")
    precision_limited <- review_flag(tails, "precision_limited")

    metadata <- batch$columns[setdiff(names(batch$columns), c("test_id", "weights"))]
    reserved <- c(tail_columns, "minus_log10_p_upper", "review_alpha", "review_cutoff", "review_cutoff_source",
                  "review_result", "old_call", "call_changed")
    conflict <- intersect(names(metadata), reserved)
    if (length(conflict)) {
        workflow_error(batch$path, batch$header_line, conflict[1L],
                       "column name is used by the review. Rename the batch column.")
    }
    numeric_columns <- c("sample_count", "variant_count", "input_variant_count", "q", "statistic",
                         "skat_q", "q_difference", "residual_variance", "rho")
    for (column in intersect(names(metadata), numeric_columns)) {
        metadata[[column]] <- review_numbers(batch, column, missing_p, allow_subnormal = TRUE)
    }
    # Keep the statistic used for computation when Q differs from it.
    if (!is.null(metadata$q) && identical(metadata$statistic, metadata$q)) metadata$statistic <- NULL
    old_p_column <- sources[["old_p_value"]]
    if (!is.na(old_p_column)) {
        metadata$old_p_value <- review_numbers(batch, old_p_column, missing_p, allow_subnormal = TRUE)
    }
    marker_counts <- workflow_marker_counts(names(metadata), function(column, label) {
        review_numbers(batch, column, missing_p, allow_subnormal = TRUE)
    }, function(row, column, detail) workflow_error(batch$path, batch$lines[row], column, detail))
    if (length(marker_counts)) {
        positions <- match(workflow_name(names(marker_counts)), names(metadata))
        metadata[positions] <- marker_counts
        names(metadata)[positions] <- names(marker_counts)
    }

    scan_columns <- c(scan_cutoff = sources[["scan_cutoff"]], scan_alpha = "scan_alpha",
                      scan_planned_tests = "scan_planned_tests")
    scan_columns <- scan_columns[scan_columns %in% batch_header]
    saved_values <- lapply(scan_columns, function(column) {
        workflow_number(batch, column, allow_subnormal = TRUE)
    })
    threshold_error <- function(row, column, detail) {
        if (column %in% names(scan_columns)) {
            workflow_error(batch$path, batch$lines[row], scan_columns[[column]], detail)
        }
        workflow_error(batch$path, batch$header_line, column, detail)
    }
    alpha <- NA_real_
    source <- source_description <- NULL
    if (row_cutoffs) {
        if (is.null(saved_values$scan_cutoff)) {
            workflow_error(batch$path, batch$header_line, "scan_cutoff",
                           "--row-cutoffs requires scan_cutoff or P-value Cutoff.")
        }
        plan <- intersect(c("scan_alpha", "scan_planned_tests"), names(scan_columns))
        if (length(plan)) {
            workflow_error(batch$path, batch$header_line, plan[1L],
                           "--row-cutoffs cannot be combined with saved scan-wide alpha or planned tests.")
        }
        cutoff <- saved_values$scan_cutoff
        review_check(batch, scan_columns[["scan_cutoff"]], cutoff <= 0 | cutoff > 1,
                     "enter a probability greater than 0 and at most 1.")
        cutoff_text <- vapply(cutoff, workflow_threshold_text, "")
        metadata$scan_cutoff <- cutoff_text
        source <- "row_scan_cutoff"
        source_description <- "Saved p-value cutoff on each batch row."
    } else {
        saved <- workflow_scan_threshold(saved_values, threshold_error)
        for (column in names(saved_values)) {
            metadata[[column]] <- rep(workflow_threshold_text(saved_values[[column]][1L]), length(ids))
        }
        if (is.null(cutoff)) {
            if (is.null(saved)) {
                alpha <- 0.05
                cutoff <- alpha / length(ids)
            } else {
                cutoff <- saved$cutoff
                alpha <- saved$alpha
                source <- saved$source
                source_description <- saved$description
                if (source == "scan_cutoff" && scan_columns[["scan_cutoff"]] != "scan_cutoff") {
                    format <- if (delimiter == "\t") "TSV" else "CSV"
                    source_description <- paste0("Saved p-value cutoff from the batch ", format, ".")
                }
            }
            cutoff_text <- if (is.null(saved)) sprintf("%.8g", cutoff) else workflow_threshold_text(cutoff)
        } else if (!is.null(saved)) {
            source <- "command_line"
            source_description <- "Command line (--cutoff)."
        }
    }
    log_cutoff <- log(cutoff)
    eligible <- (!unresolved & tolerance_met & !precision_limited)[index]
    result <- rep("review needed", length(ids))
    result[eligible & upper[index] <= log_cutoff] <- "at or below cutoff"
    result[eligible & lower[index] > log_cutoff] <- "above cutoff"
    score <- -upper / log(10)
    score[unresolved] <- NA_real_
    fields <- c(list(test_id = ids), metadata,
                list(p_upper = p_upper[index], minus_log10_p_upper = score[index],
                     log_lower = lower[index], log_upper = upper[index], status = status[index],
                     tolerance_met = tolerance_met[index], precision_limited = precision_limited[index],
                     review_alpha = alpha, review_cutoff = cutoff, review_result = result))
    # Assign headers after data.frame construction to keep their UTF-8 bytes.
    data <- setNames(as.data.frame(unname(fields), check.names = FALSE), names(fields))
    if (!is.null(source)) data$review_cutoff_source <- source
    data$old_call <- rep(NA_character_, nrow(data))
    data$call_changed <- rep(NA, nrow(data))
    if ("old_p_value" %in% names(data)) {
        old_p <- data$old_p_value
        known <- !is.na(old_p) & old_p >= 0 & old_p <= 1
        data$old_call[known] <- ifelse((old_p <= cutoff)[known], "at or below", "above")
        comparable <- known & data$review_result != "review needed"
        data$call_changed[comparable] <- (data$old_call[comparable] == "at or below") !=
            (data$review_result[comparable] == "at or below cutoff")
    }
    # Save the decimal cutoff before sorting rows for the report.
    if (!is.null(source) || is.na(alpha)) {
        data$review_cutoff <- gsub(",", "", cutoff_text, fixed = TRUE)
    }
    data <- data[order(unresolved[index], upper[index]), , drop = FALSE]
    cutoff_summary <- if (row_cutoffs) "row-specific cutoffs" else paste("cutoff", cutoff_text)
    summary <- sprintf("Review: %d at or below cutoff, %d above cutoff, %d need review (%s).",
                       sum(result == "at or below cutoff"), sum(result == "above cutoff"),
                       sum(result == "review needed"), cutoff_summary)
    if (markdown) {
        display_columns <- sources[names(markdown_aliases)]
        display_columns <- display_columns[!is.na(display_columns)]
        data[names(display_columns)] <- data[unname(display_columns)]
        review_markdown(files[3L], data, summary, focus, inputs, scan_file, source_description, row_cutoffs)
    } else {
        workflow_write(files[3L], data)
    }
    cat(summary, "\nWrote ", files[3L], "\n", sep = "")
}
