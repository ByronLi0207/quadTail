scan_archive_error <- function(path, component) {
    function(row, column, detail) {
        stop(sprintf("%s (%s): row %d, column '%s': %s", path, component, row, column, detail),
             call. = FALSE)
    }
}

scan_archive_names <- function(x) {
    chartr("ABCDEFGHIJKLMNOPQRSTUVWXYZ", "abcdefghijklmnopqrstuvwxyz", trimws(x))
}

scan_archive_table <- function(x, required, fail) {
    if (!is.data.frame(x) || !nrow(x)) fail(1L, required[1L], "supply a data frame with at least one row.")
    columns <- scan_archive_names(names(x))
    duplicate <- anyDuplicated(columns)
    if (duplicate) fail(1L, names(x)[duplicate], "keep one column with this name.")
    missing <- setdiff(required, columns)
    if (length(missing)) fail(1L, missing[1L], "add the original column.")
    names(x) <- columns
    x
}

scan_archive_text <- function(x, column, fail, unique = FALSE) {
    if (is.factor(x)) x <- as.character(x)
    if (!is.character(x) || !length(x) || !is.null(dim(x))) {
        fail(1L, column, "supply the original text. Import IDs as text to keep leading zeros.")
    }
    x <- enc2utf8(x)
    bad <- which(is.na(x) | !validUTF8(x) | !nzchar(trimws(x)) | grepl("[\r\n]", x, useBytes = TRUE))
    if (length(bad)) fail(bad[1L], column, "fill in the original value as UTF-8 text on one line.")
    if (unique && anyDuplicated(x)) fail(anyDuplicated(x), column, "keep one entry per original ID.")
    x
}

scan_archive_number <- function(x, column, fail, lower, upper = Inf, whole = FALSE, optional = FALSE) {
    if (is.factor(x)) x <- as.character(x)
    if (is.character(x) && is.null(dim(x))) {
        x <- trimws(x)
        missing <- is.na(x) | toupper(x) %in% c("", "NA", "N/A")
        grouped <- grepl("^[+]?[1-9][0-9]{0,2}(,[0-9]{3})+(\\.[0-9]*)?([eE][+-]?[0-9]+)?$", x)
        x[grouped] <- gsub(",", "", x[grouped], fixed = TRUE)
        decimal <- grepl("^[+-]?([0-9]+(\\.[0-9]*)?|\\.[0-9]+)([eE][+-]?[0-9]+)?$", x)
        nonzero <- grepl("[1-9]", sub("[eE].*$", "", x))
        x <- as.numeric(ifelse(decimal, x, NA_character_))
        x[which(x == 0 & nonzero)] <- NA_real_
    } else if ((is.numeric(x) && !is.complex(x) || is.logical(x) && all(is.na(x))) && is.null(dim(x))) {
        missing <- is.na(x) & !is.nan(x)
    } else {
        fail(1L, column, "use numeric values with a decimal point and standard thousands grouping.")
    }
    bad <- !is.finite(x) | x < lower | x > upper
    if (whole) bad <- bad | x != trunc(x) | x >= 2^53
    if (optional) bad[missing] <- FALSE
    if (any(bad)) {
        detail <- if (whole) "enter a whole number in the allowed range." else
            "enter a finite number in the allowed range. Use a decimal point and standard thousands grouping."
        fail(which(bad)[1L], column, detail)
    }
    x
}

scan_archive_results <- function(results, selected, output, ssd = NULL) {
    fail <- scan_archive_error(output, "results")
    results <- scan_archive_table(results, c("setid", "p.value"), fail)
    archive_ids <- results$setid
    if (!is.null(ssd)) {
        reported <- ssd$reported_ids
        original <- ssd$SetInfo$SetID
        identity <- as.character(archive_ids)
        # SKAT may turn a whole column of digit IDs into numbers.
        if (!anyDuplicated(reported) && !anyNA(reported) && identical(identity, reported)) {
            archive_ids <- original
        } else if (is.character(archive_ids) || is.factor(archive_ids)) {
            ambiguous <- reported[duplicated(reported) | duplicated(reported, fromLast = TRUE)]
            if (any(identity %in% ambiguous) &&
                !(length(identity) == length(original) && setequal(identity, original))) {
                fail(which(identity %in% ambiguous)[1L], "SetID",
                     "SKAT reported the same ID for multiple sets. Restore the original text IDs for the complete scan.")
            }
        }
    }
    ids <- scan_archive_text(archive_ids, "SetID", fail, unique = TRUE)
    selection_fail <- scan_archive_error(output, "selected")
    selected <- scan_archive_table(selected, c("setid", "gene", "mask"), selection_fail)
    chosen <- scan_archive_text(selected$setid, "SetID", selection_fail, unique = TRUE)
    ix <- match(chosen, ids)
    if (anyNA(ix)) {
        selection_fail(which(is.na(ix))[1L], "SetID",
                       "no matching result. Use the original text IDs or the complete SKAT SSD results in SSD order.")
    }
    result_fail <- function(row, column, detail) fail(ix[row], column, detail)
    archive <- data.frame(test_id = chosen,
                          old_p_value = scan_archive_number(results$p.value[ix], "P.value", result_fail, 0, 1),
                          gene = scan_archive_text(selected$gene, "gene", selection_fail),
                          mask = scan_archive_text(selected$mask, "mask", selection_fail))
    if (!is.null(results[["q"]])) {
        archive$Q <- scan_archive_number(results[["q"]][ix], "Q", result_fail, 0)
    }
    for (column in c("N.Marker.All", "N.Marker.Test")) {
        value <- results[[scan_archive_names(column)]]
        if (!is.null(value)) {
            archive[[column]] <- scan_archive_number(value[ix], column, result_fail, 0, whole = TRUE,
                                                     optional = TRUE)
        }
    }
    if (all(c("N.Marker.All", "N.Marker.Test") %in% names(archive))) {
        bad <- which(archive$N.Marker.Test > archive$N.Marker.All)
        if (length(bad)) fail(ix[bad[1L]], "N.Marker.Test", "use the original tested count, at most N.Marker.All.")
    }
    list(archive = archive, result_rows = ix)
}

scan_archive_write <- function(null, dosage, sets, archive, metadata, output) {
    fail <- scan_archive_error(output, "metadata")
    if (!is.list(metadata) || is.null(names(metadata))) fail(1L, "scan_id", "use a named list.")
    names(metadata) <- scan_archive_names(names(metadata))
    duplicate <- anyDuplicated(names(metadata))
    if (duplicate) fail(1L, names(metadata)[duplicate], "keep one value for each field.")
    for (column in c("scan_id", "phenotype", "phenotype_unit", "model")) {
        if (length(metadata[[column]]) != 1L) fail(1L, column, "supply one text value for the scan.")
        metadata[[column]] <- scan_archive_text(metadata[[column]], column, fail)
    }
    if (is.null(metadata[["cutoff"]]) && (is.null(metadata[["alpha"]]) || is.null(metadata[["planned_tests"]]))) {
        fail(1L, "cutoff", "save the original cutoff or both alpha and planned_tests.")
    }
    if (xor(is.null(metadata[["alpha"]]), is.null(metadata[["planned_tests"]]))) {
        fail(1L, "alpha/planned_tests", "supply both alpha and planned_tests for the original scan plan.")
    }
    for (column in intersect(c("cutoff", "alpha", "planned_tests"), names(metadata))) {
        value <- metadata[[column]]
        if (is.null(value)) next
        if (length(value) != 1L) fail(1L, column, "supply one number for the scan.")
        tests <- column == "planned_tests"
        value <- scan_archive_number(value, column, fail, if (tests) 1 else 0,
                                     if (tests) Inf else 1, whole = tests)
        if (value == 0) fail(1L, column, "supply a probability greater than zero and at most one.")
        metadata[[column]] <- value
    }
    if (is.null(metadata[["cutoff"]]) && metadata[["alpha"]] / metadata[["planned_tests"]] == 0) {
        fail(1L, "alpha", "the original cutoff is too small to store. Check the saved plan.")
    }

    temporary <- tempfile(".quad-tail-", tmpdir = dirname(output))
    on.exit(unlink(temporary))
    tryCatch({
        saveRDS(list(null = null, dosage = dosage, sets = sets, archive = archive, metadata = metadata),
                temporary)
        if (!file.rename(temporary, output)) stop("could not replace the output file.")
    }, error = function(e) stop(output, ": ", conditionMessage(e), call. = FALSE))
    invisible(output)
}

scan_archive_null_rows <- function(null, dosage, output) {
    fail <- scan_archive_error(output, "null")
    if (!is.list(null) || !identical(null$out_type, "C") ||
        inherits(null, c("SKAT_NULL_Model_ADJ", "SKAT_NULL_Model_EMMAX"))) {
        fail(1L, "out_type", "use the original continuous SKAT null model with out_type = 'C'.")
    }
    included <- null$id_include
    if (is.null(included)) included <- seq_len(nrow(dosage))
    if ((!is.null(null$n.all) && !isTRUE(null$n.all == nrow(dosage))) ||
        !is.numeric(included) || is.complex(included) || !length(included) || anyDuplicated(included) ||
        any(!is.finite(included) | included != trunc(included) | included < 1 | included > nrow(dosage))) {
        fail(1L, "id_include", "use the model and all original sample rows in their original order.")
    }
    samples <- rownames(dosage)[included]
    design <- null[["X1"]]
    residuals <- null[["res"]]
    variance <- null[["s2"]]
    if (!is.matrix(design) || !is.numeric(design) || is.complex(design) || nrow(design) != length(included) ||
        !ncol(design) || ncol(design) >= nrow(design) || any(!is.finite(design))) {
        fail(1L, "X1", "supply the original finite design matrix for the included samples.")
    }
    if (!is.numeric(residuals) || is.complex(residuals) || !is.null(dim(residuals)) ||
        length(residuals) != length(included) ||
        any(!is.finite(residuals))) {
        fail(1L, "res", "supply the original residuals for the included samples.")
    }
    if (!is.numeric(variance) || is.complex(variance) || length(variance) != 1L ||
        !is.finite(variance) || variance <= 0) {
        fail(1L, "s2", "supply the original positive residual variance.")
    }
    for (ids in list(rownames(design), names(residuals))) {
        if (length(ids) && !identical(ids, as.character(included)) && !identical(ids, samples)) {
            fail(1L, "sample_id", "restore dosage rows to the original null model sample order.")
        }
    }
    included
}

scan_dosage_varies <- function(dosage) {
    apply(dosage, 2L, function(x) any(x != x[1L]))
}

scan_dosage_statistic <- function(z, residuals, variance) {
    sum(crossprod(z, residuals)^2) / (2 * variance)
}

scan_dosage_q_matches <- function(statistic, archived_q, scale) {
    abs(statistic - archived_q) <= 1e-8 * max(archived_q, scale)
}

save_dosage_scan <- function(results, selected, null, dosage, sets, metadata, output) {
    selection <- scan_archive_results(results, selected, output)
    archive <- selection$archive
    fail <- scan_archive_error(output, "dosage")
    if (!is.matrix(dosage) || !is.numeric(dosage) || is.complex(dosage) || !nrow(dosage) || !ncol(dosage)) {
        fail(1L, "variant_id", "use a numeric matrix with samples in rows and variants in columns.")
    }
    scan_archive_text(rownames(dosage), "sample_id", fail, unique = TRUE)
    variants <- scan_archive_text(colnames(dosage), "variant_id", fail, unique = TRUE)
    sets_fail <- scan_archive_error(output, "sets")
    sets <- scan_archive_table(sets, "variant_id", sets_fail)
    if ("setid" %in% names(sets)) {
        if ("test_id" %in% names(sets)) sets_fail(1L, "test_id", "use one column for the original set ID.")
        names(sets)[names(sets) == "setid"] <- "test_id"
    }
    sets$test_id <- scan_archive_text(sets[["test_id"]], "test_id", sets_fail)
    rows <- which(sets$test_id %in% archive$test_id)
    keys <- match(sets$test_id[rows], archive$test_id)
    count <- tabulate(keys, nbins = nrow(archive))
    selected_fail <- scan_archive_error(output, "selected")
    result_fail <- scan_archive_error(output, "results")
    missing <- which(count == 0L)
    if (length(missing)) {
        selected_fail(missing[1L], "SetID", "add the retained variants for this test to sets.")
    }
    membership <- scan_archive_text(sets$variant_id, "variant_id", sets_fail)[rows]
    duplicate <- anyDuplicated(data.frame(keys, membership))
    if (duplicate) sets_fail(rows[duplicate], "variant_id", "keep one row per test and variant.")
    columns <- match(membership, variants)
    if (anyNA(columns)) sets_fail(rows[which(is.na(columns))[1L]], "variant_id", "add the matching dosage column.")
    used <- unique(columns)
    values <- dosage[, used, drop = FALSE]
    invalid <- which(!is.finite(values) | values < 0 | values > 2, arr.ind = TRUE)
    if (nrow(invalid)) {
        fail(invalid[1L, 1L], variants[used[invalid[1L, 2L]]], "supply the original prepared dosage from 0 to 2.")
    }
    included <- scan_archive_null_rows(null, dosage, output)
    varies <- scan_dosage_varies(values)
    means <- colMeans(values)
    major <- which(varies & means > 1)
    if (length(major)) fail(1L, variants[used[major[1L]]], "use the minor allele coding from the original scan.")
    tested <- varies & colMeans(values[included, , drop = FALSE]) > 0
    keep <- tested[match(columns, used)]
    dropped <- sum(!keep)
    rows <- rows[keep]
    keys <- keys[keep]
    retained <- tabulate(keys, nbins = nrow(archive))
    empty <- which(retained == 0L)
    if (length(empty)) {
        selected_fail(empty[1L], "SetID",
                      paste("all supplied variants have constant dosage across all samples or zero dosage in the",
                            "analyzed samples. Select a test with a variant retained in the original scan."))
    }
    bad <- which(archive$N.Marker.Test != retained)
    if (length(bad)) {
        result_fail(selection$result_rows[bad[1L]], "N.Marker.Test",
                    paste("the retained variant count differs from the original tested count.",
                          "Supply the variants retained in the original test."))
    }
    sets <- sets[rows, , drop = FALSE]
    if (!is.null(sets[["dosage_weight"]])) {
        sets$dosage_weight <- scan_archive_number(
            sets[["dosage_weight"]], "dosage_weight",
            function(row, column, detail) sets_fail(rows[row], column, detail), 0
        )
    }
    sets$variant_id <- membership[keep]
    if (!is.null(archive$Q)) {
        multiplier <- sets[["dosage_weight"]]
        columns <- columns[keep]
        if (is.null(multiplier)) multiplier <- stats::dbeta(means / 2, 1, 25)[match(columns, used)]
        design_qr <- qr(null[["X1"]])
        groups <- split(seq_along(keys), keys)
        for (i in seq_along(groups)) {
            members <- groups[[i]]
            z <- sweep(dosage[included, columns[members], drop = FALSE], 2L, multiplier[members], "*")
            statistic <- scan_dosage_statistic(z, null[["res"]], null[["s2"]])
            scale <- if (is.finite(statistic)) max(colSums(qr.resid(design_qr, z)^2)) / 2 else Inf
            if (!is.finite(scale) || !scan_dosage_q_matches(statistic, archive$Q[i], scale)) {
                result_fail(selection$result_rows[i], "Q",
                            paste0("Q does not match the reconstructed statistic for test '", archive$test_id[i],
                                   "'. Supply full-precision Q and check the original null model, dosages, ",
                                   "retained variants and dosage_weight multipliers. ",
                                   "If full-precision Q is unavailable, drop the Q column."))
            }
        }
    }
    scan_archive_write(null, dosage, sets, archive, metadata, output)
    if (dropped) {
        message(output, ": Removed ", dropped, if (dropped == 1L) " row" else " rows",
                " from sets for variants with constant dosage across all samples or zero dosage in the analyzed samples.")
    }
    invisible(output)
}

open_ssd_with_ids <- function(ssd_file, info_file) {
    if (!requireNamespace("SKAT", quietly = TRUE)) {
        stop('Opening an SSD needs SKAT. Run install.packages("SKAT") in R.', call. = FALSE)
    }
    info <- tryCatch(
        utils::read.delim(info_file, skip = 7L, header = FALSE, quote = "", comment.char = "",
                          colClasses = c("integer", "NULL", "character", "NULL"),
                          na.strings = NULL, encoding = "UTF-8"),
        error = function(e) stop(info_file, ": ", conditionMessage(e),
                                 ". Use the original SSD info file.", call. = FALSE)
    )
    fail <- scan_archive_error(info_file, "SSD info")
    ids <- scan_archive_text(info[[2L]], "SetID", function(row, column, detail) fail(row + 7L, column, detail),
                             unique = TRUE)
    index <- info[[1L]]
    if (!identical(sort(index, na.last = TRUE), seq_along(ids))) {
        fail(8L, "SetIndex", "use the original info file with one index per SSD set.")
    }
    ssd <- SKAT::Open_SSD(ssd_file, info_file)
    order <- match(ssd$SetInfo$SetIndex, index)
    if (length(order) != length(ids) || anyNA(order) || anyDuplicated(order)) {
        SKAT::Close_SSD()
        fail(8L, "SetIndex", "use the original SSD and its matching info file.")
    }
    ssd$reported_ids <- as.character(ssd$SetInfo$SetID)
    ssd$SetInfo$SetID <- ids[order]
    attr(ssd, "quadTail_files") <- normalizePath(c(ssd_file, info_file), mustWork = TRUE)
    ssd
}

save_ssd_scan <- function(results, selected, null, ssd, sample_id, metadata, output) {
    if (!requireNamespace("SKAT", quietly = TRUE)) {
        stop('Saving an SSD scan needs SKAT. Run install.packages("SKAT") in R.', call. = FALSE)
    }
    files <- attr(ssd, "quadTail_files")
    if (is.null(files)) stop("Open the original SSD with open_ssd_with_ids() first.", call. = FALSE)
    if (normalizePath(output, mustWork = FALSE) %in% files) {
        stop(output, ": choose an output path different from the SSD and info files.", call. = FALSE)
    }
    archive <- scan_archive_results(results, selected, output, ssd)$archive
    fail <- scan_archive_error(files[1L], "SSD")
    chosen <- archive$test_id
    index <- match(chosen, ssd$SetInfo$SetID)
    if (anyNA(index)) fail(which(is.na(index))[1L], "SetID", "use the original SSD with this test.")
    sample_id <- scan_archive_text(sample_id, "sample_id", fail, unique = TRUE)
    if (!isTRUE(length(sample_id) == ssd$nSample)) {
        fail(1L, "sample_id", "supply one sample ID per SSD row in original FAM order.")
    }
    if (is.null(archive$N.Marker.Test) || anyNA(archive$N.Marker.Test)) {
        fail(1L, "N.Marker.Test", "include the original tested variant count for each selected SSD set.")
    }
    # SKAT can have only one SSD open. Reopen the paths from this handle before reading.
    invisible(utils::capture.output(active <- open_ssd_with_ids(files[1L], files[2L])))
    if (!identical(active$SetInfo, ssd$SetInfo) || !identical(active$nSample, ssd$nSample)) {
        fail(1L, "SetID", "the SSD info changed. Open the original files and retry.")
    }
    genotypes <- lapply(seq_along(index), function(i) {
        g <- SKAT::Get_Genotypes_SSD(active, active$SetInfo$SetIndex[index[i]])
        if (anyNA(g) || any(!g %in% 0:2) || any(colMeans(g) > 1)) {
            fail(i, "SetID", paste0("set '", chosen[i],
                 "' needs complete minor allele calls. Use save_dosage_scan() for prepared doses."))
        }
        if (ncol(g) != archive$N.Marker.Test[i]) {
            fail(i, "N.Marker.Test", paste0("set '", chosen[i],
                 "' dropped variants. Use save_dosage_scan() with the retained variants."))
        }
        scan_archive_text(colnames(g), "variant_id", function(row, column, detail) fail(i, column, detail),
                          unique = TRUE)
        g
    })
    sets <- data.frame(test_id = rep(chosen, vapply(genotypes, ncol, integer(1L))),
                       variant_id = unlist(lapply(genotypes, colnames), use.names = FALSE))
    dosage <- do.call(cbind, genotypes)
    variants <- colnames(dosage)
    repeated <- which(duplicated(variants))
    first <- match(variants[repeated], variants)
    mismatch <- which(colSums(dosage[, repeated, drop = FALSE] != dosage[, first, drop = FALSE]) > 0)
    if (length(mismatch)) {
        column <- repeated[mismatch[1L]]
        fail(column, "variant_id", paste0("variant '", variants[column],
             "' has different calls across masks. Check the original variant IDs."))
    }
    dosage <- dosage[, !duplicated(variants), drop = FALSE]
    rownames(dosage) <- sample_id
    scan_archive_null_rows(null, dosage, output)
    scan_archive_write(null, dosage, sets, archive, metadata, output)
}
