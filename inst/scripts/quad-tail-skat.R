skat_usage <- paste(
    "Usage: quad-tail-batch.R --skat-export PHENOTYPES.csv DOSAGES.csv VARIANTS.csv OUTPUT.csv",
    "--trait COLUMN --unit UNIT [--covariates COL,COL] [--factors COL,COL]"
)

skat_options <- function(args) {
    keys <- c("--trait", "--unit", "--covariates", "--factors")
    extra <- args[-seq_len(4L)]
    flags <- extra[seq_along(extra) %% 2L == 1L]
    if (length(args) < 8L || length(extra) %% 2L ||
        any(!flags %in% keys) || anyDuplicated(flags)) stop(skat_usage, call. = FALSE)
    options <- setNames(extra[seq.int(2L, length(extra), by = 2L)], flags)
    if (!all(keys[1:2] %in% flags) || any(!nzchar(trimws(options)))) {
        stop("Supply --trait and --unit, and a value for each option. ", skat_usage, call. = FALSE)
    }
    columns <- function(flag) {
        if (!flag %in% flags) return(character())
        x <- workflow_name(head(strsplit(paste0(options[[flag]], ",end"), ",", fixed = TRUE)[[1L]], -1L))
        if (any(!nzchar(x)) || anyDuplicated(x)) {
            stop(flag, " needs distinct column names separated by commas.", call. = FALSE)
        }
        x
    }
    trait <- workflow_name(options[["--trait"]])
    covariates <- columns("--covariates")
    factors <- columns("--factors")
    if (any(c(trait, covariates) == "sample_id") || trait %in% covariates ||
        any(!factors %in% covariates)) {
        stop("Use distinct trait and covariate columns. List only covariates in --factors.",
             call. = FALSE)
    }
    list(trait = trait, unit = trimws(options[["--unit"]]), covariates = covariates, factors = factors)
}

skat_cells <- function(input, column, unique = FALSE) {
    x <- input$columns[[column]]
    bad <- !nzchar(trimws(x)) | if (unique) duplicated(x) else FALSE
    if (any(bad)) {
        i <- which(bad)[1L]
        detail <- if (nzchar(trimws(x[i]))) "duplicate value. Give each sample a unique ID." else
            "empty value. Fill in this field."
        workflow_error(input$path, input$lines[i], column, detail)
    }
    x
}

skat_dates <- function(input) {
    if (!"collection_date" %in% names(input$columns)) return(c("", ""))
    text <- trimws(skat_cells(input, "collection_date"))
    iso <- gsub("/", "-", text, fixed = TRUE)
    us <- grepl("^[0-9]{1,2}/[0-9]{1,2}/[0-9]{4}$", text)
    iso[us] <- vapply(strsplit(text[us], "/", fixed = TRUE), function(x) {
        sprintf("%04d-%02d-%02d", as.integer(x[3L]), as.integer(x[1L]), as.integer(x[2L]))
    }, "")
    dates <- as.Date(iso, format = "%Y-%m-%d")
    bad <- is.na(dates) | format(dates, "%Y-%m-%d") != iso
    if (any(bad)) {
        workflow_error(input$path, input$lines[which(bad)[1L]], "collection_date",
                       "enter a real date as YYYY-MM-DD, YYYY/MM/DD, or M/D/YYYY.")
    }
    format(range(dates), "%Y-%m-%d")
}

skat_export_command <- function(args) {
    if (identical(args, "--help") || identical(args, "-h")) {
        writeLines(c(skat_usage, "Each input can also be a tab-separated .tsv file. Output is CSV."))
        return(invisible(NULL))
    }
    options <- skat_options(args)
    if (!requireNamespace("SKAT", quietly = TRUE)) {
        stop('The SKAT export needs SKAT. Run install.packages("SKAT") in R.', call. = FALSE)
    }
    output <- args[4L]
    if (normalizePath(output, mustWork = FALSE) %in% normalizePath(args[1:3], mustWork = FALSE)) {
        stop(output, ": choose an output path different from the input files.", call. = FALSE)
    }
    model_columns <- c(options$trait, options$covariates)
    pheno <- workflow_read(args[1L], c("sample_id", model_columns), batch_delimiter(args[1L]))
    dosage <- workflow_read(args[2L], "sample_id", batch_delimiter(args[2L]))
    variants <- workflow_read(args[3L], c("variant_id", "gene", "mask", "build", "cohort"),
                              batch_delimiter(args[3L]))

    sample_id <- skat_cells(pheno, "sample_id", unique = TRUE)
    dosage_id <- skat_cells(dosage, "sample_id", unique = TRUE)
    i <- match(TRUE, !dosage_id %in% sample_id, nomatch = 0L)
    if (i) workflow_error(dosage$path, dosage$lines[i], "sample_id",
                          "sample missing from phenotypes. Use the same samples in both files.")
    order <- match(sample_id, dosage_id)
    if (anyNA(order)) workflow_error(pheno$path, pheno$lines[which(is.na(order))[1L]], "sample_id",
                                    "sample missing from dosages. Use the same samples in both files.")

    keys <- c("variant_id", "gene", "mask", "build", "cohort")
    metadata <- as.data.frame(setNames(lapply(keys, function(column) skat_cells(variants, column)), keys))
    for (column in c("cohort", "build")) {
        other <- which(metadata[[column]] != metadata[[column]][1L])
        if (length(other)) workflow_error(variants$path, variants$lines[other[1L]], column,
                                         "use a separate export for each cohort and genome build.")
    }
    variant_columns <- workflow_name(metadata$variant_id)
    missing <- which(!variant_columns %in% setdiff(names(dosage$columns), "sample_id"))
    if (length(missing)) {
        workflow_error(variants$path, variants$lines[missing[1L]], "variant_id",
                       paste0("no dosage column for '", metadata$variant_id[missing[1L]],
                              "'. Add the matching dosage column or correct the variant ID."))
    }
    membership <- duplicated(data.frame(variant_columns, gene = metadata$gene, mask = metadata$mask))
    if (any(membership)) workflow_error(variants$path, variants$lines[which(membership)[1L]], "variant_id",
                                        "duplicate variant in this gene and mask. Keep one membership row.")

    model_data <- as.data.frame(setNames(lapply(model_columns, function(column) {
        if (!column %in% options$factors) return(workflow_number(pheno, column))
        values <- skat_cells(pheno, column)
        missing <- toupper(trimws(values)) %in% c("NA", "N/A")
        if (any(missing)) workflow_error(pheno$path, pheno$lines[which(missing)[1L]], column,
                                         "missing category. Fill in each sample's category.")
        x <- factor(values)
        if (nlevels(x) < 2L) workflow_error(pheno$path, pheno$header_line, column,
                                          "only one category. Remove this column from the model.")
        x
    }), model_columns), check.names = FALSE)
    dates <- skat_dates(pheno)
    symbol <- function(x) vapply(x, function(name) deparse(as.name(name), backtick = TRUE), "")
    formula <- reformulate(if (length(options$covariates)) symbol(options$covariates) else "1",
                           response = symbol(options$trait))
    fit <- lm.fit(model.matrix(formula, model_data), model_data[[options$trait]])
    if (fit$rank != length(fit$coefficients) || fit$df.residual <= 0L) {
        workflow_error(pheno$path, pheno$header_line, options$trait,
                       "model needs independent covariates and residual degrees of freedom. Check covariates or add samples.")
    }
    s2 <- sum(fit$residuals^2) / fit$df.residual
    if (!is.finite(s2) || s2 <= 0) {
        workflow_error(pheno$path, pheno$header_line, options$trait,
                       "residual variance must be positive and finite. Check trait values, scale and covariates.")
    }
    null <- SKAT::SKAT_Null_Model(formula, data = model_data, out_type = "C")
    geno <- vapply(unique(variant_columns), function(column) {
        x <- workflow_number(dosage, column)
        bad <- which(x < 0 | x > 2)
        if (length(bad)) workflow_error(dosage$path, dosage$lines[bad[1L]], column,
                                       "enter a dosage between 0 and 2 minor allele copies.")
        if (mean(x) > 1) workflow_error(dosage$path, dosage$header_line, column,
                                       "mean dosage exceeds 1. Recode as 2 minus dosage for minor allele copies.")
        x[order]
    }, numeric(length(order)))

    trait <- pheno$header[match(options$trait, names(pheno$columns))]
    id_part <- function(x) gsub(":", "%3A", gsub("%", "%25", x, fixed = TRUE), fixed = TRUE)
    ids <- paste(id_part(metadata$cohort), id_part(trait), id_part(metadata$gene),
                 id_part(metadata$mask), sep = ":")
    groups <- split(seq_along(ids), match(ids, unique(ids)))
    model <- paste(deparse(formula, width.cutoff = 500L), collapse = " ")
    skat_version <- as.character(packageVersion("SKAT"))
    rows <- lapply(groups, function(i) {
        first <- i[1L]
        g <- geno[, variant_columns[i], drop = FALSE]
        varies <- apply(g, 2L, function(x) any(x != x[1L]))
        g <- g[, varies, drop = FALSE]
        fail <- function(detail) workflow_error(variants$path, variants$lines[first], "variant_id",
                                               paste0(ids[first], " has ", detail))
        if (!ncol(g)) fail("no polymorphic variants. Review this mask or remove it from the batch.")
        weighted <- sweep(g, 2L, dbeta(colMeans(g) / 2, 1, 25), "*")
        q <- sum(crossprod(weighted, fit$residuals)^2) / (2 * s2)
        projected <- qr.resid(fit$qr, weighted)
        gram <- crossprod(projected) / 2
        if (max(diag(gram)) <= .Machine$double.eps^2 * max(colSums(weighted^2))) {
            fail("no signal outside the covariates. Review the model and mask.")
        }
        # Use the same eigenvalue cutoff as the SKAT Davies calculation.
        weights <- SKAT::Get_Lambda(gram)
        old <- SKAT::SKAT(g, null, kernel = "linear.weighted", method = "davies",
                          weights.beta = c(1, 25), r.corr = 0, is_dosage = TRUE)
        reference <- as.numeric(old$Q)
        if (length(reference) != 1L || !is.finite(q) || !is.finite(reference) ||
            abs(q - reference) > 1e-8 * max(abs(reference), diag(gram))) {
            fail("a Q mismatch with SKAT. Check the dosage coding and model before exporting.")
        }
        method <- if (length(weights) == 1L) "Liu (one weight)" else
            if (isTRUE(old$param$Is_Converged == 1)) "Davies" else
            if (isTRUE(old$p.value == old$param$liu_pval)) "Liu fallback" else "Davies flagged"
        # Keep full double precision for the input handed to the batch command.
        data.frame(test_id = ids[first], Q = sprintf("%.17g", q),
                   weights = paste(sprintf("%.17g", weights), collapse = ";"),
                   statistic = sprintf("%.17g", q), cohort = metadata$cohort[first],
                   phenotype = trait, phenotype_unit = options$unit, gene = metadata$gene[first],
                   mask = metadata$mask[first], build = metadata$build[first],
                   sample_count = length(sample_id), variant_count = ncol(g),
                   input_variant_count = length(i), old_p_value = old$p.value,
                   old_p_method = paste("SKAT", skat_version, method), model = model,
                   factor_covariates = paste(options$factors, collapse = ", "),
                   dosage_unit = "minor allele copies",
                   residual_variance = s2, rho = 0, variant_weights = "Beta(1, 25)",
                   SKAT_Q = reference, Q_difference = abs(q - reference),
                   collection_start = dates[1L], collection_end = dates[2L])
    })
    result <- do.call(rbind, rows)
    workflow_write(output, result)
    cat(sprintf("Exported %d test(s) from %d samples. Q check passed. Max absolute difference: %.3g.\n",
                nrow(result), length(sample_id), max(result$Q_difference)))
    cat("Wrote ", output, "\n", sep = "")
}

skat_scan_table <- function(table, required, aliases, fail) {
    if (!is.data.frame(table) || !nrow(table)) {
        fail(1L, required[1L], "supply a data frame with at least one row.")
    }
    columns <- workflow_name(names(table))
    alias <- match(columns, names(aliases))
    columns[!is.na(alias)] <- unname(aliases[alias[!is.na(alias)]])
    duplicate <- anyDuplicated(columns)
    if (duplicate) fail(1L, columns[duplicate], "remove the duplicate column or alias.")
    missing <- setdiff(required, columns)
    if (length(missing)) fail(1L, missing[1L], "add the required column and fill it in.")
    setNames(table, columns)
}

skat_scan_text <- function(x, column, fail, required = TRUE) {
    if (is.factor(x)) x <- as.character(x)
    if (!required && is.logical(x) && all(is.na(x))) x <- as.character(x)
    if (!is.character(x) || !is.null(dim(x))) {
        fail(1L, column, "use text. Import IDs as text to keep leading zeros.")
    }
    x <- enc2utf8(x)
    bad <- which(!is.na(x) & (!validUTF8(x) | grepl("[\r\n]", x, useBytes = TRUE)))
    if (length(bad)) fail(bad[1L], column, "use UTF-8 text on one line.")
    if (required) {
        empty <- which(is.na(x) | !nzchar(trimws(x)))
        if (length(empty)) fail(empty[1L], column, "fill in the original value.")
    }
    x
}

skat_scan_numbers <- function(x, column, fail, lower, upper = Inf, allow_subnormal = FALSE,
                              allow_missing = FALSE) {
    if (allow_missing && is.logical(x) && all(is.na(x)) && is.null(dim(x))) x <- as.numeric(x)
    if (!is.null(dim(x)) || !(is.character(x) || (is.numeric(x) && !is.complex(x)))) {
        fail(1L, column, "use a number with a decimal point.")
    }
    rows <- seq_along(x)
    if (allow_missing) {
        missing <- is.na(x) & !is.nan(x)
        if (is.character(x)) missing <- missing | toupper(trimws(x)) %in% c("", "NA", "N/A")
        rows <- rows[!missing]
    }
    if (is.character(x)) {
        values <- rep(NA_real_, length(x))
        values[rows] <- tryCatch(csv_numbers(x[rows], rows, column, allow_subnormal = allow_subnormal),
                                error = function(e) {
                                    problem <- conditionMessage(e)
                                    row <- as.integer(sub("^line ([0-9]+),.*", "\\1", problem))
                                    fail(row, column, sub("^line [0-9]+, column '[^']+': ", "", problem))
                                })
        x <- values
    }
    bad <- rows[which(!is.finite(x[rows]) | x[rows] < lower | x[rows] > upper)]
    if (length(bad)) {
        range <- if (is.finite(upper)) paste(lower, "and", upper) else paste(lower, "and infinity")
        fail(bad[1L], column, paste0("enter a finite number between ", range, "."))
    }
    tiny <- which(x != 0 & abs(x) < .Machine$double.xmin)
    if (!allow_subnormal && length(tiny)) {
        fail(tiny[1L], column, "number is subnormal. Check the scale used in the original scan.")
    }
    x
}

skat_scan_export_command <- function(args, announce = TRUE, require_cutoff = FALSE) {
    usage <- "Usage: quad-tail-batch.R --skat-scan-export SCAN.rds OUTPUT.csv"
    if (identical(args, "--help") || identical(args, "-h")) {
        cat(usage, "\nSave the continuous null model, dosages, mask membership, archive and scan metadata with saveRDS.\n",
            sep = "")
        return(invisible(NULL))
    }
    if (length(args) != 2L || any(!nzchar(args) | startsWith(args, "--"))) stop(usage, call. = FALSE)
    path <- args[1L]
    output <- args[2L]
    if (normalizePath(output, mustWork = FALSE) == normalizePath(path, mustWork = FALSE)) {
        stop(output, ": choose an output path different from the scan file.", call. = FALSE)
    }
    problem <- function(component) function(row, column, detail) {
        stop(sprintf("%s (%s): row %d, column '%s': %s", path, component, row, column, detail),
             call. = FALSE)
    }
    scan <- tryCatch(readRDS(path), error = function(e) {
        stop(path, ": ", conditionMessage(e), ". Supply a scan file written with saveRDS.", call. = FALSE)
    })
    fields <- c("null", "dosage", "sets", "archive", "metadata")
    if (!is.list(scan) || anyDuplicated(names(scan)) || !all(fields %in% names(scan))) {
        stop(path, ": save a named list with null, dosage, sets, archive and metadata.", call. = FALSE)
    }

    fail <- problem("metadata")
    metadata <- scan[["metadata"]]
    if (!is.list(metadata) || is.null(names(metadata))) fail(1L, "scan_id", "use a named list.")
    names(metadata) <- workflow_name(names(metadata))
    duplicate <- anyDuplicated(names(metadata))
    if (duplicate) fail(1L, names(metadata)[duplicate], "keep one value for each field.")
    threshold_fields <- c("cutoff", "alpha", "planned_tests")
    saved <- threshold_fields[!vapply(metadata[threshold_fields], is.null, logical(1))]
    threshold <- setNames(lapply(saved, function(column) {
        x <- metadata[[column]]
        if (length(x) != 1L) fail(1L, column, "supply one number for the scan.")
        skat_scan_numbers(x, column, fail, lower = 0, allow_subnormal = TRUE)
    }), paste0("scan_", threshold_fields)[threshold_fields %in% saved])
    workflow_scan_threshold(threshold, function(row, column, detail) {
        fail(row, sub("^scan_", "", column), detail)
    })
    if (require_cutoff && !length(threshold)) {
        fail(1L, "cutoff", "Save the original cutoff or both alpha and planned_tests in metadata.")
    }
    format_number <- function(x) sprintf("%.17g", x)
    text <- function(column, required = FALSE) {
        x <- metadata[[column]]
        if (is.null(x) && !required) return(NA_character_)
        if (length(x) != 1L) fail(1L, column, "supply one text value for the scan.")
        skat_scan_text(x, column, fail)
    }
    context <- list(scan_id = text("scan_id", TRUE), phenotype = text("phenotype", TRUE),
                    phenotype_unit = text("phenotype_unit", TRUE), model = text("model", TRUE),
                    cohort = text("cohort"), build = text("build"), skat_version = text("skat_version"),
                    scan_file = basename(path), dosage_unit = "minor allele copies", rho = 0)
    old_method <- text("old_p_method")
    if (inherits(metadata[["collection_date"]], "Date")) {
        metadata[["collection_date"]] <- format(metadata[["collection_date"]], "%Y-%m-%d")
    }
    date <- text("collection_date")
    if (!is.na(date)) {
        context$collection_date <- skat_dates(list(path = paste0(path, " (metadata)"), lines = 1L,
                                                   columns = list(collection_date = date)))[1L]
    }
    if ((!is.null(metadata[["kernel"]]) && !identical(metadata[["kernel"]], "linear.weighted")) ||
        (!is.null(metadata[["rho"]]) && !isTRUE(metadata[["rho"]] == 0))) {
        fail(1L, "kernel/rho", "use a continuous linear weighted SKAT scan with rho equal to zero.")
    }

    fail <- problem("dosage")
    dosage <- scan[["dosage"]]
    if (!is.matrix(dosage) || !is.numeric(dosage) || is.complex(dosage) || !nrow(dosage) || !ncol(dosage)) {
        fail(1L, "variant_id", "supply a numeric dosage matrix with samples in rows and named variants in columns.")
    }
    variant_ids <- skat_scan_text(colnames(dosage), "variant_id", fail)
    if (anyDuplicated(variant_ids)) fail(1L, "variant_id", "give the dosage columns distinct variant IDs.")

    fail <- problem("null")
    null <- scan[["null"]]
    if (!is.list(null) || !identical(null[["out_type"]], "C") ||
        inherits(null, c("SKAT_NULL_Model_ADJ", "SKAT_NULL_Model_EMMAX"))) {
        fail(1L, "out_type", "save the original continuous SKAT null model with out_type = 'C'.")
    }
    included <- null[["id_include"]]
    if (is.null(included)) included <- seq_len(nrow(dosage))
    original_n <- null[["n.all"]]
    if ((!is.null(original_n) && !isTRUE(original_n == nrow(dosage))) ||
        !is.numeric(included) || is.complex(included) || !length(included) ||
        any(!is.finite(included) | included != trunc(included) | included < 1 | included > nrow(dosage)) ||
        anyDuplicated(included)) {
        fail(1L, "id_include", "use the sample row indices and dosage matrix from the same scan.")
    }
    res <- null[["res"]]
    design <- null[["X1"]]
    s2 <- null[["s2"]]
    n <- length(included)
    if (!is.matrix(design) || !is.numeric(design) || is.complex(design) ||
        nrow(design) != n || !ncol(design) || ncol(design) >= n || any(!is.finite(design))) {
        fail(1L, "X1", "use the original finite design matrix with one row per included sample.")
    }
    if (!is.numeric(res) || is.complex(res) || !is.null(dim(res)) || length(res) != n || any(!is.finite(res))) {
        fail(1L, "res", "use one original finite residual per included sample.")
    }
    if (!is.numeric(s2) || is.complex(s2) || length(s2) != 1L || !is.finite(s2) || s2 <= 0) {
        fail(1L, "s2", "use the original positive residual variance.")
    }
    if (!is.null(rownames(dosage))) {
        # R often names model rows by their original positions rather than sample IDs.
        for (keys in list(rownames(design), names(res))) {
            if (length(keys) && !identical(keys, as.character(included))) {
                bad <- which(keys != rownames(dosage)[included] | is.na(keys) | is.na(rownames(dosage)[included]))
                if (length(bad)) fail(bad[1L], "sample_id", "restore the original dosage sample order.")
            }
        }
    }
    design_qr <- qr(design)
    if (design_qr$rank != ncol(design)) fail(1L, "X1", "supply the full-rank design used in the scan.")

    archive_fail <- problem("archive")
    aliases <- c(analysis_test_id = "test_id", gene_id = "gene", annotation_mask = "mask",
                 pheno = "phenotype")
    archive <- skat_scan_table(scan[["archive"]], c("test_id", "old_p_value"),
                               c(aliases, p_skat = "old_p_value", q = "statistic"), archive_fail)
    ids <- skat_scan_text(archive[["test_id"]], "test_id", archive_fail)
    duplicate <- anyDuplicated(ids)
    if (duplicate) archive_fail(duplicate, "test_id", "keep one archive row per original test ID.")
    old_p <- skat_scan_numbers(archive[["old_p_value"]], "old_p_value", archive_fail, 0, 1,
                               allow_subnormal = TRUE)
    archived_q <- archive[["statistic"]]
    if (!is.null(archived_q)) archived_q <- skat_scan_numbers(archived_q, "statistic", archive_fail, 0)
    marker_counts <- workflow_marker_counts(names(archive), function(column, label) {
        value <- archive[[column]]
        if (is.factor(value)) value <- as.character(value)
        skat_scan_numbers(value, label, archive_fail, -Inf, allow_subnormal = TRUE, allow_missing = TRUE)
    }, archive_fail)

    fail <- problem("sets")
    sets <- skat_scan_table(scan[["sets"]], "variant_id", aliases, fail)
    scan_context <- function(table, context, fail) {
        for (column in intersect(c("cohort", "build", "phenotype"), names(table))) {
            value <- skat_scan_text(table[[column]], column, fail)
            if (is.na(context[[column]])) context[[column]] <- value[1L]
            other <- which(value != context[[column]])
            if (length(other)) fail(other[1L], column, "use the same cohort, build and trait in one scan file.")
        }
        context
    }
    context <- scan_context(archive, context, archive_fail)
    context <- scan_context(sets, context, fail)
    if ("test_id" %in% names(sets)) {
        set_ids <- skat_scan_text(sets[["test_id"]], "test_id", fail)
        index <- match(set_ids, ids)
        if (anyNA(index)) {
            i <- which(is.na(index))[1L]
            fail(i, "test_id", paste0("test '", set_ids[i], "' is missing from the archive. Add the matching test ID."))
        }
    } else {
        mask_key <- function(table, fail) {
            if (!all(c("gene", "mask") %in% names(table))) {
                fail(1L, "gene/mask", "supply both gene and mask in sets and archive, or use test_id in sets.")
            }
            gene <- skat_scan_text(table[["gene"]], "gene", fail)
            mask <- skat_scan_text(table[["mask"]], "mask", fail)
            paste0(nchar(gene, type = "bytes"), ":", gene, mask)
        }
        keys <- mask_key(archive, archive_fail)
        duplicate <- anyDuplicated(keys)
        if (duplicate) archive_fail(duplicate, "gene/mask", "more than one test has this gene and mask. Use test_id in sets.")
        index <- match(mask_key(sets, fail), keys)
        if (anyNA(index)) fail(which(is.na(index))[1L], "gene/mask", "add the matching gene and mask to the archive.")
    }
    variants <- skat_scan_text(sets[["variant_id"]], "variant_id", fail)
    missing <- which(!seq_along(ids) %in% index)
    if (length(missing)) {
        i <- missing[1L]
        archive_fail(i, "test_id", paste0("add mask membership for test '", ids[i], "' in sets."))
    }
    duplicate <- anyDuplicated(data.frame(index, variants))
    if (duplicate) fail(duplicate, "variant_id", "keep one membership per test and variant.")
    columns <- match(variants, variant_ids)
    if (anyNA(columns)) {
        i <- which(is.na(columns))[1L]
        fail(i, "variant_id", paste0("no dosage column for '", variants[i], "'. Add the matching column."))
    }
    used <- unique(columns)
    used_dosage <- dosage[, used, drop = FALSE]
    invalid <- which(!is.finite(used_dosage) | used_dosage < 0 | used_dosage > 2, arr.ind = TRUE)
    if (nrow(invalid)) {
        problem("dosage")(invalid[1L, 1L], variant_ids[used[invalid[1L, 2L]]],
                           "supply the original prepared dosage from 0 to 2 allele copies.")
    }
    maf <- colMeans(used_dosage) / 2
    major <- which(maf > 0.5)
    if (length(major)) {
        problem("dosage")(1L, variant_ids[used[major[1L]]],
                           "mean dosage exceeds 1. Supply the minor allele copies used in the scan.")
    }
    multiplier <- sets[["dosage_weight"]]
    context$variant_weights <- "Beta(1, 25)"
    if (is.null(multiplier)) {
        multiplier <- dbeta(maf, 1, 25)[match(columns, used)]
    } else {
        multiplier <- skat_scan_numbers(multiplier, "dosage_weight", fail, 0)
        context$variant_weights <- "Saved dosage weights"
    }
    groups <- split(seq_along(index), factor(index, levels = seq_along(ids)))
    rows <- lapply(groups, function(i) {
        j <- index[i[1L]]
        g <- dosage[, columns[i], drop = FALSE]
        varies <- quadTail:::scan_dosage_varies(g)
        z <- g[included, , drop = FALSE]
        keep <- varies & colMeans(z) > 0
        z <- sweep(z[, keep, drop = FALSE], 2L, multiplier[i][keep], "*")
        no_weights <- function() fail(i[1L], "variant_id",
                                      "no positive null weights. Review the original mask and dosage weights.")
        if (!ncol(z)) no_weights()
        statistic <- quadTail:::scan_dosage_statistic(z, res, s2)
        gram <- crossprod(qr.resid(design_qr, z)) / 2
        if (!is.finite(statistic) || any(!is.finite(gram)) ||
            (statistic > 0 && statistic < .Machine$double.xmin)) {
            fail(i[1L], "variant_id", "statistic or weights are out of range. Check the saved scale.")
        }
        scale <- max(diag(gram))
        if (scale <= .Machine$double.eps^2 * max(colSums(z^2))) no_weights()
        values <- eigen(gram, symmetric = TRUE, only.values = TRUE)$values
        # SKAT keeps eigenvalues above 1e-5 times the mean of the nonnegative eigenvalues.
        weights <- values[values > mean(values[values >= 0]) / 1e5]
        if (!length(weights) || any(weights < .Machine$double.xmin)) no_weights()
        if (!is.null(archived_q) && !quadTail:::scan_dosage_q_matches(statistic, archived_q[j], scale)) {
            archive_fail(j, "statistic", "Q does not match the saved model and dosages. Check the mask and weights.")
        }
        c(statistic = format_number(statistic), weights = paste(format_number(weights), collapse = ";"))
    })
    result <- data.frame(test_id = ids, statistic = vapply(rows, `[[`, "", "statistic"),
                         weights = vapply(rows, `[[`, "", "weights"), old_p_value = format_number(old_p))
    for (column in c("gene", "mask", "old_p_method")) {
        if (!is.null(archive[[column]])) {
            result[[column]] <- skat_scan_text(archive[[column]], column, archive_fail, required = FALSE)
        }
    }
    if (is.null(result$old_p_method)) {
        result$old_p_method <- old_method
    } else if (!is.na(old_method)) {
        missing <- is.na(result$old_p_method) | !nzchar(trimws(result$old_p_method))
        result$old_p_method[missing] <- old_method
    }
    for (column in names(marker_counts)) result[[column]] <- marker_counts[[column]]
    result <- cbind(result, as.data.frame(context), sample_count = n)
    for (column in names(threshold)) result[[column]] <- workflow_threshold_text(threshold[[column]])
    workflow_write(output, result)
    if (announce) {
        note <- if (is.null(archived_q)) "" else " Archived Q check passed."
        cat(sprintf("Exported %d test(s) from %d samples.%s\n", nrow(result), n, note))
        cat("Wrote ", output, "\n", sep = "")
    }
}
