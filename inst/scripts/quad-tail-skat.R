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
        cat(skat_usage, "\n", sep = "")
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
    pheno <- workflow_read(args[1L], c("sample_id", model_columns))
    dosage <- workflow_read(args[2L], "sample_id")
    variants <- workflow_read(args[3L], c("variant_id", "gene", "mask", "build", "cohort"))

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
