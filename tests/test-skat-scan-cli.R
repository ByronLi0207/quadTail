script <- system.file("scripts", "quad-tail-batch.R", package = "quadTail", mustWork = TRUE)

check_skat_scan_cli <- function() {
    work <- tempfile("existing SKAT scan ")
    dir.create(work)
    on.exit(unlink(work, recursive = TRUE))
    input <- file.path(work, "LDL scan.rds")
    output <- file.path(work, "tail input.csv")
    stdout <- file.path(work, "stdout")
    stderr <- file.path(work, "stderr")
    run_script <- function(script_path, args) {
        system2(file.path(R.home("bin"), "Rscript"), c("--vanilla", shQuote(c(script_path, args))),
                stdout = stdout, stderr = stderr,
                env = c(paste0("R_LIBS=", shQuote(paste(.libPaths(), collapse = .Platform$path.sep))),
                        "LC_ALL=C"))
    }
    run <- function(args) run_script(script, args)
    run_export <- function(path = output) run(c("--skat-scan-export", input, path))
    run_review <- function(path, flags = character(), archive = input) {
        run(c("--skat-scan-review", flags, archive, path))
    }
    slash <- function(path) chartr("\\", "/", path)
    bytes <- function(path) readBin(path, "raw", n = file.size(path))
    read_result <- function(path) {
        lines <- readLines(path, encoding = "UTF-8")
        lines[1L] <- sub("^\ufeff", "", lines[1L], useBytes = TRUE)
        read.csv(text = lines, check.names = FALSE, colClasses = "character", encoding = "UTF-8")
    }

    stopifnot("scan export help documents both paths" =
                  run(c("--skat-scan-export", "--help")) == 0L &&
                  any(grepl("SCAN.rds OUTPUT.csv", readLines(stdout), fixed = TRUE)))

    sample <- seq_len(24L)
    observations <- data.frame(age_years = rep(c(44, 61), each = 12L),
                               sex = rep(rep(c("F", "M"), each = 6L), 2L),
                               ancestry_PC1 = rep(c(-0.06, -0.03, -0.01, 0.01, 0.03, 0.06), 4L),
                               row.names = sprintf("%04d", sample))
    LDL_C_mg_dL <- with(observations, 120 + 0.4 * age_years + 10 * (sex == "M") + 15 * ancestry_PC1 +
                           rep(c(-10, -4, -2, 2, 4, 10), 4L))
    design <- model.matrix(~ age_years + sex + ancestry_PC1, observations)
    dosage <- cbind(rs_demo_1 = as.numeric(sample %in% c(1L, 2L, 7L, 13L, 22L)),
                    rs_demo_2 = as.numeric(sample %in% c(3L, 4L, 8L, 14L, 18L, 24L)))
    rownames(dosage) <- rownames(observations)
    fit <- lm.fit(design, LDL_C_mg_dL)
    null <- structure(list(out_type = "C", res = fit$residuals, X1 = design,
                           s2 = sum(fit$residuals^2) / fit$df.residual,
                           id_include = sample, n.all = length(sample)), class = "SKAT_NULL_Model")

    # Work in sample space. Project the full kernel with the hat matrix, then
    # compute the rank-two tail by integrating the radial survival over angle.
    projector <- diag(length(sample)) - design %*% solve(crossprod(design), t(design))
    residual <- drop(projector %*% LDL_C_mg_dL)
    variance <- sum(residual^2) / (length(sample) - ncol(design))
    reference <- function(columns, multipliers = 25 * (1 - colMeans(dosage[, columns, drop = FALSE]) / 2)^24) {
        g <- dosage[, columns, drop = FALSE]
        kernel <- (g %*% diag(multipliers^2, nrow = length(columns)) %*% t(g)) / 2
        statistic <- drop(crossprod(residual, kernel %*% residual)) / variance
        weights <- eigen(projector %*% kernel %*% projector, symmetric = TRUE, only.values = TRUE)$values
        weights <- weights[seq_along(columns)]
        tail <- if (length(weights) == 1L) {
            pchisq(statistic / weights, 1, lower.tail = FALSE)
        } else {
            integrand <- function(angle) {
                exp(-statistic / (2 * (weights[1L] * cos(angle)^2 + weights[2L] * sin(angle)^2)))
            }
            integrate(integrand, 0, pi / 2, rel.tol = 1e-10)$value * 2 / pi
        }
        list(statistic = statistic, weights = weights, tail = tail)
    }
    expected <- list(reference(c(1L, 2L)), reference(1L))
    ids <- c("00004002", "00004001-\u00e9")
    old <- c("0.041000000000000015", "0.9")
    sets <- data.frame(test_id = ids[c(2L, 1L, 1L)], variant_id = colnames(dosage)[c(1L, 1L, 2L)])
    archive <- data.frame(` Analysis_Test_ID ` = ids, ` P_SKAT ` = old,
                          Q = vapply(expected, `[[`, 0, "statistic"),
                          gene_id = c("000021", "000021"), annotation_mask = c("pLoF_missense", "pLoF"),
                          old_p_method = c("Davies", "Liu"), check.names = FALSE)
    metadata <- list(scan_id = "SYN-LDL-2026-01", phenotype = "LDL_C_mg_dL", phenotype_unit = "mg/dL",
                     model = "LDL_C_mg_dL ~ age_years + sex + ancestry_PC1", cohort = "Study \u00e9",
                     skat_version = "2.2.5", collection_date = "1/31/2026")
    scan <- list(null = null, dosage = dosage, sets = sets, archive = archive, metadata = metadata)
    saveRDS(scan, input)

    stopifnot("the saved scan exports under the C locale" = run_export() == 0L)
    printed <- readLines(stdout)
    stopifnot(length(printed) == 2L, startsWith(printed[1L], "Exported 2 test(s) from 24 samples."),
              identical(slash(printed[2L]), paste("Wrote", slash(output))),
              "export writes an Excel UTF-8 BOM" = identical(bytes(output)[1:3], as.raw(c(239, 187, 191))))
    result <- read_result(output)
    stopifnot(identical(names(result)[1:4], c("test_id", "statistic", "weights", "old_p_value")),
              "IDs, masks and p-values are copied in archive order" =
                  identical(result$test_id, ids) && identical(result$gene, archive$gene_id) &&
                  identical(result$mask, archive$annotation_mask) &&
                  identical(as.numeric(result$old_p_value), as.numeric(old)),
              identical(result$old_p_method, archive$old_p_method),
              all(c("scan_id", "phenotype", "phenotype_unit", "cohort", "model",
                    "skat_version", "collection_date") %in% names(result)),
              all(result$scan_id == metadata$scan_id), all(result$phenotype == metadata$phenotype),
              all(result$phenotype_unit == "mg/dL"), all(result$cohort == metadata$cohort),
              all(result$model == metadata$model), all(result$skat_version == metadata$skat_version),
              all(result$collection_date == "2026-01-31"), !"build" %in% names(result))

    compare_inputs <- function(result, expected) {
        for (i in seq_along(expected)) {
            weights <- as.numeric(strsplit(result$weights[i], ";", fixed = TRUE)[[1L]])
            stopifnot("Q and null weights agree with the projected sample-space kernel" =
                          length(weights) == length(expected[[i]]$weights) &&
                          abs(as.numeric(result$statistic[i]) / expected[[i]]$statistic - 1) < 1e-9 &&
                          max(abs(sort(weights) / sort(expected[[i]]$weights) - 1)) < 1e-9)
        }
    }
    compare_inputs(result, expected)
    stopifnot("the existing batch command reads this BOM and original IDs under the C locale" = run(output) == 0L)
    tail <- read_result(stdout)
    expected_tail <- vapply(expected, `[[`, 0, "tail")
    stopifnot(identical(tail$test_id, ids), all(tail$tolerance_met == "TRUE"),
              "tails agree with independent chi-square and angular probability calculations" =
                  all(as.numeric(tail$log_lower) <= log(expected_tail) + 1e-10) &&
                  all(as.numeric(tail$log_upper) >= log(expected_tail) - 1e-10) &&
                  max(abs(as.numeric(tail$p_upper) / expected_tail - 1)) < 2e-8)

    report <- file.path(work, "scan review.csv")
    handoff <- file.path(work, "scan handoff.md")
    stopifnot("direct review help documents the archive path" = run(c("--skat-scan-review", "--help")) == 0L,
              any(grepl("SCAN.rds", readLines(stdout), fixed = TRUE)),
              "direct review requires the saved threshold" = run_review(report) == 1L,
              !file.exists(report),
              any(grepl("Save the original cutoff or both alpha and planned_tests in metadata.",
                        readLines(stderr), fixed = TRUE)))
    planned <- scan
    planned$metadata[[" Alpha "]] <- 0.05
    planned$metadata[[" PLANNED_TESTS "]] <- "20,000"
    planned$archive[[" P_SKAT "]] <- c("2.5e-6", "0.9")
    saveRDS(planned, input)
    previous_files <- list.files(work, all.files = TRUE, no.. = TRUE)
    stopifnot("direct review writes one Excel UTF-8 CSV under the C locale" = run_review(report) == 0L,
              identical(setdiff(list.files(work, all.files = TRUE, no.. = TRUE), previous_files), basename(report)),
              identical(bytes(report)[1:3], as.raw(c(239, 187, 191))))
    lines <- readLines(stdout)
    direct <- read_result(report)
    marker_columns <- c("N.Marker.All", "N.Marker.Test")
    cutoff <- 0.05 / 20000
    stopifnot(grepl("^Review: 0 at or below cutoff, 2 above cutoff, 0 need review \\(cutoff 2\\.5e-0?6\\)\\.$",
                    lines[1L]),
              identical(slash(lines[2L]), paste("Wrote", slash(report))), length(lines) == 2L,
              identical(direct$test_id, ids), identical(direct$gene, archive$gene_id),
              identical(direct$mask, archive$annotation_mask),
              max(abs(as.numeric(direct$p_upper) / expected_tail - 1)) < 2e-8,
              all(abs(as.numeric(direct$review_cutoff) / cutoff - 1) < 1e-12),
              all(direct$review_cutoff_source == "scan_alpha_and_planned_tests"),
              identical(direct$review_result, ifelse(expected_tail <= cutoff, "at or below cutoff", "above cutoff")),
              identical(direct$old_call, c("at or below", "above")), identical(direct$call_changed, c("TRUE", "FALSE")),
              !any(marker_columns %in% names(direct)))

    stopifnot("direct Markdown keeps the altered call and original units" =
                  run_review(handoff, c("--markdown", "--focus")) == 0L)
    lines <- readLines(handoff, encoding = "UTF-8")
    rows <- lines[startsWith(lines, "|")]
    context <- c("**Cutoff source** Saved scan alpha 0.05 / 20,000 planned tests.",
                 "**Source file** LDL scan.rds", "**Cohort** Study \u00e9", "**Trait unit** mg/dL",
                 "**Dosage unit** minor allele copies")
    stopifnot(all(vapply(context, function(value) sum(lines == value) == 1L, TRUE)),
              all(match(context, lines) < which(startsWith(lines, "|"))[1L]),
              length(rows) == 3L, startsWith(rows[3L], "| 00004002 | 000021 | pLoF_missense |"),
              endsWith(rows[3L], "| at or below | above |"))

    stopifnot("the export carries the archived plan to the existing review command" = run_export() == 0L)
    exported <- read_result(output)
    stopifnot(all(as.numeric(exported$scan_alpha) == 0.05), all(as.numeric(exported$scan_planned_tests) == 20000),
              !"scan_cutoff" %in% names(exported))
    stopifnot(run(output) == 0L)
    tails <- file.path(work, "scan tails.csv")
    separate <- file.path(work, "separate review.csv")
    stopifnot(file.copy(stdout, tails), run(c("--review", output, tails, separate)) == 0L,
              identical(read_result(separate), direct))

    with_counts <- planned
    tested <- as.integer(table(factor(sets$test_id, levels = ids)))
    with_counts$archive[[" N.MARKER.ALL "]] <- c("1,250", "6")
    with_counts$archive$N.Marker.Test <- tested
    with_counts$archive <- with_counts$archive[2:1, ]
    saveRDS(with_counts, input)
    stopifnot(run_review(report) == 0L)
    counted <- read_result(report)
    index <- match(counted$test_id, ids)
    stopifnot("review keeps the original counts by ID under their SKAT column names" =
                  identical(as.numeric(counted$N.Marker.All), c(1250, 6)[index]) &&
                  identical(as.integer(counted$N.Marker.Test), tested[index]) &&
                  identical(counted[setdiff(names(counted), marker_columns)], direct),
              "marker counts stay out of the narrow handoff table" =
                  run_review(handoff, c("--markdown", "--focus")) == 0L &&
                  identical(readLines(handoff, encoding = "UTF-8"), lines),
              "separate export and review preserve the same counts" =
                  run_export() == 0L && run(output) == 0L && file.copy(stdout, tails, overwrite = TRUE) &&
                  run(c("--review", output, tails, separate)) == 0L && identical(read_result(separate), counted))

    with_counts$archive[[" N.MARKER.ALL "]] <- c("", "N/A")
    with_counts$archive$N.Marker.Test[1L] <- NA
    saveRDS(with_counts, input)
    stopifnot(run_review(report) == 0L)
    incomplete <- read_result(report)
    stopifnot("review drops all-empty marker columns and keeps partial ones" =
                  !"N.Marker.All" %in% names(incomplete) &&
                  identical(incomplete$N.Marker.Test[match(ids, incomplete$test_id)], c("2", "")))

    explicit <- planned
    explicit$metadata[[" Cutoff "]] <- 0.5
    saveRDS(explicit, input)
    stopifnot("an explicit saved cutoff takes precedence in direct review" = run_review(report) == 0L)
    direct <- read_result(report)
    stopifnot(all(direct$review_cutoff_source == "scan_cutoff"), all(as.numeric(direct$review_cutoff) == 0.5),
              identical(direct$review_result, ifelse(expected_tail <= 0.5, "at or below cutoff", "above cutoff")))
    previous_input <- bytes(input)
    stopifnot("direct review cannot overwrite the scan archive" = run_review(input) == 1L,
              identical(bytes(input), previous_input),
              "direct focus requires Markdown" = run_review(handoff, "--focus") == 1L,
              any(grepl("--focus with --markdown", readLines(stderr), fixed = TRUE)))

    by_mask <- scan
    archive_index <- match(sets$test_id, ids)
    by_mask$sets <- data.frame(variant_id = sets$variant_id, gene = archive$gene_id[archive_index],
                               mask = archive$annotation_mask[archive_index], build = "GRCh38")
    by_mask$archive$BUILD <- "GRCh38"
    saveRDS(by_mask, input)
    stopifnot("the export joins original unkeyed memberships by gene and mask" = run_export() == 0L)
    by_mask_result <- read_result(output)
    compare_inputs(by_mask_result, expected)
    stopifnot(identical(by_mask_result$test_id, ids), all(by_mask_result$build == "GRCh38"))

    # Use the supplied weights and the same analyzed rows after inserting an
    # excluded sample into the original dosage order.
    custom <- scan
    custom$dosage <- rbind(dosage[1:11, ], "9999" = c(2, 2), dosage[12:24, ])
    custom$null$id_include <- c(1:11, 13:25)
    custom$null$n.all <- nrow(custom$dosage)
    custom$sets$dosage_weight <- c("0.75", "1,250", "625")
    custom$archive$Q <- NULL
    custom$archive[[" P_SKAT "]] <- c("0", "1")
    custom$archive$old_p_method <- NULL
    custom$metadata$old_p_method <- "Saved scan method"
    saveRDS(custom, input)
    stopifnot("scan export accepts saved variant multipliers and analyzed sample indices" = run_export() == 0L)
    result <- read_result(output)
    compare_inputs(result, list(reference(c(1L, 2L), c(1250, 625)), reference(1L, 0.75)))
    stopifnot("archived probabilities may be zero or one" = identical(as.numeric(result$old_p_value), c(0, 1)),
              identical(result$old_p_method, rep(custom$metadata$old_p_method, 2L)))

    subset <- custom
    subset$sets$dosage_weight <- NULL
    subset$metadata$collection_date <- as.Date("2026-01-31")
    saveRDS(subset, input)
    stopifnot("default weights use the original scan dosage frequencies" = run_export() == 0L)
    original_weights <- 25 * (1 - colMeans(subset$dosage) / 2)^24
    result <- read_result(output)
    compare_inputs(result, list(reference(c(1L, 2L), original_weights), reference(1L, original_weights[1L])))
    stopifnot("an R Date stays in ISO form" = all(result$collection_date == "2026-01-31"))

    previous <- bytes(output)
    expect_failure <- function(bad, expected_words) {
        saveRDS(bad, input)
        stopifnot(run_export() == 1L, !length(readLines(stdout)), identical(bytes(output), previous))
        error <- paste(readLines(stderr), collapse = "\n")
        if (!grepl(slash(input), slash(error), fixed = TRUE) ||
            !all(vapply(expected_words, grepl, TRUE, x = error, fixed = TRUE))) {
            stop("Unexpected scan error: ", error, call. = FALSE)
        }
    }
    bad <- scan
    bad$archive$Q[2L] <- bad$archive$Q[2L] + 1
    expect_failure(bad, c("(archive)", "row 2, column 'statistic'", "Q does not match"))
    bad <- scan
    bad$archive$N.Marker.All <- c("", "1,25")
    expect_failure(bad, c("(archive)", "row 2, column 'N.Marker.All'", "standard thousands grouping"))
    bad$archive$N.Marker.All <- c(NA, 1.5)
    expect_failure(bad, c("(archive)", "row 2, column 'N.Marker.All'", "nonnegative whole marker count"))
    bad$archive$N.Marker.All <- c(2, 1)
    bad$archive$N.Marker.Test <- c(2, 2)
    expect_failure(bad, c("(archive)", "row 2, column 'N.Marker.Test'", "cannot exceed N.Marker.All"))
    bad <- scan
    bad$sets$variant_id[1L] <- "rs_demo_missing"
    expect_failure(bad, c("(sets)", "row 1, column 'variant_id'", "rs_demo_missing", "matching column"))
    bad <- scan
    bad$sets$test_id[1L] <- "00009999"
    expect_failure(bad, c("(sets)", "row 1, column 'test_id'", "matching test ID"))
    bad <- by_mask
    bad$archive$gene_id[2L] <- bad$archive$gene_id[1L]
    bad$archive$annotation_mask[2L] <- bad$archive$annotation_mask[1L]
    expect_failure(bad, c("(archive)", "row 2, column 'gene/mask'", "Use test_id in sets"))
    bad <- by_mask
    bad$sets$build[1L] <- "GRCh37"
    expect_failure(bad, c("(sets)", "row 1, column 'build'", "same cohort, build and trait"))
    bad <- scan
    bad$archive[[" Analysis_Test_ID "]] <- c(4002L, 4001L)
    expect_failure(bad, c("(archive)", "row 1, column 'test_id'", "leading zeros"))
    bad <- scan
    bad$archive[[" P_SKAT "]][1L] <- "1,25"
    expect_failure(bad, c("(archive)", "row 1, column 'old_p_value'", "decimal point"))
    bad <- scan
    bad$null$out_type <- "D"
    expect_failure(bad, c("(null)", "row 1, column 'out_type'", "continuous"))
    bad <- scan
    bad$dosage[1:2, ] <- bad$dosage[2:1, ]
    rownames(bad$dosage)[1:2] <- rev(rownames(bad$dosage)[1:2])
    expect_failure(bad, c("(null)", "row 1, column 'sample_id'", "sample order"))
    bad <- scan
    bad$dosage[, 1L] <- 2 - bad$dosage[, 1L]
    expect_failure(bad, c("(dosage)", "mean dosage exceeds 1", "minor allele copies"))
    bad <- scan
    bad$metadata$collection_date <- "2/30/2026"
    expect_failure(bad, c("metadata", "collection_date", "date"))
    bad <- scan
    bad$metadata$alpha <- 0.05
    expect_failure(bad, c("(metadata)", "row 1, column 'planned_tests'", "supply both alpha"))
    bad <- planned
    bad$metadata[[" PLANNED_TESTS "]] <- "20,00"
    expect_failure(bad, c("(metadata)", "row 1, column 'planned_tests'", "standard thousands grouping"))
    bad <- scan
    bad$metadata$cutoff <- 1.25
    expect_failure(bad, c("(metadata)", "row 1, column 'cutoff'", "at most 1"))
    saveRDS(scan, input)
    previous_input <- bytes(input)
    stopifnot("scan export cannot overwrite the saved scan" = run_export(input) == 1L &&
                  identical(bytes(input), previous_input))

    # A source package excludes examples. A clone with SKAT can exercise the
    # complete SSD conversion and review against the real SKAT API offline.
    example <- file.path("examples", "skat-ssd-scan.R")
    if (file.exists(example) && nzchar(system.file(package = "SKAT"))) {
        weekly <- file.path(work, "weekly SSD scan.rds")
        weekly_review <- file.path(work, "weekly review.csv")
        status <- run_script(example, weekly)
        if (status != 0L) stop(paste(readLines(stderr), collapse = "\n"), call. = FALSE)
        saved <- readRDS(weekly)
        ids <- sprintf("%08d", 4100L + seq_len(120L))
        stopifnot("the SSD archive retains the original selected IDs and mask sizes" =
                      identical(saved$archive$test_id, ids) &&
                      identical(as.integer(table(saved$sets$test_id)), rep(c(3L, 5L), 60L)),
                  identical(dim(saved$dosage), c(640L, 300L)),
                  identical(rownames(saved$dosage), sprintf("SYN%04d", seq_len(640L))),
                  identical(colnames(saved$null$X1), c("(Intercept)", "age_years", "sexM", "ancestry_PC1", "statin_use")),
                  identical(saved$metadata$phenotype_unit, "mg/dL"),
                  run_review(weekly_review, archive = weekly) == 0L)
        reviewed <- read_result(weekly_review)
        rank <- match(ids, reviewed$test_id)
        stopifnot("review preserves the SSD keys as it ranks the tests" =
                      nrow(reviewed) == length(ids) && !anyNA(rank) &&
                      identical(reviewed$gene[rank], saved$archive$gene) &&
                      identical(reviewed$mask[rank], saved$archive$mask),
                  all(reviewed$review_cutoff_source == "scan_alpha_and_planned_tests"),
                  all(abs(as.numeric(reviewed$review_cutoff) / (0.05 / 20000) - 1) < 1e-12))
    }
}

check_skat_scan_cli()
