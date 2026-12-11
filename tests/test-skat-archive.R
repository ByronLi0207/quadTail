library(quadTail)

check_prepared_archive <- function() {
    output <- tempfile("prepared scan ", fileext = ".rds")
    review <- tempfile("prepared handoff ", fileext = ".md")
    on.exit(unlink(c(output, review)))
    ids <- sprintf("%04d", 1:36)
    pheno <- data.frame(age_years = 32 + (1:36 * 7) %% 30, row.names = ids)
    dosage <- cbind(syn_v1 = as.numeric(1:36 %in% c(1, 7, 9, 29)),
                    syn_v2 = as.numeric(1:36 %in% c(2, 10, 24)))
    rownames(dosage) <- ids
    dosage[5L, 1L] <- 0.125
    pheno$ApoB_mg_dL <- 80 + 0.4 * pheno$age_years + 20 * dosage[, 1L] + cos(1:36) * 3
    fit <- lm(ApoB_mg_dL ~ age_years, pheno)
    variance <- deviance(fit) / df.residual(fit)
    null <- list(out_type = "C", X1 = model.matrix(fit), res = residuals(fit),
                 s2 = variance, id_include = 1:36, n.all = 36L)
    # For one variant, compute the score from the drop in residual sum of
    # squares between the two regressions, then use a chi-square tail.
    copies <- dosage[, 1L]
    score <- (deviance(fit) - deviance(update(fit, . ~ . + copies))) / variance
    weight <- deviance(lm(copies ~ age_years, pheno)) * (25 * (1 - mean(copies) / 2)^24)^2 / 2
    old_p <- pchisq(score, 1, lower.tail = FALSE)
    results <- data.frame(" SETID " = c("000010", "000008"), " P.Value " = c(NA, old_p),
                          Q = c(NA, score * weight), N.Marker.All = c(NA, "1,250"),
                          N.Marker.Test = c(NA, 1), check.names = FALSE)
    selected <- data.frame(SetID = "000008", gene = "SYNLIP008", mask = "pLoF")
    sets <- data.frame(" SetID " = c("000010", "000008"), " Variant_ID " = rev(colnames(dosage)),
                       check.names = FALSE)
    metadata <- list(" Scan_ID " = "SYN-APOB", phenotype = "ApoB_mg_dL", phenotype_unit = "mg/dL",
                     model = "ApoB_mg_dL ~ age_years", alpha = 0.05, " PLANNED_TESTS " = "24,000",
                     collection_date = "12/7/2026")
    save <- function(d = dosage, s = selected, m = metadata, membership = sets, r = results) {
        save_dosage_scan(r, s, null, d, membership, m, output)
    }
    stopifnot(identical(save(), output))
    archive <- readRDS(output)
    stopifnot(identical(archive$archive$test_id, "000008"),
              identical(archive$archive$old_p_value, old_p),
              identical(archive$archive$N.Marker.All, 1250),
              identical(archive$archive$N.Marker.Test, 1),
              identical(archive$sets$test_id, "000008"),
              identical(archive$metadata$planned_tests, 24000),
              identical(archive$dosage, dosage))

    cli <- system.file("scripts", "quad-tail-batch.R", package = "quadTail", mustWork = TRUE)
    reply <- system2(file.path(R.home("bin"), "Rscript"),
                     c("--vanilla", shQuote(c(cli, "--skat-scan-review", "--markdown", "--focus", output, review))),
                     stdout = TRUE, stderr = TRUE,
                     env = c(paste0("R_LIBS=", shQuote(paste(.libPaths(), collapse = .Platform$path.sep))),
                             "LC_ALL=C"))
    path_text <- function(text) chartr("\\", "/", text)
    if (!is.null(attr(reply, "status"))) stop(paste(reply, collapse = "\n"), call. = FALSE)
    stopifnot(any(path_text(reply) == paste("Wrote", path_text(review))))
    handoff <- readLines(review, encoding = "UTF-8")
    row <- grep("^\\| 000008 \\|", handoff, value = TRUE)
    upper <- as.numeric(trimws(strsplit(row, "|", fixed = TRUE)[[1L]][6L]))
    stopifnot(abs(log(upper / old_p)) < 1e-5,
              any(grepl("2026-12-07", handoff, fixed = TRUE)),
              any(grepl("mg/dL", handoff, fixed = TRUE)))

    expect_error <- function(expr, component, column) {
        problem <- tryCatch(force(expr), error = conditionMessage)
        stopifnot(is.character(problem), grepl(path_text(output), path_text(problem), fixed = TRUE),
                  grepl(component, problem, fixed = TRUE), grepl(column, problem, fixed = TRUE),
                  identical(readRDS(output), archive))
    }
    expect_error(save(d = dosage[36:1, ]), "(null)", "row 1, column 'sample_id'")
    bad <- dosage
    bad[5L, 1L] <- NA_real_
    expect_error(save(d = bad), "(dosage)", "row 5, column 'syn_v1'")
    bad <- selected
    bad$SetID <- 8L
    expect_error(save(s = bad), "(selected)", "row 1, column 'SetID'")
    bad <- metadata[1:4]
    expect_error(save(m = bad), "(metadata)", "row 1, column 'cutoff'")
    expect_error(save(membership = sets[1L, , drop = FALSE]), "(selected)", "row 1, column 'SetID'")

    check_dosage_q <- function() {
        custom <- sets
        custom$dosage_weight <- c(1, 2.5)
        problem <- tryCatch(save(membership = custom), error = conditionMessage)
        stopifnot("wrong dosage weights fail before saving" =
                      grepl("Q does not match", problem, fixed = TRUE),
                  grepl(path_text(output), path_text(problem), fixed = TRUE),
                  grepl("(results): row 2, column 'Q'", problem, fixed = TRUE),
                  grepl("000008", problem, fixed = TRUE),
                  grepl("dosage_weight", problem, fixed = TRUE),
                  "mismatched Q error explains how to omit an unavailable original Q" =
                      grepl("drop the Q column", problem, fixed = TRUE),
                  identical(readRDS(output), archive))

        matching <- results
        matching$Q[2L] <- sum(copies * residuals(fit))^2 * 2.5^2 / (2 * variance)
        stopifnot(identical(save(membership = custom, r = matching), output),
                  identical(readRDS(output)$sets$dosage_weight, 2.5))
        matching$Q <- NULL
        stopifnot(identical(save(membership = custom, r = matching), output),
                  is.null(readRDS(output)$archive$Q))
        save()
    }

    check_monomorphic_membership <- function() {
        with_fixed <- cbind(dosage, syn_fixed = 0)
        membership <- sets[c(1L, 2L, 2L), , drop = FALSE]
        membership[[2L]][2:3] <- c("syn_fixed", "syn_v1")
        notices <- character()
        saved <- withCallingHandlers(save(d = with_fixed, membership = membership), message = function(note) {
            notices <<- c(notices, conditionMessage(note))
            invokeRestart("muffleMessage")
        })
        saved_scan <- readRDS(saved)
        stopifnot("monomorphic memberships are dropped with a note" =
                      any(grepl("Removed 1 row from sets for variants with constant dosage", notices, fixed = TRUE)),
                  identical(saved_scan$sets$variant_id, "syn_v1"),
                  identical(saved_scan$dosage, with_fixed),
                  identical(saved_scan$archive, archive$archive))
        for (fixed in 1:2) {
            with_fixed[, "syn_fixed"] <- fixed
            stopifnot(identical(suppressMessages(save(d = with_fixed, membership = membership)), output),
                      identical(readRDS(output)$sets$variant_id, "syn_v1"))
        }
        save()

        bad <- results
        bad$N.Marker.Test[2L] <- 2
        expect_error(save(d = with_fixed, membership = membership, r = bad),
                     "(results)", "row 2, column 'N.Marker.Test'")
        expect_error(save(d = with_fixed, membership = membership[2L, , drop = FALSE]),
                     "(selected)", "row 1, column 'SetID'")
    }

    check_analyzed_sample_membership <- function() {
        included <- setdiff(seq_len(nrow(dosage)), 12L)
        analyzed <- seq_len(nrow(dosage)) %in% included
        with_subset <- cbind(dosage, syn_excluded = as.numeric(!analyzed), syn_constant = as.numeric(analyzed))
        subset_fit <- lm(ApoB_mg_dL ~ age_years, pheno, subset = included)
        subset_variance <- deviance(subset_fit) / df.residual(subset_fit)
        subset_null <- list(out_type = "C", X1 = model.matrix(subset_fit), res = residuals(subset_fit),
                            s2 = subset_variance, id_include = included, n.all = nrow(dosage))
        membership <- data.frame(SetID = "000008", variant_id = c("syn_v1", "syn_excluded", "syn_constant"))
        # Only syn_v1 contributes to Q. Its default weight uses all sample rows.
        multiplier <- 25 * (1 - mean(copies) / 2)^24
        statistic <- sum(copies[included] * residuals(subset_fit))^2 * multiplier^2 / (2 * subset_variance)
        subset_results <- data.frame(SetID = "000008", P.value = old_p, N.Marker.All = 3,
                                     N.Marker.Test = 2, Q = statistic)
        saved <- suppressMessages(save_dosage_scan(subset_results, selected, subset_null, with_subset,
                                                   membership, metadata, output))
        saved_scan <- readRDS(saved)
        stopifnot("only variants with minor allele copies in analyzed samples count" =
                      identical(saved_scan$sets$variant_id, c("syn_v1", "syn_constant")),
                  identical(saved_scan$archive$N.Marker.Test, 2),
                  identical(saved_scan$dosage, with_subset))
    }

    check_dosage_q()
    check_monomorphic_membership()
    check_analyzed_sample_membership()
}

check_prepared_archive()
