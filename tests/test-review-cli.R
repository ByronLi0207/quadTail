script <- system.file("scripts", "quad-tail-batch.R", package = "quadTail")
stopifnot(nzchar(script))

check_review_cli <- function() {
    work <- tempfile("quad review ")
    dir.create(work)
    on.exit(unlink(work, recursive = TRUE))
    batch <- file.path(work, "batch.csv")
    tails <- file.path(work, "tails.csv")
    report <- file.path(work, "review.csv")
    markdown <- file.path(work, "review.md")
    stdout <- file.path(work, "stdout")
    stderr <- file.path(work, "stderr")

    run_args <- function(args, locale = "C") {
        system2(file.path(R.home("bin"), "Rscript"),
                c("--vanilla", shQuote(c(script, "--review", args))),
                stdout = stdout, stderr = stderr,
                env = c(paste0("R_LIBS=", shQuote(paste(.libPaths(), collapse = .Platform$path.sep))),
                        paste0("LC_ALL=", locale)))
    }
    run <- function(output, flags = character()) run_args(c(flags, batch, tails, output))
    write_utf8 <- function(lines, path) writeLines(enc2utf8(lines), path, useBytes = TRUE)

    stopifnot("review help documents the join arguments" = run_args("--help") == 0L,
              any(grepl("BATCH.csv TAIL.csv OUTPUT", readLines(stdout), fixed = TRUE)))

    batch_lines <- c(
        " TEST_ID , Q, statistic, weights, cohort, gene, mask, Sample_Count, old_p_value, model, phenotype_unit",
        '0001|A,800,800,1,EUR,GENE01,pLoF,"1,250",1e-13,LDL_C ~ age_years,mg/dL',
        "",
        "0002,2,2,1,EUR,GENE02,pLoF,960,0.2,LDL_C ~ age_years,mg/dL",
        "0003,3,3,1,EUR,GENE03,pLoF,960,0.3,LDL_C ~ age_years,mg/dL",
        "0004,4,4,1,EUR,GENE04,pLoF,960,0.4,LDL_C ~ age_years,mg/dL",
        "0005,5,5,1,Cohorte \u00e9,GENE05,pLoF,960,0.5,LDL_C ~ age_years,mg/dL"
    )
    tail_lines <- c(
        " test_id , P_UPPER, LOG_LOWER, log_upper, status, tolerance_met, precision_limited",
        "0005,0.00247875217666636,-6,-6,converged,TRUE,TRUE",
        "0002,0.2,-1.6094379124341,-1.6094379124341,exact,TRUE,FALSE",
        "0003,NA,-Inf,0,numeric_limit,FALSE,TRUE",
        "0004,0.0183156388887342,-5,-4,term_limit,FALSE,FALSE",
        "0001|A,0,-800,-800,converged,TRUE,FALSE"
    )
    write_utf8(batch_lines, batch)
    write_utf8(tail_lines, tails)

    status <- run(report)
    stopifnot("review command succeeds" = status == 0L)
    summary <- readLines(stdout)
    stopifnot(grepl("1 at or below cutoff, 1 above cutoff, 3 need review", summary[1L], fixed = TRUE),
              grepl(report, summary[2L], fixed = TRUE), !length(readLines(stderr)))
    result <- read.csv(report, check.names = FALSE, colClasses = c(test_id = "character"),
                       encoding = "UTF-8")
    stopifnot(
        "metadata joins by exact ID before ranking" =
            identical(result$test_id, c("0001|A", "0005", "0004", "0002", "0003")),
        identical(result$gene, c("GENE01", "GENE05", "GENE04", "GENE02", "GENE03")),
        identical(result$cohort[2L], "Cohorte \u00e9"),
        all(result$mask == "pLoF"), all(result$phenotype_unit == "mg/dL"),
        result$sample_count[1L] == 1250, result$old_p_value[1L] == 1e-13,
        !any(c("weights", "statistic") %in% names(result)),
        "an underflowed tail ranks on the original log scale" = result$p_upper[1L] == 0,
        abs(result$minus_log10_p_upper[1L] - 347.435585522601) < 1e-8,
        "unresolved rows have no reported probability or rank" =
            is.na(result$p_upper[5L]) && is.na(result$minus_log10_p_upper[5L]),
        all(result$review_alpha == 0.05), all(abs(result$review_cutoff - 0.01) < 1e-12),
        identical(result$review_result,
                  c("at or below cutoff", "review needed", "review needed", "above cutoff", "review needed"))
    )

    stopifnot("Markdown command succeeds" = run(markdown, "--markdown") == 0L)
    table <- readLines(markdown, encoding = "UTF-8")
    stopifnot(any(grepl("| test_id |", table, fixed = TRUE)),
              any(grepl("0001&#124;A", table, fixed = TRUE)),
              any(grepl("Cohorte \u00e9", table, fixed = TRUE)),
              any(grepl("mg/dL", table, fixed = TRUE)))

    expect_bad_input <- function(output, location, advice) {
        status <- run(output)
        error <- paste(readLines(stderr), collapse = "\n")
        stopifnot(status == 1L, !file.exists(output),
                  grepl(location, error, fixed = TRUE), grepl(advice, error, fixed = TRUE))
    }
    bad_output <- file.path(work, "bad.csv")
    write_utf8(c(tail_lines, tail_lines[2L]), tails)
    expect_bad_input(bad_output, paste0(tails, ": line 7, column 'test_id'"), "unique")
    write_utf8(tail_lines[-2L], tails)
    expect_bad_input(bad_output, paste0(batch, ": line 7, column 'test_id'"), "matching")
    write_utf8(c(tail_lines[-2L], sub("0005", "0006", tail_lines[2L], fixed = TRUE)), tails)
    expect_bad_input(bad_output, paste0(tails, ": line 6, column 'test_id'"), "matching")
    write_utf8(sub("-800,-800", "-800,1", tail_lines, fixed = TRUE), tails)
    expect_bad_input(bad_output, paste0(tails, ": line 6, column 'log_upper'"), "zero")
    write_utf8(tail_lines, tails)
    stopifnot("review cannot overwrite either input" = run(batch) == 1L,
              identical(readLines(batch, encoding = "UTF-8"), batch_lines))

    write_utf8(c("test_id,statistic,weights", "0001|A,1489,1"), batch)
    write_utf8(c(tail_lines[1L], "0001|A,4.94065645841247e-324,-744.5,-744.5,exact,TRUE,FALSE"), tails)
    stopifnot("review accepts a plain batch and a subnormal upper probability" = run(report) == 0L)
    subnormal <- read.csv(report)
    stopifnot(subnormal$statistic == 1489, subnormal$p_upper > 0,
              subnormal$p_upper < .Machine$double.xmin, subnormal$review_cutoff == 0.05)
}

check_review_cli()
