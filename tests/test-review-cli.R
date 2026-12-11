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

    run_cli <- function(args) {
        system2(file.path(R.home("bin"), "Rscript"),
                c("--vanilla", shQuote(c(script, args))),
                stdout = stdout, stderr = stderr,
                env = c(paste0("R_LIBS=", shQuote(paste(.libPaths(), collapse = .Platform$path.sep))),
                        "LC_ALL=C"))
    }
    run_args <- function(args) run_cli(c("--review", args))
    run <- function(output, flags = character()) run_args(c(flags, batch, tails, output))
    write_utf8 <- function(lines, path) writeLines(enc2utf8(lines), path, useBytes = TRUE)
    slash <- function(path) chartr("\\", "/", path)
    read_report <- function(path) {
        lines <- readLines(path, encoding = "UTF-8")
        lines[1L] <- sub("^\ufeff", "", lines[1L], useBytes = TRUE)
        read.csv(text = lines, check.names = FALSE, colClasses = c(test_id = "character"),
                 encoding = "UTF-8", na.strings = c("", "NA"))
    }

    stopifnot("review help documents the join arguments" = run_args("--help") == 0L,
              any(grepl("BATCH.csv TAIL.csv OUTPUT", readLines(stdout), fixed = TRUE)))

    batch_lines <- c(
        " TEST_ID , Q, statistic, weights, cohort, gene, mask, Sample_Count, old_p_value, model, phenotype_unit, skat_q, q_difference, notes",
        '0001|A,800,800,1,EUR,GENE01,pLoF,"1,250",1e-13,LDL_C ~ age_years,mg/dL,800,0,',
        "",
        "0002,2,2,1,EUR,GENE02,pLoF,960,0.2,LDL_C ~ age_years,mg/dL,2,0,",
        "0003,3,3,1,EUR,GENE03,pLoF,960,,LDL_C ~ age_years,mg/dL,3,0,",
        "0004,4,4,1,EUR,GENE04,pLoF,960,0.4,LDL_C ~ age_years,mg/dL,4,0,",
        "0005,5,5,1,Cohorte \u00e9,GENE05,pLoF,960,0.5,LDL_C ~ age_years,mg/dL,5,0, "
    )
    tail_lines <- c(
        " test_id , P_UPPER, LOG_LOWER, log_upper, status, tolerance_met, precision_limited",
        "0005,0.00247875217666636,-6,-6,converged,TRUE,TRUE",
        "0002,0.2,-1.6094379124341,-1.6094379124341,exact,TRUE,FALSE",
        "0003,NA,-Inf,0,numeric_limit,FALSE,TRUE",
        "0004,0.0183156388887342,-5,-4,term_limit,FALSE,FALSE",
        "0001|A,0,-800,-800,converged,TRUE,FALSE"
    )
    bom <- function(lines) c(paste0("\ufeff", lines[1L]), lines[-1L])
    write_utf8(bom(batch_lines), batch)
    write_utf8(bom(tail_lines), tails)

    status <- run(report)
    stopifnot("review command succeeds" = status == 0L)
    summary <- readLines(stdout)
    stopifnot(grepl("1 at or below cutoff, 1 above cutoff, 3 need review", summary[1L], fixed = TRUE),
              identical(slash(summary[2L]), paste("Wrote", slash(report))),
              !length(readLines(stderr)))
    result <- read_report(report)
    stopifnot(
        "metadata joins by exact ID before ranking" =
            identical(result$test_id, c("0001|A", "0005", "0004", "0002", "0003")),
        identical(result$gene, c("GENE01", "GENE05", "GENE04", "GENE02", "GENE03")),
        identical(result$cohort[2L], "Cohorte \u00e9"),
        all(result$mask == "pLoF"), all(result$phenotype_unit == "mg/dL"),
        result$sample_count[1L] == 1250, result$old_p_value[1L] == 1e-13,
        !any(c("weights", "statistic", "notes", "review_reason", "review_cutoff_source") %in% names(result)),
        identical(result$q, result$skat_q), all(result$q_difference == 0),
        "an underflowed tail ranks on the original log scale" = result$p_upper[1L] == 0,
        abs(result$minus_log10_p_upper[1L] - 347.435585522601) < 1e-8,
        "unresolved rows have no reported probability or rank" =
            is.na(result$p_upper[5L]) && is.na(result$minus_log10_p_upper[5L]),
        all(result$review_alpha == 0.05), all(abs(result$review_cutoff - 0.01) < 1e-12),
        identical(result$review_result,
                  c("at or below cutoff", "review needed", "review needed", "above cutoff", "review needed")),
        identical(result$old_call, c("at or below", "above", "above", "above", NA_character_)),
        identical(result$call_changed, c(FALSE, NA, NA, FALSE, NA))
    )

    stopifnot("focus keeps unresolved tests as well as selected tests" =
                  run(markdown, c("--markdown", "--focus")) == 0L)
    table <- readLines(markdown, encoding = "UTF-8")
    rows <- table[startsWith(table, "|")]
    # The probability is below the double range. Compare its displayed log value.
    upper_text <- trimws(strsplit(rows[3L], "|", fixed = TRUE)[[1L]][6L])
    parts <- as.numeric(strsplit(upper_text, "e", fixed = TRUE)[[1L]])
    stopifnot(length(rows) == 6L,
              "focus prints a nonzero underflowed bound" =
                  length(parts) == 2L && abs(log(parts[1L]) + parts[2L] * log(10) + 800) < 1e-5,
              !any(startsWith(rows, "| 0002 |")),
              all(vapply(c("0001&#124;A", "0005", "0004", "0003"),
                         function(id) any(startsWith(rows, paste0("| ", id, " |"))), TRUE)),
              any(endsWith(table, "Showing 4 of 5 tests.")))

    stopifnot("Markdown command succeeds" = run(markdown, "--markdown") == 0L)
    table <- readLines(markdown, encoding = "UTF-8")
    rows <- table[startsWith(table, "|")]
    stopifnot(
        "Markdown keeps seven columns and every test" =
            length(rows) == 7L &&
            identical(rows[1L], "| test_id | gene | mask | Old p | Upper p | Old call | New call |"),
        "Markdown prints the same nonzero underflowed bound as focus" =
            identical(rows[3L], paste0("| 0001&#124;A | GENE01 | pLoF | 1e-13 | ", upper_text,
                                       " | at or below | at or below |")),
        identical(rows[4L], paste0("| 0005 | GENE05 | pLoF | 0.5 | 0.00247875 | above | ",
                                  "review needed (precision limit reached) |")),
        endsWith(rows[5L], "| review needed (term_limit: reached the series term limit) |"),
        identical(rows[7L], "| 0003 | GENE03 | pLoF |  |  |  | review needed (numeric_limit: outside the numerical range) |"),
        "only definite calls are compared" = any(endsWith(table, "0 of 2 comparable calls changed.")),
        "the report defines its upper bound" =
            any(startsWith(table, "Upper p is the upper bound of the p-value interval.")),
        "run metadata appears once above the table" =
            sum(grepl("LDL_C ~ age_years", table, fixed = TRUE)) == 1L &&
            sum(grepl("mg/dL", table, fixed = TRUE)) == 1L &&
            sum(grepl("Review alpha 0.05", table, fixed = TRUE)) == 1L &&
            !any(grepl("LDL_C ~ age_years|mg/dL|cutoff|alpha", rows))
    )

    expect_bad_input <- function(output, location, advice) {
        status <- run(output)
        error <- paste(readLines(stderr), collapse = "\n")
        stopifnot(status == 1L, !file.exists(output),
                  grepl(slash(location), slash(error), fixed = TRUE), grepl(advice, error, fixed = TRUE))
    }
    bad_output <- file.path(work, "bad.csv")
    write_utf8(bom(c("", "test_id,status", "0001|A,exact")), tails)
    missing_location <- paste0(tails, ": line 2, columns 'p_upper', 'log_lower', 'log_upper', ",
                               "'tolerance_met', 'precision_limited'")
    expect_bad_input(bad_output, missing_location, "comma-separated header")
    write_utf8(c(tail_lines, tail_lines[2L]), tails)
    expect_bad_input(bad_output, paste0(tails, ": line 7, column 'test_id'"), "unique")
    write_utf8(tail_lines[-2L], tails)
    expect_bad_input(bad_output, paste0(batch, ": line 7, column 'test_id'"), "matching")
    write_utf8(c(tail_lines[-2L], sub("0005", "0006", tail_lines[2L], fixed = TRUE)), tails)
    expect_bad_input(bad_output, paste0(tails, ": line 6, column 'test_id'"), "matching")
    write_utf8(sub("-800,-800", "-800,1", tail_lines, fixed = TRUE), tails)
    expect_bad_input(bad_output, paste0(tails, ": line 6, column 'log_upper'"), "zero")
    write_utf8(tail_lines, tails)
    read_bytes <- function(path) readBin(path, "raw", n = file.size(path))
    before <- read_bytes(batch)
    stopifnot("review cannot overwrite either input" = run(batch) == 1L,
              identical(read_bytes(batch), before))

    write_utf8(c("test_id,statistic,weights", "0001|A,1489,1"), batch)
    write_utf8(c(tail_lines[1L], "0001|A,4.94065645841247e-324,-744.5,-744.5,exact,TRUE,FALSE"), tails)
    stopifnot("review accepts a plain batch and a subnormal upper probability" = run(report) == 0L)
    subnormal <- read_report(report)
    stopifnot(subnormal$statistic == 1489, subnormal$p_upper > 0,
              subnormal$p_upper < .Machine$double.xmin, subnormal$review_cutoff == 0.05,
              !any(c("old_call", "call_changed") %in% names(subnormal)))
    stopifnot("Markdown omits absent SKAT fields for a plain batch" = run(markdown, "--markdown") == 0L,
              "| test_id | Upper p | New call |" %in% readLines(markdown, encoding = "UTF-8"))

    log_p <- "-918.7314521446243"
    write_utf8(c(tail_lines[1L], paste("0001|A", 0, log_p, log_p, "exact", "TRUE", "FALSE", sep = ",")), tails)
    stopifnot(run(markdown, c("--markdown", "--focus")) == 0L)
    table <- readLines(markdown, encoding = "UTF-8")
    row <- table[startsWith(table, "| 0001&#124;A |")]
    upper_text <- trimws(strsplit(row, "|", fixed = TRUE)[[1L]][3L])
    parts <- as.numeric(strsplit(upper_text, "e", fixed = TRUE)[[1L]])
    stopifnot("Markdown normalizes a mantissa that rounds to ten" =
                  length(parts) == 2L && parts[1L] >= 1 && parts[1L] < 10 && parts[2L] == -399 &&
                  abs(log(parts[1L]) + parts[2L] * log(10) - as.numeric(log_p)) < 1e-5)

    write_utf8(c("test_id,statistic,weights", "span,2,1", "split,2,1", "settled,2,1"), batch)
    write_utf8(c(tail_lines[1L],
                 "span,0.0183156388887342,-5,-4,converged,TRUE,FALSE",
                 "split,0.0183156388887342,-5,-4,split,FALSE,FALSE",
                 "settled,0.00673794699908547,-5,-5,exact,TRUE,FALSE"), tails)
    stopifnot(run(markdown, c("--markdown", "--focus", "--cutoff", "0.01")) == 0L)
    table <- readLines(markdown, encoding = "UTF-8")
    stopifnot("a split and a converged interval get distinct explanations" =
                  any(startsWith(table, "| split |") &
                      endsWith(table, "review needed (split: stopping target not met) |")) &&
                  any(startsWith(table, "| span |") &
                      endsWith(table, "review needed (p-value interval spans the cutoff) |")),
              "a definite call has no explanation" =
                  any(startsWith(table, "| settled |") & endsWith(table, "| at or below |")))

    candidate_batch <- c(
        "test_id,statistic,weights,df,gene,mask,old_p_value,model,phenotype_unit,scan_id,old_p_method,skat_version",
        "0001,30,1,2,GENE01,pLoF,3e-7,LDL_C ~ age_years,mg/dL,000042,Davies,2.2.5",
        "",
        "0002,24,1,2,GENE02,pLoF,2.5e-6,LDL_C ~ age_years,mg/dL,000042,Davies,2.2.5",
        "0003,10,1,2,GENE03,pLoF,0.006,LDL_C ~ age_years,mg/dL,000042,Davies,2.2.5"
    )
    write_utf8(bom(candidate_batch), batch)
    stopifnot("the batch command generates the tail CSV" = run_cli(batch) == 0L,
              file.copy(stdout, tails, overwrite = TRUE))
    stopifnot("all three tests meet the default batch cutoff" = run(report) == 0L,
              all(read_report(report)$review_result == "at or below cutoff"))
    stopifnot("review accepts the original scan cutoff after the paths" =
                  run_args(c(batch, tails, report, "--cutoff", "2.5e-6")) == 0L)
    fixed <- read_report(report)
    summary <- readLines(stdout)
    # A single unit weight with df = 2 has the ordinary chi-square survival.
    reference <- stats::pchisq(c(30, 24, 10), df = 2, lower.tail = FALSE)
    stopifnot(
        identical(fixed$test_id, c("0001", "0002", "0003")),
        max(abs(fixed$p_upper / reference - 1)) < 1e-12,
        identical(fixed$review_result, c("at or below cutoff", "above cutoff", "above cutoff")),
        identical(fixed$old_call, c("at or below", "at or below", "above")),
        identical(fixed$call_changed, c(FALSE, TRUE, FALSE)),
        all(fixed$review_cutoff == 0.05 / 20000), !"review_alpha" %in% names(fixed),
        grepl("1 at or below cutoff, 2 above cutoff, 0 need review (cutoff 2.5e-6)",
              summary[1L], fixed = TRUE),
        identical(slash(summary[2L]), paste("Wrote", slash(report)))
    )

    stopifnot("focus accepts the archived cutoff" =
                  run(markdown, c("--cutoff", "2.5e-6", "--focus", "--markdown")) == 0L)
    table <- readLines(markdown, encoding = "UTF-8")
    rows <- table[startsWith(table, "|")]
    metadata <- c("**Batch file** batch.csv", "**Tail file** tails.csv", "**Scan ID** 000042",
                  "**Old p method** Davies", "**SKAT version** 2.2.5", "**Trait unit** mg/dL",
                  paste("**quadTail version**", packageVersion("quadTail")))
    stopifnot("focus retains a change to above the cutoff" =
                  identical(rows[1L], "| Test ID | Gene | Mask | Old p | Upper p bound | Old call | New call |"),
              length(rows) == 4L, startsWith(rows[3L], "| 0001 |"), startsWith(rows[4L], "| 0002 |"),
              any(endsWith(table, "1 of 3 comparable calls changed. Showing 2 of 3 tests.")),
              all(vapply(metadata, function(value) sum(table == value) == 1L, TRUE)),
              all(match(metadata, table) < match(rows[1L], table)))

    stopifnot("focus handles a scan with no selected, changed, or unresolved rows" =
                  run(markdown, c("--cutoff", "1e-9", "--markdown", "--focus")) == 0L)
    table <- readLines(markdown, encoding = "UTF-8")
    stopifnot(any(endsWith(table, "Showing 0 of 3 tests.")),
              "No tests to hand off." %in% table, !any(startsWith(table, "|")),
              "focus requires Markdown output" = run(bad_output, "--focus") == 1L,
              !file.exists(bad_output),
              any(grepl("--focus with --markdown", readLines(stderr), fixed = TRUE)))
    stopifnot("Markdown accepts the same cutoff" =
                  run(markdown, c("--cutoff", "2.5e-6", "--markdown")) == 0L)
    table <- readLines(markdown, encoding = "UTF-8")
    changed <- table[startsWith(table, "| 0002 |")]
    stopifnot(
        any(grepl("cutoff 2.5e-6", table, fixed = TRUE)),
        any(endsWith(table, "1 of 3 comparable calls changed.")),
        !any(grepl("Review alpha", table, fixed = TRUE)),
        "old p equal to cutoff qualifies while the new interval is above" =
            identical(endsWith(changed, "| at or below | above |"), TRUE)
    )

    stopifnot("one is a valid probability cutoff" = run(report, c("--cutoff", "1")) == 0L,
              all(read_report(report)$review_result == "at or below cutoff"))
    precise_cutoff <- "2.500000012345678e-6"
    stopifnot("CSV preserves the supplied cutoff precision" =
                  run(report, c("--cutoff", precise_cutoff)) == 0L &&
                  all(read_report(report)$review_cutoff == as.numeric(precise_cutoff)))
    for (value in c("", "0", "-0.1", "1.001", "Inf", "1e-400", "0,01", "bad")) {
        stopifnot(run_args(c(batch, tails, bad_output, "--cutoff", value)) == 1L,
                  !file.exists(bad_output),
                  any(grepl("--cutoff", readLines(stderr), fixed = TRUE)))
    }
    stopifnot("a cutoff requires a value" = run_args(c(batch, tails, bad_output, "--cutoff")) == 1L,
              !file.exists(bad_output), any(grepl("--cutoff", readLines(stderr), fixed = TRUE)),
              "a cutoff can be supplied once" =
                  run(bad_output, c("--cutoff", "0.1", "--cutoff", "0.2")) == 1L,
              !file.exists(bad_output), any(grepl("only once", readLines(stderr), fixed = TRUE)))
    stopifnot("review help describes the fixed cutoff" = run_args("--help") == 0L,
              any(grepl("--cutoff", readLines(stdout), fixed = TRUE)),
              any(grepl("--focus", readLines(stdout), fixed = TRUE)))

    write_threshold <- function(fields) {
        lines <- candidate_batch
        populated <- which(nzchar(lines))
        lines[populated] <- paste(lines[populated], fields, sep = ",")
        write_utf8(bom(lines), batch)
    }
    plan <- c(" Scan_Alpha , SCAN_PLANNED_TESTS ", '0.05,"20,000"', ".05,20000", '5e-2,"20,000"')
    write_threshold(plan)
    stopifnot("review uses the whole scan plan even for a three-row selection" = run(report) == 0L)
    planned <- read_report(report)
    planned_cutoff <- 0.05 / 20000
    stopifnot(all(planned$review_cutoff_source == "scan_alpha_and_planned_tests"),
              all(abs(planned$review_cutoff / planned_cutoff - 1) < 1e-12),
              identical(planned$review_result, ifelse(reference <= planned_cutoff,
                                                     "at or below cutoff", "above cutoff")),
              identical(planned$old_call, fixed$old_call), identical(planned$call_changed, fixed$call_changed))
    stopifnot(run(markdown, "--markdown") == 0L)
    table <- readLines(markdown, encoding = "UTF-8")
    source <- which(table == "**Cutoff source** Saved scan alpha 0.05 / 20,000 planned tests.")
    stopifnot("the plan is stated once before the handoff table" =
                  length(source) == 1L && source < which(startsWith(table, "|"))[1L])

    write_threshold(paste(plan, c(" Scan_cutoff ", "1e-5", "0.00001", "0.000010"), sep = ","))
    stopifnot("an archived explicit cutoff takes precedence over a saved plan" = run(report) == 0L)
    archived <- read_report(report)
    stopifnot(all(archived$review_cutoff_source == "scan_cutoff"),
              all(abs(archived$review_cutoff / 1e-5 - 1) < 1e-12),
              identical(archived$review_result, ifelse(reference <= 1e-5, "at or below cutoff", "above cutoff")),
              run(markdown, "--markdown") == 0L,
              "**Cutoff source** Saved scan cutoff." %in% readLines(markdown, encoding = "UTF-8"))
    stopifnot("an explicit command cutoff takes precedence over archive metadata" =
                  run(report, c("--cutoff", "1e-8")) == 0L)
    overridden <- read_report(report)
    stopifnot(all(overridden$review_cutoff_source == "command_line"),
              all(abs(overridden$review_cutoff / 1e-8 - 1) < 1e-12),
              all(overridden$review_result == "above cutoff"), all(overridden$old_call == "above"),
              run(markdown, c("--markdown", "--cutoff", "1e-8")) == 0L,
              "**Cutoff source** Command line (--cutoff)." %in% readLines(markdown, encoding = "UTF-8"))

    write_threshold(c("scan_cutoff", "2.5e-6", "3e-6", "2.5e-6"))
    expect_bad_input(bad_output, paste0(batch, ": line 4, column 'scan_cutoff'"), "same")
    write_threshold(c("scan_alpha,scan_planned_tests", "0.05,20000", "0.05,19999.5", "0.05,20000"))
    expect_bad_input(bad_output, paste0(batch, ": line 4, column 'scan_planned_tests'"), "whole number")

    bench_batch <- c("Test ID,Test Statistic,Eigenvalues,df,Station ID,Reported p-value,P-value Cutoff",
                     "0031,18,0.5;1.5,2;2,BENCH-07,0.014,0.01",
                     "0035,15,0.5;1.5,2;2,BENCH-12,0.009,0.01",
                     "0050,6,0.5;1.5,2;2,BENCH-07,0.23,0.01")
    write_utf8(bench_batch, batch)
    stopifnot(run_cli(batch) == 0L, file.copy(stdout, tails, overwrite = TRUE), run(report) == 0L)
    bench <- read_report(report)
    stopifnot("bench review uses the reported p-values and the exported cutoff" =
                  identical(bench$test_id, c("0031", "0035", "0050")) &&
                  all(bench$review_cutoff == 0.01) &&
                  identical(bench$old_p_value, c(0.014, 0.009, 0.23)) &&
                  identical(bench$review_result, c("at or below cutoff", "above cutoff", "above cutoff")) &&
                  identical(bench$old_call, c("above", "at or below", "above")) &&
                  identical(bench$call_changed, c(TRUE, TRUE, FALSE)),
              run(report, c("--cutoff", "0.02")) == 0L,
              all(read_report(report)$review_cutoff_source == "command_line"))

    stopifnot(run(markdown, c("--markdown", "--focus")) == 0L)
    table <- readLines(markdown, encoding = "UTF-8")
    stopifnot("the focused bench handoff shows the station for each changed call" =
                  all(c("| Test ID | Station ID | Old p | Upper p bound | Old call | New call |",
                        "| 0031 | BENCH-07 | 0.014 | 0.00371812 | above | at or below |",
                        "| 0035 | BENCH-12 | 0.009 | 0.0101068 | at or below | above |") %in% table) &&
                  !any(startsWith(table, "| 0050 |")))

    bench_station <- paste(bench_batch, c("station_id", "BENCH|PRIMARY", "BENCH-13", "BENCH-14"), sep = ",")
    write_utf8(bench_station, batch)
    stopifnot(run(markdown, "--markdown") == 0L)
    table <- readLines(markdown, encoding = "UTF-8")
    stopifnot("the standard station header wins and its values are escaped" =
                  any(startsWith(table, "| 0031 | BENCH&#124;PRIMARY |")) &&
                  !any(grepl("BENCH-07", table, fixed = TRUE)))

    write_utf8(sub(",0.009,0.01$", ",0.009,0.02", bench_batch), batch)
    expect_bad_input(bad_output, paste0(batch, ": line 3, column 'p-value cutoff'"), "same")

    bench_exact <- paste(bench_batch, c("old_p_value,scan_cutoff", "0.002,0.004", "0.02,0.004", "0.23,0.004"),
                         sep = ",")
    write_utf8(sub(",0.014,0.01,", ",ignored,ignored,", bench_exact, fixed = TRUE), batch)
    stopifnot(run(report) == 0L)
    bench <- read_report(report)
    stopifnot("standard review headers take precedence over export aliases" =
                  all(bench$review_cutoff == 0.004) &&
                  identical(bench$old_p_value, c(0.002, 0.02, 0.23)) &&
                  identical(bench$call_changed, rep(FALSE, 3L)))

    hydro_batch <- c("Test ID,Test Statistic,Eigenvalues,df,Station ID,Reported p-value,P-value Cutoff",
                     "HT-03,8,1,2,TURBINE-03,0.008,0.01",
                     "HT-01,10,1,2,TURBINE-01,0.014,0.01",
                     "HT-07,6,1,2,TURBINE-07,0.06,0.1")
    write_utf8(hydro_batch, batch)
    stopifnot("a weekly review can use each turbine's saved cutoff" =
                  run_cli(c("--batch-review", "--row-cutoffs", batch, report)) == 0L)
    hydro <- read_report(report)
    stopifnot(identical(hydro$test_id, c("HT-01", "HT-03", "HT-07")),
              identical(hydro$review_cutoff, c(0.01, 0.01, 0.1)),
              all(hydro$review_cutoff_source == "row_scan_cutoff"),
              max(abs(hydro$p_upper - exp(c(-5, -4, -3)))) < 1e-14,
              identical(hydro$review_result, c("at or below cutoff", "above cutoff", "at or below cutoff")),
              identical(hydro$old_call, c("above", "at or below", "at or below")),
              identical(hydro$call_changed, c(TRUE, TRUE, FALSE)),
              run_cli(c("--batch-review", "--row-cutoffs", "--markdown", "--focus",
                        batch, markdown)) == 0L)
    handoff <- readLines(markdown)
    stopifnot(any(grepl("row-specific cutoffs", handoff, fixed = TRUE)),
              "| HT-07 | TURBINE-07 | 0.06 | 0.0497871 | 0.1 | at or below | at or below |" %in% handoff)
    stopifnot(run_cli(batch) == 0L)
    hydro_tails <- readLines(stdout)
    write_utf8(c(hydro_tails[1L], rev(hydro_tails[-1L])), tails)
    stopifnot(run(report, "--row-cutoffs") == 0L,
              "cutoffs follow IDs even when tail rows are shuffled" = identical(hydro, read_report(report)))

    hydro_edge <- file.path(work, "hydro-edge.TSV")
    writeBin(charToRaw(enc2utf8(paste0(
        "\ufefftest_id\tstatistic\tweights\tdf\tstation_id\told_p_value\tscan_cutoff\tP-value Cutoff\tP value cutoff\r\n",
        "00caf\u00e9\t1\t1\t2\tEst | Nord\t\t0.70123456789012345\t0,01\t"
    ))), hydro_edge)
    row_args <- c("--batch-review", "--row-cutoffs")
    stopifnot(run_cli(c(row_args, hydro_edge, report)) == 0L,
              run_cli(c(row_args, "--markdown", hydro_edge, markdown)) == 0L)
    single_cutoff <- read_report(report)
    cutoff_value <- as.numeric("0.70123456789012345")
    stopifnot("the exact cutoff wins on a single BOM and CRLF row with conflicting aliases" =
                  identical(single_cutoff$test_id, "00caf\u00e9") &&
                  !("old_call" %in% names(single_cutoff)) &&
                  identical(single_cutoff$review_cutoff, cutoff_value) &&
                  abs(single_cutoff$p_upper - exp(-0.5)) < 1e-14 &&
                  single_cutoff$review_result == "at or below cutoff",
              any(grepl("Est &#124; Nord", readLines(markdown), fixed = TRUE)))
    previous_hydro <- read_bytes(report)
    check_bad_row_cutoff <- function(header, field, detail, flags = character()) {
        write_utf8(c(paste0("test_id,statistic,weights,", header), paste0("HT-01,10,1,", field)), batch)
        stopifnot(run_cli(c(row_args, flags, batch, report)) == 1L,
                  any(grepl(detail, readLines(stderr), fixed = TRUE)),
                  identical(previous_hydro, read_bytes(report)))
    }
    check_bad_row_cutoff("P-value Cutoff,P value cutoff", "0.01,0.02", "ambiguous aliases")
    check_bad_row_cutoff("P-value Cutoff", '"0,01"', "line 2, column 'p-value cutoff': invalid number")
    check_bad_row_cutoff("scan_cutoff", "", "line 2, column 'scan_cutoff': missing value")
    check_bad_row_cutoff("scan_cutoff", "1.01", "line 2, column 'scan_cutoff': enter a probability")
    check_bad_row_cutoff("station_id", "TURBINE-01", "--row-cutoffs requires scan_cutoff")
    check_bad_row_cutoff("scan_cutoff,scan_alpha,scan_planned_tests", "0.01,0.05,5",
                         "line 1, column 'scan_alpha': --row-cutoffs cannot be combined")
    check_bad_row_cutoff("scan_cutoff", "0.01", "Use either --row-cutoffs or --cutoff.", c("--cutoff", "0.02"))

    alias_batch <- c("Region,Q,Lambda,df,cohort",
                     '0008\u03b2,4,"2,2",1;1,cohort A',
                     '0010,12,"2,2",1;1,cohort B')
    write_utf8(bom(alias_batch), batch)
    stopifnot(run_cli(batch) == 0L, file.copy(stdout, tails, overwrite = TRUE))
    stopifnot("review joins tails to the original aliased batch" = run(report) == 0L)
    reviewed <- read_report(report)
    stopifnot(identical(reviewed$test_id, c("0010", "0008\u03b2")),
              identical(reviewed$region, reviewed$test_id),
              identical(reviewed$cohort, c("cohort B", "cohort A")),
              max(abs(reviewed$p_upper - exp(c(-3, -1)))) < 1e-14)

    write_utf8(c(alias_batch, alias_batch[2L]), batch)
    expect_bad_input(bad_output, paste0(batch, ": line 4, column 'region'"), "unique ID")

    write_utf8(c('"\u00a0Region\u00a0","SKAT\u00a0Q","Eigen\u202fValues",df',
                 '0008\u03b2,4,"2,2",1'), batch)
    stopifnot(run_cli(batch) == 0L, file.copy(stdout, tails, overwrite = TRUE))
    stopifnot(
        "review preserves Unicode alias headers in a non-UTF-8 locale" =
            run(report) == 0L && !length(readLines(stderr)) &&
            all(c("region", "skat\u00a0q", "eigen\u202fvalues") %in% names(read_report(report)))
    )

    items <- file.path(work, "weekly-item-review.tsv")
    write_utf8(c(
        "Test ID\tTest Statistic\tEigenvalues\tdf\tItem Code\tLanguage Pair\tReported p-value\tP-value Cutoff",
        "0017\t15.25\t0.75;1.25\t2;2\tR7-041\tEN/FR\t0.012\t0.01",
        "0018\t11.50\t0.75;1.25\t2;2\tR7-052\tEN/FR\t0.009\t0.01",
        "0019\t6.00\t1;1\t2;2\tM7-114\tEN/FR\t0.21\t0.01"
    ), items)
    stopifnot("a weekly tab-separated item export runs as a batch" = run_cli(items) == 0L,
              file.copy(stdout, tails, overwrite = TRUE),
              "the review accepts the original TSV and the tail CSV" = run_args(c(items, tails, report)) == 0L)
    reviewed <- read_report(report)
    stopifnot(
        "item codes and changed calls are preserved from a TSV" =
            identical(reviewed$test_id, c("0017", "0018", "0019")) &&
            identical(reviewed[["item code"]], c("R7-041", "R7-052", "M7-114")) &&
            all(reviewed$review_cutoff == 0.01) &&
            identical(reviewed$review_result, c("at or below cutoff", "above cutoff", "above cutoff")) &&
            identical(reviewed$call_changed, c(TRUE, TRUE, FALSE))
    )

    edge_tsv <- file.path(work, "edge.TSV")
    write_tsv <- function(lines) {
        writeBin(charToRaw(enc2utf8(paste0(paste(lines, collapse = "\r\n"), "\r\n"))), edge_tsv)
    }
    write_tsv(c(
        paste(c("\ufefftest_id", "Test ID", "Region", "statistic", "Test Statistic", "weights", "Eigenvalues",
                "df", "Degrees of Freedom", "Note", "old_p_value", "Reported p-value", "scan_cutoff",
                "P-value Cutoff"), collapse = "\t"),
        paste(c("00caf\u00e9", "wrong-id", "other-id", "1,250.5", "wrong-statistic", "500", "wrong-spectrum",
                "2", "wrong-degree", '"\u00c9chelle\t""A"""', "", "wrong-previous-p", "0.25", "wrong-cutoff"),
              collapse = "\t")
    ))
    stopifnot(run_cli(edge_tsv) == 0L, !length(readLines(stderr)),
              file.copy(stdout, tails, overwrite = TRUE), run_args(c(edge_tsv, tails, report)) == 0L)
    reviewed <- read_report(report)
    stopifnot(
        "one BOM/CRLF TSV row keeps Unicode and quoted tabs and gives exact headers precedence" =
            identical(reviewed$test_id, "00caf\u00e9") && identical(reviewed$note, '\u00c9chelle\t"A"') &&
            reviewed$statistic == 1250.5 && abs(reviewed$log_upper + 1.2505) < 1e-14 &&
            reviewed$review_cutoff == 0.25 && reviewed$review_result == "above cutoff" &&
            !"old_p_value" %in% names(reviewed)
    )

    write_tsv(c("test_id\tstatistic\tweights", "00caf\u00e9\t1250.5\t500", "\t\t"))
    empty_report <- file.path(work, "empty row.csv")
    stopifnot("the TSV review rejects an all-empty data row" =
                  run_args(c(edge_tsv, tails, empty_report)) == 1L && !file.exists(empty_report) &&
                  any(grepl("line 3, column 'test_id': empty test ID", readLines(stderr), fixed = TRUE)))

    write_utf8(c("test_id,statistic,Q,weights,df,old_p_value,scan_cutoff",
                 "0012,12,4,1,2,0.01,0.05"), batch)
    stopifnot(run_cli(c("--batch-review", batch, report)) == 0L)
    exact_stat <- read_report(report)
    stopifnot(
        "the review reports the exact statistic used in the tail calculation despite a conflicting Q" =
            identical(exact_stat$statistic, 12L) && identical(exact_stat$q, 4L) &&
            abs(exact_stat$p_upper - exp(-6)) < 1e-14
    )

    weekly_input <- file.path(work, "weekly export", "tails.csv")
    dir.create(dirname(weekly_input))
    write_utf8(c("test_id,statistic,weights,df,collection_date,old_p_value,scan_cutoff",
                 "007004,15,0.75;1.25,2;2,2026-12-11,0.014,0.01",
                 "007091,8,0.75;1.25,2;2,2026-12-11,0.005,0.01",
                 "008012,5,0.75;1.25,2;2,2026-12-11,0.2,0.01"), weekly_input)
    weekly_bytes <- read_bytes(weekly_input)
    run_batch_review <- function(output, flags = character(), input = weekly_input) {
        run_cli(c("--batch-review", flags, input, output))
    }
    stopifnot("a single weekly export is enough to recompute the review" =
                  run_batch_review(report) == 0L)
    fresh <- read_report(report)
    q <- c(15, 8, 5)
    expected <- 2.5 * exp(-q / 2.5) - 1.5 * exp(-q / 1.5)
    stopifnot(
        identical(fresh$test_id, c("007004", "007091", "008012")),
        max(abs(fresh$p_upper / expected - 1)) < 1e-8,
        identical(fresh$review_result, c("at or below cutoff", "above cutoff", "above cutoff")),
        identical(fresh$call_changed, c(TRUE, TRUE, FALSE)),
        identical(weekly_bytes, read_bytes(weekly_input)),
        run_cli(weekly_input) == 0L, file.copy(stdout, tails, overwrite = TRUE),
        run_args(c(weekly_input, tails, bad_output)) == 0L,
        "the single-input CSV has the same results as the two-file review" =
            identical(read_bytes(report), read_bytes(bad_output))
    )
    stopifnot(run_batch_review(markdown, c("--markdown", "--focus")) == 0L)
    table <- readLines(markdown, encoding = "UTF-8")
    rows <- table[startsWith(table, "| 0")]
    stopifnot("the handoff cites the original batch and keeps both changes" =
                  all(c("**Batch file** tails.csv", "**Collection date** 2026-12-11") %in% table) &&
                  length(rows) == 2L && startsWith(rows[1L], "| 007004 |") &&
                  startsWith(rows[2L], "| 007091 |") && !any(startsWith(table, "**Tail file**")))

    write_utf8(c("test_id,statistic,weights,df,station_id,old_p_value,scan_cutoff",
                 "OBS-1804,6800,1;10;100,2,IR-CAMERA,2.4e-15,2e-15",
                 "OBS-1917,4500,1;10;100,2,IR-CAMERA,2.1e-10,2e-15"), batch)
    stopifnot(run_batch_review(report, input = batch) == 0L,
              read_report(report)$review_result[1L] == "review needed",
              "the single-input review can raise the detector tail term budget" =
                  run_batch_review(report, c("--max-terms", "10000"), batch) == 0L)
    detector <- read_report(report)
    stopifnot(identical(detector$test_id, c("OBS-1804", "OBS-1917")),
              all(detector$status == "converged"),
              identical(detector$review_result, c("at or below cutoff", "above cutoff")),
              identical(detector$call_changed, c(TRUE, FALSE)),
              abs(detector$p_upper[1L] / 1.923578486579139e-15 - 1) < 1e-8,
              run_cli(c("--max-terms", "10000", batch)) == 0L,
              file.copy(stdout, tails, overwrite = TRUE),
              run(bad_output) == 0L,
              "the raised-budget report matches review of separately calculated tails" =
                  identical(read_bytes(report), read_bytes(bad_output)))

    budget_edge <- file.path(work, "budget-edge.tsv")
    writeBin(charToRaw(enc2utf8(paste0(
        "\ufefftest_id\tstatistic\tweights\tdf\tscan_cutoff\r\n",
        "IR-\u00e9\t6800\t1;10;100\t2\t2e-15\r\n"
    ))), budget_edge)
    stopifnot(run_batch_review(report, c("--max-terms", "1"), budget_edge) == 0L)
    limited <- read_report(report)
    stopifnot("a one-term budget leaves a single UTF-8 TSV row unresolved" =
                  identical(limited$test_id, "IR-\u00e9") && limited$status == "term_limit" &&
                  limited$review_result == "review needed" && !limited$tolerance_met,
              any(grepl("term_limit at line 2", readLines(stderr), fixed = TRUE)))
    previous_budget <- read_bytes(report)
    check_bad_budget <- function(flags, detail) {
        stopifnot(run_batch_review(report, flags, budget_edge) == 1L,
                  any(grepl(detail, readLines(stderr), fixed = TRUE)),
                  identical(previous_budget, read_bytes(report)))
    }
    bad_budget <- "--max-terms needs an integer from 1 through 2147483646."
    for (value in c("0", "10,000", "5.5", "2147483647", strrep("9", 400L))) {
        check_bad_budget(c("--max-terms", value), bad_budget)
    }
    check_bad_budget(c("--max-terms", "10000", "--max-terms", "1"), "Use --max-terms only once.")
    stopifnot("the join-only review rejects a calculation budget" =
                  run(report, c("--max-terms", "10000")) == 1L &&
                  identical(previous_budget, read_bytes(report)))

    weekly_tsv <- file.path(work, "weekly export.tsv")
    writeBin(charToRaw(enc2utf8(paste0(
        "\ufefftest_id\tTest ID\tGene\tstatistic\tweights\tdf\tstation_id\told_p_value\tscan_cutoff\r\n",
        "0007\u03b2\tOLD-1\tOLD-2\t10\t1\t2\tCaf\u00e9 | Est\t\t0.01\r\n"
    ))), weekly_tsv)
    stopifnot(run_batch_review(report, input = weekly_tsv) == 0L)
    single <- read_report(report)
    stopifnot(
        "a single BOM and CRLF TSV row uses the exact ID and tolerates a blank old p" =
            identical(single$test_id, "0007\u03b2") && !"old_p_value" %in% names(single) &&
            abs(single$p_upper - exp(-5)) < 1e-14,
        run_batch_review(markdown, c("--markdown", "--focus"), weekly_tsv) == 0L
    )
    table <- readLines(markdown, encoding = "UTF-8")
    stopifnot("the handoff preserves the TSV source and escapes UTF-8 metadata" =
                  "**Batch file** weekly export.tsv" %in% table &&
                  any(startsWith(table, "| 0007\u03b2 | Caf\u00e9 &#124; Est |")))

    air_input <- file.path(work, "weekly-air.tsv")
    air_rows <- c(
        "Test ID\tTest Statistic\tEigenvalues\tdf\tSampling Point\tAnalyte Pair\tReported p-value\tP-value Cutoff",
        "AIR-074\t12\t1;2\t2\t007\tPM10 / inhalable dust\t0.078\t0.01",
        "AIR-073\t28\t1;2\t2\t007\tPM2.5 / respirable dust\t0.021\t0.01",
        "AIR-120\t22\t1;2\t2\t012\tPM2.5 / respirable dust\t0.006\t0.01"
    )
    write_utf8(air_rows, air_input)
    stopifnot(run_batch_review(markdown, "--markdown", air_input) == 0L)
    air_table <- readLines(markdown)
    stopifnot("the air monitoring handoff identifies each comparison at the sampling point" =
        "| test_id | Sampling Point | Analyte Pair | Old p | Upper p | Old call | New call |" %in% air_table &&
        identical(air_table[startsWith(air_table, "| AIR-")], c(
            "| AIR-073 | 007 | PM2.5 / respirable dust | 0.021 | 0.00182293 | above | at or below |",
            "| AIR-120 | 012 | PM2.5 / respirable dust | 0.006 | 0.00815684 | at or below | at or below |",
            "| AIR-074 | 007 | PM10 / inhalable dust | 0.078 | 0.0970954 | above | above |"
        )))
    stopifnot(run_cli(air_input) == 0L)
    air_tails <- readLines(stdout)
    write_utf8(c(air_tails[1L], rev(air_tails[-1L])), tails)
    write_utf8(paste(air_rows, c("sampling_point\tanalyte_pair", "007B\tPM10 | inhalable dust",
                                 "0007\tPM2.5 | respirable dust", "\tPM2.5 | respirable dust"), sep = "\t"),
               air_input)
    stopifnot(run_args(c("--markdown", "--focus", air_input, tails, markdown)) == 0L)
    air_table <- readLines(markdown)
    stopifnot("exact air monitoring headers win after joining out-of-order tails" =
        identical(air_table[startsWith(air_table, "| AIR-")], c(
            "| AIR-073 | 0007 | PM2.5 &#124; respirable dust | 0.021 | 0.00182293 | above | at or below |",
            "| AIR-120 |  | PM2.5 &#124; respirable dust | 0.006 | 0.00815684 | at or below | at or below |"
        )))

    write_utf8(c("test_id,statistic,weights", '007004,"12,34",1'), batch)
    previous_output <- read_bytes(report)
    stopifnot("a wrong decimal convention leaves the existing report intact" =
                  run_batch_review(report, input = batch) == 1L &&
                  any(grepl(paste0(slash(batch), ": line 2, column 'statistic': invalid number"),
                            slash(readLines(stderr)), fixed = TRUE)) &&
                  identical(previous_output, read_bytes(report)))

    long_input <- file.path(work, paste0(strrep("w", 251L), ".csv"))
    if (suppressWarnings(file.create(long_input))) {
        write_utf8(c("test_id,statistic,weights,df", "0007,10,1,2"), long_input)
        stopifnot("a maximum-length source basename fits the private review directory" =
                      run_batch_review(markdown, c("--markdown", "--focus"), long_input) == 0L,
                  paste("**Batch file**", basename(long_input)) %in% readLines(markdown))
    }

    write_utf8(c("test_id,statistic,weights",
                 "no_resolution,15,1e-10;1e-9;1e-8;1;2;3"), batch)
    stopifnot(run_batch_review(markdown, c("--markdown", "--focus"), batch) == 0L)
    stopifnot("numeric limits report the original source and produce an unresolved handoff" =
                  any(startsWith(slash(readLines(stderr)), paste0("Warning: ", slash(batch), ":"))) &&
                  any(endsWith(readLines(markdown),
                               "| review needed (numeric_limit: outside the numerical range) |")))
}

check_review_cli()
