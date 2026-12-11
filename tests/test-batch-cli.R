script <- system.file("scripts", "quad-tail-batch.R", package = "quadTail")
stopifnot("batch command is installed" = nzchar(script))

portable_path <- function(path) chartr("\\", "/", path)

run_batch <- function(csv = NULL, args = character(), locale = NULL,
                      launcher = shQuote(script), extension = ".csv") {
    input <- tempfile("score tests ", fileext = extension)
    output <- tempfile()
    errors <- tempfile()
    on.exit(unlink(c(input, output, errors)))
    if (!is.null(csv)) {
        writeBin(charToRaw(enc2utf8(csv)), input)
        args <- c(args, input)
    }
    status <- system2(
        file.path(R.home("bin"), "Rscript"),
        c("--vanilla", launcher, shQuote(args)),
        stdout = output, stderr = errors,
        env = c(paste0("R_LIBS=", shQuote(paste(.libPaths(), collapse = .Platform$path.sep))),
                if (!is.null(locale)) paste0("LC_ALL=", shQuote(locale)))
    )
    list(status = status, output = readLines(output), errors = readLines(errors),
         output_bytes = readBin(output, "raw", file.info(output)$size), input = input)
}

# A split that tightens only the lower bound must not pass without a warning.
missed_targets <- run_batch(paste(c(
    "test_id,statistic,weights,df",
    "near_rank1,80,1e-17;1,2",
    "",
    "wide,10000,1;10;100,1",
    "at_support,0,1e-17;1,2"
), collapse = "\n"), "--details")
stopifnot(
    "batch summarizes rows that miss the target" = length(missed_targets$errors) == 1L,
    missed_targets$status == 0L,
    grepl(portable_path(missed_targets$input), portable_path(missed_targets$errors), fixed = TRUE),
    grepl("2 test(s) missed", missed_targets$errors, fixed = TRUE),
    grepl("split at line 2", missed_targets$errors, fixed = TRUE),
    grepl("term_limit at line 4", missed_targets$errors, fixed = TRUE),
    grepl("'statistic', 'weights' and 'df'", missed_targets$errors, fixed = TRUE)
)
out <- read.csv(text = missed_targets$output)
stopifnot(
    identical(out$test_id, c("near_rank1", "wide", "at_support")),
    identical(out$tolerance_met, c(FALSE, FALSE, TRUE)),
    out$status[1L] == "split", out$terms[1L] == 1L,
    out$log_lower[1L] == -40, out$log_upper[1L] == 0, out$p_upper[1L] == 1
)

csv <- paste(c(
    "\ufeff  ",
    " StAtIsTiC , WEIGHTS , TEST_ID , Df, Export",
    '25.5,3;2.5,"0001, ""replicate""",2;2,screen A',
    " \t ",
    '"6,000",2.9;3,0002,2,',
    '"1,220","1,200;1,200",0003,1;3,screen C',
    "15,1e-10;1e-9;1e-8;1;2;3,no-resolution,1,screen D"
), collapse = "\r\n")
run <- run_batch(csv)
stopifnot(
    run$status == 2L,
    length(run$errors) == 1L,
    grepl(portable_path(run$input), portable_path(run$errors), fixed = TRUE),
    grepl("numeric_limit at line 7", run$errors, fixed = TRUE),
    grepl("No p-value for 1 test", run$errors, fixed = TRUE),
    grepl("higher precision", run$errors, fixed = TRUE)
)
out <- read.csv(text = run$output, colClasses = c(test_id = "character"))
stopifnot(
    identical(out$test_id, c('0001, "replicate"', "0002", "0003", "no-resolution")),
    identical(out$status, c("converged", "converged", "exact", "numeric_limit")),
    identical(out$tolerance_met, c(TRUE, TRUE, TRUE, FALSE)),
    identical(out$precision_limited, c(FALSE, FALSE, FALSE, TRUE))
)

# The sum of two scaled chi-square(2) variables is a sum of exponentials.
# Integrating their convolution gives S(q) = (a exp(-q/a) - b exp(-q/b)) / (a-b).
log_exponential_sum <- function(q, a, b) {
    -q / a + log(a / (a - b)) + log1p(-(b / a) * exp(-q * (1 / b - 1 / a)))
}
reference <- c(log_exponential_sum(25.5, 6, 5),
               log_exponential_sum(6000, 6, 5.8),
               pchisq(1220 / 1200, 4, lower.tail = FALSE, log.p = TRUE))
stopifnot(
    all(abs(out$log_lower[1:3] - reference) < 2e-8),
    all(abs(out$log_upper[1:3] - reference) < 2e-8),
    all(abs(log(out$p_upper[c(1, 3)]) - reference[c(1, 3)]) < 2e-8),
    out$p_upper[2] == 0,
    is.na(out$p_upper[4]),
    out$log_lower[4] == -Inf,
    out$log_upper[4] == 0
)

run <- run_batch("test_id,statistic,weights\n0004,12,2;2\n")
stopifnot(run$status == 0L, !length(run$errors))
default_df <- read.csv(text = run$output)
stopifnot(abs(default_df$log_upper - pchisq(6, 2, lower.tail = FALSE,
                                           log.p = TRUE)) < 1e-12)

retrieval <- run_batch(paste(c(
    "Test ID,Test Statistic,Eigenvalues,Degrees of Freedom,Reported p-value,P-value Cutoff",
    "RET-042,36,2;2,2;4,0.008,0.01",
    "RET-057,32,2;2,2;4,0.009,0.01",
    "RET-083,18,2;2,2;4,0.17,0.01"
), collapse = "\n"))
stopifnot("retrieval batch runs" = retrieval$status == 0L)
retrieval_out <- read.csv(text = retrieval$output)
stopifnot(
    "retrieval export uses the supplied degrees of freedom" =
        isTRUE(all.equal(retrieval_out$p_upper, pchisq(c(36, 32, 18) / 2, 6, lower.tail = FALSE))),
    "retrieval review crosses the saved cutoff on the second test" =
        identical(retrieval_out$p_upper <= 0.01, c(TRUE, FALSE, FALSE)),
    any(grepl("df='Degrees of Freedom'", retrieval$errors, fixed = TRUE))
)

exact_df <- run_batch(paste0(
    "\ufeffTest ID,Test Statistic,Eigenvalues,df,Degrees of Freedom,Degrees-of-Freedom\r\n",
    'R\u00e9t-007,"1,250.5",500;500,2;4,,bad'
), locale = "C")
stopifnot("exact df ignores competing aliases" = exact_df$status == 0L)
exact_out <- read.csv(text = exact_df$output, encoding = "UTF-8")
stopifnot(
    identical(exact_out$test_id, "R\u00e9t-007"),
    abs(exact_out$p_upper - pchisq(1250.5 / 500, 6, lower.tail = FALSE)) < 1e-14,
    any(grepl("df='df'", exact_df$errors, fixed = TRUE))
)

ambiguous_df <- run_batch(paste0(
    "test_id,statistic,weights,Degrees of Freedom,Degrees-of-Freedom\n",
    "ret-amb,32,2;2,2;4,1;1\n"
))
stopifnot(
    "competing aliases without df fail on the header" = ambiguous_df$status == 1L,
    !length(ambiguous_df$output),
    any(grepl("line 1, column 'df': ambiguous aliases", ambiguous_df$errors, fixed = TRUE))
)

invalid_df <- c('""' = "missing value", '"2,5;4"' = "invalid number",
                '"2;4;6"' = "expected one value or one per weight")
for (field in names(invalid_df)) {
    rejected_df <- run_batch(paste0(
        "test_id,statistic,weights,Degrees of Freedom\n",
        "ret-bad,32,2;2,", field, "\n"
    ))
    stopifnot(
        "invalid supplied degrees of freedom fail on the source column" = rejected_df$status == 1L,
        !length(rejected_df$output),
        any(grepl(paste0("line 2, column 'degrees of freedom': ", invalid_df[[field]]),
                  rejected_df$errors, fixed = TRUE))
    )
}

run <- run_batch(paste(c(
    "test_id,statistic,weights,df",
    "0001,25.5,3;2.5,2",
    "0002,12,2;2,1",
    "0003,18,3;2.5,2;4",
    "0004,40,3;2.5,2",
    "0005,0,3;2.5,2"
), collapse = "\n"))
stopifnot(run$status == 0L, !length(run$errors))
out <- read.csv(text = run$output, colClasses = c(test_id = "character"))
scalar <- rbind(
    quadTail::quad_tail(25.5, c(3, 2.5), 2),
    quadTail::quad_tail(12, c(2, 2)),
    quadTail::quad_tail(18, c(3, 2.5), c(2, 4)),
    quadTail::quad_tail(40, c(3, 2.5), 2),
    quadTail::quad_tail(0, c(3, 2.5), 2)
)
stopifnot(
    identical(out$test_id, c("0001", "0002", "0003", "0004", "0005")),
    isTRUE(all.equal(out$p_upper, exp(scalar$log_upper), tolerance = 1e-12)),
    isTRUE(all.equal(out$log_lower, scalar$log_lower, tolerance = 1e-12)),
    isTRUE(all.equal(out$log_upper, scalar$log_upper, tolerance = 1e-12)),
    identical(out$status, scalar$status),
    identical(out$tolerance_met, scalar$tolerance_met),
    identical(out$precision_limited, scalar$precision_limited)
)

batch_error <- function(lines, location, explanation) {
    run <- run_batch(paste(lines, collapse = "\n"))
    run$status == 1L && !length(run$output) && length(run$errors) == 1L &&
        grepl(portable_path(run$input), portable_path(run$errors), fixed = TRUE) &&
        grepl(location, run$errors, fixed = TRUE) &&
        grepl(explanation, run$errors, fixed = TRUE)
}

expect_error <- function(lines, location, explanation) {
    stopifnot(batch_error(lines, location, explanation))
}

header <- "test_id,statistic,weights"
with_row_names <- capture.output(
    write.csv(data.frame(test_id = "a", statistic = 10, weights = "3"))
)
expect_error(with_row_names, "line 1, column 1", "row.names = FALSE")
expect_error(c("", "test_id,statistic", "a,10"),
             "line 2, column 'weights'", "required")
stopifnot(
    "batch lists all missing header columns together" = batch_error(
        c("", "test_id", "a"),
        "line 2, columns 'statistic', 'weights'", "comma-separated header"
    )
)
expect_error(c(header, "a,10,3", "", "b,2"),
             "line 4, column 'weights'", "Supply a field for each header column")
expect_error(c(header, "a,1,200,3"),
             "line 2, column 4", "fields containing commas")
expect_error(c(header, "", 'a,"12,34",2'),
             "line 3, column 'statistic'", "invalid number")
expect_error(c(header, 'a,10,"2"extra'),
             "line 2, column 3", "malformed CSV")
expect_error(c(header, "a,10,2;"),
             "line 2, column 'weights'", "remove the extra semicolon")
expect_error(c(header, "a,10,3", "", "b,12,"),
             "line 4, column 'weights'", "missing value. Enter a number")
expect_error(c(header, "a,NA,3"),
             "line 2, column 'statistic'", "missing value. Enter a number")
expect_error(c(paste0(header, ",df"), "a,10,3,N/A"),
             "line 2, column 'df'", "missing value. Enter a number")
expect_error(c(header, "a,10,0"),
             "line 2, column 'weights'", "positive")
expect_error(c(paste0(header, ",df"), "a,10,1;2,1;2;3"),
             "line 2, column 'df'", "one value or one per weight")
expect_error(c(paste0(header, ",WEIGHTS"), "a,10,1,2"),
             "line 1, column 4", "duplicate")
expect_error(c(header, "a,1e-400,2"),
             "line 2, column 'statistic'", "Check the exponent")

header_with_df <- paste0(header, ",df")
grouped <- run_batch(paste(c(
    header_with_df,
    'one_digit,"1,250",1250,2',
    'two_digits,"12,480",1250,2',
    'three_digits,"+125,000",1250,2',
    'decimal,"1,250.5",1250,2',
    'negative,"-1,250",1250,2',
    'multiple_groups,"1,250,500",1250,2'
), collapse = "\n"))
stopifnot("standard thousands grouping is accepted without warnings" =
              grouped$status == 0L && !length(grouped$errors))
grouped_tails <- read.csv(text = grouped$output)
stopifnot("grouped statistics give the expected exponential tails" =
              isTRUE(all.equal(grouped_tails$log_upper, c(-0.5, -4.992, -50, -0.5002, 0, -500.2),
                               tolerance = 1e-12)))

stopifnot("thousands groups cannot start with zero" = batch_error(
    c(header_with_df, 'locale,"0,125",1,2', "decimal,0.125,1,2"),
    "line 2, column 'statistic'", "decimal point"
))
for (number in c("1,2", "1,25", "12,34,567", "1,2500")) {
    expect_error(c(header_with_df, paste0('a,"', number, '",1,2')),
                 "line 2, column 'statistic'", "decimal point")
}
expect_error(c(header_with_df, 'a,4,"1;00,125",2'),
             "line 2, column 'weights'", "decimal point")
expect_error(c(header_with_df, 'a,4,1,"1,25"'),
             "line 2, column 'df'", "decimal point")

utf8 <- run_batch(paste(c(header_with_df, "\u961f\u5217\u7532:chr1,4,1,2",
                          '"\u961f\u5217\u7532, ""chr1""",4,1,2'),
                        collapse = "\n"), locale = "C")
expected_ids <- enc2utf8(c('"\u961f\u5217\u7532:chr1",', '"\u961f\u5217\u7532, ""chr1""",'))
utf8_rows <- strsplit(rawToChar(utf8$output_bytes), "\n", fixed = TRUE)[[1L]][-1L]
stopifnot(utf8$status == 0L, !length(utf8$errors), length(utf8_rows) == length(expected_ids))
for (i in seq_along(expected_ids)) {
    stopifnot("UTF-8 IDs retain their bytes in the C locale" =
                  regexpr(expected_ids[i], utf8_rows[i], fixed = TRUE, useBytes = TRUE)[1L] == 1L)
}
out <- read.csv(text = utf8$output, encoding = "UTF-8")
stopifnot(all(abs(out$p_upper - exp(-2)) < 1e-12))

stopifnot("nonzero subnormal input is rejected before computing a tail" = batch_error(
    c(header_with_df, "scaled,7e-324,1e-323,2", "rescaled,0.7,1,2"),
    "line 2, column 'statistic'", "Rescale"
))
expect_error(c(header, "a,4,1e-323"), "line 2, column 'weights'", "Rescale")
expect_error(c(header_with_df, "a,4,1,1e-323"), "line 2, column 'df'", "normal")

run <- run_batch(args = "--help")
help <- paste(run$output, collapse = "\n")
stopifnot(run$status == 0L, !length(run$errors),
          all(vapply(c("INPUT.csv", "test_id", "statistic", "weights", "df",
                       "--max-terms N", "--details"),
                     grepl, logical(1), x = help, fixed = TRUE)))

launcher <- sub("^Usage: Rscript --vanilla ", "", run$output[1L])
launcher <- sub(" \\[.*$", "", launcher)
from_usage <- run_batch("test_id,statistic,weights\nfrom-help,0,1\n", launcher = launcher)
stopifnot(
    "the help command runs with just the installed package" =
        from_usage$status == 0L && !length(from_usage$errors),
    read.csv(text = from_usage$output)$p_upper == 1
)

wide_csv <- '\ufeff Test_ID , STATISTIC , Weights , DF , export\r\n\r\nwide,"10,000",1;10;100,1,review\r\n'
run <- run_batch(wide_csv)
stopifnot(run$status == 0L, length(run$errors) == 1L,
          grepl("term_limit at line 3", run$errors, fixed = TRUE),
          grepl("--max-terms", run$errors, fixed = TRUE))
default <- read.csv(text = run$output)
stopifnot(identical(names(default), c("test_id", "p_upper", "log_lower", "log_upper",
                                     "status", "tolerance_met", "precision_limited", "log10_p_upper")),
          default$test_id == "wide", default$status == "term_limit",
          default$log_upper - default$log_lower > log(400))

run <- run_batch(wide_csv, c("--max-terms", "10000", "--details"))
stopifnot(run$status == 0L, !length(run$errors))
retried <- read.csv(text = run$output)
stopifnot(identical(names(retried), c(names(default), "terms")),
          retried$test_id == "wide", retried$status == "converged",
          retried$tolerance_met, retried$terms > 5000L, retried$terms < 10000L,
          retried$log_upper - retried$log_lower < 1e-8)

for (args in list("--max-terms", c("--max-terms", "0"),
                  c("--max-terms", "2.5"), c("--max-terms", "2147483647"))) {
    run <- run_batch(wide_csv, args)
    stopifnot(run$status == 1L, !length(run$output), length(run$errors) == 1L,
              grepl("--max-terms", run$errors, fixed = TRUE))
}

# A file that starts with a byte-order mark reads the same in the C locale.
with_bom <- run_batch("\ufeff\"test_id\",\"statistic\",\"weights\"\n\"a\",3,1;2\n", locale = "C")
stopifnot(
    "a byte-order mark before a quoted header is accepted in the C locale" = with_bom$status == 0L,
    length(with_bom$errors) == 0L,
    grepl("^\"?a\"?,", with_bom$output[2L])
)

local({
    utf16 <- tempfile(fileext = ".csv")
    on.exit(unlink(utf16))
    export <- 'Gene,Q,Eigenvalues\r\nregion-a,6,"2,2"\r\n'
    writeBin(c(as.raw(c(0xff, 0xfe)), iconv(export, to = "UTF-16LE", toRaw = TRUE)[[1L]]), utf16)
    diagnostic <- paste("line 1, column 1: expected UTF-8 text without embedded NUL bytes.",
                        "Re-export the file as UTF-8 CSV.")
    batch <- run_batch(args = utf16, locale = "C")
    review <- run_batch(args = c("--review", utf16, tempfile(), tempfile()), locale = "C")
    for (run in list(batch, review)) {
        stopifnot("a UTF-16 spreadsheet export reports where and how to repair its encoding" =
                      run$status == 1L && !length(run$output) && length(run$errors) == 1L &&
                      endsWith(run$errors, diagnostic),
                  grepl(portable_path(utf16), portable_path(run$errors), fixed = TRUE))
    }
})

skat_csv <- paste(c(
    "Gene,Q,Eigenvalues,Variants",
    'wide,23,"2,0.001,0.0,1e-14",4',
    'tiny,4000,"2,2,0.0",3',
    'support,0,"2,0.001,0.0,1e-14",4'
), collapse = "\n")
filter_args <- c("--drop-small-weights", "1e-10", "--details")
run <- run_batch(skat_csv, filter_args)
stopifnot(
    "the SKAT export runs directly and identifies the source columns" =
        run$status == 0L &&
        any(grepl("test_id='Gene', statistic='Q', weights='Eigenvalues'", run$errors, fixed = TRUE)),
    any(grepl("Dropped 5 weights", run$errors, fixed = TRUE)),
    any(grepl("split at line 2", run$errors, fixed = TRUE))
)
before_retry <- read.csv(text = run$output)
run <- run_batch(skat_csv, c(filter_args, "--retry-split", "50000"))
stopifnot(run$status == 0L, !any(grepl("missed the truncation target", run$errors, fixed = TRUE)))
after_retry <- read.csv(text = run$output)
stopifnot(
    identical(after_retry$test_id, c("wide", "tiny", "support")),
    "a higher budget resolves the split without changing other rows" =
        identical(after_retry[2:3, ], before_retry[2:3, ]) &&
        before_retry$status[1L] == "split" && after_retry$status[1L] == "converged" &&
        after_retry$tolerance_met[1L] && after_retry$terms[1L] > 5000L &&
        after_retry$terms[1L] <= 50000L,
    after_retry$log_upper[1L] - after_retry$log_lower[1L] < 1e-8
)
limited_retry <- run_batch(skat_csv, c(filter_args, "--retry-split", "5100"))
stopifnot(limited_retry$status == 0L,
          any(grepl("split at line 2", limited_retry$errors, fixed = TRUE)),
          !read.csv(text = limited_retry$output)$tolerance_met[1L])

precedence <- run_batch(paste(c(
    "Gene,test_id,Q,statistic,Eigenvalues,weights,df",
    'wrong,right,invalid,2400,invalid,"1,200",2'
), collapse = "\n"))
stopifnot(precedence$status == 0L, !length(precedence$errors))
out <- read.csv(text = precedence$output)
stopifnot(out$test_id == "right", out$log_upper == -1)

aligned <- run_batch(paste(c("Gene ID,Test Statistic,Lambda,DF",
                           'aligned,4,"2,0.25,0",2;4;8'), collapse = "\n"),
                     c("--drop-small-weights", "0.125"))
stopifnot(aligned$status == 0L, read.csv(text = aligned$output)$log_upper == -1)
expect_error(c("Gene,Gene ID,Q,Eigenvalues", "a,b,4,2"), "line 1, column 'test_id'", "ambiguous")
expect_error(c("Gene,Q,Eigenvalues", 'a,4,"2,0"'), "line 2, column 'eigenvalues'", "positive")
expect_error(c("Gene,Q,Eigenvalues", 'a,4,"2,"'), "line 2, column 'eigenvalues'", "comma")

for (weights in c("0", "-1;2")) {
    run <- run_batch(paste(header, paste0("a,4,", weights), sep = "\n"),
                     c("--drop-small-weights", "0"))
    stopifnot(run$status == 1L, !length(run$output),
              grepl("line 2, column 'weights'", run$errors, fixed = TRUE))
}

for (args in list("--drop-small-weights", c("--drop-small-weights", "1"), "--retry-split",
                  c("--retry-split", "5000"), c("--retry-split", "5100", "--max-terms", "5100"))) {
    run <- run_batch(skat_csv, args)
    stopifnot(run$status == 1L, !length(run$output),
              grepl(args[1L], run$errors, fixed = TRUE))
}

local({
    header <- "Gene,Q,Lambda,df"
    run <- run_batch(paste(header, 'scale,2500,"1,250",2', sep = "\n"))
    stopifnot(
        "an eigenvalue alias rejects an ambiguous grouped number" =
            run$status == 1L && !length(run$output) &&
            grepl("line 2, column 'lambda': ambiguous commas", run$errors, fixed = TRUE) &&
            grepl("Remove thousands separators from a single weight or use semicolons between weights.",
                  run$errors, fixed = TRUE)
    )

    run <- run_batch(paste(header, "scalar,2500,1250,2", 'vector,8,"2, 250",1;2', sep = "\n"))
    stopifnot(run$status == 0L)
    result <- read.csv(text = run$output)
    stopifnot(result$log_upper[1L] == -1)
})

local({
    run <- run_batch(paste(c('\ufeff"Gene";"SKAT Q";"Eigenvalues";"DF"',
                             'set-08;8,5;"2,5;2,5";1'), collapse = "\r\n"))
    stopifnot(
        "a regional spreadsheet export gets delimiter and decimal guidance" =
            run$status == 1L && !length(run$output) &&
            grepl("line 1, column 1:", run$errors, fixed = TRUE) &&
            grepl("Export a comma-separated UTF-8 CSV and use a decimal point.", run$errors, fixed = TRUE)
    )
})

local({
    run <- run_batch(paste(c('"\u00a0Region-ID\u00a0","SKAT\u00a0Q","Eigen\u202fValues",DF',
                             'spaced,8,"2,2",1;1'), collapse = "\n"), locale = "C")
    stopifnot(
        "aliases accept nonbreaking spaces in a non-UTF-8 locale" =
            run$status == 0L && read.csv(text = run$output)$log_upper == -2
    )
})

local({
    run <- run_batch('Gene,Q,Eigenvalues,df\n\nzeroes,6,"0,0",1;2',
                     c("--drop-small-weights", "0"))
    stopifnot(
        "an all-zero spectrum says what to correct" =
            run$status == 1L && !length(run$output) &&
            grepl("line 3, column 'eigenvalues'", run$errors, fixed = TRUE) &&
            grepl("Supply at least one positive weight.", run$errors, fixed = TRUE)
    )
})

local({
    csv <- "Gene,Q,Lambda,df\nverify,1600,1,2"
    for (cutoff in c("0,125", "--details")) {
        run <- run_batch(csv, c("--drop-small-weights", cutoff))
        stopifnot(
            "an invalid cutoff argument is diagnosed as a CLI option" =
                run$status == 1L && !length(run$output) &&
                grepl("--drop-small-weights needs a relative cutoff", run$errors, fixed = TRUE) &&
                grepl("Use a decimal point", run$errors, fixed = TRUE) &&
                !grepl("line 1", run$errors, fixed = TRUE)
        )
    }
})

local({
    run <- run_batch("Test ID\tTest Statistic\tEigenvalues\r\n0017\t12,5\t1\r\n", extension = ".tsv")
    stopifnot("a decimal comma in a TSV is diagnosed rather than reinterpreted" =
                  run$status == 1L && !length(run$output) &&
                  grepl("line 2, column 'test statistic': invalid number", run$errors, fixed = TRUE))

    run <- run_batch("Test ID\tRegion\tQ\tweights\r\n0017\tother\t4\t1\r\n", extension = ".tsv")
    stopifnot("competing TSV aliases fail without a standard header" =
                  run$status == 1L && !length(run$output) &&
                  grepl("line 1, column 'test_id': ambiguous aliases", run$errors, fixed = TRUE))

    run <- run_batch("test_id\tstatistic\tweights\tdf\r\nvalid\t24\t3\t2\r\n\t\t\t\r\n", extension = ".tsv")
    stopifnot("a TSV row of empty fields is not silently skipped" =
                  run$status == 1L && !length(run$output) &&
                  grepl("line 3, column 'test_id': test ID is empty", run$errors, fixed = TRUE))
})
