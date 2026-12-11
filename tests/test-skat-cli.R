script <- system.file("scripts", "quad-tail-batch.R", package = "quadTail", mustWork = TRUE)
folder <- tempfile("skat fixture ")
dir.create(folder)
phenotypes <- file.path(folder, "phenotypes.csv")
dosages <- file.path(folder, "dosages.csv")
variants <- file.path(folder, "variants.csv")
export <- file.path(folder, "monthly-tail.csv")
writeLines(c(' Sample_ID , LDL_C_mg_dL , age_years , SEX , collection_date ',
             '0001,"1,250",40,F,2026-01-21', '0002,1256,40,F,1/22/2026', '',
             '0003,1253,40,M,2026/01/23', '0004,1263,40,M,2026-01-24',
             '0005,1260,60,F,2026-01-25', '0006,1266,60,F,2026-01-26',
             '0007,1263,60,M,2026-01-27', '0008,1273,60,M,2026-01-28'), phenotypes)
writeLines(c("Variant_ID, gene , MASK , build ,cohort",
             "Var-01,0007,rare,GRCh38,SYN01", "Constant,0007,rare,GRCh38,SYN01"), variants)
writeLines(c("\ufeff sample_ID , VAR-01 , Constant ",
             sprintf("%04d,%d,0", 8:1, rep(c(1, 0), 4))), dosages, useBytes = TRUE)
portable_path <- function(x) gsub("\\", "/", x, fixed = TRUE)
run <- function(args, extra_env = character()) {
    output <- tempfile()
    errors <- tempfile()
    on.exit(unlink(c(output, errors)))
    status <- system2(file.path(R.home("bin"), "Rscript"), c("--vanilla", shQuote(script),
                      shQuote(args)), stdout = output, stderr = errors,
                      env = c(paste0("R_LIBS=", shQuote(paste(.libPaths(), collapse = .Platform$path.sep))),
                              extra_env))
    list(status = status, output = readLines(output), errors = readLines(errors))
}

args <- c("--skat-export", phenotypes, dosages, variants, export,
          "--trait", "ldl_c_mg_dl", "--unit", "mg/dL",
          "--covariates", "AGE_YEARS, sex", "--factors", "sex")
help <- run(c("--skat-export", "--help"))
stopifnot(help$status == 0L, any(grepl("DOSAGES.csv VARIANTS.csv", help$output, fixed = TRUE)))
result <- run(args)

if (nzchar(system.file(package = "SKAT"))) {
    stopifnot("export reports conclusion before path" = result$status == 0L,
              length(result$output) == 2L, grepl("1 test", result$output[1L], fixed = TRUE),
              grepl("Q check", result$output[1L], fixed = TRUE),
              identical(portable_path(result$output[2L]), paste("Wrote", portable_path(export))))
    x <- read.csv(export, colClasses = c(gene = "character", weights = "character"),
                  check.names = FALSE, fileEncoding = "UTF-8-BOM")
    # The four age/sex cells have residual pairs ±3, ±5, ±3, ±5. Each
    # pair's 0/1 genotype has centered squared norm 1/2 and MAF 1/4.
    w <- 25 * (3/4)^24
    expected_variance <- 136/5
    expected_q <- 16^2 * w^2 / (2 * expected_variance)
    expected_lambda <- w^2
    expected_p <- pchisq(expected_q / expected_lambda, 1, lower.tail = FALSE)
    stopifnot("rank-one SKAT scale agrees with centered cells" =
                  abs(x$Q / expected_q - 1) < 1e-10 &&
                  abs(as.numeric(x$weights) / expected_lambda - 1) < 1e-10 &&
                  abs(x$residual_variance - expected_variance) < 1e-10 &&
                  abs(x$old_p_value - expected_p) < 1e-8,
              x$Q == x$statistic, abs(x$SKAT_Q / x$Q - 1) < 1e-10,
              abs(x$Q_difference) < 1e-10,
              identical(x$test_id, "SYN01:LDL_C_mg_dL:0007:rare"),
              identical(x$gene, "0007"), identical(x$phenotype_unit, "mg/dL"),
              x$sample_count == 8, x$variant_count == 1, x$input_variant_count == 2, x$rho == 0,
              grepl("Liu (one weight)", x$old_p_method, fixed = TRUE),
              identical(x$collection_start, "2026-01-21"),
              identical(x$collection_end, "2026-01-28"),
              grepl("age_years", x$model, fixed = TRUE), grepl("sex", x$model, fixed = TRUE))
    tail <- run(export)
    p <- read.csv(text = tail$output)
    stopifnot("export feeds the existing batch" = tail$status == 0L,
              p$test_id == x$test_id, abs(p$p_upper - expected_p) < 1e-10)

    tsv_args <- args
    for (i in 2:4) {
        tsv_args[i] <- sub("\\.csv$", ".tsv", args[i])
        table <- read.csv(args[i], colClasses = "character", check.names = FALSE,
                          fileEncoding = "UTF-8-BOM")
        write.table(table, tsv_args[i], sep = "\t", row.names = FALSE)
    }
    tsv_args[5L] <- file.path(folder, "tsv-export.csv")
    tsv_export <- run(tsv_args)
    stopifnot("the original TSV inputs export without a conversion" = tsv_export$status == 0L,
              identical(readLines(tsv_args[5L]), readLines(export)))

    mixed <- args
    mixed[3:5] <- file.path(folder, c("mixed-dosages.tsv", "mixed-variants.TSV", "mixed-export.csv"))
    mixed_dosage <- c("sample_id\tSample ID\tVar-01",
                      sprintf("%04d\twrong-%d\t%d", 8:1, 1:8, rep(c(1, 0), 4)))
    writeLines(mixed_dosage, mixed[3L])
    mixed_variant <- paste0("\ufeffvariant_id\tgene\tmask\tbuild\tcohort\r\n",
                            'Var-01\t0007\trare\tGRCh38\t"Cr\u00e8me | ""East"""')
    writeBin(charToRaw(enc2utf8(mixed_variant)), mixed[4L])
    mixed_result <- run(mixed, "LC_ALL=C")
    stopifnot("CSV and TSV inputs can be mixed, with a one-row BOM and CRLF variant export" =
                  mixed_result$status == 0L)
    mixed_output <- read.csv(mixed[5L], colClasses = c(gene = "character", weights = "character"),
                             check.names = FALSE, fileEncoding = "UTF-8-BOM")
    stopifnot(identical(mixed_output$gene, "0007"),
              identical(mixed_output$cohort, 'Cr\u00e8me | "East"'),
              identical(mixed_output$test_id, 'Cr\u00e8me | "East":LDL_C_mg_dL:0007:rare'),
              mixed_output$sample_count == 8, mixed_output$variant_count == 1,
              abs(mixed_output$Q / expected_q - 1) < 1e-10,
              abs(mixed_output$old_p_value - expected_p) < 1e-8)

    original_export <- readBin(mixed[5L], "raw", n = file.size(mixed[5L]))
    for (bad in c("", "0,5")) {
        invalid <- mixed_dosage
        invalid[2L] <- sub("1$", bad, invalid[2L])
        writeLines(invalid, mixed[3L])
        result <- run(mixed, "LC_ALL=C")
        advice <- if (nzchar(bad)) "invalid number" else "missing value"
        stopifnot("bad dosage in TSV fails at the original cell and preserves the report" =
                      result$status == 1L && !length(result$output),
                  any(grepl("mixed-dosages.tsv: line 2, column 'var-01'", result$errors, fixed = TRUE)),
                  any(grepl(advice, result$errors, fixed = TRUE)),
                  identical(readBin(mixed[5L], "raw", n = file.size(mixed[5L])), original_export))
    }

    variant_rows <- readLines(variants)
    writeLines(c(variant_rows, "Var-01,0007,pLoF,GRCh38,SYN01"), variants)
    stopifnot("a variant may occur in separate masks" = run(args)$status == 0L,
              identical(read.csv(export, fileEncoding = "UTF-8-BOM")$mask, c("rare", "pLoF")))
    writeLines(variant_rows, variants)

    no_dates <- args[1:9]
    no_dates[2L] <- file.path(folder, "phenotypes-no-dates.csv")
    no_dates[5L] <- file.path(folder, "no-dates.csv")
    writeLines(sub(",[^,]+$", "", readLines(phenotypes)), no_dates[2L])
    stopifnot(run(no_dates)$status == 0L)
    columns <- names(read.csv(no_dates[5L], fileEncoding = "UTF-8-BOM"))
    stopifnot("export omits empty optional columns" =
                  !any(c("factor_covariates", "collection_start", "collection_end") %in% columns))

    check_error <- function(path, lines, location, advice, reported_path = path) {
        original <- readLines(path)
        on.exit(writeLines(original, path))
        writeLines(lines, path)
        before <- readLines(export)
        result <- run(args)
        stopifnot(result$status == 1L, !length(result$output),
                  any(grepl(portable_path(reported_path), portable_path(result$errors), fixed = TRUE)),
                  any(grepl(location, result$errors, fixed = TRUE)),
                  any(grepl(advice, result$errors, fixed = TRUE)),
                  identical(readLines(export), before))
    }
    x <- readLines(phenotypes)
    x[5L] <- sub("1253", '"1,25"', x[5L], fixed = TRUE)
    check_error(phenotypes, x, "line 5, column 'ldl_c_mg_dl'", "decimal point")
    x <- readLines(phenotypes)
    x[3L] <- sub("1/22/2026", "2/30/2026", x[3L], fixed = TRUE)
    check_error(phenotypes, x, "line 3, column 'collection_date'", "real date")
    x <- readLines(dosages)
    x[3L] <- "0007,2.5,0"
    check_error(dosages, x, "line 3, column 'var-01'", "between 0 and 2")
    x[3L] <- "0008,0,0"
    check_error(dosages, x, "line 3, column 'sample_id'", "duplicate")
    x[3L] <- "9999,0,0"
    check_error(dosages, x, "line 3, column 'sample_id'", "phenotypes")
    x <- readLines(variants)
    x[2L] <- sub("Var-01", "Missing-01", x[2L], fixed = TRUE)
    check_error(variants, x, "line 2, column 'variant_id'", "dosage")
    check_error(variants, c(variant_rows, variant_rows[2L]), "line 4, column 'variant_id'", "duplicate")
    x <- readLines(dosages)
    x[-1L] <- sprintf("%04d,0,0", 8:1)
    check_error(dosages, x, "column 'variant_id'", "polymorphic", reported_path = variants)
} else {
    stopifnot("missing SKAT gives an install command" = result$status == 1L,
              any(grepl('install.packages("SKAT")', result$errors, fixed = TRUE)),
              !file.exists(export))
}
unlink(folder, recursive = TRUE)
