script <- system.file("scripts", "quad-tail-batch.R", package = "quadTail", mustWork = TRUE)
input <- tempfile(fileext = ".csv")
output <- tempfile()
errors <- tempfile()
writeLines(c("test_id,statistic,weights,df",
             "underflow,1600,1,2",
             "ordinary,2,1,2",
             "unresolved,15,1e-10;1e-9;1e-8;1;2;3,1"), input)
status <- system2(file.path(R.home("bin"), "Rscript"), c("--vanilla", shQuote(c(script, input))),
                  stdout = output, stderr = errors,
                  env = paste0("R_LIBS=", shQuote(paste(.libPaths(), collapse = .Platform$path.sep))))
result <- read.csv(output)
unlink(c(input, output, errors))

stopifnot(status == 2L, result$p_upper[1L] == 0, result$status[3L] == "numeric_limit",
          "batch CSV reports the base-10 log upper bound" = "log10_p_upper" %in% names(result))
# A chi-square with two degrees of freedom has survival function exp(-q / 2).
stopifnot(all(abs(result$log10_p_upper[1:2] - c(-800, -1) / log(10)) < 1e-10),
          is.na(result$log10_p_upper[3L]))
