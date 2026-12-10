# The source package omits the checkout documentation and sample CSV.
if (file.exists("docs/details.md")) local({
    readme <- grep("^\\| Run the sample CSV \\|", readLines("README.md"), value = TRUE)
    readme_command <- strsplit(readme, "`", fixed = TRUE)[[1L]][2L]
    details <- readLines("docs/details.md")
    section <- match("## Run score tests from a CSV", details)
    sample_block <- function(language) {
        first <- which(seq_along(details) > section & details == paste0("```", language))[1L]
        last <- which(seq_along(details) > first & details == "```")[1L]
        details[seq.int(first + 1L, last - 1L)]
    }
    expected <- read.csv(text = sample_block("csv"))
    sample_url <- "https://raw.githubusercontent.com/ByronLi0207/quadTail/main/examples/score-tests.csv"
    sample_path <- normalizePath("examples/score-tests.csv", mustWork = TRUE)
    escaped_path <- utils::URLencode(sample_path, reserved = TRUE, repeated = TRUE)
    local_url <- paste0("file://", gsub("%2F", "/", escaped_path, fixed = TRUE))

    check_download <- function(command, document) {
        offline_command <- sub(sample_url, shQuote(local_url), command, fixed = TRUE)
        if (identical(command, offline_command)) {
            stop(document, " sample URL does not match the offline fixture", call. = FALSE)
        }
        original <- charToRaw("test_id,statistic,weights,df\nwork_my_test,4,1,2\n")
        work <- tempfile("sample-download-")
        dir.create(work)
        temporary <- file.path(work, "tmp")
        dir.create(temporary)
        old <- setwd(work)
        on.exit({
            setwd(old)
            unlink(work, recursive = TRUE)
        })

        writeBin(original, "score-tests.csv")
        writeLines(offline_command, "example.sh")
        library_path <- paste(.libPaths(), collapse = .Platform$path.sep)
        status <- system2("sh", "example.sh", stdout = "result.csv", stderr = "errors.txt",
                          env = c(paste0("TMPDIR=", shQuote(temporary)),
                                  paste0("R_LIBS=", shQuote(library_path))))
        if (!identical(readBin("score-tests.csv", "raw", n = file.size("score-tests.csv")), original)) {
            stop(document, " overwrote score-tests.csv", call. = FALSE)
        }
        if (status != 0L || file.size("errors.txt") != 0L) {
            stop(document, " sample command failed: ", paste(readLines("errors.txt"), collapse = "\n"),
                 call. = FALSE)
        }
        files <- list.files(all.files = TRUE, no.. = TRUE)
        stopifnot(
            "sample output matches the guide" = isTRUE(all.equal(read.csv("result.csv"), expected,
                                                                 tolerance = 1e-12)),
            "sample command removes temporary files" = !length(list.files(temporary, all.files = TRUE,
                                                                           no.. = TRUE)) &&
                identical(files, c("errors.txt", "example.sh", "result.csv", "score-tests.csv", "tmp"))
        )
        cat(document, "preserves score-tests.csv and prints the sample results.\n")
    }

    check_download(readme_command, "README.md")
    check_download(sample_block("sh"), "docs/details.md")
})
