# Build a synthetic LDL-C scan, or source this file to convert a saved SSD scan.

open_ssd_with_ids <- function(ssd_file, info_file) {
    # Read IDs as text. Open_SSD may strip zeros from an all-numeric SetID column.
    info <- read.delim(info_file, skip = 7L, header = FALSE, quote = "", comment.char = "",
                       colClasses = c("integer", "NULL", "character", "NULL"), na.strings = NULL)
    ssd <- SKAT::Open_SSD(ssd_file, info_file)
    index <- match(ssd$SetInfo$SetIndex, info[[1L]])
    ids <- info[[2L]][index]
    if (anyNA(index) || anyNA(ids) || any(!nzchar(ids)) || anyDuplicated(ids)) {
        SKAT::Close_SSD()
        stop(info_file, ": use the original SSD info file with one distinct text SetID per set.", call. = FALSE)
    }
    ssd$reported_ids <- as.character(ssd$SetInfo$SetID)
    ssd$SetInfo$SetID <- ids
    ssd
}

save_ssd_scan <- function(results, selected, null, ssd, sample_id, metadata, output) {
    if (!is.data.frame(results) || !all(c("SetID", "P.value", "N.Marker.Test") %in% names(results))) {
        stop("Use the original SKAT.SSD.All() results table.", call. = FALSE)
    }
    if (!is.data.frame(selected) || !all(c("SetID", "gene", "mask") %in% names(selected))) {
        stop("Supply the selected SetID, gene and mask columns.", call. = FALSE)
    }
    # Use the complete unmodified results table if SKAT dropped leading zeros.
    ids <- as.character(results$SetID)
    if (identical(ids, ssd$reported_ids) && !anyNA(ids) && !anyDuplicated(ids)) {
        ids <- ssd$SetInfo$SetID
    }
    chosen <- selected$SetID
    if (!is.character(chosen) || !length(chosen) || anyNA(chosen) || any(!nzchar(chosen)) ||
        anyDuplicated(chosen)) {
        stop("Select distinct original SetIDs as text in selected$SetID.", call. = FALSE)
    }
    rows <- match(chosen, ids)
    index <- match(chosen, ssd$SetInfo$SetID)
    if (anyNA(rows) || anyNA(index) || anyDuplicated(ids)) {
        stop("SetIDs do not match. Use the original SSD info and the original SKAT results.", call. = FALSE)
    }
    if (length(sample_id) != ssd$nSample || !is.character(sample_id) ||
        anyNA(sample_id) || any(!nzchar(sample_id)) || anyDuplicated(sample_id)) {
        stop("Supply the original sample IDs as text in SSD/FAM row order.", call. = FALSE)
    }
    if (!identical(null$out_type, "C") || !isTRUE(null$n.all == length(sample_id))) {
        stop("Supply the original continuous null model fitted in SSD/FAM row order.", call. = FALSE)
    }
    included <- null$id_include
    model_ids <- rownames(null$X1)
    if (length(model_ids) && !identical(model_ids, as.character(included)) &&
        !identical(model_ids, unname(sample_id[included]))) {
        stop("Sample IDs differ between the model and the SSD. Restore the original SSD/FAM row order.",
             call. = FALSE)
    }
    archive <- data.frame(test_id = chosen, old_p_value = results$P.value[rows],
                          gene = selected$gene, mask = selected$mask)
    if (!is.null(results$Q)) archive$Q <- results$Q[rows]
    genotypes <- lapply(seq_along(index), function(i) {
        g <- SKAT::Get_Genotypes_SSD(ssd, ssd$SetInfo$SetIndex[index[i]])
        if (anyNA(g) || any(!g %in% 0:2) || any(colMeans(g) > 1)) {
            stop("Set ", chosen[i], ": use complete minor allele calls, or archive the prepared dosages.",
                 call. = FALSE)
        }
        if (!isTRUE(ncol(g) == results$N.Marker.Test[rows[i]])) {
            stop("Set ", chosen[i], ": archive the variants retained by the original scan.", call. = FALSE)
        }
        g
    })
    sets <- data.frame(test_id = rep(chosen, vapply(genotypes, ncol, integer(1L))),
                       variant_id = unlist(lapply(genotypes, colnames), use.names = FALSE))
    dosage <- do.call(cbind, genotypes)
    variant_ids <- colnames(dosage)
    repeated <- which(duplicated(variant_ids))
    first <- match(variant_ids[repeated], variant_ids)
    mismatch <- which(colSums(dosage[, repeated, drop = FALSE] != dosage[, first, drop = FALSE]) > 0)
    if (length(mismatch)) {
        stop("Variant ", variant_ids[repeated[mismatch[1L]]],
             " has different calls across masks. Check the variant IDs in the original SSD.", call. = FALSE)
    }
    dosage <- dosage[, !duplicated(variant_ids), drop = FALSE]
    rownames(dosage) <- sample_id
    saveRDS(list(null = null, dosage = dosage, sets = sets, archive = archive, metadata = metadata), output)
}

make_example_scan <- function(output) {
    if (!requireNamespace("SKAT", quietly = TRUE)) {
        stop('This example needs SKAT. Run install.packages("SKAT") in R.', call. = FALSE)
    }
    work <- tempfile("synthetic-skat-")
    dir.create(work)
    on.exit(unlink(work, recursive = TRUE))

    # Synthetic people, genotypes and gene labels. LDL-C is in mg/dL, age is in
    # years and genotype values count copies of the minor allele.
    set.seed(3341)
    n <- 640L
    positions <- 44000100L + seq_len(300L) * 103L
    variant_id <- paste0("chr19_", positions, "_A_G")
    maf <- rep(c(0.008, 0.015, 0.022, 0.032, 0.04), 60L)
    dosage <- matrix(rbinom(n * length(maf), 2L, rep(maf, each = n)), nrow = n,
                     dimnames = list(NULL, variant_id))
    sample_id <- sprintf("SYN%04d", seq_len(n))
    pheno <- data.frame(sample_id = sample_id, age_years = sample(35:79, n, replace = TRUE),
                        sex = sample(c("F", "M"), n, replace = TRUE), ancestry_PC1 = rnorm(n),
                        statin_use = rbinom(n, 1, 0.27), row.names = sample_id)
    pheno$LDL_C_mg_dL <- round(124 + 0.5 * (pheno$age_years - 55) + 4 * (pheno$sex == "M") +
                                3 * pheno$ancestry_PC1 - 21 * pheno$statin_use +
                                31.5 * dosage[, 2L] + 19 * dosage[, 9L] + rnorm(n, sd = 15), 1L)
    model <- LDL_C_mg_dL ~ age_years + sex + ancestry_PC1 + statin_use
    null <- SKAT::SKAT_Null_Model(model, pheno, out_type = "C")

    selected <- data.frame(SetID = sprintf("%08d", 4100L + seq_len(120L)),
                           gene = rep(sprintf("SYNGENE%03d", seq_len(60L)), each = 2L),
                           mask = rep(c("pLoF", "pLoF+missense"), 60L))
    # Each gene has a three-variant mask nested in a five-variant mask.
    sizes <- rep(c(3L, 5L), 60L)
    mask_variants <- unlist(Map(function(gene, size) (gene - 1L) * 5L + seq_len(size),
                                rep(seq_len(60L), each = 2L), sizes))
    set_file <- file.path(work, "masks.txt")
    bed <- file.path(work, "synthetic.bed")
    bim <- file.path(work, "synthetic.bim")
    fam <- file.path(work, "synthetic.fam")
    ssd_file <- file.path(work, "synthetic.ssd")
    info_file <- file.path(work, "synthetic.info")
    write.table(data.frame(rep(selected$SetID, sizes), variant_id[mask_variants]), set_file,
                quote = FALSE, row.names = FALSE, col.names = FALSE)
    write.table(data.frame(19L, variant_id, 0L, positions, "G", "A"), bim,
                quote = FALSE, row.names = FALSE, col.names = FALSE)
    write.table(data.frame(sample_id, sample_id, 0L, 0L, ifelse(pheno$sex == "M", 1L, 2L), -9L), fam,
                quote = FALSE, row.names = FALSE, col.names = FALSE)
    # PLINK SNP-major BED packs four calls per byte. Allele G is the first allele.
    codes <- matrix(c(3L, 2L, 0L)[dosage + 1L], nrow = 4L)
    writeBin(as.raw(c(0x6c, 0x1b, 0x01, colSums(codes * c(1L, 4L, 16L, 64L)))), bed)

    invisible(capture.output(SKAT::Generate_SSD_SetID(bed, bim, fam, set_file, ssd_file, info_file)))
    invisible(capture.output(ssd <- open_ssd_with_ids(ssd_file, info_file)))
    on.exit(invisible(capture.output(SKAT::Close_SSD())), add = TRUE, after = FALSE)
    invisible(capture.output(scan <- SKAT::SKAT.SSD.All(ssd, null, kernel = "linear.weighted",
                                                        method = "davies", r.corr = 0)))
    metadata <- list(scan_id = "SYN-LDL-WEEKLY", phenotype = "LDL_C_mg_dL", phenotype_unit = "mg/dL",
                     model = deparse(model, width.cutoff = 500L), cohort = "SYN-LDL", build = "GRCh38",
                     skat_version = as.character(packageVersion("SKAT")), old_p_method = "SKAT SSD Davies",
                     collection_date = "2026-12-07", alpha = 0.05, planned_tests = 20000L)
    save_ssd_scan(scan$results, selected, null, ssd, sample_id, metadata, output)
    cat(sprintf("Saved %d SKAT tests from %d synthetic samples.\nWrote %s\n", nrow(selected), n, output))
}

if (sys.nframe() == 0L) {
    args <- commandArgs(trailingOnly = TRUE)
    if (length(args) != 1L) stop("Use Rscript examples/skat-ssd-scan.R OUTPUT.rds.", call. = FALSE)
    make_example_scan(args[1L])
}
