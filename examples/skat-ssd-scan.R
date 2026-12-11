# Build a synthetic LDL-C scan for the saved-scan review example.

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
    invisible(capture.output(original_ssd <- SKAT::Open_SSD(ssd_file, info_file)))
    on.exit(invisible(capture.output(SKAT::Close_SSD())), add = TRUE, after = FALSE)
    invisible(capture.output(scan <- SKAT::SKAT.SSD.All(original_ssd, null, kernel = "linear.weighted",
                                                        method = "davies", r.corr = 0)))
    metadata <- list(scan_id = "SYN-LDL-WEEKLY", phenotype = "LDL_C_mg_dL", phenotype_unit = "mg/dL",
                     model = deparse(model, width.cutoff = 500L), cohort = "SYN-LDL", build = "GRCh38",
                     skat_version = as.character(packageVersion("SKAT")), old_p_method = "SKAT SSD Davies",
                     collection_date = "2026-12-07", alpha = 0.05, planned_tests = 20000L)
    invisible(capture.output(ssd <- quadTail::open_ssd_with_ids(ssd_file, info_file)))
    quadTail::save_ssd_scan(scan$results, selected, null, ssd, sample_id, metadata, output)
    cat(sprintf("Saved %d SKAT tests from %d synthetic samples.\nWrote %s\n", nrow(selected), n, output))
}

if (sys.nframe() == 0L) {
    args <- commandArgs(trailingOnly = TRUE)
    if (length(args) != 1L) stop("Use Rscript examples/skat-ssd-scan.R OUTPUT.rds.", call. = FALSE)
    make_example_scan(args[1L])
}
