# Build an archive from a synthetic continuous ApoB scan.
# Sample, site, gene and variant IDs are fictional. ApoB is in mg/dL,
# age is in years and dosages count copies of the minor allele.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) stop("Use Rscript examples/skat-apob-scan.R OUTPUT.rds.", call. = FALSE)
if (!requireNamespace("SKAT", quietly = TRUE)) {
    stop('This example needs SKAT. Run install.packages("SKAT") in R.', call. = FALSE)
}

set.seed(9206)
n <- 1024L
sample_id <- sprintf("SYN%05d", seq_len(n))
variant_id <- sprintf("syn_chr19_%08d_A_G", 44000000L + 103L * seq_len(480L))
maf <- rep(c(0.009, 0.014, 0.022, 0.028, 0.035, 0.045), 80L)
dosage <- matrix(rbinom(n * length(maf), 2L, rep(maf, each = n)), nrow = n,
                 dimnames = list(sample_id, variant_id))
dosage[, 6L] <- 0L
missing <- sample(length(dosage), round(0.018 * length(dosage)))
dosage[missing] <- NA_real_
observed_mean <- colMeans(dosage, na.rm = TRUE)
dosage[missing] <- observed_mean[(missing - 1L) %/% n + 1L]

pheno <- data.frame(age_years = sample(30:80, n, replace = TRUE),
                    sex = sample(c("F", "M"), n, replace = TRUE),
                    site = sample(sprintf("SYN-SITE-%02d", seq_len(4L)), n, replace = TRUE),
                    statin_use = rbinom(n, 1L, 0.26), ancestry_PC1 = rnorm(n), ancestry_PC2 = rnorm(n),
                    row.names = sample_id)
pheno$ApoB_mg_dL <- round(91 + 0.38 * (pheno$age_years - 55) + 4 * (pheno$sex == "M") +
                          2 * as.integer(factor(pheno$site)) - 18 * pheno$statin_use +
                          3 * pheno$ancestry_PC1 - pheno$ancestry_PC2 + 51 * dosage[, 1L] +
                          34 * dosage[, 7L] - 40 * dosage[, 13L] + rnorm(n, sd = 13), 1L)
model <- ApoB_mg_dL ~ age_years + sex + site + statin_use + ancestry_PC1 + ancestry_PC2
null <- SKAT::SKAT_Null_Model(model, pheno, out_type = "C")

selected <- data.frame(SetID = sprintf("%08d", 7100L + seq_len(160L)),
                       gene = rep(sprintf("SYNLIP%03d", seq_len(80L)), each = 2L),
                       mask = rep(c("pLoF", "pLoF+missense"), 80L))
sizes <- c(1L, 6L, rep(c(3L, 6L), 79L))
members <- Map(function(gene, size) (gene - 1L) * 6L + seq_len(size),
               rep(seq_len(80L), each = 2L), sizes)
variable <- apply(dosage, 2L, function(x) any(x != x[1L]))
retained <- lapply(members, function(i) i[variable[i]])
sets <- data.frame(test_id = rep(selected$SetID, lengths(retained)),
                   variant_id = variant_id[unlist(retained, use.names = FALSE)])
results <- do.call(rbind, lapply(seq_along(members), function(i) {
    # This scan excludes monomorphic sites before it sends each mask to SKAT.
    old <- SKAT::SKAT(dosage[, retained[[i]], drop = FALSE], null, kernel = "linear.weighted",
                      method = "davies", r.corr = 0, is_dosage = TRUE)
    data.frame(SetID = selected$SetID[i], P.value = old$p.value, Q = old$Q,
               N.Marker.All = sizes[i], N.Marker.Test = old$param$n.marker.test)
}))
metadata <- list(scan_id = "SYN-APOB-WEEKLY", phenotype = "ApoB_mg_dL", phenotype_unit = "mg/dL",
                 model = deparse(model, width.cutoff = 500L), cohort = "SYN-APOB", build = "GRCh38",
                 skat_version = as.character(packageVersion("SKAT")), old_p_method = "SKAT (Davies requested)",
                 collection_date = "2026-12-07", alpha = 0.05, planned_tests = 24000L)
quadTail::save_dosage_scan(results, selected, null, dosage, sets, metadata, args[1L])
cat(sprintf("Saved %d SKAT tests from %d synthetic samples (%.1f%% of dosage cells imputed).\nWrote %s\n",
            nrow(selected), n, 100 * length(missing) / length(dosage), args[1L]))
