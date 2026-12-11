# Build a synthetic LDL-C scan for the saved-scan export example.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) stop("Use Rscript examples/skat-scan.R OUTPUT.rds.", call. = FALSE)

i <- seq_len(60L)
sample_id <- sprintf("SYN%03d", i)
pheno <- data.frame(age_years = 38L + (i * 7L) %% 39L,
                    sex = rep(c("F", "M"), length.out = length(i)),
                    ancestry_PC1 = sin(i / 4), row.names = sample_id)
dosage <- cbind(chr19_44000103_A_G = as.integer(i %in% c(4, 9, 18, 30, 38, 57)),
                chr19_44000206_A_G = as.integer(i %in% c(3, 14, 43)),
                chr19_44000309_A_G = as.integer(i %in% c(2, 22, 41, 52)))
rownames(dosage) <- sample_id
pheno$LDL_C_mg_dL <- round(115 + 0.4 * (pheno$age_years - 55) + 5 * (pheno$sex == "M") +
                          2 * pheno$ancestry_PC1 + 55 * dosage[, 1L] + 12 * cos(i), 1L)
fit <- lm(LDL_C_mg_dL ~ age_years + sex + ancestry_PC1, data = pheno)
variance <- deviance(fit) / df.residual(fit)
null <- list(out_type = "C", res = residuals(fit), X1 = model.matrix(fit), s2 = variance,
             id_include = i, n.all = length(i))

# For one variant, the tail is a chi-square with one degree of freedom.
# Obtain the scaled score from the reduction in residual sum of squares.
score <- apply(dosage, 2L, function(copies) {
    full <- update(fit, . ~ . + copies, data = cbind(pheno, copies = copies))
    (deviance(fit) - deviance(full)) / variance
})
lambda <- apply(dosage, 2L, function(copies) {
    fit_copies <- lm(copies ~ age_years + sex + ancestry_PC1, data = pheno)
    dbeta(mean(copies) / 2, 1, 25)^2 * deviance(fit_copies) / 2
})
test_id <- sprintf("%08d", 4000L + seq_len(ncol(dosage)))
gene <- sprintf("SYNGENE%03d", seq_len(ncol(dosage)))
sets <- data.frame(gene = gene, mask = "pLoF", variant_id = colnames(dosage))
archive <- data.frame(analysis_test_id = test_id, Q = unname(score * lambda),
                      P_SKAT = unname(pchisq(score, df = 1, lower.tail = FALSE)),
                      gene_id = gene, annotation_mask = "pLoF")
metadata <- list(scan_id = "SYN-LDL-2026-11", phenotype = "LDL_C_mg_dL", phenotype_unit = "mg/dL",
                 model = "LDL_C_mg_dL ~ age_years + sex + ancestry_PC1",
                 cohort = "SYN-LDL", build = "GRCh38", old_p_method = "Chi-square (one weight)",
                 collection_date = "2026-11-30")
saveRDS(list(null = null, dosage = dosage, sets = sets, archive = archive, metadata = metadata), args[1L])
