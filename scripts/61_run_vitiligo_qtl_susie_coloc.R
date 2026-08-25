#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(LAVA)
  library(coloc)
  library(susieR)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 4) {
  stop(
    "Usage: 61_run_vitiligo_qtl_susie_coloc.R HARMONIZED_TSV_GZ ",
    "GENE_ID LAVA_REFERENCE_PREFIX OUT_PREFIX"
  )
}

input_file <- args[[1]]
gene_id <- args[[2]]
target_gene_id <- gene_id
reference_prefix <- args[[3]]
out_prefix <- args[[4]]
dir.create(dirname(out_prefix), recursive = TRUE, showWarnings = FALSE)

complement <- c(A = "T", T = "A", C = "G", G = "C")
signed_z <- function(p, beta) sign(beta) * qnorm(p / 2, lower.tail = FALSE)

dat <- fread(
  cmd = paste("gzip -cd", shQuote(input_file)),
  showProgress = FALSE
)
dat <- dat[gene_id == target_gene_id]
if (nrow(dat) == 0) stop("Gene is absent from harmonized request: ", gene_id)
dat[, SNP := tolower(snp_gwas)]
if (anyDuplicated(dat$SNP)) stop("Duplicated rsID rows remain for selected gene")

chromosomes <- unique(dat$chromosome)
if (length(chromosomes) != 1) stop("Selected gene spans multiple chromosomes")
chromosome <- chromosomes[[1]]
reference <- LAVA:::load.reference(
  LAVA:::check.reference(paste0(reference_prefix, "_chr", chromosome))
)
reference_info <- as.data.table(reference$snp.info)
reference_info[, SNP := tolower(SNP)]
setkey(reference_info, SNP)
dat <- reference_info[dat, on = "SNP", nomatch = 0]
if (nrow(dat) < 100) stop("Fewer than 100 selected-gene variants are in the LD reference")

alt <- toupper(dat$alt_effect_allele)
ref <- toupper(dat$ref)
ld_a1 <- toupper(dat$A1)
ld_a2 <- toupper(dat$A2)
comp_alt <- unname(complement[alt])
comp_ref <- unname(complement[ref])

orientation <- rep(NA_real_, nrow(dat))
orientation[alt == ld_a1 & ref == ld_a2] <- 1
orientation[alt == ld_a2 & ref == ld_a1] <- -1
orientation[comp_alt == ld_a1 & comp_ref == ld_a2] <- 1
orientation[comp_alt == ld_a2 & comp_ref == ld_a1] <- -1
allele_status <- ifelse(is.na(orientation), "mismatch", ifelse(
  alt == ld_a1 & ref == ld_a2, "ALT_equals_LD_A1",
  ifelse(alt == ld_a2 & ref == ld_a1, "ALT_equals_LD_A2_flipped",
    ifelse(comp_alt == ld_a1 & comp_ref == ld_a2,
      "complement_ALT_equals_LD_A1",
      "complement_ALT_equals_LD_A2_flipped"
    )
  )
))

allele_qc <- as.data.table(table(allele_status))
setnames(allele_qc, c("allele_status", "n_variants"))
fwrite(allele_qc, paste0(out_prefix, ".allele_qc.tsv"), sep = "\t")
dat[, allele_status := allele_status]
dat[, orientation_to_ld_a1 := orientation]
dat <- dat[!is.na(orientation_to_ld_a1)]
if (nrow(dat) < 100) stop("Fewer than 100 variants survive LD-reference allele alignment")

ld_data <- LAVA:::read.ld(reference, dat$SNP)
ld <- ld_data$ld
ordered_snps <- rownames(ld)
dat <- dat[match(ordered_snps, SNP)]
if (anyNA(dat$SNP) || !identical(dat$SNP, ordered_snps)) {
  stop("Harmonized data order does not match LD matrix")
}
if (nrow(dat) < 100) stop("Fewer than 100 variants remain after LD matrix extraction")

ld_asymmetry <- max(abs(ld - t(ld)))
ld <- (ld + t(ld)) / 2
diag(ld) <- 1
ld_raw <- ld
decomposition <- eigen(ld_raw, symmetric = TRUE)
eigenvalues <- decomposition$values
psd_correction_required <- any(eigenvalues < -1e-8)
if (psd_correction_required) {
  clipped_values <- pmax(eigenvalues, 0)
  ld <- decomposition$vectors %*% (clipped_values * t(decomposition$vectors))
  scale <- sqrt(diag(ld))
  ld <- ld / tcrossprod(scale)
  ld <- (ld + t(ld)) / 2
  diag(ld) <- 1
  rownames(ld) <- colnames(ld) <- ordered_snps
}
minimum_eigenvalue_after_correction <- min(
  eigen(ld, symmetric = TRUE, only.values = TRUE)$values
)
maximum_absolute_psd_correction <- max(abs(ld - ld_raw))
ld_qc <- data.frame(
  metric = c(
    "gene_id", "chromosome", "input_gene_variants", "ld_aligned_variants",
    "max_asymmetry_before_symmetrizing", "minimum_eigenvalue_raw",
    "negative_eigenvalues_below_minus_1e-8", "ld_reference_sample_size",
    "psd_correction_required", "minimum_eigenvalue_after_correction",
    "maximum_absolute_psd_correction", "ld_reference", "qtl_ld_limitation"
  ),
  value = c(
    gene_id, chromosome, nrow(dat) + sum(allele_status == "mismatch"), nrow(dat),
    ld_asymmetry, min(eigenvalues), sum(eigenvalues < -1e-8),
    reference$sample.size, psd_correction_required,
    minimum_eigenvalue_after_correction, maximum_absolute_psd_correction,
    "LAVA UK Biobank release 1.1",
    "external ancestry-matched LD used for QTL sensitivity analysis"
  )
)
write.table(
  ld_qc, paste0(out_prefix, ".ld_qc.tsv"),
  row.names = FALSE, quote = FALSE, sep = "\t"
)

dat[, gwas_beta_ld_a1 := as.numeric(gwas_beta_alt) * orientation_to_ld_a1]
dat[, qtl_beta_ld_a1 := as.numeric(qtl_beta_alt) * orientation_to_ld_a1]
dat[, gwas_z_ld_a1 := signed_z(as.numeric(gwas_p), gwas_beta_ld_a1)]
dat[, qtl_z_ld_a1 := signed_z(as.numeric(qtl_p), qtl_beta_ld_a1)]
qtl_n <- median(as.numeric(dat$qtl_an) / 2)
ld_consistency <- data.frame(
  phenotype = c("vitiligo", "qtl"),
  sample_size = c(40258, qtl_n),
  estimate_s_raw = c(
    estimate_s_rss(dat$gwas_z_ld_a1, ld_raw, 40258),
    estimate_s_rss(dat$qtl_z_ld_a1, ld_raw, qtl_n)
  ),
  estimate_s_analysis_matrix = c(
    estimate_s_rss(dat$gwas_z_ld_a1, ld, 40258),
    estimate_s_rss(dat$qtl_z_ld_a1, ld, qtl_n)
  )
)
write.table(
  ld_consistency, paste0(out_prefix, ".ld_consistency.tsv"),
  row.names = FALSE, quote = FALSE, sep = "\t"
)

dataset_gwas <- list(
  beta = dat$gwas_beta_ld_a1,
  varbeta = as.numeric(dat$gwas_se)^2,
  z = dat$gwas_z_ld_a1,
  type = "cc",
  snp = dat$SNP,
  position = as.numeric(dat$position),
  N = 40258,
  LD = ld
)
dataset_qtl <- list(
  beta = dat$qtl_beta_ld_a1,
  varbeta = as.numeric(dat$qtl_se)^2,
  z = dat$qtl_z_ld_a1,
  MAF = as.numeric(dat$qtl_maf),
  type = "quant",
  snp = dat$SNP,
  position = as.numeric(dat$position),
  N = qtl_n,
  LD = ld
)
check_dataset(
  dataset_gwas, suffix = "vitiligo",
  req = c("beta", "varbeta", "LD", "snp", "N")
)
check_dataset(
  dataset_qtl, suffix = "qtl",
  req = c("beta", "varbeta", "LD", "snp", "N")
)

set.seed(20260811)
fit_gwas <- runsusie(dataset_gwas, suffix = "vitiligo", maxit = 1000)
set.seed(20260811)
fit_qtl <- runsusie(dataset_qtl, suffix = "qtl", maxit = 1000)
saveRDS(fit_gwas, paste0(out_prefix, ".gwas_susie.rds"))
saveRDS(fit_qtl, paste0(out_prefix, ".qtl_susie.rds"))

gwas_summary <- summary(fit_gwas)
qtl_summary <- summary(fit_qtl)
n_gwas_cs <- if (is.null(gwas_summary$cs)) 0L else nrow(gwas_summary$cs)
n_qtl_cs <- if (is.null(qtl_summary$cs)) 0L else nrow(qtl_summary$cs)
fwrite(as.data.table(gwas_summary$cs), paste0(out_prefix, ".gwas_credible_sets.tsv"), sep = "\t")
fwrite(as.data.table(qtl_summary$cs), paste0(out_prefix, ".qtl_credible_sets.tsv"), sep = "\t")

prior_results <- list()
variant_results <- list()
for (p12 in c(1e-6, 1e-5)) {
  coloc_fit <- coloc.susie(
    fit_gwas, fit_qtl, p1 = 1e-4, p2 = 1e-4, p12 = p12
  )
  summary_table <- as.data.table(coloc_fit$summary, keep.rownames = "signal_pair")
  summary_table[, p12 := p12]
  prior_results[[as.character(p12)]] <- summary_table
  if (p12 == 1e-5) {
    result_table <- as.data.table(coloc_fit$results, keep.rownames = "variant")
    variant_results[[1]] <- result_table
  }
}

combined_summary <- rbindlist(prior_results, fill = TRUE)
setcolorder(combined_summary, c("p12", setdiff(names(combined_summary), "p12")))
fwrite(combined_summary, paste0(out_prefix, ".summary.tsv"), sep = "\t")
if (length(variant_results)) {
  fwrite(variant_results[[1]], paste0(out_prefix, ".snp_posteriors.tsv.gz"), sep = "\t")
}

main_summary <- combined_summary[p12 == 1e-5]
conservative_summary <- combined_summary[p12 == 1e-6]
maximum_main_h4 <- if ("PP.H4.abf" %in% names(main_summary) && nrow(main_summary)) max(main_summary$PP.H4.abf) else NA_real_
maximum_conservative_h4 <- if ("PP.H4.abf" %in% names(conservative_summary) && nrow(conservative_summary)) max(conservative_summary$PP.H4.abf) else NA_real_
strong_main_pairs <- if ("PP.H4.abf" %in% names(main_summary)) sum(main_summary$PP.H4.abf >= 0.8) else 0L
result_status <- if (n_gwas_cs == 0L) {
  "PASS_no_GWAS_SuSiE_credible_set"
} else if (n_qtl_cs == 0L) {
  "PASS_no_QTL_SuSiE_credible_set"
} else {
  "PASS_external_LD_SuSiE_coloc_sensitivity"
}
result_qc <- data.frame(
  metric = c(
    "gene_id", "qtl_effective_n", "gwas_credible_sets", "qtl_credible_sets",
    "signal_pairs", "maximum_PP.H4_p12_1e-5", "maximum_PP.H4_p12_1e-6",
    "signal_pairs_PP.H4_ge_0.8_p12_1e-5", "gwas_susie_converged",
    "qtl_susie_converged", "psd_correction_used", "status"
  ),
  value = c(
    gene_id, qtl_n, n_gwas_cs, n_qtl_cs,
    nrow(main_summary), maximum_main_h4, maximum_conservative_h4,
    strong_main_pairs, isTRUE(fit_gwas$converged),
    isTRUE(fit_qtl$converged), psd_correction_required,
    result_status
  )
)
write.table(
  result_qc, paste0(out_prefix, ".result_qc.tsv"),
  row.names = FALSE, quote = FALSE, sep = "\t"
)
writeLines(capture.output(sessionInfo()), paste0(out_prefix, ".sessionInfo.txt"))
cat(
  "SUMMARY\tPASS",
  paste0("gene=", gene_id),
  paste0("snps=", nrow(dat)),
  paste0("gwas_cs=", n_gwas_cs),
  paste0("qtl_cs=", n_qtl_cs),
  paste0("max_h4=", signif(maximum_main_h4, 6)),
  sep = "\t"
)
cat("\n")
