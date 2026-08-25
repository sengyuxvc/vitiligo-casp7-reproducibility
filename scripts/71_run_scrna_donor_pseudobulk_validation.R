#!/usr/bin/env Rscript
# Analysis: donor-level pseudobulk validation of the locked vitiligo score
# Date: 2026-08-13
# Random seed: 42
suppressPackageStartupMessages({
  library(data.table)
  library(edgeR)
})
set.seed(42)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) stop("Usage: 71_run_scrna_donor_pseudobulk_validation.R PROJECT_ROOT")
root <- normalizePath(args[[1]], mustWork = TRUE)
input_dir <- file.path(root, "data/processed/scrna_pseudobulk")
output_dir <- file.path(root, "results/expression/scrna_donor_pseudobulk")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

score_spec <- fread(file.path(root, "config/GSE311770_locked_score_spec.tsv"))
score_spec <- score_spec[primary_score_role == "included"]
if (nrow(score_spec) != 3L) stop("Validation score must contain the same three bulk-measurable genes")

exact_sign_flip <- function(differences) {
  n <- length(differences)
  observed <- abs(mean(differences))
  patterns <- as.matrix(expand.grid(rep(list(c(-1, 1)), n)))
  permuted <- as.numeric(patterns %*% differences / n)
  list(
    p_value = sum(abs(permuted) >= observed - 1e-12) / length(permuted),
    permutations = length(permuted)
  )
}

paired_summary <- function(differences, endpoint, dataset) {
  n <- length(differences)
  estimate <- mean(differences)
  se <- sd(differences) / sqrt(n)
  if (!is.finite(se) || se <= 0) stop(dataset, ": non-positive standard error for ", endpoint)
  interval <- estimate + c(-1, 1) * qt(0.975, df = n - 1) * se
  permutation <- exact_sign_flip(differences)
  data.table(
    dataset = dataset,
    endpoint = endpoint,
    n_donors = n,
    mean_paired_difference = estimate,
    standard_error = se,
    ci95_lower = interval[[1]],
    ci95_upper = interval[[2]],
    paired_t_statistic = estimate / se,
    paired_t_df = n - 1,
    paired_t_p_value = 2 * pt(-abs(estimate / se), df = n - 1),
    exact_sign_flip_p_value = permutation$p_value,
    exact_sign_flip_permutations = permutation$permutations,
    direction_consistent = estimate > 0
  )
}

analyze_dataset <- function(dataset) {
  counts_path <- file.path(input_dir, paste0(dataset, "_donor_state_counts.tsv.gz"))
  counts_connection <- gzfile(counts_path, open = "rt")
  on.exit(close(counts_connection), add = TRUE)
  counts <- as.data.table(read.delim(
    counts_connection, header = TRUE, sep = "\t", check.names = FALSE,
    stringsAsFactors = FALSE
  ))
  close(counts_connection)
  on.exit(NULL, add = FALSE)
  metadata <- fread(file.path(input_dir, paste0(dataset, "_donor_state_metadata.tsv")))
  sample_names <- metadata$sample_id
  if (!all(sample_names %in% names(counts))) stop(dataset, ": metadata/count columns mismatch")
  if (uniqueN(metadata$donor_id) * 2L != nrow(metadata)) stop(dataset, ": incomplete paired design")
  if (!all(table(metadata$donor_id) == 2L)) stop(dataset, ": donor does not have exactly two states")
  state_counts <- metadata[, .N, by = .(donor_id, lesion_state)]
  if (!setequal(unique(metadata$lesion_state), c("lesional", "nonlesional"))) {
    stop(dataset, ": unexpected lesion-state labels")
  }
  if (nrow(state_counts) != 2L * uniqueN(metadata$donor_id) || any(state_counts$N != 1L)) {
    stop(dataset, ": each donor must have one unique sample per lesion state")
  }
  if (!all(score_spec$gene_id %in% counts$gene_id)) stop(dataset, ": score gene absent")

  count_matrix <- as.matrix(counts[, ..sample_names])
  storage.mode(count_matrix) <- "integer"
  rownames(count_matrix) <- counts$gene_id
  dge <- calcNormFactors(DGEList(counts = count_matrix), method = "TMM")
  log_cpm <- cpm(dge, log = TRUE, prior.count = 2)
  expression <- log_cpm[score_spec$gene_id, , drop = FALSE]
  z <- t(scale(t(expression), center = TRUE, scale = TRUE))
  if (anyNA(z)) stop(dataset, ": zero variance in score gene")
  multiplier <- setNames(score_spec$direction_multiplier, score_spec$gene_id)
  directed_z <- z * multiplier[rownames(z)]
  score <- colMeans(directed_z)

  sample_table <- copy(metadata)
  sample_table[, directed_score := score[sample_id]]
  for (index in seq_len(nrow(score_spec))) {
    gene_id <- score_spec$gene_id[[index]]
    symbol <- score_spec$gene_symbol[[index]]
    sample_table[, (paste0(symbol, "_logCPM")) := expression[gene_id, sample_id]]
    sample_table[, (paste0(symbol, "_directed_z")) := directed_z[gene_id, sample_id]]
  }

  score_wide <- dcast(sample_table, donor_id ~ lesion_state, value.var = "directed_score")
  score_wide[, paired_difference := lesional - nonlesional]
  endpoint_results <- list(paired_summary(score_wide$paired_difference, "three_gene_directed_score", dataset))
  donor_differences <- score_wide[, .(dataset, donor_id, endpoint = "three_gene_directed_score", paired_difference)]

  for (index in seq_len(nrow(score_spec))) {
    symbol <- score_spec$gene_symbol[[index]]
    value_column <- paste0(symbol, "_directed_z")
    wide <- dcast(sample_table, donor_id ~ lesion_state, value.var = value_column)
    wide[, paired_difference := lesional - nonlesional]
    endpoint_results[[length(endpoint_results) + 1L]] <- paired_summary(
      wide$paired_difference, paste0(symbol, "_directed_z"), dataset
    )
    donor_differences <- rbind(
      donor_differences,
      wide[, .(dataset, donor_id, endpoint = paste0(symbol, "_directed_z"), paired_difference)]
    )
  }

  normalization <- data.table(
    dataset = dataset,
    sample_id = colnames(dge),
    library_size = dge$samples$lib.size,
    TMM_norm_factor = dge$samples$norm.factors,
    effective_library_size = dge$samples$lib.size * dge$samples$norm.factors
  )
  list(
    results = rbindlist(endpoint_results),
    donor_differences = donor_differences,
    samples = sample_table,
    normalization = normalization
  )
}

datasets <- c("GSE298871", "GSE203262")
analyses <- setNames(lapply(datasets, analyze_dataset), datasets)
cohort_results <- rbindlist(lapply(analyses, `[[`, "results"))
donor_differences <- rbindlist(lapply(analyses, `[[`, "donor_differences"))
sample_scores <- rbindlist(lapply(analyses, `[[`, "samples"), fill = TRUE)
normalization <- rbindlist(lapply(analyses, `[[`, "normalization"))

cohort_results[, endpoint_family := fifelse(
  endpoint == "three_gene_directed_score", "locked_primary_score", "supportive_gene"
)]
cohort_results[, exact_sign_flip_p_BH := exact_sign_flip_p_value]
cohort_results[endpoint_family == "supportive_gene", exact_sign_flip_p_BH :=
  p.adjust(exact_sign_flip_p_value, method = "BH"), by = dataset]

meta_results <- rbindlist(lapply(unique(cohort_results$endpoint), function(endpoint_name) {
  dat <- cohort_results[endpoint == endpoint_name]
  weights <- 1 / dat$standard_error^2
  pooled <- sum(weights * dat$mean_paired_difference) / sum(weights)
  pooled_se <- sqrt(1 / sum(weights))
  q <- sum(weights * (dat$mean_paired_difference - pooled)^2)
  q_df <- nrow(dat) - 1L
  q_p <- pchisq(q, df = q_df, lower.tail = FALSE)
  i2 <- if (q > 0) max(0, (q - q_df) / q) * 100 else 0
  data.table(
    endpoint = endpoint_name,
    cohorts = nrow(dat),
    donors = sum(dat$n_donors),
    fixed_effect_mean_difference = pooled,
    standard_error = pooled_se,
    ci95_lower = pooled - qnorm(0.975) * pooled_se,
    ci95_upper = pooled + qnorm(0.975) * pooled_se,
    z_statistic = pooled / pooled_se,
    p_value = 2 * pnorm(-abs(pooled / pooled_se)),
    cochran_Q = q,
    Q_df = q_df,
    Q_p_value = q_p,
    I2_percent = i2,
    direction_consistent_both_cohorts = all(dat$direction_consistent)
  )
}))
meta_results[, endpoint_family := fifelse(
  endpoint == "three_gene_directed_score", "locked_primary_score", "supportive_gene"
)]
meta_results[, p_value_BH := p_value]
meta_results[endpoint_family == "supportive_gene", p_value_BH := p.adjust(p_value, method = "BH")]

pooled_donor_sensitivity <- rbindlist(lapply(unique(donor_differences$endpoint), function(endpoint_name) {
  dat <- donor_differences[endpoint == endpoint_name]
  summary <- paired_summary(dat$paired_difference, endpoint_name, "pooled_standardized_donors")
  positive_donors <- sum(dat$paired_difference > 0)
  summary[, `:=`(
    positive_donors = positive_donors,
    negative_donors = nrow(dat) - positive_donors,
    exact_two_sided_sign_test_p = binom.test(positive_donors, nrow(dat), p = 0.5)$p.value
  )]
  summary
}))
pooled_donor_sensitivity[, endpoint_family := fifelse(
  endpoint == "three_gene_directed_score", "locked_primary_score", "supportive_gene"
)]
pooled_donor_sensitivity[, exact_sign_flip_p_BH := exact_sign_flip_p_value]
pooled_donor_sensitivity[endpoint_family == "supportive_gene", exact_sign_flip_p_BH :=
  p.adjust(exact_sign_flip_p_value, method = "BH")]

leave_one_donor_out <- rbindlist(lapply(unique(donor_differences$endpoint), function(endpoint_name) {
  endpoint_dat <- donor_differences[endpoint == endpoint_name]
  rbindlist(lapply(seq_len(nrow(endpoint_dat)), function(index) {
    reduced <- endpoint_dat[-index]
    cohort_stats <- reduced[, .(
      estimate = mean(paired_difference),
      standard_error = sd(paired_difference) / sqrt(.N)
    ), by = dataset]
    if (any(!is.finite(cohort_stats$standard_error)) || any(cohort_stats$standard_error <= 0)) {
      stop("Non-positive leave-one-donor-out standard error for ", endpoint_name)
    }
    weights <- 1 / cohort_stats$standard_error^2
    pooled <- sum(weights * cohort_stats$estimate) / sum(weights)
    pooled_se <- sqrt(1 / sum(weights))
    data.table(
      endpoint = endpoint_name,
      omitted_dataset = endpoint_dat$dataset[[index]],
      omitted_donor = endpoint_dat$donor_id[[index]],
      donors_remaining = nrow(reduced),
      fixed_effect_mean_difference = pooled,
      standard_error = pooled_se,
      ci95_lower = pooled - qnorm(0.975) * pooled_se,
      ci95_upper = pooled + qnorm(0.975) * pooled_se,
      p_value = 2 * pnorm(-abs(pooled / pooled_se))
    )
  }))
}))

fwrite(cohort_results, file.path(output_dir, "cohort_paired_validation.tsv"), sep = "\t")
fwrite(meta_results, file.path(output_dir, "fixed_effect_meta_validation.tsv"), sep = "\t")
fwrite(donor_differences, file.path(output_dir, "donor_paired_differences.tsv"), sep = "\t")
fwrite(pooled_donor_sensitivity, file.path(output_dir, "pooled_donor_sensitivity.tsv"), sep = "\t")
fwrite(leave_one_donor_out, file.path(output_dir, "leave_one_donor_out_meta.tsv"), sep = "\t")
fwrite(sample_scores, file.path(output_dir, "sample_level_scores.tsv"), sep = "\t")
fwrite(normalization, file.path(output_dir, "TMM_normalization_factors.tsv"), sep = "\t")

qc <- data.table(
  metric = c(
    "analysis_status", "datasets", "biological_unit", "score_genes",
    "normalization", "within_dataset_scaling", "primary_contrast",
    "small_sample_test", "meta_analysis", "cell_level_pseudoreplication"
  ),
  value = c(
    "PASS", paste(datasets, collapse = ";"), "donor",
    paste(score_spec$gene_symbol, collapse = ";"),
    "edgeR_TMM_log2CPM_prior_count_2", "gene_z_then_risk_direction_mean",
    "lesional_minus_nonlesional_within_donor",
    "exhaustive_two_sided_sign_flip_on_mean_paired_difference",
    "inverse_variance_fixed_effect_with_Q_and_I2", "not_used"
  )
)
fwrite(qc, file.path(output_dir, "analysis_qc.tsv"), sep = "\t")
writeLines(capture.output(sessionInfo()), file.path(output_dir, "sessionInfo.txt"))

primary_cohort <- cohort_results[endpoint == "three_gene_directed_score"]
primary_meta <- meta_results[endpoint == "three_gene_directed_score"]
cat(
  "SUMMARY", "PASS",
  paste0("GSE298871_delta=", signif(primary_cohort[dataset == "GSE298871", mean_paired_difference], 5)),
  paste0("GSE203262_delta=", signif(primary_cohort[dataset == "GSE203262", mean_paired_difference], 5)),
  paste0("meta_delta=", signif(primary_meta$fixed_effect_mean_difference, 5)),
  paste0("meta_p=", signif(primary_meta$p_value, 5)),
  sep = "\t"
)
cat("\n")
