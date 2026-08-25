#!/usr/bin/env Rscript
# Analysis: frozen donor-level CASP7 cell-type localization
# Date: 2026-08-13
# Random seed: 42
suppressPackageStartupMessages({
  library(data.table)
  library(edgeR)
})
set.seed(42)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) stop("Usage: 76_run_CASP7_celltype_localization.R PROJECT_ROOT")
root <- normalizePath(args[[1]], mustWork = TRUE)
input_dir <- file.path(root, "data/processed/scrna_celltype_pseudobulk")
output_dir <- file.path(root, "results/expression/CASP7_celltype_localization")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

target_id <- "ENSG00000165806"
target_symbol <- "CASP7"
minimum_cells <- 20L
minimum_pairs <- 3L

exact_sign_flip <- function(differences) {
  n <- length(differences)
  observed <- abs(mean(differences))
  patterns <- as.matrix(expand.grid(rep(list(c(-1, 1)), n)))
  permuted <- as.numeric(patterns %*% differences / n)
  sum(abs(permuted) >= observed - 1e-12) / length(permuted)
}

paired_result <- function(differences, dataset, cell_type, analysis_role) {
  n <- length(differences)
  estimate <- mean(differences)
  se <- sd(differences) / sqrt(n)
  if (!is.finite(se) || se <= 0) stop("Invalid SE: ", dataset, " / ", cell_type)
  interval <- estimate + c(-1, 1) * qt(0.975, df = n - 1L) * se
  data.table(
    dataset = dataset,
    broad_cell_type = cell_type,
    analysis_role = analysis_role,
    n_donor_pairs = n,
    mean_log2CPM_difference = estimate,
    standard_error = se,
    ci95_lower = interval[[1]],
    ci95_upper = interval[[2]],
    paired_t_statistic = estimate / se,
    paired_t_p_value = 2 * pt(-abs(estimate / se), df = n - 1L),
    exact_sign_flip_p_value = exact_sign_flip(differences),
    positive_donors = sum(differences > 0),
    negative_donors = sum(differences < 0),
    direction_positive = estimate > 0
  )
}

read_counts <- function(path) {
  connection <- gzfile(path, open = "rt")
  on.exit(close(connection))
  as.data.table(read.delim(
    connection, header = TRUE, sep = "\t", check.names = FALSE,
    stringsAsFactors = FALSE
  ))
}

analyze_dataset <- function(dataset) {
  metadata <- fread(file.path(input_dir, paste0(dataset, "_celltype_metadata.tsv")))
  counts <- read_counts(file.path(input_dir, paste0(dataset, "_celltype_counts.tsv.gz")))
  if (!target_id %in% counts$gene_id) stop(dataset, ": CASP7 Ensembl ID absent")

  eligible_samples <- metadata[n_cells >= minimum_cells]
  pair_counts <- eligible_samples[, uniqueN(lesion_state), by = .(broad_cell_type, donor_id)]
  eligible_types <- pair_counts[V1 == 2L, .N, by = broad_cell_type][N >= minimum_pairs, broad_cell_type]
  if (!"Keratinocyte" %in% eligible_types) stop(dataset, ": primary cell type is not eligible")

  results <- list()
  donor_rows <- list()
  normalized_rows <- list()
  for (cell_type in sort(eligible_types)) {
    paired_donors <- pair_counts[broad_cell_type == cell_type & V1 == 2L, donor_id]
    current <- eligible_samples[broad_cell_type == cell_type & donor_id %in% paired_donors]
    setorder(current, donor_id, lesion_state)
    if (!all(current$sample_id %in% names(counts))) stop(dataset, ": count/metadata mismatch")
    sample_names <- current$sample_id
    matrix <- as.matrix(counts[, ..sample_names])
    storage.mode(matrix) <- "integer"
    if (nrow(matrix) != length(counts$gene_id)) stop(dataset, ": count matrix row mismatch")
    rownames(matrix) <- counts$gene_id
    dge <- calcNormFactors(DGEList(counts = matrix), method = "TMM")
    log_cpm <- cpm(dge, log = TRUE, prior.count = 2)
    expression <- as.numeric(log_cpm[target_id, current$sample_id])
    expression_table <- copy(current)
    expression_table[, CASP7_log2CPM := expression]
    wide <- dcast(expression_table, donor_id ~ lesion_state, value.var = "CASP7_log2CPM")
    wide[, paired_difference := lesional - nonlesional]
    role <- if (cell_type == "Keratinocyte") "prespecified_primary" else "supportive_single_dataset"
    results[[cell_type]] <- paired_result(wide$paired_difference, dataset, cell_type, role)
    donor_rows[[cell_type]] <- wide[, .(
      dataset = dataset, broad_cell_type = cell_type, donor_id,
      nonlesional_log2CPM = nonlesional, lesional_log2CPM = lesional, paired_difference
    )]
    normalized_rows[[cell_type]] <- expression_table[, .(
      dataset, sample_id, donor_id, lesion_state, broad_cell_type, n_cells,
      library_size, CASP7_log2CPM
    )]
  }
  list(
    results = rbindlist(results),
    donors = rbindlist(donor_rows),
    normalized = rbindlist(normalized_rows)
  )
}

datasets <- c("GSE298871", "GSE203262")
analyses <- setNames(lapply(datasets, analyze_dataset), datasets)
cohort_results <- rbindlist(lapply(analyses, `[[`, "results"))
donor_differences <- rbindlist(lapply(analyses, `[[`, "donors"))
normalized_expression <- rbindlist(lapply(analyses, `[[`, "normalized"))

cohort_results[, exact_sign_flip_p_BH := exact_sign_flip_p_value]
cohort_results[
  dataset == "GSE298871" & analysis_role == "supportive_single_dataset",
  exact_sign_flip_p_BH := p.adjust(exact_sign_flip_p_value, method = "BH")
]

primary <- cohort_results[broad_cell_type == "Keratinocyte"]
if (nrow(primary) != 2L) stop("Expected two primary keratinocyte cohort estimates")
weights <- 1 / primary$standard_error^2
pooled <- sum(weights * primary$mean_log2CPM_difference) / sum(weights)
pooled_se <- sqrt(1 / sum(weights))
q <- sum(weights * (primary$mean_log2CPM_difference - pooled)^2)
q_df <- nrow(primary) - 1L
primary_meta <- data.table(
  gene_symbol = target_symbol,
  broad_cell_type = "Keratinocyte",
  cohorts = nrow(primary),
  donors = sum(primary$n_donor_pairs),
  fixed_effect_log2CPM_difference = pooled,
  standard_error = pooled_se,
  ci95_lower = pooled - qnorm(0.975) * pooled_se,
  ci95_upper = pooled + qnorm(0.975) * pooled_se,
  z_statistic = pooled / pooled_se,
  p_value = 2 * pnorm(-abs(pooled / pooled_se)),
  cochran_Q = q,
  Q_df = q_df,
  Q_p_value = pchisq(q, df = q_df, lower.tail = FALSE),
  I2_percent = if (q > 0) max(0, (q - q_df) / q) * 100 else 0,
  direction_consistent_both_cohorts = all(primary$direction_positive)
)

primary_donors <- donor_differences[broad_cell_type == "Keratinocyte"]
pooled_sign_test <- binom.test(
  sum(primary_donors$paired_difference > 0), nrow(primary_donors), p = 0.5
)$p.value
primary_sensitivity <- data.table(
  donors = nrow(primary_donors),
  positive_donors = sum(primary_donors$paired_difference > 0),
  negative_donors = sum(primary_donors$paired_difference < 0),
  exact_two_sided_sign_test_p = pooled_sign_test,
  pooled_standardized_sign_flip_not_applicable = "log2CPM scales normalized separately by cohort"
)

fwrite(cohort_results, file.path(output_dir, "cohort_celltype_results.tsv"), sep = "\t")
fwrite(primary_meta, file.path(output_dir, "primary_keratinocyte_meta.tsv"), sep = "\t")
fwrite(primary_sensitivity, file.path(output_dir, "primary_keratinocyte_direction_sensitivity.tsv"), sep = "\t")
fwrite(donor_differences, file.path(output_dir, "donor_celltype_differences.tsv"), sep = "\t")
fwrite(normalized_expression, file.path(output_dir, "normalized_CASP7_expression.tsv"), sep = "\t")

qc <- data.table(
  metric = c(
    "status", "target_gene", "primary_cell_type", "biological_unit", "minimum_cells",
    "minimum_pairs", "normalization", "small_sample_test", "cell_pseudoreplication"
  ),
  value = c(
    "PASS", target_symbol, "Keratinocyte", "donor", minimum_cells,
    minimum_pairs, "edgeR_TMM_log2CPM_prior_count_2_within_dataset_and_celltype",
    "exhaustive_two_sided_sign_flip", "not_used"
  )
)
fwrite(qc, file.path(output_dir, "analysis_qc.tsv"), sep = "\t")
writeLines(capture.output(sessionInfo()), file.path(output_dir, "sessionInfo.txt"))

cat(
  "SUMMARY", "PASS",
  paste0("GSE298871_delta=", signif(primary[dataset == "GSE298871", mean_log2CPM_difference], 5)),
  paste0("GSE203262_delta=", signif(primary[dataset == "GSE203262", mean_log2CPM_difference], 5)),
  paste0("meta_delta=", signif(primary_meta$fixed_effect_log2CPM_difference, 5)),
  paste0("meta_p=", signif(primary_meta$p_value, 5)),
  sep = "\t"
)
cat("\n")
