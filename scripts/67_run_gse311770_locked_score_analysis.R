#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(data.table)
  library(edgeR)
  library(lme4)
  library(lmerTest)
  library(emmeans)
})

args <- commandArgs(trailingOnly = TRUE)
project_root <- if (length(args)) normalizePath(args[[1]], mustWork = TRUE) else normalizePath(file.path(dirname(commandArgs(FALSE)[grep("--file=", commandArgs(FALSE))]), ".."), mustWork = TRUE)
if (startsWith(project_root, "--file=")) project_root <- normalizePath(file.path(dirname(sub("--file=", "", project_root)), ".."), mustWork = TRUE)

counts_path <- file.path(project_root, "data/raw/geo/GSE311770/GSE311770_all_samples_rsem_gene_counts.tsv.gz")
mapping_path <- file.path(project_root, "results/expression/GSE311770/qc/sample_mapping.tsv")
spec_path <- file.path(project_root, "config/GSE311770_locked_score_spec.tsv")
output_dir <- file.path(project_root, "results/expression/GSE311770/locked_score")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

mapping <- fread(mapping_path)
mapping <- mapping[primary_triplet_included == "yes"]
setorder(mapping, matrix_column_index_1based)
if (nrow(mapping) != 66L || uniqueN(mapping$subject_id) != 22L) stop("Primary cohort is not 22 complete triplets")
if (!all(table(mapping$subject_id) == 3L)) stop("Each primary patient must contribute exactly three samples")
if (!all(sort(unique(mapping$ordinal_state)) == 0:2)) stop("Ordinal states must be 0, 1, 2")

spec <- fread(spec_path)
score_spec <- spec[primary_score_role == "included"]
if (nrow(score_spec) != 3L) stop("Locked bulk score must contain exactly three measurable genes")

counts <- fread(cmd = paste("gzip -cd", shQuote(counts_path)), showProgress = FALSE)
if (!"gene_id" %in% names(counts)) stop("Count matrix lacks gene_id")
if (!all(mapping$library_name %in% names(counts))) stop("Primary sample is absent from count matrix")
if (anyDuplicated(counts$gene_id)) stop("Duplicated gene IDs in count matrix")

sample_names <- mapping$library_name
count_matrix <- as.matrix(counts[, ..sample_names])
storage.mode(count_matrix) <- "integer"
rownames(count_matrix) <- counts$gene_id
rm(counts)

dge <- DGEList(counts = count_matrix)
dge <- calcNormFactors(dge, method = "TMM")
log_cpm <- cpm(dge, log = TRUE, prior.count = 2)

if (!all(score_spec$gene_id %in% rownames(log_cpm))) stop("A locked score gene is absent after normalization")
score_expression <- log_cpm[score_spec$gene_id, , drop = FALSE]
score_z <- t(scale(t(score_expression), center = TRUE, scale = TRUE))
if (anyNA(score_z)) stop("A locked score gene has zero variance")
direction <- setNames(score_spec$direction_multiplier, score_spec$gene_id)
directed_z <- score_z * direction[rownames(score_z)]
directed_score <- colMeans(directed_z)

analysis <- copy(mapping)
analysis[, directed_score := directed_score[library_name]]
analysis[, state_factor := factor(
  lesion_state,
  levels = c("patient_healthy_nonlesional", "perilesional", "lesional")
)]
for (gene_id in score_spec$gene_id) {
  gene_key <- gene_id
  symbol <- score_spec[gene_id == gene_key, gene_symbol]
  analysis[, (paste0(symbol, "_logCPM")) := score_expression[gene_id, library_name]]
  analysis[, (paste0(symbol, "_z")) := score_z[gene_id, library_name]]
  analysis[, (paste0(symbol, "_directed_z")) := directed_z[gene_id, library_name]]
}

primary_fit <- lmer(directed_score ~ ordinal_state + (1 | subject_id), data = analysis, REML = TRUE)
primary_coef <- coef(summary(primary_fit))["ordinal_state", ]
primary_df <- unname(primary_coef["df"])
primary_estimate <- unname(primary_coef["Estimate"])
primary_se <- unname(primary_coef["Std. Error"])
primary_ci <- primary_estimate + c(-1, 1) * qt(0.975, df = primary_df) * primary_se

wide_score <- dcast(analysis, subject_id ~ ordinal_state, value.var = "directed_score")
setnames(wide_score, c("0", "1", "2"), c("nonlesional", "perilesional", "lesional"))
wide_score[, patient_slope := (lesional - nonlesional) / 2]
set.seed(20260811)
bootstrap_replicates <- 10000L
bootstrap_slopes <- replicate(
  bootstrap_replicates,
  mean(sample(wide_score$patient_slope, nrow(wide_score), replace = TRUE))
)
bootstrap_ci <- quantile(bootstrap_slopes, c(0.025, 0.975), names = FALSE, type = 6)

primary_result <- data.table(
  endpoint = "directed_score_ordinal_state_slope",
  n_patients = uniqueN(analysis$subject_id),
  n_samples = nrow(analysis),
  beta_per_state = primary_estimate,
  standard_error = primary_se,
  degrees_of_freedom = primary_df,
  ci95_lower = primary_ci[[1]],
  ci95_upper = primary_ci[[2]],
  p_value = unname(primary_coef["Pr(>|t|)"]),
  cluster_bootstrap_replicates = bootstrap_replicates,
  cluster_bootstrap_ci95_lower = bootstrap_ci[[1]],
  cluster_bootstrap_ci95_upper = bootstrap_ci[[2]],
  random_intercept_variance = as.data.frame(VarCorr(primary_fit))$vcov[[1]],
  residual_variance = sigma(primary_fit)^2,
  singular_fit = isSingular(primary_fit, tol = 1e-4)
)
fwrite(primary_result, file.path(output_dir, "primary_ordinal_model.tsv"), sep = "\t")

categorical_fit <- lmer(directed_score ~ state_factor + (1 | subject_id), data = analysis, REML = TRUE)
state_emmeans <- emmeans(categorical_fit, ~ state_factor, lmer.df = "satterthwaite")
adjacent <- contrast(
  state_emmeans,
  method = list(
    perilesional_vs_nonlesional = c(-1, 1, 0),
    lesional_vs_perilesional = c(0, -1, 1)
  ),
  adjust = "holm"
)
adjacent_table <- as.data.table(summary(adjacent, infer = c(TRUE, TRUE), adjust = "holm"))
setnames(adjacent_table, "p.value", "p_value_holm")
fwrite(adjacent_table, file.path(output_dir, "adjacent_state_contrasts.tsv"), sep = "\t")

emmeans_table <- as.data.table(summary(state_emmeans, infer = c(TRUE, TRUE)))
fwrite(emmeans_table, file.path(output_dir, "state_estimated_marginal_means.tsv"), sep = "\t")

gene_models <- rbindlist(lapply(seq_len(nrow(score_spec)), function(index) {
  gene_id <- score_spec$gene_id[[index]]
  symbol <- score_spec$gene_symbol[[index]]
  outcome <- paste0(symbol, "_directed_z")
  fit <- lmer(as.formula(paste0(outcome, " ~ ordinal_state + (1 | subject_id)")), data = analysis, REML = TRUE)
  estimate <- coef(summary(fit))["ordinal_state", ]
  degrees <- unname(estimate["df"])
  interval <- unname(estimate["Estimate"]) + c(-1, 1) * qt(0.975, df = degrees) * unname(estimate["Std. Error"])
  data.table(
    gene_id = gene_id,
    gene_symbol = symbol,
    risk_expression_direction = score_spec$risk_expression_direction[[index]],
    beta_directed_z_per_state = unname(estimate["Estimate"]),
    standard_error = unname(estimate["Std. Error"]),
    degrees_of_freedom = degrees,
    ci95_lower = interval[[1]],
    ci95_upper = interval[[2]],
    p_value_supportive = unname(estimate["Pr(>|t|)"]),
    direction_consistent = unname(estimate["Estimate"]) > 0,
    singular_fit = isSingular(fit, tol = 1e-4)
  )
}))
fwrite(gene_models, file.path(output_dir, "supportive_gene_ordinal_models.tsv"), sep = "\t")

leave_one_out <- rbindlist(lapply(score_spec$gene_id, function(excluded_gene) {
  retained <- setdiff(score_spec$gene_id, excluded_gene)
  outcome <- colMeans(directed_z[retained, , drop = FALSE])
  loo_data <- copy(mapping)
  loo_data[, score := outcome[library_name]]
  fit <- lmer(score ~ ordinal_state + (1 | subject_id), data = loo_data, REML = TRUE)
  estimate <- coef(summary(fit))["ordinal_state", ]
  degrees <- unname(estimate["df"])
  interval <- unname(estimate["Estimate"]) + c(-1, 1) * qt(0.975, df = degrees) * unname(estimate["Std. Error"])
  data.table(
    excluded_gene_id = excluded_gene,
    excluded_gene_symbol = score_spec[gene_id == excluded_gene, gene_symbol],
    retained_gene_symbols = paste(score_spec[gene_id %in% retained, gene_symbol], collapse = ";"),
    beta_per_state = unname(estimate["Estimate"]),
    standard_error = unname(estimate["Std. Error"]),
    ci95_lower = interval[[1]],
    ci95_upper = interval[[2]],
    p_value_sensitivity = unname(estimate["Pr(>|t|)"]),
    direction_consistent = unname(estimate["Estimate"]) > 0,
    singular_fit = isSingular(fit, tol = 1e-4)
  )
}))
fwrite(leave_one_out, file.path(output_dir, "leave_one_gene_out_models.tsv"), sep = "\t")

normalization <- data.table(
  library_name = colnames(dge),
  library_size = dge$samples$lib.size,
  TMM_norm_factor = dge$samples$norm.factors,
  effective_library_size = dge$samples$lib.size * dge$samples$norm.factors
)
fwrite(normalization, file.path(output_dir, "TMM_normalization_factors.tsv"), sep = "\t")
fwrite(analysis, file.path(output_dir, "sample_level_locked_scores.tsv"), sep = "\t")
fwrite(wide_score, file.path(output_dir, "patient_level_state_scores.tsv"), sep = "\t")
fwrite(data.table(bootstrap_slope = bootstrap_slopes), file.path(output_dir, "cluster_bootstrap_slopes.tsv.gz"), sep = "\t")

qc <- data.table(
  metric = c(
    "analysis_status", "primary_patients", "primary_samples", "score_genes",
    "normalization", "score_scaling", "primary_formula", "bootstrap_seed",
    "bootstrap_replicates", "primary_model_singular"
  ),
  value = c(
    "PASS", 22, 66, paste(score_spec$gene_symbol, collapse = ";"),
    "edgeR_TMM_log2CPM_prior_count_2", "gene_z_across_66_samples_then_direction_mean",
    "directed_score ~ ordinal_state + (1 | subject_id)", 20260811,
    bootstrap_replicates, isSingular(primary_fit, tol = 1e-4)
  )
)
fwrite(qc, file.path(output_dir, "analysis_qc.tsv"), sep = "\t")
writeLines(capture.output(sessionInfo()), file.path(output_dir, "sessionInfo.txt"))

cat(
  "SUMMARY", "PASS",
  paste0("beta=", signif(primary_estimate, 6)),
  paste0("p=", signif(primary_result$p_value, 6)),
  paste0("bootstrap_ci=", paste(signif(bootstrap_ci, 6), collapse = ",")),
  sep = "\t"
)
cat("\n")
