#!/usr/bin/env Rscript
# Analysis: Locked GSE65127 CASP7 stage replication using submitter-normalized RMA log2 signals
# Date: 2026-08-13
# Random seed: 42

set.seed(42)

args <- commandArgs(trailingOnly = TRUE)
script_arg <- grep("^--file=", commandArgs(), value = TRUE)
script_path <- normalizePath(sub("^--file=", "", script_arg[[1]]))
default_root <- dirname(dirname(script_path))
project_root <- if (length(args) >= 1) normalizePath(args[[1]]) else default_root

raw_dir <- file.path(project_root, "data", "raw", "geo", "GSE65127")
result_dir <- file.path(project_root, "results", "gse65127")
figure_dir <- file.path(project_root, "results", "figures")
dir.create(result_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

unlock_file <- file.path(result_dir, "GSE65127_EXPRESSION_UNLOCKED.txt")
if (!file.exists(unlock_file)) stop("Blinded audit has not passed; expression is locked.")

metadata <- read.delim(file.path(result_dir, "GSE65127_frozen_sample_metadata.tsv"), check.names = FALSE)
mapping <- read.delim(file.path(result_dir, "GSE65127_frozen_probe_mapping.tsv"), check.names = FALSE)
matrix_path <- file.path(raw_dir, "GSE65127_series_matrix.txt.gz")

read_geo_matrix <- function(path) {
  con <- gzfile(path, open = "rt")
  on.exit(close(con))
  lines <- readLines(con, warn = FALSE)
  begin <- grep("^!series_matrix_table_begin", lines)
  end <- grep("^!series_matrix_table_end", lines)
  if (length(begin) != 1 || length(end) != 1 || end <= begin + 1) stop("Invalid GEO matrix boundaries")
  table_lines <- lines[(begin + 1):(end - 1)]
  expression <- read.delim(text = paste(table_lines, collapse = "\n"), check.names = FALSE, quote = '"')
  rownames(expression) <- expression[[1]]
  expression[[1]] <- NULL
  as.matrix(expression)
}

expr <- read_geo_matrix(matrix_path)
if (!setequal(colnames(expr), metadata$gsm_accession)) stop("Expression columns and frozen metadata differ")
metadata <- metadata[match(colnames(expr), metadata$gsm_accession), ]

measurable <- mapping[!is.na(mapping$probe_id) & mapping$probe_id != "NA", ]
if (!all(measurable$probe_id %in% rownames(expr))) stop("One or more frozen probes are absent from expression matrix")

aggregate_gene <- function(gene) {
  probes <- measurable$probe_id[measurable$gene == gene]
  if (length(probes) == 0) return(NULL)
  if (length(probes) == 1) return(as.numeric(expr[probes, ]))
  apply(expr[probes, , drop = FALSE], 2, median, na.rm = TRUE)
}

genes <- unique(mapping$gene[!is.na(mapping$probe_id) & mapping$probe_id != "NA"])
gene_expr <- do.call(rbind, lapply(genes, aggregate_gene))
rownames(gene_expr) <- genes
colnames(gene_expr) <- colnames(expr)

patient <- metadata$analysis_inclusion == "yes"
stage <- c(nonlesional = 0, perilesional = 1, lesional = 2)
patient_meta <- metadata[patient, ]
patient_meta$stage <- unname(stage[patient_meta$lesion_state])

exact_signflip_p <- function(differences) {
  n <- length(differences)
  observed <- abs(mean(differences))
  grid <- as.matrix(expand.grid(rep(list(c(-1, 1)), n)))
  permuted <- abs(as.vector(grid %*% differences) / n)
  mean(permuted >= observed - 1e-12)
}

paired_summary <- function(values, state_a, state_b, gene, contrast) {
  temp <- data.frame(patient_meta, value = values[patient])
  wide <- reshape(temp[, c("subject_id", "lesion_state", "value")], idvar = "subject_id", timevar = "lesion_state", direction = "wide")
  diff <- wide[[paste0("value.", state_a)]] - wide[[paste0("value.", state_b)]]
  n <- length(diff)
  estimate <- mean(diff)
  standard_error <- sd(diff) / sqrt(n)
  ci <- estimate + qt(c(0.025, 0.975), df = n - 1) * standard_error
  test <- t.test(diff, mu = 0)
  dz <- estimate / sd(diff)
  correction <- 1 - 3 / (4 * (n - 1) - 1)
  hedges_gz <- correction * dz
  data.frame(
    gene = gene,
    contrast = contrast,
    n_pairs = n,
    mean_log2_difference = estimate,
    se_log2_difference = standard_error,
    ci95_low = ci[1],
    ci95_high = ci[2],
    t_statistic = unname(test$statistic),
    df = unname(test$parameter),
    p_ttest = test$p.value,
    p_exact_signflip = exact_signflip_p(diff),
    positive_pairs = sum(diff > 0),
    zero_pairs = sum(diff == 0),
    hedges_gz = hedges_gz,
    stringsAsFactors = FALSE
  )
}

ordinal_summary <- function(values, gene) {
  dat <- data.frame(value = values[patient], stage = patient_meta$stage, subject_id = factor(patient_meta$subject_id))
  fit <- lm(value ~ stage + subject_id, data = dat)
  coef_row <- summary(fit)$coefficients["stage", ]
  ci <- confint(fit, "stage", level = 0.95)
  data.frame(
    gene = gene,
    n_patients = length(unique(dat$subject_id)),
    n_observations = nrow(dat),
    slope_per_stage = unname(coef_row["Estimate"]),
    se = unname(coef_row["Std. Error"]),
    ci95_low = ci[1],
    ci95_high = ci[2],
    t_statistic = unname(coef_row["t value"]),
    df = df.residual(fit),
    p_value = unname(coef_row["Pr(>|t|)"]),
    stringsAsFactors = FALSE
  )
}

ordinal <- do.call(rbind, lapply(genes, function(gene) ordinal_summary(gene_expr[gene, ], gene)))
supportive <- ordinal$gene != "CASP7"
ordinal$p_BH_supportive_family <- NA_real_
ordinal$p_BH_supportive_family[supportive] <- p.adjust(ordinal$p_value[supportive], method = "BH")

contrasts <- do.call(rbind, lapply(genes, function(gene) {
  values <- gene_expr[gene, ]
  rbind(
    paired_summary(values, "perilesional", "nonlesional", gene, "PLST_minus_NLST"),
    paired_summary(values, "lesional", "perilesional", gene, "LST_minus_PLST"),
    paired_summary(values, "lesional", "nonlesional", gene, "LST_minus_NLST")
  )
}))

write.table(ordinal, file.path(result_dir, "GSE65127_locked_ordinal_results.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(contrasts, file.path(result_dir, "GSE65127_locked_paired_contrasts.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

long <- data.frame(
  gsm_accession = rep(colnames(gene_expr), each = nrow(gene_expr)),
  gene = rep(rownames(gene_expr), times = ncol(gene_expr)),
  expression = as.vector(gene_expr),
  stringsAsFactors = FALSE
)
long <- merge(long, metadata[, c("gsm_accession", "subject_id", "lesion_state", "analysis_inclusion")], by = "gsm_accession", sort = FALSE)
write.table(long, file.path(result_dir, "GSE65127_locked_target_expression.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

casp <- long[long$gene == "CASP7" & long$analysis_inclusion == "yes", ]
casp$lesion_state <- factor(casp$lesion_state, levels = c("nonlesional", "perilesional", "lesional"))
casp <- casp[order(casp$subject_id, casp$lesion_state), ]
state_labels <- c("Non-lesional", "Perilesional", "Lesional")

plot_casp7 <- function(path, device) {
  if (device == "pdf") pdf(path, width = 6.4, height = 5.2, useDingbats = FALSE)
  if (device == "png") png(path, width = 1920, height = 1560, res = 300)
  if (device == "tiff") tiff(path, width = 1920, height = 1560, res = 300, compression = "lzw")
  on.exit(dev.off())
  par(mar = c(4.6, 4.6, 1.2, 0.8), las = 1)
  plot(NA, xlim = c(0.8, 3.2), ylim = range(casp$expression) + c(-0.08, 0.08), xaxt = "n",
       xlab = "Vitiligo skin state", ylab = expression(CASP7~log[2]~RMA~signal), bty = "l")
  axis(1, at = 1:3, labels = state_labels)
  for (subject in unique(casp$subject_id)) {
    dat <- casp[casp$subject_id == subject, ]
    lines(as.numeric(dat$lesion_state), dat$expression, col = "#A8A8A8", lwd = 1)
    points(as.numeric(dat$lesion_state), dat$expression, pch = 16, col = "#555555", cex = 0.8)
  }
  means <- tapply(casp$expression, casp$lesion_state, mean)
  points(1:3, means, pch = 18, col = "#B22222", cex = 1.5)
  lines(1:3, means, col = "#B22222", lwd = 2.5)
  legend("topleft", legend = c("Patient trajectory", "Mean"), col = c("#777777", "#B22222"),
         lty = 1, lwd = c(1, 2.5), pch = c(16, 18), bty = "n")
}

plot_casp7(file.path(figure_dir, "Figure_GSE65127_CASP7_stage_replication.pdf"), "pdf")
plot_casp7(file.path(figure_dir, "Figure_GSE65127_CASP7_stage_replication.png"), "png")
plot_casp7(file.path(figure_dir, "Figure_GSE65127_CASP7_stage_replication.tiff"), "tiff")

primary_ordinal <- ordinal[ordinal$gene == "CASP7", ]
primary_contrasts <- contrasts[contrasts$gene == "CASP7", ]
cat("GSE65127 locked CASP7 analysis complete\n")
cat(sprintf("Ordinal slope: %.6f (95%% CI %.6f to %.6f), p=%.8f\n",
            primary_ordinal$slope_per_stage, primary_ordinal$ci95_low, primary_ordinal$ci95_high, primary_ordinal$p_value))
for (i in seq_len(nrow(primary_contrasts))) {
  row <- primary_contrasts[i, ]
  cat(sprintf("%s: mean difference %.6f (95%% CI %.6f to %.6f), exact sign-flip p=%.8f, positive=%d/%d\n",
              row$contrast, row$mean_log2_difference, row$ci95_low, row$ci95_high,
              row$p_exact_signflip, row$positive_pairs, row$n_pairs))
}
cat("Session information:\n")
print(sessionInfo())
