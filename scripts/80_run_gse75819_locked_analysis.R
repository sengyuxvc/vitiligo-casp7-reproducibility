#!/usr/bin/env Rscript
# Analysis: Locked paired GSE75819 CASP7 replication
# Date: 2026-08-13
# Random seed: 42

set.seed(42)
library(limma)

script_path <- normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[[1]]))
root <- dirname(dirname(script_path))
raw_dir <- file.path(root, "data", "raw", "geo", "GSE75819")
out_dir <- file.path(root, "results", "gse75819")
fig_dir <- file.path(root, "results", "figures")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
if (!file.exists(file.path(out_dir, "GSE75819_EXPRESSION_UNLOCKED.txt"))) stop("Expression remains locked")

metadata <- read.delim(file.path(out_dir, "GSE75819_frozen_sample_metadata.tsv"), check.names = FALSE)
mapping <- read.delim(file.path(out_dir, "GSE75819_frozen_probe_mapping.tsv"), check.names = FALSE)
raw <- read.delim(gzfile(file.path(raw_dir, "GSE75819_non-normalized.txt.gz")), skip = 5, check.names = FALSE)
raw <- raw[!is.na(raw$PROBE_ID) & nzchar(trimws(raw$PROBE_ID)), ]
if (nrow(raw) != 48803) stop("Unexpected number of non-empty probe rows")
signal_names <- grep("\\.AVG_Signal$", names(raw), value = TRUE)
signal <- as.matrix(data.frame(lapply(raw[, signal_names, drop = FALSE], as.numeric), check.names = FALSE))
if (anyNA(signal)) stop("Non-numeric signal remains after empty-row removal")
rownames(signal) <- raw$PROBE_ID
colnames(signal) <- sub("\\.AVG_Signal$", "", signal_names)
if (!setequal(colnames(signal), metadata$sample_id)) stop("Sample mismatch")
metadata <- metadata[match(colnames(signal), metadata$sample_id), ]

measurable <- mapping[!is.na(mapping$probe_id) & mapping$probe_id != "NA", ]
if (!all(measurable$probe_id %in% rownames(signal))) stop("Frozen probe absent")

log_signal <- log2(pmax(signal, 1))
norm <- normalizeBetweenArrays(log_signal, method = "quantile")
rank_matrix <- apply(signal, 2, rank, ties.method = "average") / nrow(signal)

aggregate_targets <- function(matrix) {
  genes <- unique(measurable$gene)
  values <- lapply(genes, function(gene) {
    probes <- measurable$probe_id[measurable$gene == gene]
    if (length(probes) == 1) as.numeric(matrix[probes, ]) else apply(matrix[probes, , drop = FALSE], 2, median)
  })
  result <- do.call(rbind, values)
  rownames(result) <- genes
  colnames(result) <- colnames(matrix)
  result
}

gene_norm <- aggregate_targets(norm)
gene_rank <- aggregate_targets(rank_matrix)

exact_signflip <- function(diff) {
  grid <- as.matrix(expand.grid(rep(list(c(-1, 1)), length(diff))))
  mean(abs(as.vector(grid %*% diff) / length(diff)) >= abs(mean(diff)) - 1e-12)
}

paired_result <- function(values, gene, analysis) {
  dat <- data.frame(subject = metadata$subject_id, state = metadata$lesion_state, value = values)
  wide <- reshape(dat, idvar = "subject", timevar = "state", direction = "wide")
  diff <- wide$value.lesional - wide$value.nonlesional
  n <- length(diff)
  estimate <- mean(diff)
  se <- sd(diff) / sqrt(n)
  ci <- estimate + qt(c(0.025, 0.975), n - 1) * se
  test <- t.test(diff)
  correction <- 1 - 3 / (4 * (n - 1) - 1)
  data.frame(gene = gene, analysis = analysis, n_pairs = n, estimate = estimate, se = se,
             ci95_low = ci[1], ci95_high = ci[2], t = unname(test$statistic), df = n - 1,
             p_ttest = test$p.value, p_exact_signflip = exact_signflip(diff),
             positive_pairs = sum(diff > 0), zero_pairs = sum(diff == 0),
             hedges_gz = correction * estimate / sd(diff), stringsAsFactors = FALSE)
}

genes <- rownames(gene_norm)
results <- do.call(rbind, lapply(genes, function(gene) rbind(
  paired_result(gene_norm[gene, ], gene, "primary_log2_quantile"),
  paired_result(gene_rank[gene, ], gene, "sensitivity_within_sample_percentile_rank")
)))
supportive_primary <- results$analysis == "primary_log2_quantile" & results$gene != "CASP7"
results$p_BH_supportive_family <- NA_real_
results$p_BH_supportive_family[supportive_primary] <- p.adjust(results$p_ttest[supportive_primary], method = "BH")

probe_results <- do.call(rbind, lapply(measurable$probe_id[measurable$gene == "CASP7"], function(probe) {
  paired_result(norm[probe, ], paste0("CASP7:", probe), "single_probe_sensitivity")
}))

write.table(results, file.path(out_dir, "GSE75819_locked_gene_results.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(probe_results, file.path(out_dir, "GSE75819_CASP7_single_probe_sensitivity.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

long <- data.frame(sample_id = rep(colnames(gene_norm), each = nrow(gene_norm)), gene = rep(rownames(gene_norm), ncol(gene_norm)), expression = as.vector(gene_norm))
long <- merge(long, metadata[, c("sample_id", "subject_id", "lesion_state")], by = "sample_id", sort = FALSE)
write.table(long, file.path(out_dir, "GSE75819_locked_target_expression.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

casp <- long[long$gene == "CASP7", ]
casp <- casp[order(casp$subject_id, casp$lesion_state), ]
plot_fun <- function(path, type) {
  if (type == "pdf") pdf(path, width = 5.5, height = 5, useDingbats = FALSE)
  if (type == "png") png(path, width = 1650, height = 1500, res = 300)
  if (type == "tiff") tiff(path, width = 1650, height = 1500, res = 300)
  on.exit(dev.off())
  par(mar = c(4.5, 4.5, 1, 0.5), las = 1)
  y <- range(casp$expression) + c(-0.08, 0.08)
  plot(NA, xlim = c(0.8, 2.2), ylim = y, xaxt = "n", xlab = "Vitiligo epidermal state", ylab = expression(CASP7~normalized~log[2]~signal), bty = "l")
  axis(1, 1:2, c("Non-lesional", "Lesional"))
  for (id in unique(casp$subject_id)) {
    dat <- casp[casp$subject_id == id, ]
    lines(1:2, dat$expression, col = "#AAAAAA")
    points(1:2, dat$expression, pch = 16, col = "#555555", cex = 0.75)
  }
  means <- tapply(casp$expression, casp$lesion_state, mean)[c("nonlesional", "lesional")]
  lines(1:2, means, col = "#B22222", lwd = 2.5)
  points(1:2, means, col = "#B22222", pch = 18, cex = 1.5)
}
plot_fun(file.path(fig_dir, "Figure_GSE75819_CASP7_paired_replication.pdf"), "pdf")
plot_fun(file.path(fig_dir, "Figure_GSE75819_CASP7_paired_replication.png"), "png")
plot_fun(file.path(fig_dir, "Figure_GSE75819_CASP7_paired_replication.tiff"), "tiff")

primary <- results[results$gene == "CASP7" & results$analysis == "primary_log2_quantile", ]
rank_sens <- results[results$gene == "CASP7" & results$analysis == "sensitivity_within_sample_percentile_rank", ]
cat(sprintf("Primary CASP7: %.6f (95%% CI %.6f to %.6f), p=%.8f, exact=%.8f, positive=%d/%d\n", primary$estimate, primary$ci95_low, primary$ci95_high, primary$p_ttest, primary$p_exact_signflip, primary$positive_pairs, primary$n_pairs))
cat(sprintf("Rank sensitivity: %.8f (95%% CI %.8f to %.8f), p=%.8f\n", rank_sens$estimate, rank_sens$ci95_low, rank_sens$ci95_high, rank_sens$p_ttest))
print(sessionInfo())
