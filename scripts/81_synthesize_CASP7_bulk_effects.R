#!/usr/bin/env Rscript
# Analysis: Cross-study synthesis of paired CASP7 lesional-minus-nonlesional effects
# Date: 2026-08-13
# Random seed: 42

set.seed(42)

script_path <- normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[[1]]))
root <- dirname(dirname(script_path))
out_dir <- file.path(root, "results", "bulk_meta")
fig_dir <- file.path(root, "results", "figures")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

exact_signflip <- function(diff) {
  signed_sums <- c(diff[[1]], -diff[[1]])
  if (length(diff) > 1) {
    for (value in diff[-1]) signed_sums <- c(signed_sums + value, signed_sums - value)
  }
  mean(abs(signed_sums / length(diff)) >= abs(mean(diff)) - 1e-12)
}

paired_effect <- function(diff, study, role, scale) {
  stopifnot(length(diff) >= 2, all(is.finite(diff)), sd(diff) > 0)
  n <- length(diff)
  d_z <- mean(diff) / sd(diff)
  correction <- exp(lgamma((n - 1) / 2) - 0.5 * log((n - 1) / 2) - lgamma((n - 2) / 2))
  g_z <- correction * d_z
  # Delta-method variance for the one-sample standardized paired difference,
  # propagated through the exact small-sample Hedges correction.
  variance <- correction^2 * (1 / n + d_z^2 / (2 * (n - 1)))
  data.frame(
    study = study, role = role, scale = scale, n_pairs = n,
    raw_mean_difference = mean(diff), raw_se = sd(diff) / sqrt(n),
    hedges_gz = g_z, sampling_variance = variance,
    sampling_se = sqrt(variance), positive_pairs = sum(diff > 0),
    exact_signflip_p = exact_signflip(diff), stringsAsFactors = FALSE
  )
}

gse311 <- read.delim(file.path(root, "results", "expression", "GSE311770", "locked_score", "sample_level_locked_scores.tsv"), check.names = FALSE)
wide311 <- reshape(gse311[, c("subject_id", "lesion_state", "CASP7_logCPM")], idvar = "subject_id", timevar = "lesion_state", direction = "wide")
stopifnot(nrow(wide311) == 22, !anyDuplicated(wide311$subject_id))
diff311 <- wide311$CASP7_logCPM.lesional - wide311$CASP7_logCPM.patient_healthy_nonlesional

read_target_diff <- function(path, expected_n, lesional_label = "lesional", nonlesional_label = "nonlesional") {
  dat <- read.delim(path, check.names = FALSE)
  dat <- dat[dat$gene == "CASP7", ]
  dat <- dat[dat$lesion_state %in% c(lesional_label, nonlesional_label), ]
  stopifnot(nrow(dat) == 2 * expected_n)
  stopifnot(all(table(dat$subject_id) == 2))
  wide <- reshape(dat[, c("subject_id", "lesion_state", "expression")], idvar = "subject_id", timevar = "lesion_state", direction = "wide")
  stopifnot(nrow(wide) == expected_n, !anyDuplicated(wide$subject_id))
  stopifnot(all(c(paste0("expression.", lesional_label), paste0("expression.", nonlesional_label)) %in% names(wide)))
  wide[[paste0("expression.", lesional_label)]] - wide[[paste0("expression.", nonlesional_label)]]
}

diff651 <- read_target_diff(file.path(root, "results", "gse65127", "GSE65127_locked_target_expression.tsv"), 10)
diff758 <- read_target_diff(file.path(root, "results", "gse75819", "GSE75819_locked_target_expression.tsv"), 15)

effects <- rbind(
  paired_effect(diff311, "GSE311770", "discovery", "TMM_log2CPM"),
  paired_effect(diff651, "GSE65127", "independent_replication", "RMA_log2_signal"),
  paired_effect(diff758, "GSE75819", "independent_replication", "log2_quantile_signal")
)

reml_hk <- function(dat, label) {
  y <- dat$hedges_gz
  v <- dat$sampling_variance
  k <- length(y)
  objective <- function(tau2) {
    w <- 1 / (v + tau2)
    mu <- sum(w * y) / sum(w)
    0.5 * (sum(log(v + tau2)) + log(sum(w)) + sum(w * (y - mu)^2))
  }
  upper <- max(10, var(y) * 20)
  optimized <- optimize(objective, interval = c(0, upper))
  tau2 <- if (objective(0) <= optimized$objective + 1e-8) 0 else optimized$minimum
  w <- 1 / (v + tau2)
  mu <- sum(w * y) / sum(w)
  se_model <- sqrt(1 / sum(w))
  q <- sum(w * (y - mu)^2)
  hk_scale_raw <- q / (k - 1)
  hk_scale_modified <- max(1, hk_scale_raw)
  se_hk_raw <- sqrt(hk_scale_raw / sum(w))
  se_hk_modified <- sqrt(hk_scale_modified / sum(w))
  critical <- qt(0.975, df = k - 1)
  ci_raw <- mu + c(-1, 1) * critical * se_hk_raw
  ci_modified <- mu + c(-1, 1) * critical * se_hk_modified
  pred_se <- sqrt(tau2 + se_hk_modified^2)
  prediction <- if (k >= 3) mu + c(-1, 1) * qt(0.975, df = k - 2) * pred_se else c(NA_real_, NA_real_)
  q_fixed <- sum((1 / v) * (y - sum(y / v) / sum(1 / v))^2)
  i2 <- if (q_fixed > 0) max(0, (q_fixed - (k - 1)) / q_fixed) * 100 else 0
  data.frame(
    synthesis = label, k = k, n_pairs = sum(dat$n_pairs), pooled_hedges_gz = mu,
    se_model = se_model, hk_scale_raw = hk_scale_raw,
    hk_scale_modified = hk_scale_modified,
    se_hartung_knapp_raw = se_hk_raw,
    se_hartung_knapp_modified = se_hk_modified,
    df = k - 1,
    ci95_mkh_low = ci_modified[1], ci95_mkh_high = ci_modified[2],
    p_modified_hartung_knapp = 2 * pt(-abs(mu / se_hk_modified), df = k - 1),
    ci95_raw_hk_low = ci_raw[1], ci95_raw_hk_high = ci_raw[2],
    p_raw_hartung_knapp = 2 * pt(-abs(mu / se_hk_raw), df = k - 1),
    tau2_REML = tau2, I2_percent = i2,
    prediction_low = prediction[1], prediction_high = prediction[2],
    stringsAsFactors = FALSE
  )
}

overall <- reml_hk(effects, "all_three_sample_level_bulk_cohorts")
replication <- reml_hk(effects[effects$role == "independent_replication", ], "independent_replication_only")
synthesis <- rbind(overall, replication)

leave_one_out <- do.call(rbind, lapply(effects$study, function(excluded) {
  result <- reml_hk(effects[effects$study != excluded, ], paste0("exclude_", excluded))
  result$excluded_study <- excluded
  result
}))

write.table(effects, file.path(out_dir, "CASP7_paired_bulk_effects.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(synthesis, file.path(out_dir, "CASP7_bulk_REML_HK_synthesis.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(leave_one_out, file.path(out_dir, "CASP7_bulk_leave_one_out.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

plot_forest <- function(path, type) {
  if (type == "pdf") pdf(path, width = 9.2, height = 5.4, useDingbats = FALSE)
  if (type == "png") png(path, width = 2760, height = 1620, res = 300)
  if (type == "tiff") tiff(path, width = 2760, height = 1620, res = 300)
  on.exit(dev.off())
  study_ci <- effects$hedges_gz + outer(effects$sampling_se, c(-1, 1)) * qnorm(0.975)
  y <- c(6.2, 5.2, 4.2)
  xlim <- range(c(study_ci, overall$ci95_mkh_low, overall$ci95_mkh_high,
                  replication$ci95_mkh_low, replication$ci95_mkh_high,
                  overall$prediction_low, overall$prediction_high), finite = TRUE)
  xlim <- xlim + c(-0.2, 0.2)
  par(mar = c(4.2, 13.5, 1, 1), las = 1)
  plot(NA, xlim = xlim, ylim = c(0.5, 6.8), yaxt = "n", xlab = expression("Paired standardized effect (Hedges "*g[z]*")"), ylab = "", bty = "n")
  abline(v = 0, lty = 2, col = "#777777")
  axis(2, at = y, labels = paste0(effects$study, " (n=", effects$n_pairs, ")"), tick = FALSE, las = 1, cex.axis = 0.86)
  segments(study_ci[, 1], y, study_ci[, 2], y, col = "#555555", lwd = 1.5)
  points(effects$hedges_gz, y, pch = 15, cex = 1.1, col = ifelse(effects$role == "discovery", "#B22222", "#333333"))
  polygon(c(overall$ci95_mkh_low, overall$pooled_hedges_gz, overall$ci95_mkh_high, overall$pooled_hedges_gz), c(3.0, 3.25, 3.0, 2.75), col = "#B22222", border = NA)
  axis(2, at = 3.0, labels = "All cohorts: REML + mHK", tick = FALSE, las = 1, cex.axis = 0.86)
  polygon(c(replication$ci95_mkh_low, replication$pooled_hedges_gz, replication$ci95_mkh_high, replication$pooled_hedges_gz), c(2.1, 2.35, 2.1, 1.85), col = "#333333", border = NA)
  axis(2, at = 2.1, labels = "Independent replication only", tick = FALSE, las = 1, cex.axis = 0.86)
  segments(overall$prediction_low, 1.1, overall$prediction_high, 1.1, lwd = 2, col = "#666666")
  points(overall$pooled_hedges_gz, 1.1, pch = 18, col = "#B22222")
  axis(2, at = 1.1, labels = "All cohorts: 95% prediction interval*", tick = FALSE, las = 1, cex.axis = 0.86)
  mtext("*Exploratory; only three cohorts", side = 1, line = 3.2, adj = 1, cex = 0.68, col = "#555555")
}

plot_forest(file.path(fig_dir, "Figure_CASP7_bulk_meta_analysis.pdf"), "pdf")
plot_forest(file.path(fig_dir, "Figure_CASP7_bulk_meta_analysis.png"), "png")
plot_forest(file.path(fig_dir, "Figure_CASP7_bulk_meta_analysis.tiff"), "tiff")

cat("Study effects:\n")
print(effects)
cat("Synthesis:\n")
print(synthesis)
cat("Session information:\n")
print(sessionInfo())
