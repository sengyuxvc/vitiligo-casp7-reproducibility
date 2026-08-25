#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(grid)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) stop("Usage: 68_plot_gse311770_locked_score_results.R PROJECT_ROOT")
root <- normalizePath(args[[1]], mustWork = TRUE)
input_dir <- file.path(root, "results/expression/GSE311770/locked_score")
figure_dir <- file.path(root, "results/figures")
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

scores <- fread(file.path(input_dir, "sample_level_locked_scores.tsv"))
primary <- fread(file.path(input_dir, "primary_ordinal_model.tsv"))
genes <- fread(file.path(input_dir, "supportive_gene_ordinal_models.tsv"))

state_labels <- c(
  patient_healthy_nonlesional = "Non-lesional",
  perilesional = "Perilesional",
  lesional = "Lesional"
)
state_colors <- c(
  "Non-lesional" = "#1B7F79",
  "Perilesional" = "#D69E2E",
  "Lesional" = "#B23A48"
)
scores[, state_plot := factor(state_labels[lesion_state], levels = unname(state_labels))]

state_summary <- scores[, .(
  mean = mean(directed_score),
  se = sd(directed_score) / sqrt(.N)
), by = state_plot]
state_summary[, `:=`(
  lower = mean - qt(0.975, df = 21) * se,
  upper = mean + qt(0.975, df = 21) * se
)]

theme_paper <- theme_classic(base_size = 10) +
  theme(
    text = element_text(family = "Helvetica", colour = "#171717"),
    axis.title = element_text(size = 10),
    axis.text = element_text(size = 9),
    plot.title = element_text(size = 11, face = "bold", hjust = 0),
    plot.margin = margin(8, 10, 7, 8),
    legend.position = "none"
  )

p1 <- ggplot(scores, aes(x = state_plot, y = directed_score, group = subject_id)) +
  geom_line(colour = "#B8B8B8", linewidth = 0.35, alpha = 0.65) +
  geom_point(aes(colour = state_plot), size = 1.25, alpha = 0.72) +
  geom_errorbar(
    data = state_summary,
    aes(x = state_plot, ymin = lower, ymax = upper, group = NULL),
    inherit.aes = FALSE,
    width = 0.09,
    linewidth = 0.65,
    colour = "#171717"
  ) +
  geom_point(
    data = state_summary,
    aes(x = state_plot, y = mean, group = NULL),
    inherit.aes = FALSE,
    shape = 21,
    size = 3.2,
    stroke = 0.8,
    fill = "white",
    colour = "#171717"
  ) +
  scale_colour_manual(values = state_colors) +
  labs(
    title = "a  Patient-matched expression score",
    x = NULL,
    y = "Genetic risk-direction score"
  ) +
  theme_paper

forest <- rbindlist(list(
  data.table(
    label = "Three-gene score",
    estimate = primary$beta_per_state,
    lower = primary$ci95_lower,
    upper = primary$ci95_upper,
    class = "Score"
  ),
  genes[, .(
    label = gene_symbol,
    estimate = beta_directed_z_per_state,
    lower = ci95_lower,
    upper = ci95_upper,
    class = "Gene"
  )]
))
forest[, label := factor(label, levels = rev(c("Three-gene score", "CASP7", "RNASET2", "SESN3")))]

p2 <- ggplot(forest, aes(x = estimate, y = label)) +
  geom_vline(xintercept = 0, linewidth = 0.45, colour = "#777777", linetype = "dashed") +
  geom_errorbar(aes(xmin = lower, xmax = upper, colour = class), orientation = "y", width = 0.13, linewidth = 0.75) +
  geom_point(aes(fill = class), shape = 21, size = 3.1, stroke = 0.7, colour = "#171717") +
  scale_colour_manual(values = c(Score = "#B23A48", Gene = "#1B7F79")) +
  scale_fill_manual(values = c(Score = "#B23A48", Gene = "#1B7F79")) +
  scale_x_continuous(limits = c(-0.3, 0.72), breaks = seq(-0.2, 0.6, 0.2)) +
  labs(
    title = "b  Ordinal-state effects",
    x = "Directed change per state (95% CI)",
    y = NULL
  ) +
  theme_paper +
  theme(axis.line.y = element_blank(), axis.ticks.y = element_blank())

draw_combined <- function(device) {
  device()
  grid.newpage()
  layout <- grid.layout(1, 2, widths = unit(c(1.25, 1), "null"))
  pushViewport(viewport(layout = layout))
  print(p1, vp = viewport(layout.pos.row = 1, layout.pos.col = 1))
  print(p2, vp = viewport(layout.pos.row = 1, layout.pos.col = 2))
  dev.off()
}

draw_combined(function() pdf(
  file.path(figure_dir, "Figure_GSE311770_locked_score.pdf"),
  width = 8.2, height = 4.25, useDingbats = FALSE
))
draw_combined(function() png(
  file.path(figure_dir, "Figure_GSE311770_locked_score.png"),
  width = 2460, height = 1275, res = 300, type = "cairo"
))

cat("SUMMARY\tPASS\tfigures=2\n")
