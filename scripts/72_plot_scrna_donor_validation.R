#!/usr/bin/env Rscript
# Figure: donor-level pseudobulk validation of the locked vitiligo score
# Date: 2026-08-13
# Random seed: 42
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(grid)
})
set.seed(42)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) stop("Usage: 72_plot_scrna_donor_validation.R PROJECT_ROOT")
root <- normalizePath(args[[1]], mustWork = TRUE)
input_dir <- file.path(root, "results/expression/scrna_donor_pseudobulk")
figure_dir <- file.path(root, "results/figures")
source_dir <- file.path(figure_dir, "source_data")
dir.create(source_dir, recursive = TRUE, showWarnings = FALSE)

cohort <- fread(file.path(input_dir, "cohort_paired_validation.tsv"))
meta <- fread(file.path(input_dir, "fixed_effect_meta_validation.tsv"))
donors <- fread(file.path(input_dir, "donor_paired_differences.tsv"))

dataset_labels <- c(GSE298871 = "298871\nn = 5", GSE203262 = "203262\nn = 6")
dataset_colors <- c(GSE298871 = "#247A76", GSE203262 = "#D18F2F")
endpoint_labels <- c(
  three_gene_directed_score = "Locked three-gene score",
  CASP7_directed_z = "CASP7",
  RNASET2_directed_z = "RNASET2",
  SESN3_directed_z = "SESN3"
)

theme_paper <- theme_classic(base_size = 7.2, base_family = "sans") +
  theme(
    text = element_text(colour = "#171717"),
    axis.title = element_text(size = 7.2),
    axis.text = element_text(size = 6.5),
    axis.line = element_line(linewidth = 0.35),
    axis.ticks = element_line(linewidth = 0.35),
    plot.title = element_text(size = 8.2, face = "bold", hjust = 0),
    plot.subtitle = element_text(size = 6.4, colour = "#555555", margin = margin(b = 4)),
    plot.margin = margin(5, 5, 5, 5),
    legend.position = "none"
  )

make_donor_panel <- function(endpoint_name, panel_title, panel_subtitle, y_label, limits) {
  raw <- donors[endpoint == endpoint_name]
  summary <- cohort[endpoint == endpoint_name]
  raw[, dataset_plot := factor(dataset, levels = names(dataset_labels), labels = dataset_labels)]
  summary[, dataset_plot := factor(dataset, levels = names(dataset_labels), labels = dataset_labels)]
  raw[, x_position := as.numeric(dataset_plot)]
  raw[order(donor_id), x_position := x_position + seq(-0.075, 0.075, length.out = .N), by = dataset]
  summary[, x_position := as.numeric(dataset_plot)]

  ggplot(raw, aes(x = x_position, y = paired_difference)) +
    geom_hline(yintercept = 0, linewidth = 0.4, linetype = "dashed", colour = "#777777") +
    geom_point(aes(colour = dataset), size = 1.7, alpha = 0.9) +
    geom_errorbar(
      data = summary,
      aes(x = x_position, ymin = ci95_lower, ymax = ci95_upper),
      inherit.aes = FALSE, width = 0.12, linewidth = 0.6, colour = "#171717"
    ) +
    geom_point(
      data = summary,
      aes(x = x_position, y = mean_paired_difference),
      inherit.aes = FALSE, shape = 23, size = 2.8, stroke = 0.65,
      fill = "white", colour = "#171717"
    ) +
    scale_colour_manual(values = dataset_colors) +
    scale_x_continuous(breaks = c(1, 2), labels = unname(dataset_labels)) +
    coord_cartesian(ylim = limits, clip = "off") +
    labs(title = panel_title, subtitle = panel_subtitle, x = NULL, y = y_label) +
    theme_paper
}

p1 <- make_donor_panel(
  "three_gene_directed_score",
  "a  Locked score",
  "Exact sign-flip P: 0.813; 0.906",
  expression(Delta*" directed score (LS - NL)"),
  c(-0.75, 0.95)
)

p2 <- make_donor_panel(
  "CASP7_directed_z",
  "b  CASP7",
  "10/11 concordant; sign P = 0.012",
  expression(Delta*" directed z score (LS - NL)"),
  c(-3.0, 3.15)
)

forest_order <- c(
  "three_gene_directed_score", "CASP7_directed_z",
  "RNASET2_directed_z", "SESN3_directed_z"
)
forest <- meta[match(forest_order, endpoint)]
forest[, label := factor(endpoint_labels[endpoint], levels = rev(endpoint_labels[forest_order]))]
forest[, display_class := fifelse(
  endpoint == "CASP7_directed_z", "CASP7",
  fifelse(endpoint == "three_gene_directed_score", "Locked score", "Other genes")
)]
forest[, p_label := fifelse(
  endpoint == "three_gene_directed_score",
  sprintf("P = %.3f", p_value),
  sprintf("P = %.3f; BH = %.3f", p_value, p_value_BH)
)]

p3 <- ggplot(forest, aes(x = fixed_effect_mean_difference, y = label)) +
  geom_vline(xintercept = 0, linewidth = 0.4, linetype = "dashed", colour = "#777777") +
  geom_errorbar(
    aes(xmin = ci95_lower, xmax = ci95_upper, colour = display_class),
    orientation = "y", width = 0.12, linewidth = 0.75
  ) +
  geom_point(
    aes(fill = display_class), shape = 21, size = 2.9,
    stroke = 0.65, colour = "#171717"
  ) +
  geom_text(
    aes(x = 1.75, label = p_label), hjust = 0, size = 2.05,
    colour = "#333333", family = "sans"
  ) +
  scale_colour_manual(values = c(
    "Locked score" = "#333333", CASP7 = "#A33A46", "Other genes" = "#247A76"
  )) +
  scale_fill_manual(values = c(
    "Locked score" = "#FFFFFF", CASP7 = "#A33A46", "Other genes" = "#247A76"
  )) +
  scale_x_continuous(limits = c(-1.28, 4.15), breaks = c(-1, 0, 1)) +
  labs(
    title = "c  Fixed-effect synthesis",
    subtitle = "Two cohorts; 11 paired donors",
    x = "Mean directed difference (95% CI)",
    y = NULL
  ) +
  theme_paper +
  theme(axis.line.y = element_blank(), axis.ticks.y = element_blank())

fwrite(
  donors[endpoint %in% c("three_gene_directed_score", "CASP7_directed_z")],
  file.path(source_dir, "Figure_scrna_validation_donor_differences.tsv"), sep = "\t"
)
fwrite(
  meta[endpoint %in% forest_order],
  file.path(source_dir, "Figure_scrna_validation_meta_estimates.tsv"), sep = "\t"
)

draw_figure <- function(device) {
  device()
  grid.newpage()
  layout <- grid.layout(1, 3, widths = unit(c(0.92, 0.92, 1.55), "null"))
  pushViewport(viewport(layout = layout))
  print(p1, vp = viewport(layout.pos.row = 1, layout.pos.col = 1))
  print(p2, vp = viewport(layout.pos.row = 1, layout.pos.col = 2))
  print(p3, vp = viewport(layout.pos.row = 1, layout.pos.col = 3))
  dev.off()
}

base_path <- file.path(figure_dir, "Figure_scrna_donor_validation")
draw_figure(function() cairo_pdf(
  paste0(base_path, ".pdf"), width = 183 / 25.4, height = 94 / 25.4,
  family = "sans", onefile = TRUE
))
draw_figure(function() png(
  paste0(base_path, ".png"), width = 2161, height = 1110,
  res = 300, type = "cairo"
))
draw_figure(function() tiff(
  paste0(base_path, ".tiff"), width = 4323, height = 2220,
  res = 600, compression = "lzw", type = "cairo"
))

cat("SUMMARY\tPASS\tfigure=Figure_scrna_donor_validation\n")
