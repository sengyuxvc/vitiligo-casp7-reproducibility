cran_packages <- c(
  "coloc",
  "data.table",
  "emmeans",
  "ggplot2",
  "lme4",
  "lmerTest",
  "susieR"
)

missing_cran <- setdiff(cran_packages, rownames(installed.packages()))
if (length(missing_cran)) {
  install.packages(missing_cran, repos = "https://cloud.r-project.org")
}

if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager", repos = "https://cloud.r-project.org")
}

bioconductor_packages <- c("edgeR", "limma")
missing_bioc <- setdiff(bioconductor_packages, rownames(installed.packages()))
if (length(missing_bioc)) {
  BiocManager::install(missing_bioc, ask = FALSE, update = FALSE)
}

message("LAVA is required for the LD-based genetic workflows and must be installed from its official distribution.")
