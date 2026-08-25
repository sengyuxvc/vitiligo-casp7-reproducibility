#!/usr/bin/env Rscript

suppressPackageStartupMessages(library(coloc))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 4) {
  stop(
    "Usage: 56_run_vitiligo_qtl_coloc_abf.R HARMONIZED_TSV_GZ SUMMARY_TSV ",
    "SNP_POSTERIORS_TSV_GZ SESSION_INFO_TXT"
  )
}

input_file <- args[[1]]
summary_file <- args[[2]]
posterior_file <- args[[3]]
session_file <- args[[4]]

for (path in c(summary_file, posterior_file, session_file)) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
}

minimum_shared_variants <- 100L
vitiligo_n <- 40258
vitiligo_case_fraction <- 2853 / 40258
prior_grid <- c(1e-6, 1e-5, 1e-4)
primary_p12 <- 1e-5

dat <- read.delim(
  gzfile(input_file),
  stringsAsFactors = FALSE,
  check.names = FALSE
)

required_columns <- c(
  "request_id", "dataset_id", "region_id", "position", "variant",
  "gwas_beta_alt", "gwas_se", "gwas_p", "gwas_maf", "qtl_beta_alt",
  "qtl_se", "qtl_p", "qtl_maf", "qtl_an", "gene_id"
)
missing_columns <- setdiff(required_columns, names(dat))
if (length(missing_columns) > 0) {
  stop("Missing required columns: ", paste(missing_columns, collapse = ", "))
}

numeric_columns <- c(
  "position", "gwas_beta_alt", "gwas_se", "gwas_p", "gwas_maf",
  "qtl_beta_alt", "qtl_se", "qtl_p", "qtl_maf", "qtl_an"
)
for (column in numeric_columns) {
  dat[[column]] <- as.numeric(dat[[column]])
}

if (length(unique(dat$request_id)) != 1L ||
    length(unique(dat$dataset_id)) != 1L ||
    length(unique(dat$region_id)) != 1L) {
  stop("Input must contain exactly one request, dataset, and region")
}

valid <- complete.cases(dat[, c(numeric_columns, "variant", "gene_id")]) &
  dat$gwas_se > 0 & dat$qtl_se > 0 &
  dat$gwas_p > 0 & dat$gwas_p <= 1 &
  dat$qtl_p > 0 & dat$qtl_p <= 1 &
  dat$gwas_maf > 0 & dat$gwas_maf <= 0.5 &
  dat$qtl_maf > 0 & dat$qtl_maf <= 0.5 &
  dat$qtl_an > 0
dat <- dat[valid, , drop = FALSE]
if (nrow(dat) == 0L) {
  stop("No complete, valid harmonized rows")
}

duplicate_keys <- duplicated(dat[, c("gene_id", "variant")]) |
  duplicated(dat[, c("gene_id", "variant")], fromLast = TRUE)
if (any(duplicate_keys)) {
  stop("Duplicate gene-variant rows remain after harmonization")
}

summary_rows <- list()
posterior_rows <- list()

for (gene in sort(unique(dat$gene_id))) {
  gene_dat <- dat[dat$gene_id == gene, , drop = FALSE]
  gene_dat <- gene_dat[order(gene_dat$position, gene_dat$variant), , drop = FALSE]
  n_shared <- nrow(gene_dat)
  qtl_n_values <- unique(gene_dat$qtl_an / 2)
  qtl_n <- if (length(qtl_n_values) == 1L) qtl_n_values[[1]] else median(qtl_n_values)

  if (n_shared < minimum_shared_variants) {
    for (p12 in prior_grid) {
      summary_rows[[length(summary_rows) + 1L]] <- data.frame(
        request_id = unique(gene_dat$request_id),
        dataset_id = unique(gene_dat$dataset_id),
        region_id = unique(gene_dat$region_id),
        gene_id = gene,
        p1 = 1e-4,
        p2 = 1e-4,
        p12 = p12,
        n_shared_variants = n_shared,
        qtl_n = qtl_n,
        minimum_gwas_p = min(gene_dat$gwas_p),
        minimum_qtl_p = min(gene_dat$qtl_p),
        PP.H0 = NA_real_, PP.H1 = NA_real_, PP.H2 = NA_real_,
        PP.H3 = NA_real_, PP.H4 = NA_real_, PP.H4_given_H3_H4 = NA_real_,
        top_shared_variant = NA_character_, top_shared_snp_PP.H4 = NA_real_,
        top_gwas_beta_alt = NA_real_, top_qtl_beta_alt = NA_real_,
        risk_expression_direction = "unknown",
        status = "DATA_INSUFFICIENT_LT100",
        stringsAsFactors = FALSE
      )
    }
    next
  }

  dataset_gwas <- list(
    beta = gene_dat$gwas_beta_alt,
    varbeta = gene_dat$gwas_se^2,
    MAF = gene_dat$gwas_maf,
    N = vitiligo_n,
    s = vitiligo_case_fraction,
    type = "cc",
    snp = gene_dat$variant,
    position = gene_dat$position
  )
  dataset_qtl <- list(
    beta = gene_dat$qtl_beta_alt,
    varbeta = gene_dat$qtl_se^2,
    MAF = gene_dat$qtl_maf,
    N = qtl_n,
    type = "quant",
    snp = gene_dat$variant,
    position = gene_dat$position
  )

  check_dataset(dataset_gwas, suffix = paste0("gwas_", gene))
  check_dataset(dataset_qtl, suffix = paste0("qtl_", gene))

  for (p12 in prior_grid) {
    fit <- suppressWarnings(coloc.abf(
      dataset1 = dataset_gwas,
      dataset2 = dataset_qtl,
      p1 = 1e-4,
      p2 = 1e-4,
      p12 = p12
    ))
    posterior <- fit$summary[c(
      "PP.H0.abf", "PP.H1.abf", "PP.H2.abf", "PP.H3.abf", "PP.H4.abf"
    )]
    top_index <- which.max(fit$results$SNP.PP.H4)
    top_variant <- fit$results$snp[[top_index]]
    source_index <- match(top_variant, gene_dat$variant)
    direction_product <- gene_dat$gwas_beta_alt[[source_index]] *
      gene_dat$qtl_beta_alt[[source_index]]
    risk_direction <- if (posterior[["PP.H4.abf"]] < 0.8 ||
                          !is.finite(direction_product) || direction_product == 0) {
      "unknown"
    } else if (direction_product > 0) {
      "up"
    } else {
      "down"
    }
    h3_h4 <- posterior[["PP.H3.abf"]] + posterior[["PP.H4.abf"]]
    status <- if (posterior[["PP.H4.abf"]] >= 0.8) {
      "COLOC_SUPPORTED"
    } else if (posterior[["PP.H3.abf"]] >= 0.8) {
      "DISTINCT_SIGNALS_H3"
    } else {
      "INDETERMINATE"
    }

    summary_rows[[length(summary_rows) + 1L]] <- data.frame(
      request_id = unique(gene_dat$request_id),
      dataset_id = unique(gene_dat$dataset_id),
      region_id = unique(gene_dat$region_id),
      gene_id = gene,
      p1 = 1e-4,
      p2 = 1e-4,
      p12 = p12,
      n_shared_variants = unname(fit$summary[["nsnps"]]),
      qtl_n = qtl_n,
      minimum_gwas_p = min(gene_dat$gwas_p),
      minimum_qtl_p = min(gene_dat$qtl_p),
      PP.H0 = posterior[["PP.H0.abf"]],
      PP.H1 = posterior[["PP.H1.abf"]],
      PP.H2 = posterior[["PP.H2.abf"]],
      PP.H3 = posterior[["PP.H3.abf"]],
      PP.H4 = posterior[["PP.H4.abf"]],
      PP.H4_given_H3_H4 = ifelse(h3_h4 > 0, posterior[["PP.H4.abf"]] / h3_h4, NA_real_),
      top_shared_variant = top_variant,
      top_shared_snp_PP.H4 = fit$results$SNP.PP.H4[[top_index]],
      top_gwas_beta_alt = gene_dat$gwas_beta_alt[[source_index]],
      top_qtl_beta_alt = gene_dat$qtl_beta_alt[[source_index]],
      risk_expression_direction = risk_direction,
      status = status,
      stringsAsFactors = FALSE
    )

    if (identical(p12, primary_p12)) {
      gene_posteriors <- fit$results
      gene_posteriors$request_id <- unique(gene_dat$request_id)
      gene_posteriors$dataset_id <- unique(gene_dat$dataset_id)
      gene_posteriors$region_id <- unique(gene_dat$region_id)
      gene_posteriors$gene_id <- gene
      posterior_rows[[length(posterior_rows) + 1L]] <- gene_posteriors
    }
  }
}

summary_table <- do.call(rbind, summary_rows)
summary_table <- summary_table[order(
  summary_table$p12,
  is.na(summary_table$PP.H4),
  -ifelse(is.na(summary_table$PP.H4), -Inf, summary_table$PP.H4),
  summary_table$gene_id
), , drop = FALSE]
write.table(summary_table, summary_file, row.names = FALSE, quote = FALSE, sep = "\t")

if (length(posterior_rows) > 0L) {
  posterior_table <- do.call(rbind, posterior_rows)
  con <- gzfile(posterior_file, "wt")
  write.table(posterior_table, con, row.names = FALSE, quote = FALSE, sep = "\t")
  close(con)
}

writeLines(capture.output(sessionInfo()), session_file)
primary <- summary_table[summary_table$p12 == primary_p12, , drop = FALSE]
cat(
  "SUMMARY\tPASS",
  paste0("genes=", nrow(primary)),
  paste0("tested=", sum(!is.na(primary$PP.H4))),
  paste0("h4_ge_0.8=", sum(primary$PP.H4 >= 0.8, na.rm = TRUE)),
  paste0("h3_ge_0.8=", sum(primary$PP.H3 >= 0.8, na.rm = TRUE)),
  sep = "\t"
)
cat("\n")
