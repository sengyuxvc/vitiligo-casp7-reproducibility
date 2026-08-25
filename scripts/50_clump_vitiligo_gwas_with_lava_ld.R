#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(data.table))
suppressPackageStartupMessages(library(LAVA))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 4 || length(args) > 5) {
  stop(
    "Usage: 50_clump_vitiligo_gwas_with_lava_ld.R <gwas.tsv.gz> ",
    "<lava_ref_prefix> <out_prefix> <chromosome|all> [region_flank_bp]"
  )
}

gwas_path <- args[[1]]
reference_prefix <- args[[2]]
output_prefix <- args[[3]]
chromosome_arg <- args[[4]]
region_flank <- if (length(args) == 5) as.integer(args[[5]]) else 1000000L

p1 <- 5e-8
p2 <- 1e-5
r2_threshold <- 0.1
window_bp <- 1000000L
mhc_chr <- 6L
mhc_start <- 25000000L
mhc_stop <- 34000000L

if (chromosome_arg == "all") {
  chromosomes <- 1:22
} else {
  chromosomes <- as.integer(chromosome_arg)
  if (is.na(chromosomes) || !(chromosomes %in% 1:22)) {
    stop("chromosome must be 1-22 or all")
  }
}

dir.create(dirname(output_prefix), recursive = TRUE, showWarnings = FALSE)

gwas <- fread(
  cmd = paste("gzip -cd", shQuote(gwas_path)),
  select = c("CHR", "BP", "SNP", "A1", "A2", "MAF", "BETA", "SE", "P"),
  showProgress = FALSE
)
gwas[, `:=`(CHR = as.integer(CHR), BP = as.integer(BP), P = as.numeric(P))]
gwas[, SNP := tolower(SNP)]
gwas <- gwas[
  CHR %in% chromosomes & P < p2 &
    !(CHR == mhc_chr & BP >= mhc_start & BP <= mhc_stop)
]
setorder(gwas, CHR, P, BP, SNP)
gwas <- unique(gwas, by = "SNP")
if (nrow(gwas) == 0) stop("No P2 candidate variants found")

reference <- LAVA:::load.reference(LAVA:::check.reference(reference_prefix))
reference_snps <- reference$snp.info$SNP
gwas[, in_ld_reference := SNP %in% reference_snps]

lead_rows <- list()
assignment_rows <- list()
qc_rows <- list()
lead_counter <- 0L

for (chromosome in chromosomes) {
  chromosome_gwas <- gwas[CHR == chromosome]
  if (nrow(chromosome_gwas) == 0) next
  reference_gwas <- chromosome_gwas[in_ld_reference == TRUE]
  missing_gws <- chromosome_gwas[in_ld_reference == FALSE & P < p1]

  if (nrow(reference_gwas) == 0) {
    qc_rows[[length(qc_rows) + 1L]] <- data.table(
      chromosome = chromosome,
      p2_variants = nrow(chromosome_gwas),
      p2_in_ld_reference = 0L,
      gws_variants = chromosome_gwas[P < p1, .N],
      gws_missing_ld_reference = nrow(missing_gws),
      lead_signals = 0L
    )
    next
  }

  ld_object <- LAVA:::read.ld(reference, reference_gwas$SNP)
  ld_matrix <- ld_object$ld
  reference_gwas <- reference_gwas[match(rownames(ld_matrix), SNP)]
  assigned_to <- rep(NA_character_, nrow(reference_gwas))
  names(assigned_to) <- reference_gwas$SNP

  candidate_order <- order(reference_gwas$P, reference_gwas$BP, reference_gwas$SNP)
  for (candidate_index in candidate_order) {
    candidate <- reference_gwas[candidate_index]
    if (candidate$P >= p1) break
    if (!is.na(assigned_to[[candidate$SNP]])) next

    lead_counter <- lead_counter + 1L
    lead_id <- sprintf("VIT_LD_%03d", lead_counter)
    distance_ok <- abs(reference_gwas$BP - candidate$BP) <= window_bp
    correlations <- ld_matrix[candidate$SNP, reference_gwas$SNP]
    ld_ok <- !is.na(correlations) & correlations^2 >= r2_threshold
    members <- which(distance_ok & ld_ok & is.na(assigned_to))
    assigned_to[members] <- lead_id

    lead_rows[[length(lead_rows) + 1L]] <- data.table(
      signal_id = lead_id,
      chromosome = candidate$CHR,
      lead_snp = candidate$SNP,
      lead_bp_grch37 = candidate$BP,
      lead_a1 = candidate$A1,
      lead_a2 = candidate$A2,
      lead_maf = candidate$MAF,
      lead_beta = candidate$BETA,
      lead_se = candidate$SE,
      lead_p = candidate$P,
      n_clumped_p2_variants = length(members),
      min_member_bp_grch37 = min(reference_gwas$BP[members]),
      max_member_bp_grch37 = max(reference_gwas$BP[members]),
      region_start_grch37 = max(1L, candidate$BP - region_flank),
      region_stop_grch37 = candidate$BP + region_flank,
      clump_p1 = p1,
      clump_p2 = p2,
      clump_r2 = r2_threshold,
      clump_window_bp = window_bp,
      ld_reference = "LAVA UK Biobank release 1.1; N=100000",
      freeze_status = "ld_clumped_pending_build38_liftover"
    )

    assignment_rows[[length(assignment_rows) + 1L]] <- data.table(
      signal_id = lead_id,
      chromosome = chromosome,
      lead_snp = candidate$SNP,
      member_snp = reference_gwas$SNP[members],
      member_bp_grch37 = reference_gwas$BP[members],
      member_p = reference_gwas$P[members],
      r2_with_lead = correlations[members]^2
    )
  }

  qc_rows[[length(qc_rows) + 1L]] <- data.table(
    chromosome = chromosome,
    p2_variants = nrow(chromosome_gwas),
    p2_in_ld_reference = nrow(reference_gwas),
    gws_variants = chromosome_gwas[P < p1, .N],
    gws_missing_ld_reference = nrow(missing_gws),
    lead_signals = sum(vapply(lead_rows, function(row) row$chromosome == chromosome, logical(1)))
  )
}

leads <- if (length(lead_rows)) rbindlist(lead_rows) else data.table()
assignments <- if (length(assignment_rows)) rbindlist(assignment_rows) else data.table()
qc <- rbindlist(qc_rows)
missing_gws <- gwas[P < p1 & in_ld_reference == FALSE]

if (nrow(leads) == 0) stop("No LD-resolved lead signals found")
fwrite(leads, paste0(output_prefix, ".lead_signals.tsv"), sep = "\t", na = "")
fwrite(assignments, paste0(output_prefix, ".assignments.tsv"), sep = "\t", na = "")
fwrite(qc, paste0(output_prefix, ".qc_by_chromosome.tsv"), sep = "\t", na = "")
fwrite(missing_gws, paste0(output_prefix, ".gws_missing_ld_reference.tsv"), sep = "\t", na = "")

summary <- data.table(
  metric = c(
    "genome_build", "p1", "p2", "r2_threshold", "window_bp",
    "region_flank_bp", "p2_variants", "p2_in_ld_reference",
    "gws_variants", "gws_missing_ld_reference", "ld_clumped_lead_signals",
    "freeze_status"
  ),
  value = c(
    "GRCh37", p1, p2, r2_threshold, window_bp, region_flank,
    nrow(gwas), gwas[in_ld_reference == TRUE, .N], gwas[P < p1, .N],
    nrow(missing_gws), nrow(leads), "HOLD_pending_GRCh38_liftover"
  )
)
fwrite(summary, paste0(output_prefix, ".summary.tsv"), sep = "\t", na = "")
writeLines(capture.output(sessionInfo()), paste0(output_prefix, ".sessionInfo.txt"))

cat(
  "SUMMARY\tPASS",
  paste0("gws_variants=", gwas[P < p1, .N]),
  paste0("gws_missing_ld=", nrow(missing_gws)),
  paste0("lead_signals=", nrow(leads)),
  sep = "\t"
)
cat("\nGATE\tHOLD\tpending_GRCh38_liftover\n")
