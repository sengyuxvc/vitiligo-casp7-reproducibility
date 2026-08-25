# Analysis Outputs

Generated: 2026-08-13
Study type: Prespecified matched-pair microarray replication

## Audit and frozen inputs

- `GSE75819_blinded_audit_assertions.tsv` - Technical gate results.
- `GSE75819_download_manifest.tsv` - Official input hashes and provenance.
- `GSE75819_frozen_sample_metadata.tsv` - Frozen sample-to-patient-to-state mapping.
- `GSE75819_frozen_probe_mapping.tsv` - Frozen exact-symbol probe mapping.
- `GSE75819_preprocessing_freeze.tsv` - Frozen signal processing and aggregation rules.

## Tables

- `GSE75819_locked_gene_results.tsv` - Prespecified gene-level paired effects and rank sensitivity analyses.
- `GSE75819_CASP7_single_probe_sensitivity.tsv` - Non-primary probe-level heterogeneity analysis.
- `GSE75819_locked_target_expression.tsv` - Target-gene values linked to public subject codes.

## Figures

- `../figures/Figure_GSE75819_CASP7_paired_replication.pdf` - Vector paired-patient figure.
- `../figures/Figure_GSE75819_CASP7_paired_replication.png` - 300-dpi raster preview.
- `../figures/Figure_GSE75819_CASP7_paired_replication.tiff` - 300-dpi submission raster.

## Reproducibility

- `../../scripts/79_audit_gse75819_blinded.py` - Blinded technical audit.
- `../../scripts/80_run_gse75819_locked_analysis.R` - Locked expression analysis.
