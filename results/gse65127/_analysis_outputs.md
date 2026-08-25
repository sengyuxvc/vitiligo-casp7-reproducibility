# Analysis Outputs

Generated: 2026-08-13
Study type: Prespecified paired repeated-measures microarray replication

## Audit and frozen inputs

- `GSE65127_blinded_audit_assertions.tsv` - Technical gate results.
- `GSE65127_download_manifest.tsv` - Official input hashes and provenance.
- `GSE65127_frozen_sample_metadata.tsv` - Frozen GSM-to-patient-to-state mapping.
- `GSE65127_frozen_probe_mapping.tsv` - Frozen exact-symbol GPL570 probe mapping.

## Tables

- `GSE65127_locked_ordinal_results.tsv` - Patient-blocked ordinal stage models.
- `GSE65127_locked_paired_contrasts.tsv` - Paired effects, confidence intervals, sign-flip tests, and standardized effects.
- `GSE65127_locked_target_expression.tsv` - Target-gene RMA values linked to deidentified public subject codes.

## Figures

- `../figures/Figure_GSE65127_CASP7_stage_replication.pdf` - Vector patient trajectories.
- `../figures/Figure_GSE65127_CASP7_stage_replication.png` - 300-dpi raster preview.
- `../figures/Figure_GSE65127_CASP7_stage_replication.tiff` - 300-dpi submission raster.

## Reproducibility

- `../../scripts/77_audit_gse65127_blinded.py` - Blinded technical audit.
- `../../scripts/78_run_gse65127_locked_analysis.R` - Locked expression analysis.
