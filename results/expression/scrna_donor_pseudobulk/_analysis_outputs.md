# Analysis Outputs

Generated: 2026-08-13
Study type: paired donor-level pseudobulk validation and fixed-effect synthesis

## Primary tables

- `cohort_paired_validation.tsv` -- Cohort-specific paired effects, 95% confidence intervals, exact sign-flip tests, and supportive-gene BH correction.
- `fixed_effect_meta_validation.tsv` -- Two-cohort fixed-effect estimates, Cochran Q, and I2.
- `donor_paired_differences.tsv` -- Source-level paired differences for every donor and endpoint.

## Sensitivity analyses

- `pooled_donor_sensitivity.tsv` -- Pooled standardized donor sign-flip and exact sign tests.
- `leave_one_donor_out_meta.tsv` -- Leave-one-donor-out fixed-effect estimates.

## Reproducibility and QC

- `sample_level_scores.tsv` -- TMM-logCPM expression and directed scores.
- `TMM_normalization_factors.tsv` -- Library sizes and TMM normalization factors.
- `analysis_qc.tsv` -- Analysis-unit and pseudoreplication checks.
- `sessionInfo.txt` -- R and package environment.

## Figures

- `../../../figures/Figure_scrna_donor_validation.pdf` -- Vector manuscript figure.
- `../../../figures/Figure_scrna_donor_validation.png` -- 300 dpi preview.
- `../../../figures/Figure_scrna_donor_validation.tiff` -- 600 dpi submission raster.
- `../../../figures/source_data/` -- Clean source-data tables for the figure.
