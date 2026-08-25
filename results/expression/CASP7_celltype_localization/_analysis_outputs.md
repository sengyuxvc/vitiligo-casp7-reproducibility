# Analysis Outputs

Generated: 2026-08-13
Study type: prespecified paired donor-level cell-type localization

## Primary results

- `cohort_celltype_results.tsv` -- Cohort-specific paired CASP7 effects and exact sign-flip tests.
- `primary_keratinocyte_meta.tsv` -- Fixed-effect synthesis of the prespecified keratinocyte result.
- `primary_keratinocyte_direction_sensitivity.tsv` -- Cross-cohort donor direction count and exact sign test.

## Source data

- `donor_celltype_differences.tsv` -- Donor-level lesional-minus-non-lesional differences.
- `normalized_CASP7_expression.tsv` -- Eligible sample-level TMM log2 CPM values.

## QC and reproducibility

- `analysis_qc.tsv` -- Frozen thresholds, biological unit, and pseudoreplication checks.
- `sessionInfo.txt` -- R and package environment.

## Interpretation

The prespecified keratinocyte localization endpoint failed: the two cohorts had opposing mean directions and the pooled estimate was near zero. Supportive non-keratinocyte analyses are single-dataset and do not establish an alternative cell of origin.
