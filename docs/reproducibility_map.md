# Reproducibility map

| Manuscript layer | Primary scripts | Committed inputs and outputs |
|---|---|---|
| Genetic prioritization and colocalization | `47-65`, `101` | `config/vitiligo_*`; `results/genetic_anchor/`; `supplementary/JID_Supplementary_Data_S1_genetic_audit_v0.9.tsv` |
| Discovery bulk expression | `66-68`, `96` | `results/expression/GSE311770/locked_score/`; `results/gse311770/CASP7_singularity_sensitivity/` |
| Independent bulk cohorts | `77-81` | `results/gse65127/`; `results/gse75819/`; `results/bulk_meta/` |
| Donor-level single-cell analyses | `69-76` | `results/expression/scrna_donor_pseudobulk/`; `results/expression/CASP7_celltype_localization/` |
| Probe reannotation | `83` | `config/CASP7_probe_reannotation_freeze_2026-08-13.tsv`; `results/probe_reannotation/` |
| Exploratory qualification audits | `82`, `84-87` | `results/mechanism_extension/`, `clinical_translation/`, `treatment_response/`, `human_safety_audit/`, and `target_qualification/` |
| Submission figures and source data | `97`, `100` | `figures/published/`; regenerated files are written to `figures/generated/` |

## Fast verification

Run `make reproduce`. The command rebuilds all four figures from committed tables, verifies exact journal width and numerical lineage, rebuilds the 17-row genetic audit, compares it byte for byte with the submitted file, and scans the release for missing required files or machine-specific paths.

## Full source-data reruns

The numbered scripts preserve the recorded analysis order. Some stages call an R script or require an external reference resource. The public repository intentionally excludes raw downloads, cached archives, temporary extraction files, prior manuscript versions, document-generation code, and internal editorial records.
