# JID Innovations v0.9 figure QA report

**Status:** PASS

- Numerical checks: genetic, discovery-singularity, replication, probe, whole-sample single-cell, and keratinocyte estimates matched source results.
- Main-figure scope: no pooled bulk synthesis, CASP3, or GSE150954 source table is included.
- Export checks: all four figures contain SVG, PDF, 600 dpi TIFF, and 300 dpi PNG files.
- Width: all PDF pages are 510.24 points (7.0866 inches; exactly 180 mm).
- TIFF metadata: ImageDescription, Software, and Artist tags are absent.
- Editable text: every SVG contains text elements.
- Source data: four panel-labeled TSV files passed content and panel checks.
- Visual review: completed after DOCX rendering; no clipping or incoherent overlap remained.

| Figure | PNG pixels | TIFF pixels | Nonwhite fraction | SVG text nodes | PDF page points |
|---|---:|---:|---:|---:|---:|
| Figure1_genetic_prioritization | 2125 x 1638 | 4251 x 3277 | 0.1054 | 38 | 510.2 x 393.3 |
| Figure2_bulk_discovery_replication | 2125 x 1786 | 4251 x 3572 | 0.0677 | 61 | 510.2 x 428.7 |
| Figure3_single_cell_localization | 2125 x 1048 | 4251 x 2096 | 0.1051 | 43 | 510.2 x 251.6 |
| Figure4_evidence_chain_summary | 2125 x 1018 | 4251 x 2037 | 0.4419 | 15 | 510.2 x 244.5 |

## Interpretive guardrails retained

- The discovery CASP7 fit is labeled singular and post hoc sensitivities remain supplementary.
- Figure 2 displays individual cohort effects without pooled diamonds.
- Figure 3 does not foreground nominal fixed-effect P values; estimates and confidence intervals remain visible.
- The keratinocyte estimate is not generalized to melanocyte or CD4 T-cell mechanisms.
- Figure 4 labels tissue confirmation as inconclusive and ends at activated protein or activity in patient tissue; treatment, safety, tractability, and CASP3 remain supplementary.
