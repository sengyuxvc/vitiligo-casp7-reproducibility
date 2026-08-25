# Version 1.0.0

This is the software and derived-data release supporting the manuscript
"Testing the tissue reproducibility of genetically prioritized CASP7 across
vitiligo skin cohorts."

## Included

- Frozen analysis definitions and candidate-selection records.
- Genetic prioritization, colocalization, bulk expression, donor-level single-cell, probe-reannotation, and sensitivity-analysis scripts.
- Committed derived result tables used by the manuscript.
- Source data and reproducible generation code for Figures 1-4.
- Machine-readable Supplementary Data S1.
- Environment specifications, release checks, and a deterministic SHA-256 manifest.

## Verification

`make reproduce` regenerates the four submitted TIFF figures exactly, rebuilds
Supplementary Data S1 exactly, and runs numerical, export, portability, and
manifest checks.

## Data scope

Raw GEO, GWAS, eQTL, and linkage-disequilibrium reference files are not
redistributed. No controlled-access individual-level data are included. Public
upstream datasets remain available from the repositories and accession numbers
listed in `docs/data_sources.md`.
