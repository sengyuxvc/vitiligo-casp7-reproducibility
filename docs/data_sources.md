# Public data sources

The repository does not redistribute raw source datasets. Retrieve them from the original repositories and retain the accession identifiers in local acquisition records.

## Transcriptomic datasets

| Accession | Repository | Direct link | Role |
|---|---|---|---|
| GSE311770 | NCBI GEO | https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE311770 | Matched nonlesional, perilesional, and lesional bulk RNA-seq |
| GSE65127 | NCBI GEO | https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE65127 | Independent matched bulk microarray cohort |
| GSE75819 | NCBI GEO | https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE75819 | Independent paired bulk microarray cohort |
| GSE298871 | NCBI GEO | https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE298871 | Donor-level single-cell analysis |
| GSE203262 | NCBI GEO | https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE203262 | Donor-level single-cell analysis |
| GSE150954 | NCBI GEO | https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE150954 | Exploratory treatment-transcriptome audit |

## Genetic and molecular-QTL sources

| Resource | Identifier or scope | Direct link |
|---|---|---|
| GWAS Catalog | GCST004785 | https://www.ebi.ac.uk/gwas/studies/GCST004785 |
| eQTL Catalogue | QTD000021, QTD000031, QTD000311, QTD000316, QTD000409, QTD000479, QTD000489, QTD000544 | https://www.ebi.ac.uk/eqtl/Data_access/ |

The eQTL Catalogue distributes its processed datasets under the Creative Commons Attribution 4.0 International license. LD-reference resources required by the SuSiE workflow are not included and must be obtained under the terms of their official distributor.

## Reanalysis boundary

Committed derived tables are sufficient to regenerate the submission figures and genetic audit. Raw-to-derived reruns additionally require the source files, genome-build conversion resources, indexed eQTL files, and LD references expected by the individual scripts. Run each script with `--help` before execution and use a separate, untracked `data/raw/` directory.
