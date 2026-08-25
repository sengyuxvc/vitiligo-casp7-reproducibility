# Vitiligo CASP7 tissue reproducibility

This repository contains the analysis code, frozen specifications, derived result tables, figure source data, and release checks for the manuscript **"Testing the tissue reproducibility of genetically prioritized CASP7 across vitiligo skin cohorts."**

Repository: https://github.com/sengyuxvc/vitiligo-casp7-reproducibility

## Scope

The repository supports two levels of reproducibility:

1. **Submission-result reproduction:** the four manuscript figures and machine-readable genetic audit can be rebuilt from the committed derived tables.
2. **Source-data reanalysis:** scripts for genetic prioritization, bulk expression, donor-level single-cell analyses, probe reannotation, and exploratory qualification are provided. These workflows require the public upstream datasets and, where applicable, external reference resources described in `docs/data_sources.md`.

Raw GEO, GWAS, eQTL, and LD-reference files are not redistributed. No controlled-access individual-level data are included.

## Repository layout

- `scripts/47-65`: genetic prioritization, colocalization, and credible-set audit.
- `scripts/66-81` and `scripts/96`: bulk and single-cell tissue analyses and sensitivity checks.
- `scripts/82-87`: exploratory mechanism, treatment, safety, and target-qualification audits.
- `scripts/97`, `100`, and `101`: final figures, figure QA, and Supplementary Data S1.
- `config/`: frozen analysis definitions and gene sets.
- `results/`: committed derived tables used by the manuscript and figure pipeline.
- `figures/published/`: submitted figure files and panel-level source data.
- `supplementary/`: machine-readable supplementary audit.

## Quick start

Python 3.11 or later is recommended.

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r environment/requirements.txt
make reproduce
```

`make reproduce` writes regenerated figures to `figures/generated/`, rebuilds Supplementary Data S1, runs numerical and export checks, and audits the release structure. It does not download or reprocess the upstream raw datasets.

For the full source-data workflows, install R 4.4 and the packages listed in `environment/install_R_packages.R`, then follow `docs/reproducibility_map.md` and the command-line help for each script.

## Citation

Citation metadata are provided in `CITATION.cff` for GitHub and in `.zenodo.json` for archival metadata. The manuscript DOI and archived software DOI will be added after they are assigned.

For verification or peer review, cite the immutable Zenodo DOI for release `v1.0.0` once available. The GitHub repository may continue to evolve after publication, whereas the archived release remains fixed.

## License

Code is released under the MIT License. Public source datasets remain subject to their original repository terms and licenses. Derived tables are provided for research verification with attribution to this repository and the cited source studies; no upstream raw-data license is superseded by this release.
