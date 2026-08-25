#!/usr/bin/env python3
"""Create the frozen CASP7 target-qualification matrix."""
from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd


def arguments():
    parser = argparse.ArgumentParser()
    parser.add_argument("--project-root", type=Path, required=True)
    return parser.parse_args()


def main():
    root = arguments().project_root.resolve()
    output = root / "results/target_qualification"
    output.mkdir(parents=True, exist_ok=True)
    rows = [
        ("genetic support", "Multi-tissue colocalization with directionally concordant higher risk-expression", "supported", "human genetics", "Supports nomination, not drug efficacy", "Fine-map causal gene/variant uncertainty further"),
        ("independent genetic replication", "Directionally concordant skin and CD4 T-cell replication QTL analyses", "supported", "human genetics", "Reduces single-QTL-dataset dependence", "Replication in additional ancestries and molecular QTLs"),
        ("patient-tissue replication", "CASP7 lesional-minus-nonlesional effect was not significant in either independent bulk cohort", "not supported", "human tissue transcriptomics", "No reproducible sustained whole-skin mRNA elevation", "Larger activity- and compartment-resolved patient cohorts"),
        ("lesion-stage consistency", "Discovery stage slope was positive; independent stage cohort was null", "not supported", "human tissue transcriptomics", "Stage-associated transcription is not reproducible", "Longitudinal active-edge sampling"),
        ("cell localization", "Whole-sample single-cell direction was mostly positive; keratinocyte meta-analysis was null; melanocyte contrast was underpowered by depletion", "technically unresolved", "single-cell donor pseudobulk", "No disease-relevant cellular source established", "Melanocyte-enriched activated-protein assay"),
        ("biochemical target engagement", "Experimental melanocyte literature supports CASP7-related apoptosis, but public patient data contain no cleaved CASP7 or activity assay", "partially supported", "preclinical plus evidence gap", "Biological plausibility only", "Patient melanocyte cleaved-CASP7/substrate-cleavage data"),
        ("pathway coherence", "Frozen apoptosis and oxidative-stress modules did not reproduce a common cross-cohort pattern", "not supported", "human tissue transcriptomics", "CASP7 mRNA is not a stable whole-tissue damage surrogate", "Activity-state rather than transcript-level pathway assay"),
        ("clinical activity-axis coherence", "CASP7-module correlations were cohort-specific and did not replicate", "not supported", "human tissue transcriptomics", "Cannot place CASP7 consistently on IFN-gamma, chemokine, TRM, or oxidative-stress axes", "Harmonized active-versus-stable prospective cohort"),
        ("composition robustness", "Composition-only models did not reproduce the mean whole-sample direction", "partially supported", "single-cell decomposition", "Simple reweighting is insufficient, but source and causality remain unknown", "Validated cell abundance and spatial localization"),
        ("treatment reversal", "No eligible paired pre/post human transcriptome was located; GSE150954 showed no CASP7 difference in either precursor compartment", "not tested", "public treatment transcriptomics", "No evidence that clinical improvement reverses CASP7", "Paired pretreatment/post-treatment response-linked tissue"),
        ("CASP7 selectivity versus CASP3", "CASP3 rose reproducibly in two independent bulk cohorts while CASP7 did not; donor-level changes were not consistently correlated", "not supported", "five-cohort comparison", "Lesion transcriptomics does not favor CASP7 over a general executioner-caspase signal", "Selective activity/substrate assays for CASP3 and CASP7"),
        ("human-genetic safety", "No non-vitiligo safety-domain signal among three queried variants; coverage was sparse and no cross-trait colocalization was performed", "technically unresolved", "limited registry audit", "Cannot infer on-target safety", "Dense PheWAS and cross-trait colocalization"),
        ("tissue/systemic safety", "No direct human inhibition study; CASP7 is broadly relevant to physiological apoptosis", "not tested", "evidence gap", "Systemic inhibition may have compartment-external effects", "Exposure-aware organ and immune safety assessment"),
        ("drug tractability", "Open Targets reports ligand/pocket support and one Phase 2 candidate, emricasan, which inhibits a broad caspase family", "partially supported", "target/drug databases", "Chemical tractability exists without CASP7 selectivity", "Selective chemical probe with cellular target engagement"),
        ("biomarker utility", "Total CASP7 mRNA lacks reproducible lesion-state discrimination and was not linked to incremental clinical decisions", "not supported", "human tissue transcriptomics", "Not ready for diagnosis or monitoring", "Prospective incremental-value study using an appropriate activated-protein assay"),
        ("clinical outcome linkage", "Baseline responder studies exist, but accessible data did not test CASP7; GSE150954 was not paired to an outcome trajectory", "not tested", "public clinical transcriptomics", "No link to lesion expansion, disease control, or repigmentation", "Outcome-linked longitudinal sampling"),
    ]
    columns = ["evidence_domain", "current_result", "current_status", "evidence_tier", "interpretation", "remaining_requirement"]
    matrix = pd.DataFrame(rows, columns=columns)
    matrix["overall_target_label"] = "genetically prioritized, biologically plausible, clinically unqualified"
    matrix.to_csv(output / "CASP7_target_qualification_matrix.tsv", sep="\t", index=False)
    markdown_columns = ["evidence_domain", "current_status", "current_result", "interpretation", "remaining_requirement"]
    lines = [
        "| " + " | ".join(markdown_columns) + " |",
        "| " + " | ".join(["---"] * len(markdown_columns)) + " |",
    ]
    for _, row in matrix[markdown_columns].iterrows():
        values = [str(row[column]).replace("|", "\\|").replace("\n", " ") for column in markdown_columns]
        lines.append("| " + " | ".join(values) + " |")
    (output / "CASP7_target_qualification_matrix.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    (output / "_analysis_outputs.md").write_text(
        "# CASP7 target qualification\n\nOverall classification: **genetically prioritized, biologically plausible, clinically unqualified**.\n",
        encoding="utf-8",
    )
    print(f"SUMMARY\tPASS\tdomains={len(matrix)}\toverall=clinically_unqualified")


if __name__ == "__main__":
    main()
