#!/usr/bin/env python3
"""Audit public vitiligo treatment transcriptomes and analyse GSE150954."""
from __future__ import annotations

import argparse
import csv
import gzip
import itertools
import json
import math
import re
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

TARGETS = ("CASP3", "CASP7")
NARROW_CHEMOKINE = {"IFNG", "STAT1", "IRF1", "CXCL9", "CXCL10", "CXCL11"}
TRM = {"CD69", "ITGAE", "CXCR6", "ZNF683", "PRDM1", "RUNX3"}


def arguments():
    parser = argparse.ArgumentParser()
    parser.add_argument("--project-root", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path)
    return parser.parse_args()


def read_msigdb(path):
    payload = json.loads(path.read_text(encoding="utf-8"))
    return set(next(iter(payload.values()))["geneSymbols"])


def bh(values):
    values = np.asarray(values, dtype=float)
    order = np.argsort(values)
    adjusted = values[order] * len(values) / np.arange(1, len(values) + 1)
    adjusted = np.minimum.accumulate(adjusted[::-1])[::-1]
    result = np.empty_like(adjusted)
    result[order] = np.minimum(adjusted, 1.0)
    return result


def exact_label_permutation(control, treated):
    control = np.asarray(control, dtype=float)
    treated = np.asarray(treated, dtype=float)
    combined = np.r_[control, treated]
    observed = abs(treated.mean() - control.mean())
    n_control = len(control)
    extreme = 0
    total = math.comb(len(combined), n_control)
    all_indices = set(range(len(combined)))
    for selected in itertools.combinations(range(len(combined)), n_control):
        selected = set(selected)
        other = list(all_indices - selected)
        difference = abs(combined[other].mean() - combined[list(selected)].mean())
        extreme += difference >= observed - 1e-12
    return extreme / total, total


def group_summary(compartment, analysis, control, treated, genes_detected=None, genes_frozen=None):
    control = np.asarray(control, dtype=float)
    treated = np.asarray(treated, dtype=float)
    estimate = treated.mean() - control.mean()
    test = stats.ttest_ind(treated, control, equal_var=False)
    se = math.sqrt(treated.var(ddof=1) / len(treated) + control.var(ddof=1) / len(control))
    ci = estimate + stats.t.ppf([0.025, 0.975], test.df) * se
    permutation_p, total = exact_label_permutation(control, treated)
    return {
        "dataset": "GSE150954", "compartment": compartment, "analysis": analysis,
        "n_untreated": len(control), "n_treated": len(treated),
        "mean_untreated": control.mean(), "mean_treated": treated.mean(),
        "treated_minus_untreated": estimate, "ci95_lower": ci[0], "ci95_upper": ci[1],
        "welch_t_p_value": test.pvalue, "exact_label_permutation_p_value": permutation_p,
        "permutations": total, "genes_detected": genes_detected, "genes_frozen": genes_frozen,
    }


def read_geo_csv(path):
    with gzip.open(path, "rt", newline="") as handle:
        frame = pd.DataFrame(csv.DictReader(handle))
    sample_columns = [c for c in frame if c.startswith("V_Untreated_") or c.startswith("V_Treated_")]
    expression = frame.set_index("Common_name")[sample_columns].apply(pd.to_numeric, errors="coerce")
    expression = expression.groupby(level=0).mean()
    return expression


def parse_samples(soft_path):
    text = gzip.open(soft_path, "rt", encoding="utf-8", errors="replace").read()
    rows = []
    for block in text.split("^SAMPLE = ")[1:]:
        accession = block.splitlines()[0].strip()
        title_match = re.search(r"^!Sample_title = (.+)$", block, re.M)
        treatment_match = re.search(r"^!Sample_characteristics_ch1 = treatment: (.+)$", block, re.M)
        source_match = re.search(r"^!Sample_source_name_ch1 = (.+)$", block, re.M)
        title = title_match.group(1).strip() if title_match else ""
        rows.append({
            "gsm": accession, "sample_title": title,
            "treatment": treatment_match.group(1).strip() if treatment_match else "",
            "cell_source": source_match.group(1).strip() if source_match else "",
            "numeric_label": re.search(r"_(\d+)_", title).group(1) if re.search(r"_(\d+)_", title) else "",
        })
    return pd.DataFrame(rows)


def main():
    args = arguments()
    root = args.project_root.resolve()
    output = args.output_dir.resolve() if args.output_dir else root / "results/treatment_response"
    output.mkdir(parents=True, exist_ok=True)
    raw = root / "data/raw/geo/GSE150954"
    config = root / "config"
    modules = {
        "IFNG_response": read_msigdb(config / "HALLMARK_INTERFERON_GAMMA_RESPONSE.v2025.1.Hs.json") - set(TARGETS),
        "vitiligo_chemokine_axis": NARROW_CHEMOKINE,
        "TRM_axis": TRM,
        "general_oxidative_stress": read_msigdb(config / "GOBP_RESPONSE_TO_OXIDATIVE_STRESS.v2025.1.Hs.json") - set(TARGETS),
    }
    metadata = parse_samples(raw / "GSE150954_family.soft.gz")
    metadata.to_csv(output / "GSE150954_sample_audit.tsv", sep="\t", index=False)

    summaries, sample_scores = [], []
    for compartment, filename in {
        "melanocyte_precursor_bulge": "GSE150954_Untreated_v_Treated_MCBG.csv.gz",
        "keratinocyte_outer_root_sheath": "GSE150954_Untreated_v_Treated_KCBG.csv.gz",
    }.items():
        expression = read_geo_csv(raw / filename)
        transformed = np.log2(expression.clip(lower=0) + 0.5)
        untreated = [c for c in transformed if c.startswith("V_Untreated_")]
        treated = [c for c in transformed if c.startswith("V_Treated_")]
        for gene in TARGETS:
            summaries.append(group_summary(compartment, gene, transformed.loc[gene, untreated], transformed.loc[gene, treated], 1, 1))

        z = transformed.sub(transformed.mean(axis=1), axis=0)
        z = z.div(transformed.std(axis=1, ddof=1).replace(0, np.nan), axis=0)
        for module, frozen in modules.items():
            measured = sorted(set(frozen) & set(z.index) - set(TARGETS))
            scores = z.loc[measured].mean(axis=0)
            summaries.append(group_summary(compartment, module, scores[untreated], scores[treated], len(measured), len(frozen)))
            for sample, value in scores.items():
                sample_scores.append({
                    "dataset": "GSE150954", "compartment": compartment, "module": module,
                    "sample_id": sample, "treatment": "treated" if sample.startswith("V_Treated_") else "untreated",
                    "module_score": value,
                })
    summaries = pd.DataFrame(summaries)
    summaries["p_BH_within_family"] = np.nan
    for compartment in summaries.compartment.unique():
        for family in (("CASP3", "CASP7"), tuple(modules)):
            mask = (summaries.compartment == compartment) & summaries.analysis.isin(family)
            summaries.loc[mask, "p_BH_within_family"] = bh(summaries.loc[mask, "exact_label_permutation_p_value"])
    summaries.to_csv(output / "GSE150954_treatment_associated_results.tsv", sep="\t", index=False)
    pd.DataFrame(sample_scores).to_csv(output / "GSE150954_activity_module_scores.tsv", sep="\t", index=False)

    audit = pd.DataFrame([
        {"study": "Goldstein 2021", "pmid": "32800877", "accession": "GSE150954", "design": "NBUVB-treated versus untreated patient groups; laser-captured hair-follicle bulge precursors", "expression_available": "yes", "analysis_role": "exploratory treatment-associated compartment-specific comparison", "reversal_eligible": "no", "reason": "not declared as paired pre/post treatment; no untreated healthy comparator"},
        {"study": "Yang 2021", "pmid": "33815367", "accession": "not identified", "design": "baseline lesional/nonlesional RNA-seq followed by 6-month NBUVB plus tacrolimus response classification", "expression_available": "no public gene-level matrix located", "analysis_role": "predictive-response literature only", "reversal_eligible": "no", "reason": "expression was measured at baseline, not after treatment"},
        {"study": "Abdolahzadeh 2022", "pmid": "35892236", "accession": "not identified", "design": "baseline lesion RNA-seq in 11 patients followed by response to epidermal-cell transplantation", "expression_available": "no public gene-level matrix located", "analysis_role": "predictive-response literature only", "reversal_eligible": "no", "reason": "expression was measured before transplantation"},
    ])
    audit.to_csv(output / "public_treatment_transcriptome_audit.tsv", sep="\t", index=False)
    (output / "_analysis_outputs.md").write_text(
        "# Treatment-response transcriptome audit\n\n"
        "No eligible human paired pre/post-treatment transcriptome was located. GSE150954 is analysed as an exploratory "
        "between-group NBUVB-associated comparison in laser-captured precursor compartments, not as treatment reversal. "
        "Yang 2021 and Abdolahzadeh 2022 measured baseline expression and therefore concern response prediction, not reversal.\n",
        encoding="utf-8",
    )
    print("SUMMARY\tPASS\tGSE150954=between_group\treversal_eligible=0")


if __name__ == "__main__":
    main()
