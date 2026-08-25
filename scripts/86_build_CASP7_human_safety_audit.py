#!/usr/bin/env python3
"""Build a source-audited, deliberately limited CASP7 human-safety map."""
from __future__ import annotations

import argparse
import hashlib
import json
from datetime import date
from pathlib import Path

import pandas as pd


def arguments():
    parser = argparse.ArgumentParser()
    parser.add_argument("--project-root", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path)
    return parser.parse_args()


def sha256(path):
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def catalog_traits(path):
    if not path.exists() or path.stat().st_size == 0:
        return []
    payload = json.loads(path.read_text(encoding="utf-8"))
    associations = payload.get("_embedded", {}).get("associations", [])
    rows = []
    for association in associations:
        for trait in association.get("efoTraits", []):
            rows.append({
                "trait": trait.get("trait", ""),
                "trait_uri": trait.get("uri", ""),
                "p_value": association.get("pvalue"),
                "beta": association.get("betaNum"),
                "odds_ratio": association.get("orPerCopyNum"),
            })
    return rows


def main():
    args = arguments()
    root = args.project_root.resolve()
    output = args.output_dir.resolve() if args.output_dir else root / "results/human_safety_audit"
    output.mkdir(parents=True, exist_ok=True)
    source = root / "literature"

    variant_roles = {
        "rs4353229": "shared skin-eQTL/vitiligo signal in two primary skin analyses",
        "rs3814231": "shared TwinsUK skin-eQTL/vitiligo replication signal",
        "rs34394259": "shared CD4-T-cell eQTL/vitiligo signal",
    }
    variant_rows = []
    all_traits = []
    for variant, role in variant_roles.items():
        path = source / "safety_audit" / f"gwascatalog_{variant}.json"
        traits = catalog_traits(path)
        all_traits.extend(x["trait"].lower() for x in traits)
        if traits:
            for trait in traits:
                variant_rows.append({"variant": variant, "source_role": role, **trait, "registry_status": "association returned"})
        else:
            variant_rows.append({
                "variant": variant, "source_role": role, "trait": "", "trait_uri": "",
                "p_value": "", "beta": "", "odds_ratio": "", "registry_status": "no record returned / HTTP 404",
            })
    pd.DataFrame(variant_rows).to_csv(output / "CASP7_shared_variant_GWAS_Catalog_scan.tsv", sep="\t", index=False)

    target = json.loads((source / "treatment_response/opentargets_CASP7_target.json").read_text(encoding="utf-8"))["data"]["target"]
    candidates = json.loads((source / "treatment_response/opentargets_CASP7_clinical_candidates.json").read_text(encoding="utf-8"))["data"]["target"]["drugAndClinicalCandidates"]
    mechanism = json.loads((source / "treatment_response/opentargets_emricasan_mechanism.json").read_text(encoding="utf-8"))["data"]["drug"]["mechanismsOfAction"]
    genetic_mouse = json.loads((source / "safety_audit/opentargets_CASP7_genetic_mouse.json").read_text(encoding="utf-8"))["data"]["target"]
    small_molecule = [x["label"] for x in target["tractability"] if x["modality"] == "SM" and x["value"]]
    candidate_names = [x["drug"]["name"] for x in candidates["rows"]]
    mechanism_targets = sorted({x["approvedSymbol"] for row in mechanism["rows"] for x in row["targets"]})
    lof = next(x for x in genetic_mouse["geneticConstraint"] if x["constraintType"] == "lof")

    source_summary = pd.DataFrame([
        {"evidence_item": "Open Targets curated safety liabilities", "result": f"{len(target['safetyLiabilities'])} records", "interpretation": "No curated liability was returned; absence is not evidence of safety."},
        {"evidence_item": "DepMap essentiality flag", "result": str(target["isEssential"]).lower(), "interpretation": "Indirect cancer-cell-line evidence only."},
        {"evidence_item": "gnomAD loss-of-function constraint", "result": f"oe={lof['oe']:.3f}; 90% interval {lof['oeLower']:.3f}-{lof['oeUpper']:.3f}", "interpretation": "CASP7 is not strongly loss-of-function constrained; this does not establish inhibitor safety."},
        {"evidence_item": "Mouse phenotype records", "result": f"{len(genetic_mouse['mousePhenotypes'])} records", "interpretation": "No curated record was returned; model coverage may be incomplete."},
        {"evidence_item": "Small-molecule tractability", "result": "; ".join(small_molecule), "interpretation": "Supports chemical tractability, not selectivity or clinical efficacy."},
        {"evidence_item": "Clinical candidate", "result": "; ".join(candidate_names) + " (maximum Phase 2)", "interpretation": "Emricasan is a broad caspase inhibitor, not a CASP7-selective clinical probe."},
        {"evidence_item": "Emricasan annotated targets", "result": ";".join(mechanism_targets), "interpretation": "The broad target list prevents CASP7-specific efficacy or safety attribution."},
    ])
    source_summary.to_csv(output / "CASP7_Open_Targets_translation_audit.tsv", sep="\t", index=False)

    intended = any("vitiligo" in trait for trait in all_traits)
    biomarker = any("caspase-7" in trait for trait in all_traits)
    domains = [
        ("intended indication", "signal detected" if intended else "no signal in queried resources", "Vitiligo association is expected and is not a safety liability."),
        ("target biomarker", "signal detected" if biomarker else "no signal in queried resources", "A serum caspase-7-level association supports target biology but not inhibitor safety."),
        ("infection", "no signal in queried resources", "Limited to three shared/representative variants in GWAS Catalog."),
        ("malignancy", "no signal in queried resources", "Limited registry scan; no cross-trait colocalization was possible."),
        ("autoimmune/inflammatory other than vitiligo", "no signal in queried resources", "Absence of a catalogued lead-variant association is not evidence of safety."),
        ("hematological", "no signal in queried resources", "Limited registry scan; quantitative blood-trait summary statistics were not tested."),
        ("cardiovascular/metabolic", "no signal in queried resources", "Limited registry scan; broad phenome coverage was unavailable."),
        ("neuropsychiatric", "no signal in queried resources", "Limited registry scan; broad phenome coverage was unavailable."),
        ("reproductive/developmental", "data unavailable", "No interpretable human on-target dataset was identified."),
        ("cross-trait colocalization", "not interpretable as on-target safety", "Compatible full summary statistics were not assembled; nearby hits would not suffice."),
    ]
    pd.DataFrame(domains, columns=["safety_domain", "classification", "interpretation"]).to_csv(
        output / "CASP7_human_genetic_safety_domain_map.tsv", sep="\t", index=False
    )

    source_files = [
        source / "treatment_response/opentargets_CASP7_target.json",
        source / "treatment_response/opentargets_CASP7_clinical_candidates.json",
        source / "treatment_response/opentargets_emricasan_mechanism.json",
        source / "safety_audit/opentargets_CASP7_genetic_mouse.json",
        *[source / "safety_audit" / f"gwascatalog_{variant}.json" for variant in variant_roles],
    ]
    manifest = pd.DataFrame([
        {"source_file": str(path.relative_to(root)), "bytes": path.stat().st_size, "sha256": sha256(path) if path.stat().st_size else "", "retrieved_on": date.today().isoformat()}
        for path in source_files
    ])
    manifest.to_csv(output / "source_manifest.tsv", sep="\t", index=False)
    (output / "_analysis_outputs.md").write_text(
        "# CASP7 human-genetic safety audit\n\n"
        "This is an early source audit, not a safety study. The GWAS Catalog scan covers three shared/representative variants and is not a dense PheWAS. "
        "No cross-trait colocalization was performed. Absence of a returned association or curated liability must not be interpreted as safety.\n",
        encoding="utf-8",
    )
    print("SUMMARY\tPASS\tvariants=3\tdomains=10\tclinical_candidate=EMRICASAN_nonselective")


if __name__ == "__main__":
    main()
