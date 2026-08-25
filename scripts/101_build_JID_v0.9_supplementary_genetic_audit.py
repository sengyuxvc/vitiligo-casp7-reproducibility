#!/usr/bin/env python3
"""Build the machine-readable Tier-1 colocalization audit from frozen outputs."""
from __future__ import annotations

import argparse
import hashlib
from pathlib import Path

import pandas as pd


GENES = ["RERE-AS1", "RNASET2", "CASP7", "SESN3", "ASIP"]


def arguments():
    parser = argparse.ArgumentParser()
    parser.add_argument("--input-root", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    return parser.parse_args()


def read(root: Path, relative: str) -> pd.DataFrame:
    return pd.read_csv(root / relative, sep="\t")


def variant_parts(value):
    pieces = str(value).split("_")
    if len(pieces) == 4:
        return pieces
    return [value, pd.NA, pd.NA, pd.NA]


def main():
    parsed = arguments()
    root = parsed.input_root.resolve()
    output = parsed.output.resolve()

    cross = read(
        root,
        "results/genetic_anchor/official_qtl_credible_sets/analysis_crosscheck.tsv",
    )
    cross = cross[cross.gene_symbol.isin(GENES)].copy()
    primary = read(
        root,
        "results/genetic_anchor/primary_qtl_batch/coloc_abf_screening_candidates.tsv",
    )
    replication = read(
        root,
        "results/genetic_anchor/replication_qtl_batch/replication_coloc_abf_all.tsv",
    )

    records = []
    for _, item in cross.iterrows():
        source = primary if item.source_role == "primary" else replication
        matched = source[
            (source.request_id == item.request_id) & (source.gene_id == item.gene_id)
        ]
        if len(matched) > 1:
            matched = matched[matched.p12 == 1e-5]
        if len(matched) != 1:
            raise ValueError(
                f"Expected one ABF row for {item.request_id}/{item.gene_id}, found {len(matched)}"
            )
        abf = matched.iloc[0]
        chromosome, position, reference, alternate = variant_parts(abf.top_shared_variant)
        reported_sample_size = (
            abf.get("qtl_metadata_sample_size", pd.NA)
            if pd.notna(abf.get("qtl_metadata_sample_size", pd.NA))
            else abf.get("qtl_n", pd.NA)
        )
        records.append({
            "analysis_role": item.source_role,
            "request_id": item.request_id,
            "region_id": item.region_id,
            "gene_id": item.gene_id,
            "gene_symbol": item.gene_symbol,
            "study": item.study_label,
            "tissue_or_cell": item.tissue_or_cell,
            "dataset_id": item.dataset_id,
            "reported_eqtl_sample_size": reported_sample_size,
            "analysis_qtl_n": abf.get("qtl_n", pd.NA),
            "n_shared_variants": abf.n_shared_variants,
            "top_shared_variant": abf.top_shared_variant,
            "top_variant_chromosome": chromosome,
            "top_variant_position": position,
            "top_variant_reference_allele": reference,
            "top_variant_alternate_allele": alternate,
            "effect_allele_for_reported_betas": "alternate",
            "top_gwas_beta_alternate_allele": abf.top_gwas_beta_alt,
            "top_eqtl_beta_alternate_allele": abf.top_qtl_beta_alt,
            "risk_expression_direction": abf.risk_expression_direction,
            "abf_p1": abf.p1,
            "abf_p2": abf.p2,
            "abf_p12": abf.p12,
            "abf_PP.H0": abf["PP.H0"],
            "abf_PP.H1": abf["PP.H1"],
            "abf_PP.H2": abf["PP.H2"],
            "abf_PP.H3": abf["PP.H3"],
            "abf_PP.H4": abf["PP.H4"],
            "abf_status": abf.status,
            "susie_max_PP.H4_primary_p12_1e-5": item["maximum_PP.H4_p12_1e-5"],
            "susie_max_PP.H4_conservative_p12_1e-6": item["maximum_PP.H4_p12_1e-6"],
            "susie_status": item.susie_status,
            "susie_shared_qtl_hits": item.shared_qtl_hits,
            "official_qtl_credible_set_status": item.official_qtl_cs_crosscheck,
            "official_qtl_credible_set_variants": item.official_gene_credible_set_variants,
            "shared_hits_in_official_credible_set": item.shared_hits_in_official_cs,
        })

    audit = pd.DataFrame(records)
    role_order = pd.Categorical(
        audit.analysis_role, categories=["primary", "replication"], ordered=True
    )
    gene_order = pd.Categorical(audit.gene_symbol, categories=GENES, ordered=True)
    audit = audit.assign(_gene=gene_order, _role=role_order).sort_values(
        ["_gene", "_role", "request_id"]
    ).drop(columns=["_gene", "_role"])
    if len(audit) != 17:
        raise ValueError(f"Expected 17 Tier-1 analysis rows, found {len(audit)}")

    output.parent.mkdir(parents=True, exist_ok=True)
    audit.to_csv(output, sep="\t", index=False, na_rep="NA", float_format="%.12g")
    digest = hashlib.sha256(output.read_bytes()).hexdigest()
    print(f"SUMMARY\tPASS\trows={len(audit)}\tsha256={digest}\toutput={output}")


if __name__ == "__main__":
    main()
