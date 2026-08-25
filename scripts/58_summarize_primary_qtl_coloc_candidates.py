#!/usr/bin/env python3
import argparse
import csv
from collections import defaultdict
from pathlib import Path


PRIMARY_P12 = 1e-5
CONSERVATIVE_P12 = 1e-6


def parse_args():
    parser = argparse.ArgumentParser()
    parser.add_argument("--coloc", type=Path, required=True)
    parser.add_argument("--annotations", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    return parser.parse_args()


def read_tsv(path):
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path, rows, fields):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=fields, delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(rows)


def main():
    args = parse_args()
    rows = read_tsv(args.coloc)
    annotations = {row["gene_id"]: row for row in read_tsv(args.annotations)}
    by_test = defaultdict(dict)
    for row in rows:
        try:
            p12 = float(row["p12"])
        except ValueError:
            continue
        by_test[(row["request_id"], row["gene_id"])][p12] = row

    grouped = defaultdict(list)
    for test_rows in by_test.values():
        primary = test_rows.get(PRIMARY_P12)
        if primary is None or primary["risk_expression_direction"] == "unknown":
            continue
        try:
            if float(primary["PP.H4"]) < 0.8:
                continue
        except ValueError:
            continue
        conservative = test_rows.get(CONSERVATIVE_P12)
        primary = dict(primary)
        primary["conservative_h4"] = (
            float(conservative["PP.H4"])
            if conservative is not None and conservative["PP.H4"] != "NA"
            else float("nan")
        )
        grouped[(primary["region_id"], primary["gene_id"])].append(primary)

    output = []
    for (region_id, gene_id), evidence in sorted(grouped.items()):
        annotation = annotations.get(gene_id, {})
        tissues = sorted({row["tissue_or_cell"] for row in evidence})
        directions = sorted({row["risk_expression_direction"] for row in evidence})
        conservative_count = sum(row["conservative_h4"] >= 0.8 for row in evidence)
        triggers = []
        cell_triggers = []
        if any(tissue.startswith("skin_") for tissue in tissues):
            triggers.append("TwinsUK_skin_QTD000544")
        if "monocyte" in tissues:
            triggers.append("Quach_monocyte_QTD000409")
            cell_triggers.append("OneK1K_classical_monocyte_QTD000883")
        if "CD4_T_cell" in tissues:
            triggers.append("Schmiedel_CD4_QTD000479")
            cell_triggers.extend((
                "OneK1K_Treg_QTD000889", "OneK1K_CD4_TCM_QTD000891"
            ))
        if "CD8_T_cell" in tissues:
            cell_triggers.append("OneK1K_cytotoxic_TEM_TEMRA_QTD000893")

        if len(evidence) >= 2 and conservative_count >= 1:
            tier = "A_multitissue_prior_robust_screen"
        elif len(evidence) >= 2 or conservative_count >= 1:
            tier = "B_supported_screen"
        else:
            tier = "C_single_dataset_prior_sensitive_screen"
        if annotation.get("annotation_status") != "resolved":
            tier = "HOLD_unresolved_gene_annotation"

        output.append({
            "region_id": region_id,
            "gene_id": gene_id,
            "gene_symbol": annotation.get("gene_symbol", ""),
            "gene_name": annotation.get("gene_name", ""),
            "biotype": annotation.get("biotype", ""),
            "annotation_status": annotation.get("annotation_status", "missing"),
            "n_primary_supporting_datasets": len(evidence),
            "supporting_tissues": ";".join(tissues),
            "supporting_request_ids": ";".join(sorted(row["request_id"] for row in evidence)),
            "minimum_primary_PP.H4": f"{min(float(row['PP.H4']) for row in evidence):.12g}",
            "maximum_primary_PP.H4": f"{max(float(row['PP.H4']) for row in evidence):.12g}",
            "n_conservative_p12_1e-6_PP.H4_ge_0.8": conservative_count,
            "risk_expression_direction": directions[0] if len(directions) == 1 else "discordant",
            "screening_tier": tier,
            "replication_triggers": ";".join(triggers),
            "cell_specificity_triggers": ";".join(dict.fromkeys(cell_triggers)),
            "tier1_status": "PENDING_replication_and_SuSiE_coloc",
        })

    fields = list(output[0]) if output else [
        "region_id", "gene_id", "gene_symbol", "tier1_status"
    ]
    write_tsv(args.output, output, fields)
    print(
        f"SUMMARY\tgenes={len(output)}"
        f"\ttier_A={sum(row['screening_tier'].startswith('A_') for row in output)}"
        f"\tunresolved={sum(row['annotation_status'] != 'resolved' for row in output)}"
    )


if __name__ == "__main__":
    main()
