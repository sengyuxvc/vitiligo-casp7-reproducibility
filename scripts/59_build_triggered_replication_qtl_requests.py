#!/usr/bin/env python3
import argparse
import csv
from collections import defaultdict
from pathlib import Path


TRIGGERS = {
    "skin": "VQTL006",
    "monocyte": "VQTL007",
    "CD4_T_cell": "VQTL008",
}


def parse_args():
    parser = argparse.ArgumentParser()
    parser.add_argument("--candidates", type=Path, required=True)
    parser.add_argument("--regions", type=Path, required=True)
    parser.add_argument("--panel", type=Path, required=True)
    parser.add_argument("--requests", type=Path, required=True)
    parser.add_argument("--qc", type=Path, required=True)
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


def candidate_trigger_types(row):
    tissues = set(row["supporting_tissues"].split(";"))
    result = []
    if any(tissue.startswith("skin_") for tissue in tissues):
        result.append("skin")
    if "monocyte" in tissues:
        result.append("monocyte")
    if "CD4_T_cell" in tissues:
        result.append("CD4_T_cell")
    return result


def main():
    args = parse_args()
    candidates = read_tsv(args.candidates)
    regions = {row["qtl_region_id"]: row for row in read_tsv(args.regions)}
    panel = {row["panel_id"]: row for row in read_tsv(args.panel)}
    replication_panels = {key for key, row in panel.items() if row["role"] == "replication"}
    if replication_panels != set(TRIGGERS.values()):
        raise SystemExit("Replication QTL panel does not match the locked trigger map")

    triggered_genes = defaultdict(list)
    for candidate in candidates:
        for trigger_type in candidate_trigger_types(candidate):
            triggered_genes[(candidate["region_id"], trigger_type)].append(candidate)

    requests = []
    for index, ((region_id, trigger_type), genes) in enumerate(
        sorted(triggered_genes.items()), start=1
    ):
        region = regions[region_id]
        dataset = panel[TRIGGERS[trigger_type]]
        chromosome = region["chromosome_grch38"]
        start = region["region_start_grch38"]
        stop = region["region_stop_grch38"]
        requests.append({
            "request_id": f"VRREQ{index:04d}",
            "qtl_region_id": region_id,
            "panel_id": dataset["panel_id"],
            "dataset_id": dataset["dataset_id"],
            "study_label": dataset["study_label"],
            "tissue_or_cell": dataset["tissue_or_cell"],
            "sample_size": dataset["sample_size"],
            "chromosome_grch38": chromosome,
            "region_start_grch38": start,
            "region_stop_grch38": stop,
            "region_query_no_chr": f"{chromosome}:{start}-{stop}",
            "region_query_chr": f"chr{chromosome}:{start}-{stop}",
            "primary_data_url": dataset["primary_data_url"],
            "tabix_index_url": dataset["index_or_access"],
            "credible_set_url": dataset["credible_set_url"],
            "signal_ids": region["signal_ids"],
            "lead_snps": region["lead_snps"],
            "trigger_type": trigger_type,
            "trigger_gene_ids": ";".join(sorted({row["gene_id"] for row in genes})),
            "trigger_gene_symbols": ";".join(sorted({row["gene_symbol"] for row in genes if row["gene_symbol"]})),
            "request_status": "triggered_locked_pending_remote_tabix",
        })

    write_tsv(args.requests, requests, list(requests[0]))
    by_trigger = defaultdict(int)
    for row in requests:
        by_trigger[row["trigger_type"]] += 1
    qc = [
        ("candidate_region_gene_rows", len(candidates)),
        ("triggered_replication_requests", len(requests)),
        ("skin_requests", by_trigger["skin"]),
        ("monocyte_requests", by_trigger["monocyte"]),
        ("CD4_requests", by_trigger["CD4_T_cell"]),
        ("genome_build", "GRCh38"),
        ("status", "PASS_triggered_replication_requests_locked"),
    ]
    write_tsv(
        args.qc,
        [{"metric": metric, "value": value} for metric, value in qc],
        ["metric", "value"],
    )
    print(
        f"SUMMARY\tPASS\trequests={len(requests)}"
        f"\tskin={by_trigger['skin']}\tmonocyte={by_trigger['monocyte']}"
        f"\tCD4={by_trigger['CD4_T_cell']}"
    )


if __name__ == "__main__":
    main()
