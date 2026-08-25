#!/usr/bin/env python3
import argparse
import csv
from pathlib import Path


def parse_args():
    parser = argparse.ArgumentParser(
        description="Build non-overlapping GRCh38 regions and primary QTL requests."
    )
    parser.add_argument("--leads", type=Path, required=True)
    parser.add_argument("--panel", type=Path, required=True)
    parser.add_argument("--regions", type=Path, required=True)
    parser.add_argument("--requests", type=Path, required=True)
    parser.add_argument("--qc", type=Path, required=True)
    return parser.parse_args()


def read_tsv(path):
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path, rows, fieldnames):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=fieldnames, delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(rows)


def merge_lead_windows(leads):
    ordered = sorted(
        leads,
        key=lambda row: (
            int(row["chromosome_grch38"]),
            int(row["qtl_region_start_grch38"]),
            int(row["qtl_region_stop_grch38"]),
        ),
    )
    merged = []
    for lead in ordered:
        chromosome = int(lead["chromosome_grch38"])
        start = int(lead["qtl_region_start_grch38"])
        stop = int(lead["qtl_region_stop_grch38"])
        if not merged or merged[-1]["chromosome"] != chromosome or start > merged[-1]["stop"]:
            merged.append(
                {
                    "chromosome": chromosome,
                    "start": start,
                    "stop": stop,
                    "leads": [lead],
                }
            )
        else:
            merged[-1]["stop"] = max(merged[-1]["stop"], stop)
            merged[-1]["leads"].append(lead)

    regions = []
    for index, region in enumerate(merged, start=1):
        region_leads = sorted(
            region["leads"], key=lambda row: (float(row["lead_p"]), row["signal_id"])
        )
        regions.append(
            {
                "qtl_region_id": f"VIT_QTL_{index:03d}",
                "chromosome_grch38": region["chromosome"],
                "region_start_grch38": region["start"],
                "region_stop_grch38": region["stop"],
                "region_span_bp": region["stop"] - region["start"] + 1,
                "n_ld_signals": len(region_leads),
                "signal_ids": ";".join(row["signal_id"] for row in region_leads),
                "lead_snps": ";".join(row["lead_snp"] for row in region_leads),
                "lead_positions_grch38": ";".join(
                    row["lead_bp_grch38"] for row in region_leads
                ),
                "minimum_lead_p": min(float(row["lead_p"]) for row in region_leads),
                "region_definition": "union_of_LD_clumped_lead_plus_minus_1Mb",
                "freeze_status": "region_locked_pending_qtl_extraction",
            }
        )
    return regions


def main():
    args = parse_args()
    leads = read_tsv(args.leads)
    panel = read_tsv(args.panel)
    if not leads or not panel:
        raise SystemExit("Lead or panel table is empty")
    primary = [row for row in panel if row["role"] == "primary"]
    if len(primary) != 5:
        raise SystemExit(f"Expected five primary QTL datasets, observed {len(primary)}")

    regions = merge_lead_windows(leads)
    write_tsv(args.regions, regions, list(regions[0]))

    requests = []
    request_index = 0
    for region in regions:
        for dataset in primary:
            request_index += 1
            chromosome = region["chromosome_grch38"]
            start = region["region_start_grch38"]
            stop = region["region_stop_grch38"]
            requests.append(
                {
                    "request_id": f"VQREQ{request_index:04d}",
                    "qtl_region_id": region["qtl_region_id"],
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
                    "request_status": "locked_pending_remote_tabix",
                }
            )
    write_tsv(args.requests, requests, list(requests[0]))

    qc_rows = [
        {"metric": "input_ld_signals", "value": len(leads)},
        {"metric": "merged_non_overlapping_qtl_regions", "value": len(regions)},
        {"metric": "primary_qtl_datasets", "value": len(primary)},
        {"metric": "primary_region_requests", "value": len(requests)},
        {"metric": "maximum_region_span_bp", "value": max(int(row["region_span_bp"]) for row in regions)},
        {"metric": "maximum_signals_per_region", "value": max(int(row["n_ld_signals"]) for row in regions)},
        {"metric": "genome_build", "value": "GRCh38"},
        {"metric": "request_status", "value": "HOLD_pending_remote_tabix_smoke"},
    ]
    write_tsv(args.qc, qc_rows, ["metric", "value"])
    print(
        f"SUMMARY\tPASS\tsignals={len(leads)}\tregions={len(regions)}"
        f"\tprimary_requests={len(requests)}"
    )
    print("GATE\tHOLD\tpending_remote_tabix_smoke")


if __name__ == "__main__":
    main()
