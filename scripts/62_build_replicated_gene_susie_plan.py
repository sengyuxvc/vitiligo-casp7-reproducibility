#!/usr/bin/env python3
import argparse
import csv
from pathlib import Path


def parse_args():
    parser = argparse.ArgumentParser()
    parser.add_argument("--candidates", type=Path, required=True)
    parser.add_argument("--replication", type=Path, required=True)
    parser.add_argument("--primary-requests", type=Path, required=True)
    parser.add_argument("--replication-requests", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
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


def main():
    args = parse_args()
    candidates = read_tsv(args.candidates)
    replication = read_tsv(args.replication)
    primary_requests = {row["request_id"]: row for row in read_tsv(args.primary_requests)}
    replication_requests = {row["request_id"]: row for row in read_tsv(args.replication_requests)}

    replicated = [
        row for row in replication
        if row["replication_status"] == "REPLICATED_H4_DIRECTION_CONCORDANT"
    ]
    replicated_keys = {(row["region_id"], row["gene_id"]) for row in replicated}
    candidate_map = {
        (row["region_id"], row["gene_id"]): row for row in candidates
    }
    plan = []

    def add(role, request, candidate, input_file):
        plan.append({
            "analysis_id": f"VSUSIE{len(plan) + 1:03d}",
            "source_role": role,
            "request_id": request["request_id"],
            "region_id": candidate["region_id"],
            "gene_id": candidate["gene_id"],
            "gene_symbol": candidate["gene_symbol"],
            "study_label": request["study_label"],
            "tissue_or_cell": request["tissue_or_cell"],
            "expected_risk_expression_direction": candidate["risk_expression_direction"],
            "harmonized_input": input_file,
            "output_prefix": (
                "results/genetic_anchor/susie_qtl_sensitivity/"
                f"{candidate['gene_symbol'] or candidate['gene_id']}_{request['request_id']}"
            ),
            "analysis_status": "locked_pending_external_LD_SuSiE",
        })

    for key in sorted(replicated_keys):
        candidate = candidate_map[key]
        for request_id in candidate["supporting_request_ids"].split(";"):
            request = primary_requests[request_id]
            add(
                "primary", request, candidate,
                f"results/genetic_anchor/primary_qtl_batch/harmonized/{request_id}.tsv.gz",
            )
        for row in replicated:
            if (row["region_id"], row["gene_id"]) != key:
                continue
            request = replication_requests[row["request_id"]]
            add(
                "replication", request, candidate,
                f"results/genetic_anchor/replication_qtl_batch/harmonized/{row['request_id']}.tsv.gz",
            )

    write_tsv(args.output, plan, list(plan[0]))
    unique_genes = len({row["gene_id"] for row in plan})
    qc = [
        ("replicated_gene_region_pairs", len(replicated_keys)),
        ("unique_replicated_genes", unique_genes),
        ("susie_analysis_units", len(plan)),
        ("primary_analysis_units", sum(row["source_role"] == "primary" for row in plan)),
        ("replication_analysis_units", sum(row["source_role"] == "replication" for row in plan)),
        ("status", "PASS_replicated_gene_SuSiE_plan_locked"),
    ]
    write_tsv(
        args.qc,
        [{"metric": metric, "value": value} for metric, value in qc],
        ["metric", "value"],
    )
    print(
        f"SUMMARY\tPASS\tgenes={unique_genes}\tanalyses={len(plan)}"
        f"\tprimary={sum(row['source_role'] == 'primary' for row in plan)}"
        f"\treplication={sum(row['source_role'] == 'replication' for row in plan)}"
    )


if __name__ == "__main__":
    main()
