#!/usr/bin/env python3
import argparse
import csv
import hashlib
from pathlib import Path

from pyliftover import LiftOver


def parse_args():
    parser = argparse.ArgumentParser(
        description="Lift GRCh37 vitiligo LD lead coordinates to GRCh38."
    )
    parser.add_argument("--leads", type=Path, required=True)
    parser.add_argument("--chain", type=Path, required=True)
    parser.add_argument("--mapped", type=Path, required=True)
    parser.add_argument("--rejected", type=Path, required=True)
    parser.add_argument("--qc", type=Path, required=True)
    parser.add_argument("--flank", type=int, default=1_000_000)
    return parser.parse_args()


def sha256(path):
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def write_tsv(path, rows, fieldnames):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=fieldnames, delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(rows)


def main():
    args = parse_args()
    converter = LiftOver(str(args.chain))
    with args.leads.open(encoding="utf-8", newline="") as handle:
        leads = list(csv.DictReader(handle, delimiter="\t"))
    if not leads:
        raise SystemExit("Lead table is empty")

    mapped = []
    rejected = []
    for row in leads:
        chromosome = int(row["chromosome"])
        position_grch37 = int(row["lead_bp_grch37"])
        mappings = converter.convert_coordinate(
            f"chr{chromosome}", position_grch37 - 1
        )
        canonical = [
            mapping
            for mapping in mappings
            if mapping[0] == f"chr{chromosome}" and mapping[2] == "+"
        ]
        if len(canonical) != 1:
            rejected.append(
                {
                    "signal_id": row["signal_id"],
                    "chromosome_grch37": chromosome,
                    "lead_bp_grch37": position_grch37,
                    "lead_snp": row["lead_snp"],
                    "n_all_mappings": len(mappings),
                    "n_canonical_same_chr_plus_mappings": len(canonical),
                    "reason": "unmapped_or_ambiguous_liftover",
                }
            )
            continue
        target_chromosome, target_zero_based, strand, chain_score = canonical[0]
        position_grch38 = int(target_zero_based) + 1
        output = dict(row)
        output.update(
            {
                "chromosome_grch38": target_chromosome.removeprefix("chr"),
                "lead_bp_grch38": position_grch38,
                "liftover_strand": strand,
                "liftover_chain_score": chain_score,
                "qtl_region_start_grch38": max(1, position_grch38 - args.flank),
                "qtl_region_stop_grch38": position_grch38 + args.flank,
                "liftover_status": "mapped_unique_same_chr_plus",
                "freeze_status": "ld_clumped_build38_mapped_pending_qtl_extraction",
            }
        )
        mapped.append(output)

    if not mapped:
        raise SystemExit("No lead signals mapped to GRCh38")
    write_tsv(args.mapped, mapped, list(mapped[0]))
    rejected_fields = [
        "signal_id",
        "chromosome_grch37",
        "lead_bp_grch37",
        "lead_snp",
        "n_all_mappings",
        "n_canonical_same_chr_plus_mappings",
        "reason",
    ]
    write_tsv(args.rejected, rejected, rejected_fields)

    chain_hash = sha256(args.chain)
    qc_rows = [
        {"metric": "source_build", "value": "GRCh37"},
        {"metric": "target_build", "value": "GRCh38"},
        {"metric": "chain_path", "value": str(args.chain)},
        {"metric": "chain_sha256", "value": chain_hash},
        {"metric": "input_lead_signals", "value": len(leads)},
        {"metric": "mapped_unique_same_chr_plus", "value": len(mapped)},
        {"metric": "rejected", "value": len(rejected)},
        {"metric": "qtl_region_flank_bp", "value": args.flank},
        {
            "metric": "rs2476601_expected_grch38",
            "value": "chr1:113834946",
        },
        {
            "metric": "freeze_status",
            "value": "HOLD_pending_QTL_region_extraction",
        },
    ]
    write_tsv(args.qc, qc_rows, ["metric", "value"])

    rs2476601 = [row for row in mapped if row["lead_snp"] == "rs2476601"]
    if len(rs2476601) != 1 or int(rs2476601[0]["lead_bp_grch38"]) != 113_834_946:
        raise SystemExit("Known-coordinate validation failed for rs2476601")
    print(
        f"SUMMARY\tPASS\tinput={len(leads)}\tmapped={len(mapped)}"
        f"\trejected={len(rejected)}"
    )
    print("VALIDATION\trs2476601\tGRCh38:1:113834946")
    print("GATE\tHOLD\tpending_QTL_region_extraction")


if __name__ == "__main__":
    main()
