#!/usr/bin/env python3
import argparse
import csv
from collections import Counter
from pathlib import Path


VALID_DIRECTIONS = {"up", "down"}
MINIMUM_GENES = 3


def read_rows(path):
    with path.open(encoding="utf-8") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def audit(rows):
    eligible = []
    rejected = []
    for row in rows:
        reasons = []
        if row["provisional_tier"] != "T1_locked":
            reasons.append("tier_not_locked")
        if row["score_eligible"] != "yes":
            reasons.append("score_eligible_not_yes")
        if not row["gene_symbol"]:
            reasons.append("gene_symbol_missing")
        if row["risk_expression_direction"] not in VALID_DIRECTIONS:
            reasons.append("risk_expression_direction_unresolved")
        if row["locus_class"] != "非MHC":
            reasons.append("not_non_MHC")
        if row["verification_flag"]:
            reasons.append("verification_pending")
        if reasons:
            rejected.append((row["record_id"], row["candidate_unit"], ";".join(reasons)))
        else:
            eligible.append(row)
    unique_symbols = sorted({row["gene_symbol"] for row in eligible})
    gate = "GO" if len(unique_symbols) >= MINIMUM_GENES else "HOLD"
    return gate, unique_symbols, rejected


def write_summary(path, rows, gate, symbols, rejected):
    tier_counts = Counter(row["provisional_tier"] for row in rows)
    with path.open("w", newline="", encoding="utf-8") as handle:
        fields = ["metric", "value", "interpretation"]
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerow({"metric": "gate", "value": gate, "interpretation": "GO requires at least 3 unique direction-resolved non-MHC T1_locked genes"})
        writer.writerow({"metric": "eligible_unique_genes", "value": len(symbols), "interpretation": ",".join(symbols) if symbols else "none"})
        writer.writerow({"metric": "minimum_required_genes", "value": MINIMUM_GENES, "interpretation": "prespecified"})
        writer.writerow({"metric": "candidate_records", "value": len(rows), "interpretation": "all evidence levels"})
        writer.writerow({"metric": "records_with_verify_flag", "value": sum(bool(row["verification_flag"]) for row in rows), "interpretation": "must not enter primary score"})
        for tier, count in sorted(tier_counts.items()):
            writer.writerow({"metric": f"tier_count:{tier}", "value": count, "interpretation": "provisional evidence ledger"})
        writer.writerow({"metric": "rejected_records", "value": len(rejected), "interpretation": "see rejection audit"})


def write_rejections(path, rejected):
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["record_id", "candidate_unit", "rejection_reasons"])
        writer.writerows(rejected)


def main():
    project_root = Path(__file__).resolve().parents[1]
    parser = argparse.ArgumentParser(description="Audit the prespecified genetic-anchor gate.")
    parser.add_argument("--ledger", type=Path, default=project_root / "config" / "vitiligo_genetic_anchor_candidates.tsv")
    parser.add_argument("--output-dir", type=Path, default=project_root / "results" / "genetic_anchor")
    args = parser.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    rows = read_rows(args.ledger)
    gate, symbols, rejected = audit(rows)
    write_summary(args.output_dir / "tier1_gate_summary.tsv", rows, gate, symbols, rejected)
    write_rejections(args.output_dir / "tier1_gate_rejections.tsv", rejected)
    print(f"gate={gate}; eligible_unique_genes={len(symbols)}; minimum={MINIMUM_GENES}")


if __name__ == "__main__":
    main()
