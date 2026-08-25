#!/usr/bin/env python3
import argparse
import csv
import gzip
from collections import Counter
from pathlib import Path

from pyliftover import LiftOver


COMPLEMENT = {"A": "T", "T": "A", "C": "G", "G": "C"}
PALINDROMIC = {frozenset(("A", "T")), frozenset(("C", "G"))}


def parse_args():
    parser = argparse.ArgumentParser()
    parser.add_argument("--gwas", type=Path, required=True)
    parser.add_argument("--leads", type=Path, required=True)
    parser.add_argument("--regions", type=Path, required=True)
    parser.add_argument("--region-id", required=True)
    parser.add_argument("--chain", type=Path, required=True)
    parser.add_argument("--mapped", type=Path, required=True)
    parser.add_argument("--rejected", type=Path, required=True)
    parser.add_argument("--qc", type=Path, required=True)
    return parser.parse_args()


def read_tsv(path):
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def open_output(path):
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.name.endswith(".gz"):
        return gzip.open(path, "wt", encoding="utf-8", newline="")
    return path.open("w", encoding="utf-8", newline="")


def write_tsv(path, rows, fields):
    with open_output(path) as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def main():
    args = parse_args()
    regions = [row for row in read_tsv(args.regions) if row["qtl_region_id"] == args.region_id]
    if len(regions) != 1:
        raise SystemExit(f"Expected one region, observed {len(regions)}")
    region = regions[0]
    signal_ids = set(region["signal_ids"].split(";"))
    leads = [row for row in read_tsv(args.leads) if row["signal_id"] in signal_ids]
    if len(leads) != len(signal_ids):
        raise SystemExit("Not all region signals were found in lead table")
    chromosomes = {int(row["chromosome"]) for row in leads}
    if len(chromosomes) != 1:
        raise SystemExit("Region signals span multiple source chromosomes")
    chromosome = chromosomes.pop()
    source_start = min(int(row["region_start_grch37"]) for row in leads)
    source_stop = max(int(row["region_stop_grch37"]) for row in leads)
    target_start = int(region["region_start_grch38"])
    target_stop = int(region["region_stop_grch38"])
    converter = LiftOver(str(args.chain))
    counts = Counter()
    mapped = []
    rejected = []

    with gzip.open(args.gwas, "rt", encoding="utf-8", errors="replace") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if int(row["CHR"]) != chromosome:
                continue
            source_position = int(row["BP"])
            if not source_start <= source_position <= source_stop:
                continue
            counts["regional_input"] += 1
            a1, a2 = row["A1"].upper(), row["A2"].upper()
            if a1 not in COMPLEMENT or a2 not in COMPLEMENT:
                counts["unsupported_non_acgt"] += 1
                rejected.append({"SNP": row["SNP"], "BP_GRCh37": source_position, "reason": "unsupported_non_acgt"})
                continue
            if frozenset((a1, a2)) in PALINDROMIC:
                counts["palindromic_without_eaf"] += 1
                rejected.append({"SNP": row["SNP"], "BP_GRCh37": source_position, "reason": "palindromic_without_eaf"})
                continue
            mappings = converter.convert_coordinate(f"chr{chromosome}", source_position - 1)
            canonical = [m for m in mappings if m[0] == f"chr{chromosome}"]
            if len(canonical) != 1:
                counts["unmapped_or_ambiguous"] += 1
                rejected.append({"SNP": row["SNP"], "BP_GRCh37": source_position, "reason": "unmapped_or_ambiguous"})
                continue
            target_chr, target_zero, strand, chain_score = canonical[0]
            target_position = int(target_zero) + 1
            if not target_start <= target_position <= target_stop:
                counts["mapped_outside_locked_target"] += 1
                rejected.append({"SNP": row["SNP"], "BP_GRCh37": source_position, "reason": "mapped_outside_locked_target"})
                continue
            target_a1 = COMPLEMENT[a1] if strand == "-" else a1
            target_a2 = COMPLEMENT[a2] if strand == "-" else a2
            mapped.append({
                "SNP": row["SNP"].lower(), "CHR_GRCh37": chromosome, "BP_GRCh37": source_position,
                "A1_GRCh37": a1, "A2_GRCh37": a2, "MAF": row["MAF"], "BETA_A1": row["BETA"],
                "SE": row["SE"], "P": row["P"], "CHR_GRCh38": target_chr.removeprefix("chr"),
                "BP_GRCh38": target_position, "A1_GRCh38": target_a1, "A2_GRCh38": target_a2,
                "liftover_strand": strand, "liftover_chain_score": chain_score,
                "region_id": args.region_id,
            })
            counts["mapped_retained"] += 1

    if not mapped:
        raise SystemExit("No regional variants survived liftover")
    target_keys = Counter((row["CHR_GRCh38"], row["BP_GRCh38"], row["A1_GRCh38"], row["A2_GRCh38"]) for row in mapped)
    duplicate_keys = {key for key, count in target_keys.items() if count > 1}
    for row in mapped:
        row["duplicate_target_allele_key"] = str((row["CHR_GRCh38"], row["BP_GRCh38"], row["A1_GRCh38"], row["A2_GRCh38"]) in duplicate_keys).lower()
    write_tsv(args.mapped, mapped, list(mapped[0]))
    write_tsv(args.rejected, rejected, ["SNP", "BP_GRCh37", "reason"])
    qc = [
        ("region_id", args.region_id), ("source_region_grch37", f"{chromosome}:{source_start}-{source_stop}"),
        ("target_region_grch38", f"{region['chromosome_grch38']}:{target_start}-{target_stop}"),
        ("regional_input", counts["regional_input"]), ("mapped_retained", counts["mapped_retained"]),
        ("unsupported_non_acgt", counts["unsupported_non_acgt"]),
        ("palindromic_without_eaf", counts["palindromic_without_eaf"]),
        ("unmapped_or_ambiguous", counts["unmapped_or_ambiguous"]),
        ("mapped_outside_locked_target", counts["mapped_outside_locked_target"]),
        ("duplicate_target_allele_keys", len(duplicate_keys)),
        ("status", "PASS_region_liftover_pending_qtl_harmonization"),
    ]
    write_tsv(args.qc, [{"metric": key, "value": value} for key, value in qc], ["metric", "value"])
    print(f"SUMMARY\tPASS\tinput={counts['regional_input']}\tmapped={counts['mapped_retained']}\trejected={len(rejected)}")


if __name__ == "__main__":
    main()
