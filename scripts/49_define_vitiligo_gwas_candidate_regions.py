#!/usr/bin/env python3
import argparse
import csv
import gzip
from collections import Counter
from pathlib import Path


GWS_THRESHOLD = 5e-8
MHC_CHROMOSOME = 6
MHC_START = 25_000_000
MHC_STOP = 34_000_000


def parse_args():
    parser = argparse.ArgumentParser(
        description="Build distance-based non-MHC vitiligo GWAS candidate regions."
    )
    parser.add_argument("--gwas", type=Path, required=True)
    parser.add_argument("--regions", type=Path, required=True)
    parser.add_argument("--leads", type=Path, required=True)
    parser.add_argument("--qc", type=Path, required=True)
    parser.add_argument("--threshold", type=float, default=GWS_THRESHOLD)
    parser.add_argument("--merge-distance", type=int, default=1_000_000)
    parser.add_argument("--flank", type=int, default=1_000_000)
    return parser.parse_args()


def read_significant_variants(path, threshold):
    variants = []
    counts = Counter()
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            counts["all_variants"] += 1
            try:
                chromosome = int(row["CHR"])
                position = int(row["BP"])
                p_value = float(row["P"])
            except (KeyError, TypeError, ValueError):
                counts["malformed"] += 1
                continue
            if p_value >= threshold:
                continue
            counts["gws_variants"] += 1
            if chromosome == MHC_CHROMOSOME and MHC_START <= position <= MHC_STOP:
                counts["extended_mhc_variants"] += 1
                continue
            counts["non_mhc_gws_variants"] += 1
            variants.append(
                {
                    "CHR": chromosome,
                    "BP": position,
                    "SNP": row["SNP"],
                    "A1": row["A1"],
                    "A2": row["A2"],
                    "MAF": row["MAF"],
                    "BETA": row["BETA"],
                    "SE": row["SE"],
                    "P": p_value,
                }
            )
    variants.sort(key=lambda row: (row["CHR"], row["BP"], row["P"]))
    return variants, counts


def cluster_variants(variants, merge_distance, flank):
    clusters = []
    for variant in variants:
        if (
            not clusters
            or clusters[-1]["chromosome"] != variant["CHR"]
            or variant["BP"] - clusters[-1]["last_significant_bp"] > merge_distance
        ):
            clusters.append(
                {
                    "chromosome": variant["CHR"],
                    "first_significant_bp": variant["BP"],
                    "last_significant_bp": variant["BP"],
                    "variants": [variant],
                }
            )
        else:
            clusters[-1]["last_significant_bp"] = variant["BP"]
            clusters[-1]["variants"].append(variant)

    regions = []
    for index, cluster in enumerate(clusters, start=1):
        lead = min(cluster["variants"], key=lambda row: row["P"])
        regions.append(
            {
                "candidate_region_id": f"VIT_GWS_{index:03d}",
                "chromosome": cluster["chromosome"],
                "region_start_grch37": max(1, cluster["first_significant_bp"] - flank),
                "region_stop_grch37": cluster["last_significant_bp"] + flank,
                "first_significant_bp_grch37": cluster["first_significant_bp"],
                "last_significant_bp_grch37": cluster["last_significant_bp"],
                "n_gws_significant_variants": len(cluster["variants"]),
                "lead_snp": lead["SNP"],
                "lead_bp_grch37": lead["BP"],
                "lead_a1": lead["A1"],
                "lead_a2": lead["A2"],
                "lead_maf": lead["MAF"],
                "lead_beta": lead["BETA"],
                "lead_se": lead["SE"],
                "lead_p": f"{lead['P']:.12g}",
                "selection_method": (
                    f"P<{GWS_THRESHOLD:g}; non-MHC; significant-SNP gap <="
                    f"{merge_distance}; flank={flank}"
                ),
                "freeze_status": "candidate_pending_ld_clumping",
            }
        )
    return regions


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
    variants, counts = read_significant_variants(args.gwas, args.threshold)
    if not variants:
        raise SystemExit("No non-MHC genome-wide significant variants found")
    regions = cluster_variants(variants, args.merge_distance, args.flank)
    region_fields = list(regions[0])
    write_tsv(args.regions, regions, region_fields)

    leads = [
        {
            "candidate_region_id": row["candidate_region_id"],
            "SNP": row["lead_snp"],
            "CHR": row["chromosome"],
            "BP_GRCh37": row["lead_bp_grch37"],
            "A1": row["lead_a1"],
            "A2": row["lead_a2"],
            "MAF": row["lead_maf"],
            "BETA": row["lead_beta"],
            "SE": row["lead_se"],
            "P": row["lead_p"],
            "freeze_status": row["freeze_status"],
        }
        for row in regions
    ]
    write_tsv(args.leads, leads, list(leads[0]))

    qc_rows = [
        {"metric": "gwas_path", "value": str(args.gwas)},
        {"metric": "genome_build", "value": "GRCh37"},
        {"metric": "gws_threshold", "value": args.threshold},
        {"metric": "extended_mhc_excluded", "value": "chr6:25000000-34000000"},
        {"metric": "merge_distance_bp", "value": args.merge_distance},
        {"metric": "region_flank_bp", "value": args.flank},
        {"metric": "all_variants", "value": counts["all_variants"]},
        {"metric": "gws_variants", "value": counts["gws_variants"]},
        {"metric": "extended_mhc_gws_variants", "value": counts["extended_mhc_variants"]},
        {"metric": "non_mhc_gws_variants", "value": counts["non_mhc_gws_variants"]},
        {"metric": "distance_based_candidate_regions", "value": len(regions)},
        {"metric": "freeze_status", "value": "HOLD_pending_LD_clumping"},
    ]
    write_tsv(args.qc, qc_rows, ["metric", "value"])
    print(
        "SUMMARY\tPASS"
        f"\tnon_mhc_gws_variants={counts['non_mhc_gws_variants']}"
        f"\tcandidate_regions={len(regions)}"
    )
    print("GATE\tHOLD\tpending_LD_clumping")


if __name__ == "__main__":
    main()
