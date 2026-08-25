#!/usr/bin/env python3
import argparse
import csv
import gzip
from collections import Counter, defaultdict
from pathlib import Path

import pysam

from importlib.machinery import SourceFileLoader


eqtl_extract = SourceFileLoader("eqtl_extract", str(Path(__file__).with_name("53_extract_eqtl_catalogue_region.py"))).load_module()


def parse_args():
    parser = argparse.ArgumentParser()
    parser.add_argument("--gwas", type=Path, required=True)
    parser.add_argument("--requests", type=Path, required=True)
    parser.add_argument("--request-id", required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--rejected", type=Path, required=True)
    parser.add_argument("--qc", type=Path, required=True)
    return parser.parse_args()


def read_gwas(path):
    opener = gzip.open if path.name.endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    by_position = defaultdict(list)
    skipped_duplicate_rows = 0
    for row in rows:
        if row["duplicate_target_allele_key"] == "true":
            skipped_duplicate_rows += 1
            continue
        by_position[(row["CHR_GRCh38"], int(row["BP_GRCh38"]))].append(row)
    return rows, by_position, skipped_duplicate_rows


def open_output(path):
    path.parent.mkdir(parents=True, exist_ok=True)
    return gzip.open(path, "wt", encoding="utf-8", newline="") if path.name.endswith(".gz") else path.open("w", encoding="utf-8", newline="")


def write_rows(path, rows, fields):
    with open_output(path) as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader(); writer.writerows(rows)


def main():
    args = parse_args()
    request = eqtl_extract.read_request(args.requests, args.request_id)
    header = eqtl_extract.read_remote_header(request["primary_data_url"])
    gwas_rows, gwas_by_position, skipped_duplicate_gwas_rows = read_gwas(args.gwas)
    chromosome = request["chromosome_grch38"]
    start, stop = int(request["region_start_grch38"]), int(request["region_stop_grch38"])
    tabix = pysam.TabixFile(request["primary_data_url"])
    qtl_rows = []
    counts = Counter()
    alleles_by_position = defaultdict(set)
    seen_without_rsid = set()
    for line in tabix.fetch(chromosome, start - 1, stop):
        counts["qtl_remote_rows"] += 1
        fields = line.split("\t")
        if len(fields) != len(header):
            counts["qtl_malformed"] += 1; continue
        row = dict(zip(header, fields))
        try:
            position = int(row["position"])
        except ValueError:
            counts["qtl_malformed"] += 1; continue
        if row["chromosome"] != chromosome or not start <= position <= stop:
            counts["qtl_coordinate_mismatch"] += 1; continue
        expected_variant = f"chr{chromosome}_{position}_{row['ref']}_{row['alt']}"
        if row["variant"] != expected_variant:
            counts["qtl_variant_id_mismatch"] += 1; continue
        if (chromosome, position) not in gwas_by_position:
            continue
        counts["qtl_rows_at_gwas_positions"] += 1
        key_no_rsid = tuple(row[column] for column in header if column != "rsid")
        if key_no_rsid in seen_without_rsid:
            counts["qtl_duplicate_rsid_rows"] += 1; continue
        seen_without_rsid.add(key_no_rsid)
        alleles_by_position[position].add((row["ref"], row["alt"]))
        qtl_rows.append(row)
    tabix.close()
    multiallelic_positions = {position for position, alleles in alleles_by_position.items() if len(alleles) > 1}
    output, rejected = [], []
    for qtl in qtl_rows:
        position = int(qtl["position"])
        if position in multiallelic_positions:
            counts["qtl_multiallelic_rows"] += 1; continue
        for gwas in gwas_by_position[(chromosome, position)]:
            a1, a2, ref, alt = gwas["A1_GRCh38"], gwas["A2_GRCh38"], qtl["ref"], qtl["alt"]
            if (a1, a2) == (alt, ref):
                orientation, beta_alt = "A1_equals_QTL_ALT", float(gwas["BETA_A1"])
            elif (a1, a2) == (ref, alt):
                orientation, beta_alt = "A1_equals_QTL_REF_beta_flipped", -float(gwas["BETA_A1"])
            else:
                counts["allele_mismatch_rows"] += 1
                rejected.append({"SNP": gwas["SNP"], "position": position, "gwas_a1": a1, "gwas_a2": a2, "qtl_ref": ref, "qtl_alt": alt, "gene_id": qtl["gene_id"], "reason": "allele_mismatch"})
                continue
            output.append({
                "request_id": args.request_id, "dataset_id": request["dataset_id"], "region_id": request["qtl_region_id"],
                "chromosome": chromosome, "position": position, "variant": qtl["variant"], "rsid_qtl": qtl["rsid"],
                "snp_gwas": gwas["SNP"], "ref": ref, "alt_effect_allele": alt,
                "gwas_beta_alt": f"{beta_alt:.12g}", "gwas_se": gwas["SE"], "gwas_p": gwas["P"], "gwas_maf": gwas["MAF"],
                "gwas_orientation": orientation, "qtl_beta_alt": qtl["beta"], "qtl_se": qtl["se"], "qtl_p": qtl["pvalue"],
                "qtl_maf": qtl["maf"], "qtl_an": qtl["an"], "molecular_trait_id": qtl["molecular_trait_id"],
                "gene_id": qtl["gene_id"], "molecular_trait_object_id": qtl["molecular_trait_object_id"],
            })
            counts["harmonized_rows"] += 1
    if not output:
        raise SystemExit("No harmonized GWAS-QTL rows")
    write_rows(args.output, output, list(output[0]))
    write_rows(args.rejected, rejected, ["SNP", "position", "gwas_a1", "gwas_a2", "qtl_ref", "qtl_alt", "gene_id", "reason"])
    unique_variants = len({row["variant"] for row in output})
    unique_genes = len({row["gene_id"] for row in output})
    mismatch_denominator = counts["harmonized_rows"] + counts["allele_mismatch_rows"]
    mismatch_fraction = counts["allele_mismatch_rows"] / mismatch_denominator if mismatch_denominator else 0
    qc = [
        ("request_id", args.request_id), ("region", f"{chromosome}:{start}-{stop}"),
        ("gwas_mapped_rows", len(gwas_rows)), ("qtl_remote_rows", counts["qtl_remote_rows"]),
        ("gwas_duplicate_target_rows_skipped", skipped_duplicate_gwas_rows),
        ("qtl_malformed_rows", counts["qtl_malformed"]),
        ("qtl_coordinate_mismatch_rows", counts["qtl_coordinate_mismatch"]),
        ("qtl_variant_id_mismatch_rows", counts["qtl_variant_id_mismatch"]),
        ("qtl_rows_at_gwas_positions", counts["qtl_rows_at_gwas_positions"]),
        ("qtl_duplicate_rsid_rows", counts["qtl_duplicate_rsid_rows"]),
        ("qtl_multiallelic_positions", len(multiallelic_positions)),
        ("allele_mismatch_rows", counts["allele_mismatch_rows"]),
        ("allele_mismatch_fraction", f"{mismatch_fraction:.12g}"),
        ("harmonized_rows", counts["harmonized_rows"]), ("harmonized_unique_variants", unique_variants),
        ("harmonized_unique_genes", unique_genes), ("status", "PASS_full_region_harmonization"),
    ]
    write_rows(args.qc, [{"metric": key, "value": value} for key, value in qc], ["metric", "value"])
    print(f"SUMMARY\tPASS\tharmonized_rows={len(output)}\tvariants={unique_variants}\tgenes={unique_genes}")


if __name__ == "__main__":
    main()
