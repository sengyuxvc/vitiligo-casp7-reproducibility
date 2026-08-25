#!/usr/bin/env python3
import argparse
import csv
import gzip
import hashlib
from collections import Counter, defaultdict
from pathlib import Path

import pysam


EXPECTED_COLUMNS = [
    "molecular_trait_id",
    "chromosome",
    "position",
    "ref",
    "alt",
    "variant",
    "ma_samples",
    "maf",
    "pvalue",
    "beta",
    "se",
    "type",
    "ac",
    "an",
    "r2",
    "molecular_trait_object_id",
    "gene_id",
    "median_tpm",
    "rsid",
]


def parse_args():
    parser = argparse.ArgumentParser(
        description="Extract one locked GRCh38 eQTL Catalogue regional request."
    )
    parser.add_argument("--requests", type=Path, required=True)
    parser.add_argument("--request-id", required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--qc", type=Path, required=True)
    parser.add_argument("--override-start", type=int)
    parser.add_argument("--override-stop", type=int)
    parser.add_argument("--max-rows", type=int)
    return parser.parse_args()


def read_request(path, request_id):
    with path.open(encoding="utf-8", newline="") as handle:
        matches = [
            row
            for row in csv.DictReader(handle, delimiter="\t")
            if row["request_id"] == request_id
        ]
    if len(matches) != 1:
        raise SystemExit(
            f"Expected exactly one request for {request_id}, observed {len(matches)}"
        )
    return matches[0]


def read_remote_header(url):
    with pysam.BGZFile(url, "rb") as handle:
        header = handle.readline().decode("utf-8").rstrip("\r\n").split("\t")
    if header != EXPECTED_COLUMNS:
        raise SystemExit(
            "Remote schema mismatch: " + "|".join(header)
        )
    return header


def open_output(path):
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.name.endswith(".gz"):
        return gzip.open(path, "wt", encoding="utf-8", newline="")
    return path.open("w", encoding="utf-8", newline="")


def sha256(path):
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def write_qc(path, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["metric", "value"])
        writer.writerows(rows)


def main():
    args = parse_args()
    request = read_request(args.requests, args.request_id)
    chromosome = request["chromosome_grch38"]
    locked_start = int(request["region_start_grch38"])
    locked_stop = int(request["region_stop_grch38"])
    start = args.override_start if args.override_start is not None else locked_start
    stop = args.override_stop if args.override_stop is not None else locked_stop
    if start < locked_start or stop > locked_stop or start > stop:
        raise SystemExit("Requested override must remain within the locked region")

    url = request["primary_data_url"]
    header = read_remote_header(url)
    tabix = pysam.TabixFile(url)
    if chromosome not in tabix.contigs:
        tabix.close()
        raise SystemExit(f"Chromosome {chromosome} is absent from remote index")

    counters = Counter()
    variant_to_alleles = defaultdict(set)
    variant_trait_without_rsid = Counter()
    output_rows = []
    for line in tabix.fetch(chromosome, start - 1, stop):
        fields = line.split("\t")
        counters["remote_rows"] += 1
        if len(fields) != len(header):
            counters["malformed_rows"] += 1
            continue
        row = dict(zip(header, fields))
        try:
            row_position = int(row["position"])
        except ValueError:
            counters["malformed_rows"] += 1
            continue
        if row["chromosome"] != chromosome or not start <= row_position <= stop:
            counters["coordinate_mismatch_rows"] += 1
            continue
        expected_variant = f"chr{chromosome}_{row_position}_{row['ref']}_{row['alt']}"
        if row["variant"] != expected_variant:
            counters["variant_id_mismatch_rows"] += 1
            continue
        variant_to_alleles[(row["chromosome"], row["position"])].add(
            (row["ref"], row["alt"])
        )
        variant_trait_without_rsid[
            (
                row["variant"],
                row["molecular_trait_id"],
                row["beta"],
                row["se"],
                row["pvalue"],
            )
        ] += 1
        output_rows.append(row)
        if args.max_rows is not None and len(output_rows) >= args.max_rows:
            counters["stopped_at_max_rows"] = 1
            break
    tabix.close()

    if not output_rows:
        raise SystemExit("Remote extraction returned no valid rows")
    multiallelic_positions = sum(
        len(alleles) > 1 for alleles in variant_to_alleles.values()
    )
    duplicate_rsid_rows = sum(
        count - 1 for count in variant_trait_without_rsid.values() if count > 1
    )

    with open_output(args.output) as handle:
        writer = csv.DictWriter(
            handle, fieldnames=header, delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(output_rows)

    output_hash = sha256(args.output)
    qc_rows = [
        ("request_id", args.request_id),
        ("dataset_id", request["dataset_id"]),
        ("panel_id", request["panel_id"]),
        ("source_url", url),
        ("genome_build", "GRCh38"),
        ("locked_region", f"{chromosome}:{locked_start}-{locked_stop}"),
        ("extracted_region", f"{chromosome}:{start}-{stop}"),
        ("schema_columns", len(header)),
        ("schema_matches_official_r7", "true"),
        ("remote_rows", counters["remote_rows"]),
        ("valid_rows_written", len(output_rows)),
        ("malformed_rows", counters["malformed_rows"]),
        ("coordinate_mismatch_rows", counters["coordinate_mismatch_rows"]),
        ("variant_id_mismatch_rows", counters["variant_id_mismatch_rows"]),
        ("unique_variant_ids", len({row["variant"] for row in output_rows})),
        ("unique_molecular_traits", len({row["molecular_trait_id"] for row in output_rows})),
        ("multiallelic_positions", multiallelic_positions),
        ("duplicate_rsid_rows", duplicate_rsid_rows),
        ("stopped_at_max_rows", bool(counters["stopped_at_max_rows"])),
        ("output_sha256", output_hash),
        ("status", "PASS_remote_tabix_extraction"),
    ]
    write_qc(args.qc, qc_rows)
    print(
        f"SUMMARY\tPASS\trequest={args.request_id}\trows={len(output_rows)}"
        f"\ttraits={len({row['molecular_trait_id'] for row in output_rows})}"
    )
    print(f"OUTPUT\t{args.output}\tsha256={output_hash}")


if __name__ == "__main__":
    main()
