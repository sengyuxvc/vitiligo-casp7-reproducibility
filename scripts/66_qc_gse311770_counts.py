#!/usr/bin/env python3
import argparse
import csv
import gzip
import hashlib
import math
import statistics
from collections import Counter, defaultdict
from pathlib import Path


LOCKED_GENES = {
    "ENSG00000165806": ("CASP7", "up"),
    "ENSG00000101440": ("ASIP", "down"),
    "ENSG00000232912": ("RERE-AS1", "down"),
    "ENSG00000026297": ("RNASET2", "down"),
    "ENSG00000149212": ("SESN3", "down"),
}
REQUIRED_STATES = {"patient_healthy_nonlesional", "perilesional", "lesional"}


def parse_args():
    root = Path(__file__).resolve().parents[1]
    parser = argparse.ArgumentParser()
    parser.add_argument("--project-root", type=Path, default=root)
    return parser.parse_args()


def read_tsv(path):
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path, rows, fields):
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_suffix(path.suffix + ".tmp")
    with temporary.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    temporary.replace(path)


def digest(path):
    value = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            value.update(block)
    return value.hexdigest()


def library_name(raw_description):
    prefix = "Library name: "
    if not raw_description.startswith(prefix):
        raise ValueError(f"Cannot parse library name: {raw_description}")
    return raw_description[len(prefix):]


def percentile(values, proportion):
    ordered = sorted(values)
    index = (len(ordered) - 1) * proportion
    lower = math.floor(index)
    upper = math.ceil(index)
    if lower == upper:
        return ordered[lower]
    return ordered[lower] * (upper - index) + ordered[upper] * (index - lower)


def main():
    args = parse_args()
    root = args.project_root.resolve()
    counts_path = root / "data/raw/geo/GSE311770/GSE311770_all_samples_rsem_gene_counts.tsv.gz"
    metadata = [
        row for row in read_tsv(root / "data/metadata/vitiligo_prelesional_field_samples.tsv")
        if row["gse_accession"] == "GSE311770"
    ]
    metadata_by_library = {library_name(row["raw_description"]): row for row in metadata}
    output_dir = root / "results/expression/GSE311770/qc"

    with gzip.open(counts_path, "rt", encoding="utf-8", newline="") as handle:
        reader = csv.reader(handle, delimiter="\t")
        header = next(reader)
        sample_columns = header[1:]
        if len(sample_columns) != len(set(sample_columns)):
            raise RuntimeError("Duplicate sample columns in count matrix")
        missing_metadata = sorted(set(sample_columns).difference(metadata_by_library))
        missing_counts = sorted(set(metadata_by_library).difference(sample_columns))
        if missing_metadata or missing_counts:
            raise RuntimeError(f"Sample mapping mismatch: metadata_missing={missing_metadata}; counts_missing={missing_counts}")

        library_sizes = [0] * len(sample_columns)
        locked_counts = {}
        genes_seen = set()
        duplicate_genes = 0
        non_integer_values = 0
        negative_values = 0
        gene_rows = 0
        for fields in reader:
            if len(fields) != len(header):
                raise RuntimeError(f"Malformed count row {gene_rows + 2}: expected {len(header)}, found {len(fields)}")
            gene_id = fields[0].split(".")[0]
            if gene_id in genes_seen:
                duplicate_genes += 1
            genes_seen.add(gene_id)
            values = []
            for value in fields[1:]:
                number = float(value)
                if number < 0:
                    negative_values += 1
                if not number.is_integer():
                    non_integer_values += 1
                values.append(int(number))
            library_sizes = [total + value for total, value in zip(library_sizes, values)]
            if gene_id in LOCKED_GENES:
                locked_counts[gene_id] = values
            gene_rows += 1

    if set(locked_counts) != set(LOCKED_GENES):
        raise RuntimeError(f"Locked gene coverage mismatch: found {sorted(locked_counts)}")

    groups = defaultdict(list)
    for library in sample_columns:
        row = metadata_by_library[library]
        if row["subject_id"].startswith("VP-"):
            groups[row["sampling_set_id"]].append((library, row))
    eligible_sets = []
    for sampling_set, rows in groups.items():
        states = Counter(row["lesion_state"] for _, row in rows)
        has_flag = any(row["verification_flag"] for _, row in rows)
        if set(states) == REQUIRED_STATES and all(states[state] == 1 for state in REQUIRED_STATES) and not has_flag:
            eligible_sets.append(sampling_set)
    eligible_sets.sort()
    if len(eligible_sets) != 22:
        raise RuntimeError(f"Expected 22 unambiguous triplets, found {len(eligible_sets)}")

    mapping_rows = []
    primary_indices = []
    for index, library in enumerate(sample_columns):
        row = metadata_by_library[library]
        included = row["sampling_set_id"] in eligible_sets and row["lesion_state"] in REQUIRED_STATES
        if included:
            primary_indices.append(index)
        mapping_rows.append({
            "matrix_column_index_1based": index + 2,
            "library_name": library,
            "gsm_accession": row["gsm_accession"],
            "subject_id": row["subject_id"],
            "sampling_set_id": row["sampling_set_id"],
            "lesion_state": row["lesion_state"],
            "ordinal_state": {"patient_healthy_nonlesional": 0, "perilesional": 1, "lesional": 2}.get(row["lesion_state"], "NA"),
            "primary_triplet_included": "yes" if included else "no",
            "verification_flag": row["verification_flag"],
            "library_size": library_sizes[index],
        })
    if len(primary_indices) != 66:
        raise RuntimeError(f"Expected 66 primary samples, found {len(primary_indices)}")
    write_tsv(output_dir / "sample_mapping.tsv", mapping_rows, list(mapping_rows[0]))

    coverage_rows = []
    for gene_id, (symbol, direction) in LOCKED_GENES.items():
        all_values = locked_counts[gene_id]
        primary_values = [all_values[index] for index in primary_indices]
        coverage_rows.append({
            "gene_id": gene_id,
            "gene_symbol": symbol,
            "risk_expression_direction": direction,
            "all_samples": len(all_values),
            "all_nonzero": sum(value > 0 for value in all_values),
            "primary_samples": len(primary_values),
            "primary_nonzero": sum(value > 0 for value in primary_values),
            "primary_count_ge_10": sum(value >= 10 for value in primary_values),
            "primary_median_raw_count": f"{statistics.median(primary_values):.6g}",
            "technical_coverage_pass": "yes" if sum(value >= 10 for value in primary_values) >= 33 else "no",
        })
    write_tsv(output_dir / "locked_gene_coverage.tsv", coverage_rows, list(coverage_rows[0]))

    qc_rows = [
        {"metric": "source_file", "value": str(counts_path.relative_to(root)), "interpretation": "official GEO supplementary count matrix"},
        {"metric": "source_sha256", "value": digest(counts_path), "interpretation": "content checksum"},
        {"metric": "gene_rows", "value": gene_rows, "interpretation": "matrix genes"},
        {"metric": "sample_columns", "value": len(sample_columns), "interpretation": "expected 105"},
        {"metric": "metadata_rows", "value": len(metadata), "interpretation": "expected 105"},
        {"metric": "sample_mapping", "value": "PASS", "interpretation": "exact library-name bijection"},
        {"metric": "duplicate_gene_ids", "value": duplicate_genes, "interpretation": "expected 0"},
        {"metric": "negative_values", "value": negative_values, "interpretation": "expected 0"},
        {"metric": "non_integer_values", "value": non_integer_values, "interpretation": "expected 0 for count input"},
        {"metric": "unambiguous_primary_triplets", "value": len(eligible_sets), "interpretation": ";".join(eligible_sets)},
        {"metric": "primary_samples", "value": len(primary_indices), "interpretation": "22 patients x 3 states"},
        {"metric": "library_size_min", "value": min(library_sizes), "interpretation": "blind all-sample QC"},
        {"metric": "library_size_p25", "value": f"{percentile(library_sizes, 0.25):.6g}", "interpretation": "blind all-sample QC"},
        {"metric": "library_size_median", "value": f"{statistics.median(library_sizes):.6g}", "interpretation": "blind all-sample QC"},
        {"metric": "library_size_p75", "value": f"{percentile(library_sizes, 0.75):.6g}", "interpretation": "blind all-sample QC"},
        {"metric": "library_size_max", "value": max(library_sizes), "interpretation": "blind all-sample QC"},
        {"metric": "locked_genes_found", "value": len(locked_counts), "interpretation": "expected 5"},
        {"metric": "locked_genes_technical_coverage_pass", "value": sum(row["technical_coverage_pass"] == "yes" for row in coverage_rows), "interpretation": "count >=10 in at least half of 66 primary samples"},
    ]
    write_tsv(output_dir / "counts_qc_summary.tsv", qc_rows, list(qc_rows[0]))
    print(f"SUMMARY\tgenes={gene_rows}\tsamples={len(sample_columns)}\ttriplets={len(eligible_sets)}\tlocked_coverage_pass={sum(row['technical_coverage_pass'] == 'yes' for row in coverage_rows)}")


if __name__ == "__main__":
    main()
