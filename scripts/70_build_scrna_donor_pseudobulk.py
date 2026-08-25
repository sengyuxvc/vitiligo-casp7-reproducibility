#!/usr/bin/env python3
import argparse
import csv
import gzip
import io
import tarfile
from array import array
from pathlib import Path


LOCKED_GENES = {
    "ENSG00000165806": "CASP7",
    "ENSG00000101440": "ASIP",
    "ENSG00000232912": "RERE-AS1",
    "ENSG00000026297": "RNASET2",
    "ENSG00000149212": "SESN3",
}


def parse_args():
    root = Path(__file__).resolve().parents[1]
    parser = argparse.ArgumentParser()
    parser.add_argument("--project-root", type=Path, default=root)
    return parser.parse_args()


def read_lines_gzip(path):
    with gzip.open(path, "rt", encoding="utf-8") as handle:
        return [line.rstrip("\n") for line in handle]


def parse_mtx_header(handle):
    first = handle.readline().strip()
    if not first.startswith("%%MatrixMarket matrix coordinate"):
        raise RuntimeError(f"Unsupported MatrixMarket header: {first}")
    for line in handle:
        line = line.strip()
        if line and not line.startswith("%"):
            rows, columns, entries = map(int, line.split())
            return rows, columns, entries
    raise RuntimeError("MatrixMarket dimension line is absent")


def aggregate_single_sample(matrix_path, n_genes, expected_cells):
    counts = array("q", [0]) * n_genes
    entries_seen = 0
    with gzip.open(matrix_path, "rt", encoding="utf-8") as handle:
        rows, columns, expected_entries = parse_mtx_header(handle)
        if rows != n_genes or columns != expected_cells:
            raise RuntimeError(f"Dimension mismatch for {matrix_path.name}: {rows}x{columns}")
        for line in handle:
            if not line.strip():
                continue
            row, _, value = line.split()
            counts[int(row) - 1] += int(value)
            entries_seen += 1
    if entries_seen != expected_entries:
        raise RuntimeError(f"Entry mismatch for {matrix_path.name}: {entries_seen} != {expected_entries}")
    return counts, expected_entries


def read_feature_rows(path):
    rows = []
    for line in read_lines_gzip(path):
        fields = line.split("\t")
        if len(fields) < 2:
            raise RuntimeError(f"Malformed feature row in {path.name}")
        rows.append((fields[0].split(".")[0], fields[1]))
    return rows


def build_gse298871(root):
    source = root / "data/raw/geo/GSE298871/paired_matrices"
    matrices = sorted(source.glob("*_matrix.mtx.gz"))
    if len(matrices) != 10:
        raise RuntimeError(f"Expected 10 GSE298871 matrices, found {len(matrices)}")
    features = None
    sample_counts = []
    metadata = []
    qc = []
    for matrix_path in matrices:
        stem = matrix_path.name.removesuffix("_matrix.mtx.gz")
        feature_path = source / f"{stem}_features.tsv.gz"
        barcode_path = source / f"{stem}_barcodes.tsv.gz"
        current_features = read_feature_rows(feature_path)
        if features is None:
            features = current_features
        elif current_features != features:
            raise RuntimeError(f"Feature ordering differs for {stem}")
        barcodes = read_lines_gzip(barcode_path)
        counts, entries = aggregate_single_sample(matrix_path, len(features), len(barcodes))
        sample_label = stem.split("_", 1)[1]
        donor = sample_label.rsplit("_", 1)[0]
        state_token = sample_label.rsplit("_", 1)[1]
        state = {"LS": "lesional", "NL": "nonlesional"}.get(state_token)
        if state is None:
            raise RuntimeError(f"Unexpected GSE298871 state: {sample_label}")
        sample_counts.append((sample_label, counts))
        metadata.append({
            "dataset": "GSE298871",
            "sample_id": sample_label,
            "donor_id": donor,
            "lesion_state": state,
            "paired_primary": "yes",
            "n_cells": len(barcodes),
            "library_size": sum(counts),
        })
        qc.append({
            "dataset": "GSE298871", "sample_id": sample_label,
            "genes": len(features), "cells": len(barcodes),
            "matrix_nonzero_entries": entries, "library_size": sum(counts),
        })
    donors = {}
    for row in metadata:
        donors.setdefault(row["donor_id"], set()).add(row["lesion_state"])
    if len(donors) != 5 or any(states != {"lesional", "nonlesional"} for states in donors.values()):
        raise RuntimeError(f"GSE298871 is not five complete pairs: {donors}")
    return features, sample_counts, metadata, qc


def member_by_suffix(archive, suffix):
    members = [member for member in archive.getmembers() if member.isfile() and member.name.endswith(suffix)]
    if len(members) != 1:
        raise RuntimeError(f"Expected one *{suffix} member, found {[item.name for item in members]}")
    return members[0]


def text_member(archive, member):
    raw = archive.extractfile(member)
    if raw is None:
        raise RuntimeError(f"Cannot extract {member.name}")
    return io.TextIOWrapper(raw, encoding="utf-8")


def build_gse203262(root):
    source = root / "data/raw/geo/GSE203262/processed_archives"
    archives = sorted(source.glob("GSE203262_Pt*_processed.tar.gz"))
    if len(archives) != 6:
        raise RuntimeError(f"Expected 6 GSE203262 archives, found {len(archives)}")
    features = None
    sample_counts = []
    metadata = []
    qc = []
    for archive_path in archives:
        donor = archive_path.name.split("_")[1]
        with tarfile.open(archive_path, "r:gz") as archive:
            genes_member = member_by_suffix(archive, "genes.tsv")
            barcodes_member = member_by_suffix(archive, "barcodes.tsv")
            matrix_member = member_by_suffix(archive, "matrix.mtx")
            with text_member(archive, genes_member) as handle:
                current_features = []
                for line in handle:
                    fields = line.rstrip("\n").split("\t")
                    current_features.append((fields[0].split(".")[0], fields[1]))
            if features is None:
                features = current_features
            elif current_features != features:
                raise RuntimeError(f"Feature ordering differs for {donor}")
            with text_member(archive, barcodes_member) as handle:
                barcodes = [line.rstrip("\n") for line in handle]
            states = []
            for barcode in barcodes:
                if barcode.endswith("-1"):
                    states.append(0)
                elif barcode.endswith("-2"):
                    states.append(1)
                else:
                    raise RuntimeError(f"Unexpected barcode suffix for {donor}: {barcode}")
            if set(states) != {0, 1}:
                raise RuntimeError(f"Both states are not represented for {donor}")
            counts = [array("q", [0]) * len(features), array("q", [0]) * len(features)]
            with text_member(archive, matrix_member) as handle:
                rows, columns, expected_entries = parse_mtx_header(handle)
                if rows != len(features) or columns != len(barcodes):
                    raise RuntimeError(f"Dimension mismatch for {donor}: {rows}x{columns}")
                entries_seen = 0
                for line in handle:
                    if not line.strip():
                        continue
                    row, column, value = line.split()
                    counts[states[int(column) - 1]][int(row) - 1] += int(value)
                    entries_seen += 1
            if entries_seen != expected_entries:
                raise RuntimeError(f"Entry mismatch for {donor}: {entries_seen} != {expected_entries}")
        for state_index, state in enumerate(("nonlesional", "lesional")):
            sample_id = f"{donor}_{'NL' if state_index == 0 else 'LS'}"
            n_cells = states.count(state_index)
            sample_counts.append((sample_id, counts[state_index]))
            metadata.append({
                "dataset": "GSE203262", "sample_id": sample_id,
                "donor_id": donor, "lesion_state": state,
                "paired_primary": "yes", "n_cells": n_cells,
                "library_size": sum(counts[state_index]),
            })
            qc.append({
                "dataset": "GSE203262", "sample_id": sample_id,
                "genes": len(features), "cells": n_cells,
                "matrix_nonzero_entries": entries_seen,
                "library_size": sum(counts[state_index]),
            })
    return features, sample_counts, metadata, qc


def write_matrix(path, features, sample_counts):
    temporary = path.with_suffix(path.suffix + ".tmp")
    with gzip.open(temporary, "wt", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["gene_id", "gene_symbol", *[name for name, _ in sample_counts]])
        for index, (gene_id, symbol) in enumerate(features):
            writer.writerow([gene_id, symbol, *[counts[index] for _, counts in sample_counts]])
    temporary.replace(path)


def write_tsv(path, rows):
    temporary = path.with_suffix(path.suffix + ".tmp")
    with temporary.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    temporary.replace(path)


def locked_coverage(dataset, features, sample_counts):
    by_id = {gene_id: index for index, (gene_id, _) in enumerate(features)}
    rows = []
    for gene_id, symbol in LOCKED_GENES.items():
        index = by_id.get(gene_id)
        values = [counts[index] for _, counts in sample_counts] if index is not None else [0] * len(sample_counts)
        rows.append({
            "dataset": dataset, "gene_id": gene_id, "gene_symbol": symbol,
            "samples": len(values), "samples_nonzero": sum(value > 0 for value in values),
            "samples_count_ge_10": sum(value >= 10 for value in values),
            "total_pseudobulk_count": sum(values),
            "technical_coverage_pass": "yes" if sum(value >= 10 for value in values) >= len(values) / 2 else "no",
        })
    return rows


def main():
    args = parse_args()
    root = args.project_root.resolve()
    output = root / "data/processed/scrna_pseudobulk"
    output.mkdir(parents=True, exist_ok=True)
    all_coverage = []
    for dataset, builder in (("GSE298871", build_gse298871), ("GSE203262", build_gse203262)):
        features, sample_counts, metadata, qc = builder(root)
        write_matrix(output / f"{dataset}_donor_state_counts.tsv.gz", features, sample_counts)
        write_tsv(output / f"{dataset}_donor_state_metadata.tsv", metadata)
        write_tsv(output / f"{dataset}_aggregation_qc.tsv", qc)
        coverage = locked_coverage(dataset, features, sample_counts)
        write_tsv(output / f"{dataset}_locked_gene_coverage.tsv", coverage)
        all_coverage.extend(coverage)
        print(f"{dataset}\tgenes={len(features)}\tsamples={len(sample_counts)}\tdonors={len(sample_counts)//2}", flush=True)
    write_tsv(output / "locked_gene_coverage_combined.tsv", all_coverage)
    print("SUMMARY\tPASS\tdatasets=2")


if __name__ == "__main__":
    main()
