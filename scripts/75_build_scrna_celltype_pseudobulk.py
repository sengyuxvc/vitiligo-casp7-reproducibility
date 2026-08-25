#!/usr/bin/env python3
"""Aggregate raw counts by donor, state, and frozen broad cell type."""
import argparse
import csv
import gzip
import io
import tarfile
from array import array
from pathlib import Path


def arguments():
    parser = argparse.ArgumentParser()
    parser.add_argument("--project-root", type=Path, required=True)
    return parser.parse_args()


def read_annotations(path):
    result = {}
    with gzip.open(path, "rt", encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if row["qc_pass"] == "yes" and row["broad_cell_type"] != "Unassigned":
                result[(row["sample_id"], row["cell_barcode"])] = row["broad_cell_type"]
    return result


def dimensions(handle):
    first = handle.readline().strip()
    if not first.startswith("%%MatrixMarket matrix coordinate"):
        raise RuntimeError("Unsupported MatrixMarket format")
    for line in handle:
        if line.strip() and not line.startswith("%"):
            return tuple(map(int, line.split()))
    raise RuntimeError("Matrix dimensions absent")


def add_matrix(handle, symbols, barcodes, sample_ids, donor_ids, states, label_map, groups):
    rows, columns, expected = dimensions(handle)
    if rows != len(symbols) or columns != len(barcodes):
        raise RuntimeError("Matrix dimensions do not match features/barcodes")
    column_groups = {}
    for index, (barcode, sample, donor, state) in enumerate(
        zip(barcodes, sample_ids, donor_ids, states), start=1
    ):
        cell_type = label_map.get((sample, barcode))
        if cell_type is None:
            continue
        key = (donor, state, cell_type)
        if key not in groups:
            groups[key] = {
                "counts": array("q", [0]) * len(symbols),
                "cells": 0,
                "library_size": 0,
            }
        groups[key]["cells"] += 1
        column_groups[index] = key
    seen = 0
    for line in handle:
        if not line.strip():
            continue
        row_text, column_text, value_text = line.split()
        key = column_groups.get(int(column_text))
        if key is not None:
            value = int(value_text)
            groups[key]["counts"][int(row_text) - 1] += value
            groups[key]["library_size"] += value
        seen += 1
    if seen != expected:
        raise RuntimeError(f"Entry mismatch: {seen} != {expected}")


def gzip_lines(path):
    with gzip.open(path, "rt", encoding="utf-8") as handle:
        return [line.rstrip("\n") for line in handle]


def build_298871(root, labels):
    source = root / "data/raw/geo/GSE298871/paired_matrices"
    features, groups = None, {}
    for path in sorted(source.glob("*_matrix.mtx.gz")):
        stem = path.name.removesuffix("_matrix.mtx.gz")
        sample = stem.split("_", 1)[1]
        donor, token = sample.rsplit("_", 1)
        state = {"LS": "lesional", "NL": "nonlesional"}[token]
        feature_rows = [line.split("\t")[:2] for line in gzip_lines(source / f"{stem}_features.tsv.gz")]
        current = [(row[0].split(".")[0], row[1]) for row in feature_rows]
        if features is None:
            features = current
        elif features != current:
            raise RuntimeError("GSE298871 feature order differs between samples")
        barcodes = gzip_lines(source / f"{stem}_barcodes.tsv.gz")
        with gzip.open(path, "rt", encoding="utf-8") as handle:
            add_matrix(
                handle, [row[1] for row in features], barcodes,
                [sample] * len(barcodes), [donor] * len(barcodes), [state] * len(barcodes),
                labels, groups,
            )
    return features, groups


def member(archive, suffix):
    found = [item for item in archive.getmembers() if item.isfile() and item.name.endswith(suffix)]
    if len(found) != 1:
        raise RuntimeError(f"Expected one {suffix} member")
    return found[0]


def build_203262(root, labels):
    source = root / "data/raw/geo/GSE203262/processed_archives"
    features, groups = None, {}
    for path in sorted(source.glob("GSE203262_Pt*_processed.tar.gz")):
        donor = path.name.split("_")[1]
        with tarfile.open(path, "r:gz") as archive:
            with io.TextIOWrapper(archive.extractfile(member(archive, "genes.tsv")), encoding="utf-8") as handle:
                current = []
                for line in handle:
                    row = line.rstrip("\n").split("\t")
                    current.append((row[0].split(".")[0], row[1]))
            if features is None:
                features = current
            elif features != current:
                raise RuntimeError("GSE203262 feature order differs between donors")
            with io.TextIOWrapper(archive.extractfile(member(archive, "barcodes.tsv")), encoding="utf-8") as handle:
                barcodes = [line.rstrip("\n") for line in handle]
            states = ["nonlesional" if barcode.endswith("-1") else "lesional" for barcode in barcodes]
            samples = [f"{donor}_{'NL' if state == 'nonlesional' else 'LS'}" for state in states]
            with io.TextIOWrapper(archive.extractfile(member(archive, "matrix.mtx")), encoding="utf-8") as handle:
                add_matrix(
                    handle, [row[1] for row in features], barcodes, samples,
                    [donor] * len(barcodes), states, labels, groups,
                )
    return features, groups


def write_outputs(output, dataset, features, groups):
    ordered = sorted(groups)
    metadata = []
    for index, key in enumerate(ordered, start=1):
        donor, state, cell_type = key
        sample_id = f"{dataset}__{donor}__{'LS' if state == 'lesional' else 'NL'}__{cell_type}"
        groups[key]["sample_id"] = sample_id
        metadata.append({
            "dataset": dataset, "sample_id": sample_id, "donor_id": donor,
            "lesion_state": state, "broad_cell_type": cell_type,
            "n_cells": groups[key]["cells"], "library_size": groups[key]["library_size"],
            "passes_minimum_20_cells": "yes" if groups[key]["cells"] >= 20 else "no",
        })
    output.mkdir(parents=True, exist_ok=True)
    matrix_path = output / f"{dataset}_celltype_counts.tsv.gz"
    temporary = matrix_path.with_suffix(matrix_path.suffix + ".tmp")
    with gzip.open(temporary, "wt", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["gene_id", "gene_symbol", *[groups[key]["sample_id"] for key in ordered]])
        for row_index, (gene_id, symbol) in enumerate(features):
            writer.writerow([gene_id, symbol, *[groups[key]["counts"][row_index] for key in ordered]])
    temporary.replace(matrix_path)
    with (output / f"{dataset}_celltype_metadata.tsv").open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(metadata[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(metadata)


def main():
    root = arguments().project_root.resolve()
    annotation_dir = root / "data/processed/scrna_broad_annotation_blinded"
    output = root / "data/processed/scrna_celltype_pseudobulk"
    for dataset, builder in (("GSE298871", build_298871), ("GSE203262", build_203262)):
        labels = read_annotations(annotation_dir / f"{dataset}_cell_annotations.tsv.gz")
        features, groups = builder(root, labels)
        write_outputs(output, dataset, features, groups)
        print(f"{dataset}\tgenes={len(features)}\tpseudobulks={len(groups)}\tassigned_cells={len(labels)}")
    print("SUMMARY\tPASS\tbiological_unit=donor")


if __name__ == "__main__":
    main()
