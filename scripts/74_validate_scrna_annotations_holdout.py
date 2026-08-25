#!/usr/bin/env python3
"""Validate frozen broad annotations using independent holdout markers."""
import argparse
import csv
import gzip
import io
import math
import tarfile
from pathlib import Path


FORBIDDEN = "CASP7"


def arguments():
    parser = argparse.ArgumentParser()
    parser.add_argument("--project-root", type=Path, required=True)
    return parser.parse_args()


def markers(path):
    result = {}
    with path.open(encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if row["gene_symbol"] == FORBIDDEN:
                raise RuntimeError("Target-gene leakage")
            result.setdefault(row["cell_type"], []).append(row["gene_symbol"])
    if any(len(value) != 4 for value in result.values()):
        raise RuntimeError("Each holdout module must contain four genes")
    return result


def annotations(path):
    result = {}
    with gzip.open(path, "rt", encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if row["qc_pass"] == "yes" and row["broad_cell_type"] != "Unassigned":
                result[(row["sample_id"], row["cell_barcode"])] = (
                    row["broad_cell_type"], int(row["library_size"])
                )
    return result


def mtx_dimensions(handle):
    first = handle.readline().strip()
    if not first.startswith("%%MatrixMarket matrix coordinate"):
        raise RuntimeError("Unsupported matrix")
    for line in handle:
        if line.strip() and not line.startswith("%"):
            return tuple(map(int, line.split()))
    raise RuntimeError("Missing dimensions")


def collect(sample_id, barcodes, symbols, handle, labels, holdout, sums, cells):
    rows, columns, entries = mtx_dimensions(handle)
    if rows != len(symbols) or columns != len(barcodes):
        raise RuntimeError("Dimension mismatch")
    symbol_module = {gene: module for module, genes in holdout.items() for gene in genes}
    selected = {}
    for column, barcode in enumerate(barcodes, start=1):
        record = labels.get((sample_id, barcode))
        if record is not None:
            selected[column] = record
            cells[record[0]] = cells.get(record[0], 0) + 1
    seen = 0
    for line in handle:
        if not line.strip():
            continue
        row_text, column_text, value_text = line.split()
        column = int(column_text)
        record = selected.get(column)
        module = symbol_module.get(symbols[int(row_text) - 1])
        if record is not None and module is not None:
            assigned, library = record
            value = math.log1p(10000 * int(value_text) / library)
            sums[(assigned, module)] = sums.get((assigned, module), 0.0) + value
        seen += 1
    if seen != entries:
        raise RuntimeError("Entry mismatch")


def gzip_lines(path):
    with gzip.open(path, "rt", encoding="utf-8") as handle:
        return [line.rstrip("\n") for line in handle]


def run_298871(root, labels, holdout):
    source = root / "data/raw/geo/GSE298871/paired_matrices"
    sums, cells = {}, {}
    for path in sorted(source.glob("*_matrix.mtx.gz")):
        stem = path.name.removesuffix("_matrix.mtx.gz")
        sample = stem.split("_", 1)[1]
        symbols = [line.split("\t")[1] for line in gzip_lines(source / f"{stem}_features.tsv.gz")]
        barcodes = gzip_lines(source / f"{stem}_barcodes.tsv.gz")
        with gzip.open(path, "rt", encoding="utf-8") as handle:
            collect(sample, barcodes, symbols, handle, labels, holdout, sums, cells)
    return sums, cells


def member(archive, suffix):
    found = [item for item in archive.getmembers() if item.isfile() and item.name.endswith(suffix)]
    if len(found) != 1:
        raise RuntimeError(f"Expected one {suffix}")
    return found[0]


def run_203262(root, labels, holdout):
    source = root / "data/raw/geo/GSE203262/processed_archives"
    sums, cells = {}, {}
    for path in sorted(source.glob("GSE203262_Pt*_processed.tar.gz")):
        donor = path.name.split("_")[1]
        with tarfile.open(path, "r:gz") as archive:
            with io.TextIOWrapper(archive.extractfile(member(archive, "genes.tsv")), encoding="utf-8") as handle:
                symbols = [line.rstrip("\n").split("\t")[1] for line in handle]
            with io.TextIOWrapper(archive.extractfile(member(archive, "barcodes.tsv")), encoding="utf-8") as handle:
                raw_barcodes = [line.rstrip("\n") for line in handle]
            sample_barcodes = []
            for barcode in raw_barcodes:
                state = "NL" if barcode.endswith("-1") else "LS"
                sample_barcodes.append((f"{donor}_{state}", barcode))
            remapped = {}
            for column, (sample, barcode) in enumerate(sample_barcodes, start=1):
                record = labels.get((sample, barcode))
                if record is not None:
                    remapped[(donor, barcode)] = record
            donor_labels = {(donor, barcode): value for (_, barcode), value in remapped.items()}
            proxy = {(donor, barcode): value for (donor, barcode), value in donor_labels.items()}
            with io.TextIOWrapper(archive.extractfile(member(archive, "matrix.mtx")), encoding="utf-8") as handle:
                # Combined archive barcodes retain state suffixes; use donor as the temporary sample key.
                collect(donor, raw_barcodes, symbols, handle, proxy, holdout, sums, cells)
    return sums, cells


def rows(dataset, holdout, sums, cells):
    output = []
    for assigned in sorted(cells):
        scores = {
            module: sums.get((assigned, module), 0.0) / cells[assigned] / len(genes)
            for module, genes in holdout.items()
        }
        winner = max(scores, key=scores.get)
        for module in holdout:
            output.append({
                "dataset": dataset, "assigned_cell_type": assigned, "holdout_module": module,
                "n_cells": cells[assigned], "mean_holdout_score": f"{scores[module]:.8f}",
                "winning_holdout_module": winner,
                "self_module_wins": "yes" if winner == assigned else "no",
            })
    return output


def write(path, records):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(records[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(records)


def main():
    root = arguments().project_root.resolve()
    holdout = markers(root / "config/scrna_broad_celltype_holdout_markers.tsv")
    ann_dir = root / "data/processed/scrna_broad_annotation_blinded"
    output = []
    for dataset, runner in (("GSE298871", run_298871), ("GSE203262", run_203262)):
        label_map = annotations(ann_dir / f"{dataset}_cell_annotations.tsv.gz")
        sums, cells = runner(root, label_map, holdout)
        current = rows(dataset, holdout, sums, cells)
        output.extend(current)
        primary = [row for row in current if row["assigned_cell_type"] == "Keratinocyte"]
        status = primary[0]["self_module_wins"] if primary else "no"
        print(f"{dataset}\tannotated_cells={sum(cells.values())}\tkeratinocyte_holdout_pass={status}")
    write(ann_dir / "holdout_marker_validation.tsv", output)
    if not all(row["self_module_wins"] == "yes" for row in output if row["assigned_cell_type"] == "Keratinocyte"):
        raise RuntimeError("Keratinocyte holdout validation failed")
    print("SUMMARY\tPASS\tkeratinocyte_holdout_validation=both_datasets")


if __name__ == "__main__":
    main()
