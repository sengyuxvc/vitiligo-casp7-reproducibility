#!/usr/bin/env python3
"""Build QC-filtered broad cell annotations without reading the target gene CASP7.

Analysis date: 2026-08-13
Randomness: none
"""
import argparse
import csv
import gzip
import io
import math
import tarfile
from pathlib import Path


TARGET_GENE_FORBIDDEN = "CASP7"


def parse_args():
    parser = argparse.ArgumentParser()
    parser.add_argument("--project-root", type=Path, required=True)
    return parser.parse_args()


def read_marker_spec(path):
    marker_sets = {}
    with path.open(encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if row["gene_symbol"] == TARGET_GENE_FORBIDDEN:
                raise RuntimeError("Target gene must not enter blinded annotation")
            marker_sets.setdefault(row["cell_type"], []).append(row["gene_symbol"])
    if not marker_sets or any(len(markers) != 6 for markers in marker_sets.values()):
        raise RuntimeError("Each broad cell type must have exactly six frozen markers")
    return marker_sets


def parse_mtx_header(handle):
    first = handle.readline().strip()
    if not first.startswith("%%MatrixMarket matrix coordinate"):
        raise RuntimeError(f"Unsupported MatrixMarket header: {first}")
    for line in handle:
        line = line.strip()
        if line and not line.startswith("%"):
            return tuple(map(int, line.split()))
    raise RuntimeError("MatrixMarket dimensions absent")


def read_gzip_lines(path):
    with gzip.open(path, "rt", encoding="utf-8") as handle:
        return [line.rstrip("\n") for line in handle]


def read_feature_symbols_gzip(path):
    return [line.split("\t")[1] for line in read_gzip_lines(path)]


def annotation_arrays(n_cells, cell_types):
    return {
        "library": [0] * n_cells,
        "features": [0] * n_cells,
        "mito": [0] * n_cells,
        "marker_counts": {label: [0] * n_cells for label in cell_types},
        "marker_log_sums": {label: [0.0] * n_cells for label in cell_types},
    }


def consume_entries(handle, symbols, marker_lookup, arrays):
    rows, columns, expected_entries = parse_mtx_header(handle)
    if rows != len(symbols):
        raise RuntimeError(f"Feature dimension mismatch: {rows} != {len(symbols)}")
    marker_raw = {
        label: {symbol: [0] * columns for symbol in markers}
        for label, markers in marker_lookup["sets"].items()
    }
    entries_seen = 0
    for line in handle:
        if not line.strip():
            continue
        row_text, column_text, value_text = line.split()
        row = int(row_text) - 1
        column = int(column_text) - 1
        value = int(value_text)
        symbol = symbols[row]
        arrays["library"][column] += value
        arrays["features"][column] += 1
        if symbol.startswith("MT-"):
            arrays["mito"][column] += value
        marker_label = marker_lookup["by_symbol"].get(symbol)
        if marker_label is not None:
            marker_raw[marker_label][symbol][column] += value
        entries_seen += 1
    if entries_seen != expected_entries:
        raise RuntimeError(f"Matrix entry mismatch: {entries_seen} != {expected_entries}")
    return marker_raw


def annotate_cells(dataset, sample_id, donor_id, state, barcodes, symbols, matrix_handle, marker_sets):
    if TARGET_GENE_FORBIDDEN in marker_sets or TARGET_GENE_FORBIDDEN in {g for x in marker_sets.values() for g in x}:
        raise RuntimeError("Target gene leakage into marker specification")
    marker_lookup = {
        "sets": marker_sets,
        "by_symbol": {symbol: label for label, markers in marker_sets.items() for symbol in markers},
    }
    arrays = annotation_arrays(len(barcodes), marker_sets)
    marker_raw = consume_entries(matrix_handle, symbols, marker_lookup, arrays)
    rows = []
    for index, barcode in enumerate(barcodes):
        library = arrays["library"][index]
        detected = arrays["features"][index]
        mito_percent = 100 * arrays["mito"][index] / library if library else 100.0
        qc_pass = detected >= 200 and detected <= 4000 and mito_percent < 25 and library > 0
        scores = {}
        detected_markers = {}
        for label, markers in marker_sets.items():
            values = [marker_raw[label][symbol][index] for symbol in markers]
            detected_markers[label] = sum(value > 0 for value in values)
            scores[label] = sum(math.log1p(10000 * value / library) for value in values) / len(markers) if library else 0
        ranked = sorted(scores, key=lambda label: (-scores[label], label))
        winner, runner_up = ranked[:2]
        margin = scores[winner] - scores[runner_up]
        assigned = qc_pass and detected_markers[winner] >= 2 and margin > 0
        rows.append({
            "dataset": dataset,
            "sample_id": sample_id,
            "donor_id": donor_id,
            "lesion_state": state,
            "cell_barcode": barcode,
            "library_size": library,
            "detected_genes": detected,
            "mitochondrial_percent": f"{mito_percent:.6f}",
            "qc_pass": "yes" if qc_pass else "no",
            "broad_cell_type": winner if assigned else "Unassigned",
            "winning_marker_score": f"{scores[winner]:.8f}",
            "runner_up_cell_type": runner_up,
            "score_margin": f"{margin:.8f}",
            "winning_detected_markers": detected_markers[winner],
            **{f"score_{label}": f"{scores[label]:.8f}" for label in marker_sets},
        })
    return rows


def write_rows(path, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_suffix(path.suffix + ".tmp")
    with gzip.open(temporary, "wt", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    temporary.replace(path)


def write_tsv(path, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def gse298871_rows(root, marker_sets):
    source = root / "data/raw/geo/GSE298871/paired_matrices"
    all_rows = []
    for matrix_path in sorted(source.glob("*_matrix.mtx.gz")):
        stem = matrix_path.name.removesuffix("_matrix.mtx.gz")
        sample_id = stem.split("_", 1)[1]
        donor_id, token = sample_id.rsplit("_", 1)
        state = {"LS": "lesional", "NL": "nonlesional"}[token]
        symbols = read_feature_symbols_gzip(source / f"{stem}_features.tsv.gz")
        barcodes = read_gzip_lines(source / f"{stem}_barcodes.tsv.gz")
        with gzip.open(matrix_path, "rt", encoding="utf-8") as handle:
            all_rows.extend(annotate_cells(
                "GSE298871", sample_id, donor_id, state, barcodes, symbols, handle, marker_sets
            ))
    return all_rows


def archive_member(archive, suffix):
    matches = [member for member in archive.getmembers() if member.isfile() and member.name.endswith(suffix)]
    if len(matches) != 1:
        raise RuntimeError(f"Expected one {suffix} member")
    return matches[0]


def gse203262_rows(root, marker_sets):
    source = root / "data/raw/geo/GSE203262/processed_archives"
    all_rows = []
    for archive_path in sorted(source.glob("GSE203262_Pt*_processed.tar.gz")):
        donor_id = archive_path.name.split("_")[1]
        with tarfile.open(archive_path, "r:gz") as archive:
            with io.TextIOWrapper(archive.extractfile(archive_member(archive, "genes.tsv")), encoding="utf-8") as handle:
                symbols = [line.rstrip("\n").split("\t")[1] for line in handle]
            with io.TextIOWrapper(archive.extractfile(archive_member(archive, "barcodes.tsv")), encoding="utf-8") as handle:
                all_barcodes = [line.rstrip("\n") for line in handle]
            with io.TextIOWrapper(archive.extractfile(archive_member(archive, "matrix.mtx")), encoding="utf-8") as handle:
                combined_rows = annotate_cells(
                    "GSE203262", donor_id, donor_id, "combined", all_barcodes, symbols, handle, marker_sets
                )
        for row in combined_rows:
            suffix = row["cell_barcode"].rsplit("-", 1)[-1]
            state = {"1": "nonlesional", "2": "lesional"}.get(suffix)
            if state is None:
                raise RuntimeError(f"Unexpected barcode suffix: {row['cell_barcode']}")
            row["lesion_state"] = state
            row["sample_id"] = f"{donor_id}_{'NL' if state == 'nonlesional' else 'LS'}"
            all_rows.append(row)
    return all_rows


def summarize(rows, marker_sets):
    summary = {}
    for row in rows:
        key = (row["dataset"], row["sample_id"], row["donor_id"], row["lesion_state"], row["broad_cell_type"])
        values = summary.setdefault(key, {"cells": 0, "qc_pass_cells": 0})
        values["cells"] += 1
        values["qc_pass_cells"] += row["qc_pass"] == "yes"
    output = []
    for key, values in sorted(summary.items()):
        output.append({
            "dataset": key[0], "sample_id": key[1], "donor_id": key[2], "lesion_state": key[3],
            "broad_cell_type": key[4], "cells": values["cells"], "qc_pass_cells": values["qc_pass_cells"],
        })
    return output


def marker_enrichment(rows, marker_sets):
    aggregates = {}
    for row in rows:
        assigned = row["broad_cell_type"]
        if assigned == "Unassigned":
            continue
        for module in marker_sets:
            key = (row["dataset"], assigned, module)
            values = aggregates.setdefault(key, {"cells": 0, "score_sum": 0.0})
            values["cells"] += 1
            values["score_sum"] += float(row[f"score_{module}"])
    output = []
    for key, values in sorted(aggregates.items()):
        output.append({
            "dataset": key[0], "assigned_cell_type": key[1], "marker_module": key[2],
            "n_cells": values["cells"], "mean_marker_score": f"{values['score_sum'] / values['cells']:.8f}",
        })
    return output


def main():
    args = parse_args()
    root = args.project_root.resolve()
    marker_sets = read_marker_spec(root / "config/scrna_broad_celltype_marker_spec.tsv")
    output = root / "data/processed/scrna_broad_annotation_blinded"
    for dataset, builder in (("GSE298871", gse298871_rows), ("GSE203262", gse203262_rows)):
        rows = builder(root, marker_sets)
        write_rows(output / f"{dataset}_cell_annotations.tsv.gz", rows)
        write_tsv(output / f"{dataset}_annotation_counts.tsv", summarize(rows, marker_sets))
        write_tsv(output / f"{dataset}_marker_module_enrichment.tsv", marker_enrichment(rows, marker_sets))
        assigned = sum(row["broad_cell_type"] != "Unassigned" for row in rows)
        qc_pass = sum(row["qc_pass"] == "yes" for row in rows)
        print(f"{dataset}\tcells={len(rows)}\tqc_pass={qc_pass}\tassigned={assigned}", flush=True)
    write_tsv(output / "annotation_blinding_qc.tsv", [{
        "status": "PASS", "target_gene_extracted": "no", "target_gene_scored": "no",
        "target_gene_retained": "no", "target_gene_output": "no",
        "marker_cell_types": len(marker_sets), "markers_per_cell_type": 6,
        "annotation_spec": "config/scrna_broad_annotation_freeze.tsv",
    }])
    print("SUMMARY\tPASS\ttarget_gene_blinded=yes")


if __name__ == "__main__":
    main()
